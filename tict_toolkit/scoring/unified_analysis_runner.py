#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
统一分析脚本（修复版 v5）

v3 改动（基于 v2）：
1. 去掉 PyMOL RMSD：用 BioPython + numpy Kabsch 算法替代
   - 新辅助函数：_extract_ca_coords, _extract_ligand_heavy_coords, _kabsch_rmsd
   - _calculate_optimized_rmsd_matrix 完全重写，无任何 PyMOL 调用
2. 新增 sequence 列：从文件夹任意一个 CIF 提取 Chain B 序列，
   并将 folder_name 末尾残基编号对应位置替换为 '*'

v4 改动（基于 v3）：
3. 新增 dihedral3：平面(C9,C8,N14) 与 平面(C4,C5,C17) 的夹角

v5 改动（基于 v4，2026-05-07）：
4. 删除 dihedral2（平面 C4,C5,C6 vs 平面 C7,C8,C9），新增 dihedral_donor：
   - dihedral_donor 为 4 原子扭转角 C17-C5-C6-C7，使用与 dihedral1 相同的
     calculate_dihedral_angle 计算（per-sample 存带符号原始值）
   - 聚合时对各 sample 取 abs() 再求均值 → 列名 dihedral_donor_mean
   - merge 阶段在 combined_analysis_results.csv 中追加
     dihedral_donor_final = min(dihedral_donor_mean, abs(180 - dihedral_donor_mean))
5. 不再写出 dihedral2 / dihedral2_mean 相关字段。
"""

import os
import sys
import glob
import json
import csv
import re
import time
import gc
import tempfile
import logging
import argparse
import subprocess
from pathlib import Path
from multiprocessing import Pool, cpu_count
from concurrent.futures import ProcessPoolExecutor, as_completed
import pandas as pd
import numpy as np
from tqdm import tqdm
from datetime import datetime, timedelta
from typing import List, Tuple, Optional, Dict

# BioPython
try:
    from Bio.PDB import MMCIFParser, PDBParser, PDBIO
    from Bio.PDB.SASA import ShrakeRupley
    from Bio.PDB.Polypeptide import protein_letters_3to1
    def three_to_one(resname: str) -> str:
        """Convert 3-letter residue code to 1-letter; raises KeyError if unknown."""
        return protein_letters_3to1[resname.upper()]
    HAS_BIOPYTHON = True
except ImportError:
    HAS_BIOPYTHON = False
    print("警告: BioPython 未安装，SASA/RMSD 计算将跳过")

import psutil

logger = logging.getLogger(__name__)


# ===========================================================================
# 时间线管理器
# ===========================================================================

class TimelineManager:
    """时间线管理器：跟踪和显示分析进度"""

    def __init__(self):
        self.start_time = datetime.now()
        self.checkpoints = []
        self.current_step = 0
        self.total_steps = 3

    def add_checkpoint(self, message, step_name=None):
        current_time = datetime.now()
        elapsed = current_time - self.start_time
        self.checkpoints.append({'time': current_time, 'elapsed': elapsed,
                                  'message': message, 'step': step_name})
        print(f"[{self._fmt(elapsed)}] {message}")

    def start_step(self, step_name, total_items=None):
        self.current_step += 1
        suffix = f" (共{total_items}项)" if total_items else ""
        self.add_checkpoint(f"步骤 {self.current_step}/{self.total_steps}: 开始{step_name}{suffix}", step_name)

    def update_progress(self, current, total, item_name="项目"):
        if total > 0:
            pct = current / total * 100
            elapsed = datetime.now() - self.start_time
            if current > 0:
                eta = timedelta(seconds=int(elapsed.total_seconds() / current * (total - current)))
                print(f"[{self._fmt(elapsed)}] {item_name}: {current}/{total} ({pct:.1f}%) - 预计剩余: {self._fmt(eta)}")
            else:
                print(f"[{self._fmt(elapsed)}] {item_name}: {current}/{total} ({pct:.1f}%)")

    def complete_step(self, step_name, success_count=None, total_count=None):
        suffix = f" ({success_count}/{total_count} 成功)" if success_count is not None else ""
        self.add_checkpoint(f"步骤 {self.current_step}/{self.total_steps}: 完成{step_name}{suffix}", step_name)

    def get_summary(self):
        total = datetime.now() - self.start_time
        print("\n" + "=" * 60)
        print("时间线摘要")
        print("=" * 60)
        for i, cp in enumerate(self.checkpoints):
            print(f"{i+1:2d}. [{self._fmt(cp['elapsed'])}] {cp['message']}")
        print(f"\n总耗时: {self._fmt(total)}")

    @staticmethod
    def _fmt(td):
        s = int(td.total_seconds())
        h, m, sec = s // 3600, (s % 3600) // 60, s % 60
        return f"{h:02d}:{m:02d}:{sec:02d}" if h > 0 else f"{m:02d}:{sec:02d}"


# ===========================================================================
# numpy 二面角计算（仿 batch_affinity_analysis_final_ver3.py）
# ===========================================================================

def calculate_dihedral_angle(p1: np.ndarray, p2: np.ndarray,
                              p3: np.ndarray, p4: np.ndarray) -> float:
    """计算由4个原子坐标定义的二面角（度数）"""
    try:
        b1 = p2 - p1
        b2 = p3 - p2
        b3 = p4 - p3
        b2_norm = b2 / np.linalg.norm(b2)
        n1 = np.cross(b1, b2)
        n2 = np.cross(b2, b3)
        n1 = n1 / np.linalg.norm(n1)
        n2 = n2 / np.linalg.norm(n2)
        m1 = np.cross(n1, b2_norm)
        x = np.dot(n1, n2)
        y = np.dot(m1, n2)
        return round(float(np.degrees(np.arctan2(y, x))), 2)
    except Exception as e:
        logger.warning(f"计算二面角失败: {e}")
        return float('nan')


def calculate_plane_dihedral(plane1_points: List[np.ndarray],
                              plane2_points: List[np.ndarray]) -> float:
    """计算两个平面法向量的夹角（度数）"""
    try:
        v1 = plane1_points[1] - plane1_points[0]
        v2 = plane1_points[2] - plane1_points[0]
        n1 = np.cross(v1, v2)
        n1 = n1 / np.linalg.norm(n1)
        v3 = plane2_points[1] - plane2_points[0]
        v4 = plane2_points[2] - plane2_points[0]
        n2 = np.cross(v3, v4)
        n2 = n2 / np.linalg.norm(n2)
        cos_angle = np.clip(np.dot(n1, n2), -1.0, 1.0)
        return round(float(np.degrees(np.arccos(np.abs(cos_angle)))), 2)
    except Exception as e:
        logger.warning(f"计算平面二面角失败: {e}")
        return float('nan')


# ===========================================================================
# CIF 原子坐标提取（BioPython，无 PyMOL）
# ===========================================================================

def _get_ligand_atom_coords(cif_file: str, ligand_name: str,
                             atom_name: str) -> Optional[np.ndarray]:
    """
    从 CIF 文件中提取指定配体残基的指定原子坐标。

    Args:
        cif_file: CIF 文件路径
        ligand_name: 残基名（如 'PAPDGLY'）
        atom_name: 原子名（如 'C15'）

    Returns:
        shape (3,) 的 ndarray，未找到时返回 None
    """
    if not HAS_BIOPYTHON:
        return None
    try:
        parser = MMCIFParser(QUIET=True)
        structure = parser.get_structure('s', cif_file)
        for model in structure:
            for chain in model:
                for residue in chain:
                    if residue.resname.strip() == ligand_name:
                        if atom_name in residue:
                            return np.array(residue[atom_name].coord)
        logger.warning(f"未在 {Path(cif_file).name} 中找到 {ligand_name}/{atom_name}")
        return None
    except Exception as e:
        logger.warning(f"提取原子坐标失败 ({cif_file}): {e}")
        return None


# ===========================================================================
# Kabsch RMSD 辅助函数（纯 numpy，替代 PyMOL）
# ===========================================================================

def _extract_ca_coords(cif_file: str) -> Optional[np.ndarray]:
    """
    从 CIF 文件提取蛋白质 CA 原子坐标（按 chain+residue 顺序）。

    Returns:
        shape (N, 3) 的 ndarray，失败时返回 None
    """
    if not HAS_BIOPYTHON:
        return None
    try:
        parser = MMCIFParser(QUIET=True)
        structure = parser.get_structure('s', cif_file)
        coords = []
        for model in structure:
            for chain in model:
                for residue in chain:
                    # 只取氨基酸残基（排除 HETATM 配体）
                    if residue.id[0] == ' ' and 'CA' in residue:
                        coords.append(residue['CA'].coord)
            break  # 只取第一个 model
        if len(coords) == 0:
            logger.warning(f"未在 {Path(cif_file).name} 中找到 CA 原子")
            return None
        return np.array(coords, dtype=float)
    except Exception as e:
        logger.warning(f"提取 CA 坐标失败 ({cif_file}): {e}")
        return None


def _extract_ligand_heavy_coords(cif_file: str,
                                  ligand_name: str = "PAPDGLY") -> Optional[np.ndarray]:
    """
    从 CIF 文件提取配体全部重原子坐标（排除氢）。

    Returns:
        shape (M, 3) 的 ndarray，失败时返回 None
    """
    if not HAS_BIOPYTHON:
        return None
    try:
        parser = MMCIFParser(QUIET=True)
        structure = parser.get_structure('s', cif_file)
        coords = []
        for model in structure:
            for chain in model:
                for residue in chain:
                    if residue.resname.strip() == ligand_name:
                        for atom in residue:
                            if not atom.element or atom.element.upper() != 'H':
                                coords.append(atom.coord)
            break  # 只取第一个 model
        if len(coords) == 0:
            logger.warning(f"未在 {Path(cif_file).name} 中找到配体 {ligand_name} 重原子")
            return None
        return np.array(coords, dtype=float)
    except Exception as e:
        logger.warning(f"提取配体坐标失败 ({cif_file}): {e}")
        return None


def _kabsch_rmsd(mobile_ca: np.ndarray, ref_ca: np.ndarray,
                 mobile_lig: np.ndarray, ref_lig: np.ndarray) -> float:
    """
    Kabsch 算法：
    1. 用 CA 坐标对（mobile_ca vs ref_ca）求最优旋转矩阵 R
    2. 将 R 应用到 mobile_lig，计算 vs ref_lig 的 RMSD

    要求 mobile_ca 与 ref_ca 行数相同（对应残基数）。
    mobile_lig 与 ref_lig 行数相同（对应配体重原子数）。

    Returns:
        RMSD 值（float），失败时返回 nan
    """
    try:
        # 去中心化 CA
        ref_ca_c = ref_ca - ref_ca.mean(axis=0)
        mob_ca_c = mobile_ca - mobile_ca.mean(axis=0)

        # SVD 求旋转矩阵
        H = mob_ca_c.T @ ref_ca_c
        U, S, Vt = np.linalg.svd(H)
        # 检查反射
        d = np.linalg.det(Vt.T @ U.T)
        D = np.diag([1.0, 1.0, d])
        R = Vt.T @ D @ U.T

        # 旋转 mobile_lig（先去中心化 mobile_ca，再平移到 ref_ca 中心）
        mob_lig_c = mobile_lig - mobile_ca.mean(axis=0)
        mob_lig_rot = (R @ mob_lig_c.T).T + ref_ca.mean(axis=0)

        # 计算配体 RMSD
        diff = mob_lig_rot - ref_lig
        rmsd = float(np.sqrt(np.mean(np.sum(diff ** 2, axis=1))))
        return rmsd
    except Exception as e:
        logger.warning(f"Kabsch RMSD 计算失败: {e}")
        return float('nan')


# ===========================================================================
# SASA 计算（纯 BioPython）
# ===========================================================================

def _calculate_sasa_biopython(cif_file: str, ligand_name: str = "PAPDGLY") -> float:
    """
    用 BioPython ShrakeRupley 计算配体在蛋白质环境中的 SASA。

    Args:
        cif_file: CIF 文件路径
        ligand_name: 配体残基名

    Returns:
        SASA 值（Å²），失败时返回 nan
    """
    if not HAS_BIOPYTHON:
        return float('nan')
    try:
        parser = MMCIFParser(QUIET=True)
        structure = parser.get_structure('s', cif_file)
        sr = ShrakeRupley()
        sr.compute(structure, level="R")
        total = 0.0
        found = False
        for model in structure:
            for chain in model:
                for residue in chain:
                    if residue.resname.strip() == ligand_name:
                        total += residue.sasa
                        found = True
        if not found:
            logger.warning(f"未找到配体残基 {ligand_name} in {Path(cif_file).name}")
            return 0.0
        return round(total, 2)
    except Exception as e:
        logger.warning(f"SASA 计算失败 ({cif_file}): {e}")
        return float('nan')


# ===========================================================================
# 二面角计算（纯 numpy，无 PyMOL）
# ===========================================================================

def _calculate_dihedrals_numpy(cif_file: str,
                                ligand_name: str = "PAPDGLY") -> Tuple[float, float, float]:
    """
    从 CIF 文件提取原子坐标，用 numpy 计算三个二面角。

    dihedral1:       C15-C7-C8-C9（4 原子扭转角）
    dihedral_donor:  C17-C5-C6-C7（4 原子扭转角，与 dihedral1 同算法）
    dihedral3:       平面(C9,C8,N14) 与 平面(C4,C5,C17) 的夹角

    Returns:
        (dihedral1, dihedral_donor, dihedral3)，失败时对应值为 nan
    """
    atom_names = ['C4', 'C5', 'C6', 'C7', 'C8', 'C9', 'C15', 'C17', 'N14']
    coords: Dict[str, Optional[np.ndarray]] = {}
    for name in atom_names:
        coords[name] = _get_ligand_atom_coords(cif_file, ligand_name, name)

    # dihedral1: C15-C7-C8-C9
    if all(coords[a] is not None for a in ['C15', 'C7', 'C8', 'C9']):
        dihedral1 = calculate_dihedral_angle(coords['C15'], coords['C7'],
                                              coords['C8'], coords['C9'])
    else:
        logger.warning(f"dihedral1 缺少原子坐标: {cif_file}")
        dihedral1 = float('nan')

    # dihedral_donor: C17-C5-C6-C7（与 dihedral1 同算法）
    if all(coords[a] is not None for a in ['C17', 'C5', 'C6', 'C7']):
        dihedral_donor = calculate_dihedral_angle(coords['C17'], coords['C5'],
                                                   coords['C6'], coords['C7'])
    else:
        logger.warning(f"dihedral_donor 缺少原子坐标: {cif_file}")
        dihedral_donor = float('nan')

    # dihedral3: 平面(C9,C8,N14) vs 平面(C4,C5,C17)
    if all(coords[a] is not None for a in ['C9', 'C8', 'N14', 'C4', 'C5', 'C17']):
        dihedral3 = calculate_plane_dihedral(
            [coords['C9'], coords['C8'], coords['N14']],
            [coords['C4'], coords['C5'], coords['C17']]
        )
    else:
        logger.warning(f"dihedral3 缺少原子坐标: {cif_file}")
        dihedral3 = float('nan')

    return dihedral1, dihedral_donor, dihedral3


# ===========================================================================
# SASA + 二面角（纯 BioPython + numpy，无 PyMOL）
# ===========================================================================

def _calculate_sasa_and_dihedrals(cif_files: List[str],
                                   best_fixed_idx: int,
                                   ligand_name: str = "PAPDGLY"):
    """
    对所有 CIF 文件计算 SASA 和二面角，不使用 PyMOL。

    Args:
        cif_files: CIF 文件路径列表
        best_fixed_idx: 最优参考样本索引（此处仅供打印，SASA/二面角独立于对齐）
        ligand_name: 配体残基名

    Returns:
        (sasa_list, dihedral_list)
        dihedral_list[i] = (dihedral1, dihedral_donor, dihedral3)
    """
    sasa_results = []
    dihedral_results = []

    for i, cif_file in enumerate(cif_files):
        print(f"计算 SASA + 二面角 [{i+1}/{len(cif_files)}]: {Path(cif_file).name}")

        sasa = _calculate_sasa_biopython(cif_file, ligand_name)
        d1, d_donor, d3 = _calculate_dihedrals_numpy(cif_file, ligand_name)

        sasa_results.append(sasa)
        dihedral_results.append((d1, d_donor, d3))

    return sasa_results, dihedral_results


# ===========================================================================
# RMSD 矩阵（纯 numpy Kabsch，替代 PyMOL）
# ===========================================================================

def _calculate_optimized_rmsd_matrix(cif_files: List[str],
                                      ligand_name: str = "PAPDGLY") -> Dict:
    """
    用 BioPython + numpy Kabsch 算法计算 RMSD 矩阵（上三角 + 对称填充）。
    以蛋白质 CA 坐标做超位，计算配体重原子 RMSD。
    使用 None 初始化区分"未计算"与"RMSD=0"。

    Returns:
        {'matrix': ..., 'best_fixed_idx': ..., 'fixed_sample_results': ...}
    """
    n = len(cif_files)
    rmsd_matrix = [[None] * n for _ in range(n)]
    for i in range(n):
        rmsd_matrix[i][i] = 0.0

    # 预提取所有 CA 坐标和配体重原子坐标
    print("预提取 CA 坐标和配体坐标...")
    ca_coords_list = []
    lig_coords_list = []
    for cif_file in cif_files:
        ca = _extract_ca_coords(cif_file)
        lig = _extract_ligand_heavy_coords(cif_file, ligand_name)
        ca_coords_list.append(ca)
        lig_coords_list.append(lig)

    fixed_sample_results = []

    for fixed_idx in range(n):
        print(f"固定样本 {fixed_idx}: {Path(cif_files[fixed_idx]).name}")
        ref_ca = ca_coords_list[fixed_idx]
        ref_lig = lig_coords_list[fixed_idx]

        for mobile_idx in range(fixed_idx + 1, n):
            mob_ca = ca_coords_list[mobile_idx]
            mob_lig = lig_coords_list[mobile_idx]

            # 检查坐标有效性及维度匹配
            if (ref_ca is None or mob_ca is None or
                    ref_lig is None or mob_lig is None):
                rmsd = float('nan')
            elif ref_ca.shape[0] != mob_ca.shape[0]:
                logger.warning(
                    f"CA 原子数不匹配: fixed={ref_ca.shape[0]}, mobile={mob_ca.shape[0]}"
                    f" ({Path(cif_files[mobile_idx]).name} vs {Path(cif_files[fixed_idx]).name})"
                )
                rmsd = float('nan')
            elif ref_lig.shape[0] != mob_lig.shape[0]:
                logger.warning(
                    f"配体原子数不匹配: fixed={ref_lig.shape[0]}, mobile={mob_lig.shape[0]}"
                )
                rmsd = float('nan')
            else:
                rmsd = _kabsch_rmsd(mob_ca, ref_ca, mob_lig, ref_lig)

            rmsd_matrix[fixed_idx][mobile_idx] = rmsd
            rmsd_matrix[mobile_idx][fixed_idx] = rmsd  # 对称填充
            print(f"  sample_{mobile_idx} vs sample_{fixed_idx}: RMSD = "
                  f"{rmsd:.4f}" if not (isinstance(rmsd, float) and np.isnan(rmsd)) else
                  f"  sample_{mobile_idx} vs sample_{fixed_idx}: RMSD = nan")

        # 统计当前固定样本
        row = [rmsd_matrix[fixed_idx][j] for j in range(n) if j != fixed_idx]
        valid = [r for r in row if r is not None and not np.isnan(r)]
        if valid:
            avg_rmsd = float(np.mean(valid))
            max_rmsd = float(np.max(valid))
        else:
            # One AlphaFold 3 sample has no pair to compare. Leave the pairwise
            # mean unchanged whenever two or more models exist.
            avg_rmsd = 0.0 if n == 1 else float('nan')
            max_rmsd = 0.0 if n == 1 else float('nan')
        fixed_sample_results.append({
            'fixed_sample': fixed_idx,
            'avg_rmsd': avg_rmsd,
            'max_rmsd': max_rmsd,
            'valid_rmsds': valid
        })
        print(f"  平均RMSD: {avg_rmsd:.4f}, 最大RMSD: {max_rmsd:.4f}")

    # 选最优固定样本（avg_rmsd 最小）
    best_fixed_idx = None
    min_avg = float('inf')
    for res in fixed_sample_results:
        if not np.isnan(res['avg_rmsd']) and res['avg_rmsd'] < min_avg:
            min_avg = res['avg_rmsd']
            best_fixed_idx = res['fixed_sample']

    if best_fixed_idx is None:
        logger.warning("所有 RMSD 均无效，best_fixed_idx fallback 到 0")
        best_fixed_idx = 0

    return {
        'matrix': rmsd_matrix,
        'best_fixed_idx': best_fixed_idx,
        'fixed_sample_results': fixed_sample_results
    }


# ===========================================================================
# Chain B 序列提取 + 突变位点标记（v3 新增）
# ===========================================================================

def _extract_chain_b_sequence(cif_file: str) -> str:
    """
    从 CIF 文件提取 Chain B（binder）的氨基酸序列（单字母码）。

    按 residue sequence number 排序，未知残基用 'X' 代替。

    Returns:
        序列字符串，失败时返回 ''
    """
    if not HAS_BIOPYTHON:
        return ''
    try:
        parser = MMCIFParser(QUIET=True)
        structure = parser.get_structure('s', cif_file)
        residues = []
        for model in structure:
            for chain in model:
                if chain.id == 'B':
                    for residue in chain:
                        if residue.id[0] == ' ':  # 只取标准氨基酸
                            resseq = residue.id[1]
                            resname = residue.resname.strip()
                            try:
                                aa = three_to_one(resname)
                            except Exception:
                                aa = 'X'
                            residues.append((resseq, aa))
            break  # 只取第一个 model

        if not residues:
            logger.warning(f"未在 {Path(cif_file).name} 找到 Chain B 残基")
            return ''

        residues.sort(key=lambda x: x[0])
        return ''.join(aa for _, aa in residues)
    except Exception as e:
        logger.warning(f"提取 Chain B 序列失败 ({cif_file}): {e}")
        return ''


def _mark_mutation_site(sequence: str, folder_name: str) -> str:
    r"""
    从 folder_name 末尾提取残基编号，将序列中对应位置（1-based）替换为 '*'。

    folder_name 末尾格式：..._<res3letter><resnum>，如 'ile53'、'leu24'
    正则：末尾 _[a-zA-Z]+(\d+)$

    Returns:
        标记后的序列字符串（失败时返回原序列）
    """
    if not sequence:
        return sequence
    m = re.search(r'_[a-zA-Z]+(\d+)$', folder_name)
    if not m:
        logger.warning(f"无法从 folder_name 解析残基编号: {folder_name}")
        return sequence
    resnum = int(m.group(1))
    idx = resnum - 1  # 转为 0-based
    if idx < 0 or idx >= len(sequence):
        logger.warning(
            f"残基编号 {resnum} 超出序列长度 {len(sequence)}（folder: {folder_name}）"
        )
        return sequence
    return sequence[:idx] + '*' + sequence[idx + 1:]


# ===========================================================================
# 结果辅助函数
# ===========================================================================

def _create_error_result(folder_path: str, error_msg: str) -> Dict:
    return {
        'folder_name': Path(folder_path).name,
        'status': 'error',
        'error': error_msg,
        'avg_rmsd': float('nan'),
        'rmsd_max': float('nan'),
        'avg_sasa': float('nan'),
        'sasa_max': float('nan'),
        'dihedral1_mean': float('nan'),
        'dihedral_donor_mean': float('nan'),
        'dihedral3_mean': float('nan'),
        'sequence': '',
    }


def _save_results(results: List[Dict], fixed_sample_results: List[Dict],
                  output_dir: str) -> None:
    """保存单个文件夹的分析结果到 output_dir（使用绝对路径）"""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    detail_path = output_dir / 'results_biopython_final.csv'
    with open(detail_path, 'w', newline='', encoding='utf-8') as f:
        f.write("Sample,File,RMSD,SASA,Dihedral1,Dihedral_donor,Dihedral3\n")
        for res in results:
            f.write(f"{res['sample']},{res['file']},{res['rmsd']},"
                    f"{res['sasa']},{res['dihedral1']},{res['dihedral_donor']},{res['dihedral3']}\n")

    rmsd_path = output_dir / 'rmsd_analysis.csv'
    with open(rmsd_path, 'w', newline='', encoding='utf-8') as f:
        f.write("Fixed_Sample,Avg_RMSD,Max_RMSD\n")
        for res in fixed_sample_results:
            if not np.isnan(res['avg_rmsd']):
                f.write(f"sample_{res['fixed_sample']},"
                        f"{res['avg_rmsd']:.4f},{res['max_rmsd']:.4f}\n")


# ===========================================================================
# 单文件夹分析（不使用 os.chdir，不使用 PyMOL）
# ===========================================================================

def analyze_single_folder(folder_path: str) -> Dict:
    """
    分析单个文件夹（静态函数，避免 pickle 问题）。
    全程使用绝对路径，不调用 os.chdir，不调用 PyMOL。
    """
    folder_path = str(Path(folder_path).resolve())

    try:
        cif_files = list_model_cifs(folder_path)
        if not cif_files:
            return _create_error_result(
                folder_path,
                "没有找到 seed-*_sample-* 里的模型 CIF",
            )

        # RMSD 矩阵（纯 numpy Kabsch，无 PyMOL）
        rmsd_results = _calculate_optimized_rmsd_matrix(cif_files)

        # SASA + 二面角（纯 BioPython + numpy，无 PyMOL）
        sasa_results, dihedral_results = _calculate_sasa_and_dihedrals(
            cif_files, rmsd_results['best_fixed_idx']
        )

        # 组合结果
        best_idx = rmsd_results['best_fixed_idx']
        results = []
        for i, cif_file in enumerate(cif_files):
            rmsd_val = rmsd_results['matrix'][best_idx][i]
            rmsd_val = 0.0 if i == best_idx else (rmsd_val if rmsd_val is not None else float('nan'))
            results.append({
                'sample': Path(Path(cif_file).parent).name,
                'file': Path(cif_file).name,
                'rmsd': round(rmsd_val, 4) if not np.isnan(rmsd_val) else float('nan'),
                'sasa': round(sasa_results[i], 2) if not np.isnan(sasa_results[i]) else float('nan'),
                'dihedral1': dihedral_results[i][0],
                'dihedral_donor': dihedral_results[i][1],
                'dihedral3': dihedral_results[i][2],
            })

        # 保存到各自文件夹内
        _save_results(results, rmsd_results['fixed_sample_results'], folder_path)

        # --- v3 新增：提取 Chain B 序列并标记突变位点 ---
        folder_name = Path(folder_path).name
        sequence = _extract_chain_b_sequence(cif_files[0])
        sequence = _mark_mutation_site(sequence, folder_name)

        valid_sasa = [r['sasa'] for r in results if not np.isnan(r['sasa'])]
        valid_d1 = [abs(r['dihedral1']) for r in results if not np.isnan(r['dihedral1'])]
        valid_d_donor = [abs(r['dihedral_donor']) for r in results if not np.isnan(r['dihedral_donor'])]
        valid_d3 = [abs(r['dihedral3']) for r in results if not np.isnan(r['dihedral3'])]

        return {
            'folder_name': folder_name,
            'status': 'success',
            'avg_rmsd': rmsd_results['fixed_sample_results'][best_idx]['avg_rmsd'],
            'rmsd_max': rmsd_results['fixed_sample_results'][best_idx]['max_rmsd'],
            'avg_sasa': float(np.mean(valid_sasa)) if valid_sasa else float('nan'),
            'sasa_max': float(np.max(valid_sasa)) if valid_sasa else float('nan'),
            'dihedral1_mean': float(np.mean(valid_d1)) if valid_d1 else float('nan'),
            'dihedral_donor_mean': float(np.mean(valid_d_donor)) if valid_d_donor else float('nan'),
            'dihedral3_mean': float(np.mean(valid_d3)) if valid_d3 else float('nan'),
            'sequence': sequence,
        }

    except Exception as e:
        return _create_error_result(folder_path, str(e))


# ===========================================================================
# JSON 解析（AF3）
# ===========================================================================

def parse_single_json_file(file_info: Tuple[str, str]) -> Optional[Dict]:
    """解析单个 AF3 summary JSON 文件"""
    id_, file_path = file_info
    try:
        with open(file_path, 'r', encoding='utf-8') as f:
            data = json.load(f)
        iptm = _find_value(data, 'iptm')
        ptm = _find_value(data, 'ptm')
        pae_01, pae_10 = _extract_chain_pair_pae_min(data)
        ranking_score = _find_value(data, 'ranking_score')
        return {
            'id': id_,
            'iptm': iptm,
            'ptm': ptm,
            'pae_01': pae_01,
            'pae_10': pae_10,
            'ranking_score': ranking_score,
            'file_path': file_path,
        }
    except Exception as e:
        logger.warning(f"处理文件 {file_path} 时出错: {e}")
        return None


def _find_value(obj, key):
    """递归查找键值"""
    if isinstance(obj, dict):
        if key in obj:
            return obj[key]
        for v in obj.values():
            if isinstance(v, (dict, list)):
                result = _find_value(v, key)
                if result is not None:
                    return result
    elif isinstance(obj, list):
        for item in obj:
            if isinstance(item, (dict, list)):
                result = _find_value(item, key)
                if result is not None:
                    return result
    return None


def _extract_chain_pair_pae_min(data) -> Tuple[Optional[float], Optional[float]]:
    pae_matrix = _find_value(data, 'chain_pair_pae_min')
    if pae_matrix and isinstance(pae_matrix, list) and len(pae_matrix) >= 2:
        if len(pae_matrix[0]) >= 2 and len(pae_matrix[1]) >= 2:
            return pae_matrix[0][1], pae_matrix[1][0]
    return None, None


# ===========================================================================
# 文件夹查找
# ===========================================================================

def find_valid_folders(base_path: str) -> List[str]:
    """Site folders under base_path, or base_path itself when it is one job.

    A single AlphaFold 3 job directory has seed-*_sample-* children. That
    directory is one site. A parent directory is a set of those job folders.
    """
    if _check_folder_structure(base_path):
        return [base_path]
    folders = []
    for item in os.listdir(base_path):
        item_path = os.path.join(base_path, item)
        if os.path.isdir(item_path) and not item.startswith('.'):
            if _check_folder_structure(item_path):
                folders.append(item_path)
    return folders


def list_model_cifs(folder_path: str) -> List[str]:
    """Model CIFs from the lab layout or from AlphaFold 3.0.1.

    AlphaFold 3 writes ``seed-<seed>_sample-<sample>/<name>_model.cif``.
    One or more samples are enough. The older ``seed-1_sample*/*_model.cif``
    layout is included by the same pattern.
    """
    folder = Path(folder_path)
    found = []
    for sample_dir in sorted(folder.glob("seed-*_sample-*")):
        if not sample_dir.is_dir():
            continue
        models = sorted(sample_dir.glob("*_model.cif")) or sorted(sample_dir.glob("model.cif"))
        if models:
            found.append(str(models[0]))
    return found


def _check_folder_structure(folder_path: str) -> bool:
    return bool(list_model_cifs(folder_path))


def find_json_files(base_path: str) -> Dict[str, List[str]]:
    id_files: Dict[str, List[str]] = {}
    for dir_name in os.listdir(base_path):
        dir_path = os.path.join(base_path, dir_name)
        if not os.path.isdir(dir_path):
            continue
        json_files = glob.glob(os.path.join(dir_path, '*summary_confidences.json'))
        for sub in os.listdir(dir_path):
            sub_path = os.path.join(dir_path, sub)
            if os.path.isdir(sub_path):
                json_files.extend(glob.glob(os.path.join(sub_path, '*summary_confidences.json')))
        json_files = sorted(set(json_files))
        id_files[dir_name] = json_files
    return id_files


# ===========================================================================
# PAPDscan 流程
# ===========================================================================

def run_papdscan_analysis(base_path: str, output_dir: str, max_workers: int,
                           timeout: int, batch_size: int,
                           timeline: Optional[TimelineManager] = None):
    valid_folders = find_valid_folders(base_path)
    if not valid_folders:
        if timeline:
            timeline.add_checkpoint("没有找到符合条件的文件夹")
        print("没有找到符合条件的文件夹")
        return None

    if timeline:
        timeline.start_step("PAPDscan结构分析", len(valid_folders))
    print(f"找到 {len(valid_folders)} 个有效文件夹")

    all_results = []
    successful_count = 0
    failed_count = 0
    total_batches = (len(valid_folders) + batch_size - 1) // batch_size

    for i in range(0, len(valid_folders), batch_size):
        batch = valid_folders[i:i + batch_size]
        batch_num = i // batch_size + 1
        if timeline:
            timeline.update_progress(batch_num, total_batches, "批次")
        print(f"\n处理批次 {batch_num}/{total_batches}，大小: {len(batch)}")

        with ProcessPoolExecutor(max_workers=min(max_workers, len(batch))) as executor:
            futures = [executor.submit(analyze_single_folder, f) for f in batch]
            for future in as_completed(futures):
                try:
                    result = future.result(timeout=timeout)
                    all_results.append(result)
                    if result['status'] == 'success':
                        successful_count += 1
                    else:
                        failed_count += 1
                        print(f"  {result['folder_name']} 失败: {result.get('error', '未知错误')}")
                except Exception as e:
                    failed_count += 1
                    logger.error(f"批次处理异常: {e}")
                    all_results.append(_create_error_result('unknown', str(e)))
        gc.collect()

    _save_papdscan_results(all_results, output_dir)
    if timeline:
        timeline.complete_step("PAPDscan结构分析", successful_count, len(valid_folders))
    print(f"\nPAPDscan完成: 成功 {successful_count}/{len(valid_folders)}，失败 {failed_count}")
    return all_results


def _save_papdscan_results(results: List[Dict], output_dir: str) -> None:
    output_path = Path(output_dir) / 'batch_analysis_results.csv'
    output_path.parent.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(results)
    column_order = ['folder_name', 'avg_rmsd', 'rmsd_max',
                    'avg_sasa', 'sasa_max', 'dihedral1_mean', 'dihedral_donor_mean',
                    'dihedral3_mean', 'sequence']
    # 容错：只保留实际存在的列
    existing_cols = [c for c in column_order if c in df.columns]
    df[existing_cols].to_csv(output_path, index=False, float_format='%.4f')
    print(f"PAPDscan 结果已保存到: {output_path}")


# ===========================================================================
# AF3 流程
# ===========================================================================

def run_af3_analysis(base_path: str, output_dir: str, max_workers: int,
                     timeline: Optional[TimelineManager] = None):
    id_files = find_json_files(base_path)
    if not id_files:
        if timeline:
            timeline.add_checkpoint("没有找到 AlphaFold3 JSON 文件")
        print("没有找到 AlphaFold3 JSON 文件")
        return None

    all_file_infos = [(id_, fp) for id_, files in id_files.items() for fp in files]
    if timeline:
        timeline.start_step("AlphaFold3置信度分析", len(all_file_infos))
    print(f"找到 {len(all_file_infos)} 个JSON文件")

    results: Dict[str, List[Dict]] = {}
    processed = 0
    with ProcessPoolExecutor(max_workers=max_workers) as executor:
        futures = [executor.submit(parse_single_json_file, fi) for fi in all_file_infos]
        for future in as_completed(futures):
            try:
                result = future.result(timeout=300)
                processed += 1
                if timeline and processed % 10 == 0:
                    timeline.update_progress(processed, len(all_file_infos), "JSON文件")
                if result is not None:
                    results.setdefault(result['id'], []).append(result)
            except Exception as e:
                processed += 1
                logger.warning(f"JSON文件处理异常: {e}")

    statistics = _calculate_af3_statistics(results)
    _save_af3_results(statistics, output_dir)
    if timeline:
        timeline.complete_step("AlphaFold3置信度分析", len(results), len(id_files))
    return statistics


def _calculate_af3_statistics(results: Dict) -> Dict:
    statistics = {}
    for id_, files in results.items():
        def _avg(key):
            vals = [f[key] for f in files if f.get(key) is not None]
            return sum(vals) / len(vals) if vals else None
        def _min(key):
            vals = [f[key] for f in files if f.get(key) is not None]
            return min(vals) if vals else None

        iptm_vals = [f['iptm'] for f in files if f.get('iptm') is not None]
        ptm_vals = [f['ptm'] for f in files if f.get('ptm') is not None]
        if iptm_vals and ptm_vals:
            statistics[id_] = {
                'file_count': len(files),
                'iptm_avg': _avg('iptm'),
                'iptm_min': _min('iptm'),
                'ptm_avg': _avg('ptm'),
                'ptm_min': _min('ptm'),
                'pae_01_avg': _avg('pae_01'),
                'pae_10_avg': _avg('pae_10'),
                'ranking_score_avg': _avg('ranking_score'),
            }
    return statistics


def _save_af3_results(statistics: Dict, output_dir: str) -> None:
    output_path = Path(output_dir) / 'iptm_ptm_pae_ranking_statistics.csv'
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = ['id', 'iptm_avg', 'iptm_min', 'ptm_avg', 'ptm_min',
                  'pae_01_avg', 'pae_10_avg', 'ranking_score_avg']
    with open(output_path, 'w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for id_, stats in statistics.items():
            writer.writerow({'id': id_, **{k: stats.get(k) for k in fieldnames[1:]}})
    print(f"AlphaFold3 结果已保存到: {output_path}")


# ===========================================================================
# 结果合并
# ===========================================================================

def merge_results(output_dir: str,
                  timeline: Optional[TimelineManager] = None) -> Optional[str]:
    if timeline:
        timeline.start_step("结果合并")

    papdscan_file = Path(output_dir) / 'batch_analysis_results.csv'
    af3_file = Path(output_dir) / 'iptm_ptm_pae_ranking_statistics.csv'
    final_output = Path(output_dir) / 'combined_analysis_results.csv'

    try:
        if not papdscan_file.exists():
            if timeline:
                timeline.add_checkpoint("PAPDscan 结果文件不存在")
            print("PAPDscan 结果文件不存在")
            return None

        df_papdscan = pd.read_csv(papdscan_file)
        print(f"PAPDscan 数据形状: {df_papdscan.shape}")
        if 'dihedral1_mean' in df_papdscan.columns:
            df_papdscan['dihedral1_mean_final'] = df_papdscan['dihedral1_mean'].apply(
                lambda x: min(x, 180 - x) if pd.notna(x) else float('nan')
            )

        if 'dihedral_donor_mean' in df_papdscan.columns:
            df_papdscan['dihedral_donor_final'] = df_papdscan['dihedral_donor_mean'].apply(
                lambda x: min(x, abs(180 - x)) if pd.notna(x) else float('nan')
            )

        if af3_file.exists():
            df_af3 = pd.read_csv(af3_file)
            print(f"AlphaFold3 数据形状: {df_af3.shape}")
            af3_merge = df_af3[['id', 'iptm_avg', 'ranking_score_avg']].rename(
                columns={'id': 'folder_name'})
            df_merged = pd.merge(df_papdscan, af3_merge, on='folder_name', how='left')
        else:
            print("AlphaFold3 结果文件不存在，仅保存 PAPDscan 结果")
            df_merged = df_papdscan

        df_merged.to_csv(final_output, index=False, float_format='%.4f')
        print(f"合并结果已保存到: {final_output}")

        if timeline:
            matched = df_merged.get('iptm_avg', pd.Series()).notna().sum()
            timeline.complete_step("结果合并", matched, len(df_merged))

        return str(final_output)

    except Exception as e:
        if timeline:
            timeline.add_checkpoint(f"合并结果时出错: {e}")
        logger.error(f"合并结果时出错: {e}")
        return None


def check_existing_results(output_dir: str) -> Dict:
    papdscan_file = Path(output_dir) / 'batch_analysis_results.csv'
    af3_file = Path(output_dir) / 'iptm_ptm_pae_ranking_statistics.csv'
    return {
        'papdscan_exists': papdscan_file.exists(),
        'af3_exists': af3_file.exists(),
        'papdscan_file': str(papdscan_file),
        'af3_file': str(af3_file),
    }


# ===========================================================================
# CLI
# ===========================================================================

def main():
    parser = argparse.ArgumentParser(description='统一分析脚本（修复版 v4）')
    parser.add_argument('--max-workers', type=int, default=None,
                        help='最大并行进程数（默认自动检测）')
    parser.add_argument('--timeout', type=int, default=3600,
                        help='单个任务超时时间（秒）')
    parser.add_argument('--batch-size', type=int, default=50,
                        help='批处理大小')
    parser.add_argument('--path', type=str, default='.',
                        help='输入基础路径')
    parser.add_argument('--output-dir', type=str, default=None,
                        help='输出目录（默认与 --path 相同）')
    parser.add_argument('--skip-papdscan', action='store_true',
                        help='跳过 PAPDscan 分析')
    parser.add_argument('--skip-af3', action='store_true',
                        help='跳过 AlphaFold3 分析')
    parser.add_argument('--force', action='store_true',
                        help='强制重新运行所有步骤')
    args = parser.parse_args()

    max_workers = args.max_workers or max(1, cpu_count() - 5)
    base_path = str(Path(args.path).resolve())
    output_dir = str(Path(args.output_dir).resolve()) if args.output_dir else base_path
    Path(output_dir).mkdir(parents=True, exist_ok=True)

    logging.basicConfig(level=logging.INFO,
                        format='%(asctime)s %(levelname)s %(message)s')

    timeline = TimelineManager()

    print("=" * 80)
    print("统一分析脚本（修复版 v4）")
    print("=" * 80)
    print(f"输入路径  : {base_path}")
    print(f"输出目录  : {output_dir}")
    print(f"最大并行度: {max_workers}")
    print(f"超时时间  : {args.timeout}秒")
    print(f"批处理大小: {args.batch_size}")
    print("=" * 80)

    timeline.add_checkpoint("开始统一分析流程")

    if not args.force:
        existing = check_existing_results(output_dir)
        if existing['papdscan_exists']:
            print(f"检测到已有 PAPDscan 结果: {existing['papdscan_file']}，自动跳过")
            args.skip_papdscan = True
            timeline.add_checkpoint("检测到 PAPDscan 结果文件，自动跳过")
        if existing['af3_exists']:
            print(f"检测到已有 AF3 结果: {existing['af3_file']}，自动跳过")
            args.skip_af3 = True
            timeline.add_checkpoint("检测到 AF3 结果文件，自动跳过")
    else:
        print("强制模式：将重新运行所有步骤")
        timeline.add_checkpoint("强制模式启用")

    try:
        if not args.skip_papdscan:
            run_papdscan_analysis(base_path, output_dir, max_workers,
                                  args.timeout, args.batch_size, timeline)
        else:
            timeline.add_checkpoint("跳过 PAPDscan 分析")

        if not args.skip_af3:
            run_af3_analysis(base_path, output_dir, max_workers, timeline)
        else:
            timeline.add_checkpoint("跳过 AlphaFold3 分析")

        merged = merge_results(output_dir, timeline)
        timeline.get_summary()

        print("\n" + "=" * 80)
        if merged:
            print(f"分析完成，最终输出: {merged}")
            timeline.add_checkpoint("分析流程成功完成")
            sys.exit(0)
        else:
            print("部分步骤失败")
            timeline.add_checkpoint("分析流程失败")
            sys.exit(1)

    except KeyboardInterrupt:
        timeline.add_checkpoint("用户中断执行")
        print("\n用户中断执行")
        timeline.get_summary()
        sys.exit(1)
    except Exception as e:
        timeline.add_checkpoint(f"执行过程中出错: {e}")
        logger.error(f"执行过程中出错: {e}", exc_info=True)
        timeline.get_summary()
        sys.exit(1)


if __name__ == "__main__":
    main()
