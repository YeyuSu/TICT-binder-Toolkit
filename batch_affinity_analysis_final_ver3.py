#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Boltz2 批量亲和力和二面角分析脚本 (ver3 - 工程化版本)

功能：
1. 提取affinity JSON中的pred_value和probability_binary（计算平均值和标准差）
2. 计算CIF文件中配体的SASA（考虑蛋白质环境）
3. 计算两个二面角（dihedral1和dihedral3）
4. 提取confidence JSON中的confidence_score
5. 多核并行处理
6. 输出CSV文件

作者：AI Assistant
日期：2025-11-05
修正日期：2025-11-30（修正SASA计算）
工程化日期：2025-12-01（添加命令行参数支持）
"""

import os
import json
import argparse
import numpy as np
import pandas as pd
from pathlib import Path
import multiprocessing as mp
from typing import Dict, List, Tuple, Optional
import warnings
warnings.filterwarnings('ignore')

# BioPython导入
try:
    from Bio.PDB import MMCIFParser, SASA
    HAS_BIOPYTHON = True
except ImportError:
    HAS_BIOPYTHON = False
    print("警告: BioPython未安装，SASA计算将跳过")

# PyMOL导入
try:
    import pymol
    from pymol import cmd
    HAS_PYMOL = True
except ImportError:
    HAS_PYMOL = False
    print("警告: PyMOL未安装，二面角计算将跳过")


def calculate_sasa_biopython(cif_file: str, ligand_residue_name: str = "PAPDL") -> float:
    """
    使用BioPython计算配体的SASA（溶剂可及表面积）
    考虑蛋白质环境的遮挡效应
    
    参数:
        cif_file: CIF文件路径
        ligand_residue_name: 配体残基名称
    
    返回:
        SASA值（Å²）
    """
    if not HAS_BIOPYTHON:
        return np.nan
    
    try:
        parser = MMCIFParser(QUIET=True)
        structure = parser.get_structure("complex", cif_file)
        
        # 使用Shrake-Rupley算法计算整个结构的SASA
        sr = SASA.ShrakeRupley()
        sr.compute(structure, level="R")  # R表示residue level
        
        # 找到配体残基并获取其SASA
        total_sasa = 0.0
        found = False
        for model in structure:
            for chain in model:
                for residue in chain:
                    if residue.resname == ligand_residue_name:
                        total_sasa += residue.sasa
                        found = True
        
        if not found:
            print(f"  警告: 未找到配体残基 {ligand_residue_name}")
            return 0.0
        
        return round(total_sasa, 2)
        
    except Exception as e:
        print(f"  错误: 计算SASA失败 - {e}")
        return np.nan


def calculate_dihedral_angle(p1: np.ndarray, p2: np.ndarray, p3: np.ndarray, p4: np.ndarray) -> float:
    """
    计算由4个点定义的二面角
    
    参数:
        p1, p2, p3, p4: 4个点的坐标（3D向量）
    
    返回:
        二面角（度数）
    """
    try:
        # 计算3个向量
        b1 = p2 - p1
        b2 = p3 - p2
        b3 = p4 - p3
        
        # 归一化b2
        b2_norm = b2 / np.linalg.norm(b2)
        
        # 计算法向量
        n1 = np.cross(b1, b2)
        n2 = np.cross(b2, b3)
        
        # 归一化法向量
        n1 = n1 / np.linalg.norm(n1)
        n2 = n2 / np.linalg.norm(n2)
        
        # 计算二面角
        m1 = np.cross(n1, b2_norm)
        x = np.dot(n1, n2)
        y = np.dot(m1, n2)
        
        angle = np.degrees(np.arctan2(y, x))
        
        return round(angle, 2)
        
    except Exception as e:
        print(f"  错误: 计算二面角失败 - {e}")
        return np.nan


def calculate_plane_dihedral(plane1_points: List[np.ndarray], plane2_points: List[np.ndarray]) -> float:
    """
    计算两个平面之间的二面角
    
    参数:
        plane1_points: 定义平面1的3个点
        plane2_points: 定义平面2的3个点
    
    返回:
        平面间二面角（度数）
    """
    try:
        # 计算平面1的法向量
        v1 = plane1_points[1] - plane1_points[0]
        v2 = plane1_points[2] - plane1_points[0]
        normal1 = np.cross(v1, v2)
        normal1 = normal1 / np.linalg.norm(normal1)
        
        # 计算平面2的法向量
        v3 = plane2_points[1] - plane2_points[0]
        v4 = plane2_points[2] - plane2_points[0]
        normal2 = np.cross(v3, v4)
        normal2 = normal2 / np.linalg.norm(normal2)
        
        # 计算两个法向量的夹角
        cos_angle = np.dot(normal1, normal2)
        cos_angle = np.clip(cos_angle, -1.0, 1.0)
        angle = np.degrees(np.arccos(np.abs(cos_angle)))
        
        return round(angle, 2)
        
    except Exception as e:
        print(f"  错误: 计算平面二面角失败 - {e}")
        return np.nan


def calculate_dihedrals_pymol(cif_file: str, ligand_residue_name: str = "PAPDL") -> Tuple[float, float]:
    """
    使用PyMOL计算二面角
    
    参数:
        cif_file: CIF文件路径
        ligand_residue_name: 配体残基名称
    
    返回:
        (dihedral1, dihedral3)
    """
    if not HAS_PYMOL:
        return np.nan, np.nan
    
    try:
        # 初始化PyMOL（静默模式）
        pymol.finish_launching(['pymol', '-c'])
        
        # 加载CIF文件
        obj_name = Path(cif_file).stem
        cmd.load(cif_file, obj_name)
        
        # 计算二面角1: C15-C7-C8-C9
        try:
            dihedral1 = cmd.get_dihedral(
                f"{obj_name} and resn {ligand_residue_name} and name C15",
                f"{obj_name} and resn {ligand_residue_name} and name C7",
                f"{obj_name} and resn {ligand_residue_name} and name C8",
                f"{obj_name} and resn {ligand_residue_name} and name C9"
            )
            dihedral1 = round(dihedral1, 2)
        except Exception as e:
            print(f"  警告: 计算dihedral1失败 - {e}")
            dihedral1 = np.nan
        
        # 计算二面角3: 平面C4C5C6 与 平面C7C8C9
        try:
            # 获取原子坐标
            coords_c4 = cmd.get_coords(f"{obj_name} and resn {ligand_residue_name} and name C4")[0]
            coords_c5 = cmd.get_coords(f"{obj_name} and resn {ligand_residue_name} and name C5")[0]
            coords_c6 = cmd.get_coords(f"{obj_name} and resn {ligand_residue_name} and name C6")[0]
            coords_c7 = cmd.get_coords(f"{obj_name} and resn {ligand_residue_name} and name C7")[0]
            coords_c8 = cmd.get_coords(f"{obj_name} and resn {ligand_residue_name} and name C8")[0]
            coords_c9 = cmd.get_coords(f"{obj_name} and resn {ligand_residue_name} and name C9")[0]
            
            plane1_points = [coords_c4, coords_c5, coords_c6]
            plane2_points = [coords_c7, coords_c8, coords_c9]
            
            dihedral3 = calculate_plane_dihedral(plane1_points, plane2_points)
            
        except Exception as e:
            print(f"  警告: 计算dihedral3失败 - {e}")
            dihedral3 = np.nan
        
        # 清理
        cmd.delete(obj_name)
        
        return dihedral1, dihedral3
        
    except Exception as e:
        print(f"  错误: PyMOL处理失败 - {e}")
        return np.nan, np.nan


def process_single_folder(folder_path: Path) -> Optional[Dict]:
    """
    处理单个子文件夹
    
    参数:
        folder_path: 子文件夹路径
    
    返回:
        结果字典或None（如果失败）
    """
    folder_name = folder_path.name
    print(f"\n处理: {folder_name}")
    
    result = {
        'folder_name': folder_name,
        'affinity_value_mean': np.nan,
        'affinity_value_std': np.nan,
        'binding_prob_mean': np.nan,
        'binding_prob_std': np.nan,
        'SASA': np.nan,
        'dihedral1': np.nan,
        'dihedral1_final': np.nan,
        'dihedral3': np.nan,
        'confidence_score': np.nan
    }
    
    try:
        # 1. 读取affinity JSON
        affinity_file = folder_path / f"affinity_{folder_name}.json"
        if affinity_file.exists():
            with open(affinity_file, 'r') as f:
                affinity_data = json.load(f)
            
            # 提取affinity_pred_value
            pred_values = [
                affinity_data.get('affinity_pred_value', np.nan),
                affinity_data.get('affinity_pred_value1', np.nan),
                affinity_data.get('affinity_pred_value2', np.nan)
            ]
            pred_values = [v for v in pred_values if not np.isnan(v)]
            
            if pred_values:
                result['affinity_value_mean'] = round(np.mean(pred_values), 4)
                result['affinity_value_std'] = round(np.std(pred_values, ddof=1), 4) if len(pred_values) > 1 else 0.0
            
            # 提取affinity_probability_binary
            prob_values = [
                affinity_data.get('affinity_probability_binary', np.nan),
                affinity_data.get('affinity_probability_binary1', np.nan),
                affinity_data.get('affinity_probability_binary2', np.nan)
            ]
            prob_values = [v for v in prob_values if not np.isnan(v)]
            
            if prob_values:
                result['binding_prob_mean'] = round(np.mean(prob_values), 4)
                result['binding_prob_std'] = round(np.std(prob_values, ddof=1), 4) if len(prob_values) > 1 else 0.0
            
            print(f"  [OK] 亲和力数据: mean={result['affinity_value_mean']}, prob={result['binding_prob_mean']}")
        else:
            print(f"  [SKIP] 未找到affinity文件")
        
        # 2. 读取CIF文件并计算SASA和二面角
        cif_file = folder_path / f"{folder_name}_model_0.cif"
        if cif_file.exists():
            # 计算SASA（正确方法：考虑蛋白质环境）
            result['SASA'] = calculate_sasa_biopython(str(cif_file), "PAPDL")
            print(f"  [OK] SASA（考虑蛋白质遮挡）: {result['SASA']}")
            
            # 计算二面角
            dihedral1, dihedral3 = calculate_dihedrals_pymol(str(cif_file), "PAPDL")
            result['dihedral1'] = dihedral1
            # 计算 dihedral1_final: min(abs(dihedral1), 180-abs(dihedral1))
            if not np.isnan(dihedral1):
                dihedral1_final = min(abs(dihedral1), 180 - abs(dihedral1))
                result['dihedral1_final'] = round(dihedral1_final, 2)
            else:
                result['dihedral1_final'] = np.nan
            result['dihedral3'] = dihedral3
            print(f"  [OK] 二面角: dihedral1={dihedral1}, dihedral1_final={result['dihedral1_final']}, dihedral3={dihedral3}")
        else:
            print(f"  [SKIP] 未找到CIF文件")
        
        # 3. 读取confidence JSON
        confidence_file = folder_path / f"confidence_{folder_name}_model_0.json"
        if confidence_file.exists():
            with open(confidence_file, 'r') as f:
                confidence_data = json.load(f)
            
            result['confidence_score'] = round(confidence_data.get('confidence_score', np.nan), 4)
            print(f"  [OK] 置信度: {result['confidence_score']}")
        else:
            print(f"  [SKIP] 未找到confidence文件")
        
        return result
        
    except Exception as e:
        print(f"  [ERROR] 处理失败: {e}")
        return result


def parse_arguments():
    """
    解析命令行参数
    
    返回:
        argparse.Namespace: 解析后的参数对象
    """
    parser = argparse.ArgumentParser(
        description='Boltz2 批量亲和力和二面角分析脚本 (ver3)',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
示例用法:
  # 使用默认参数（当前目录作为输入，自动确定输出和CPU核心数）
  python batch_affinity_analysis_final_ver3.py
  
  # 指定输入目录和输出文件
  python batch_affinity_analysis_final_ver3.py -i /path/to/data -o results.csv
  
  # 指定所有参数
  python batch_affinity_analysis_final_ver3.py -i /path/to/data -o results.csv --cpu-num 8
        """
    )
    
    parser.add_argument(
        '-i', '--input',
        type=str,
        default=None,
        help='输入目录路径（包含子文件夹的根目录）。默认为脚本所在目录'
    )
    
    parser.add_argument(
        '-o', '--output',
        type=str,
        default=None,
        help='输出CSV文件路径。默认为输入目录下的 boltz2_affinity_dihedral_analysis_corrected.csv'
    )
    
    parser.add_argument(
        '--cpu-num',
        type=int,
        default=None,
        help='使用的CPU核心数。默认为总核心数减5（至少为1）'
    )
    
    return parser.parse_args()


def validate_arguments(args):
    """
    验证命令行参数
    
    参数:
        args: argparse.Namespace对象
    
    返回:
        tuple: (base_dir, output_file, num_processes)
    """
    # 处理输入目录
    if args.input is None:
        base_dir = Path(__file__).parent
    else:
        base_dir = Path(args.input)
        if not base_dir.exists():
            raise ValueError(f"错误: 输入目录不存在: {base_dir}")
        if not base_dir.is_dir():
            raise ValueError(f"错误: 输入路径不是目录: {base_dir}")
    
    # 处理输出文件
    if args.output is None:
        output_file = base_dir / "boltz2_affinity_dihedral_analysis_corrected.csv"
    else:
        output_file = Path(args.output)
        # 确保输出目录存在
        output_file.parent.mkdir(parents=True, exist_ok=True)
    
    # 处理CPU核心数
    total_cpus = mp.cpu_count()
    if args.cpu_num is None:
        num_processes = max(1, total_cpus - 5)
    else:
        if args.cpu_num < 1:
            raise ValueError(f"错误: CPU核心数必须大于0，当前值: {args.cpu_num}")
        if args.cpu_num > total_cpus:
            print(f"警告: 请求的CPU核心数({args.cpu_num})超过系统总核心数({total_cpus})，将使用{total_cpus}个核心")
            num_processes = total_cpus
        else:
            num_processes = args.cpu_num
    
    return base_dir, output_file, num_processes, total_cpus


def main():
    """主函数"""
    print("=" * 80)
    print("Boltz2 批量亲和力和二面角分析（ver3 - 工程化版本）")
    print("=" * 80)
    
    # 解析命令行参数
    args = parse_arguments()
    
    # 验证参数
    try:
        base_dir, output_file, num_processes, total_cpus = validate_arguments(args)
    except ValueError as e:
        print(f"\n错误: {e}")
        return 1
    
    print(f"\n输入目录: {base_dir}")
    print(f"输出文件: {output_file}")
    print(f"CPU总核数: {total_cpus}, 使用核数: {num_processes}")
    
    # 获取所有子文件夹（排除隐藏文件夹和脚本/CSV文件）
    subfolders = [f for f in base_dir.iterdir() 
                  if f.is_dir() and not f.name.startswith('.')]
    print(f"找到 {len(subfolders)} 个子文件夹")
    
    if not subfolders:
        print("错误: 没有找到任何子文件夹")
        return 1
    
    # 并行处理
    print("\n" + "=" * 80)
    print("开始并行处理...")
    print("=" * 80)
    
    with mp.Pool(processes=num_processes) as pool:
        results = pool.map(process_single_folder, subfolders)
    
    # 过滤掉None结果
    results = [r for r in results if r is not None]
    
    # 转换为DataFrame并保存
    df = pd.DataFrame(results)
    df = df.sort_values('folder_name')
    df.to_csv(output_file, index=False)
    
    print("\n" + "=" * 80)
    print("处理完成！")
    print("=" * 80)
    print(f"\n结果已保存到: {output_file}")
    print(f"总处理数: {len(results)}")
    print(f"\n前5行预览:")
    print(df.head().to_string(index=False))
    print("\n统计信息:")
    print(df.describe())
    
    return 0


if __name__ == "__main__":
    exit(main())

