#!/usr/bin/env python3
"""
基于界面残基分析结果生成突变序列
将每个binder的界面残基分别替换为G（Glycine），生成单点突变序列
支持并行处理、完善的错误处理和数据验证
"""

import os
import csv
import sys
import json
import time
import argparse
import logging
from pathlib import Path
from multiprocessing import Pool, cpu_count
from typing import List, Dict, Optional, Tuple, Any
import tempfile
import subprocess
import traceback
from collections import defaultdict

# ==================== 常量定义 ====================
DEFAULT_INPUT_CSV = 'interface_residues_analysis_parallel.csv'
DEFAULT_OUTPUT_CSV = 'interface_mutations_fixed.csv'
DEFAULT_MAX_WORKERS = 8
DEFAULT_TIMEOUT = 300  # 秒
MUTATION_TARGET = 'GLY'  # 目标突变氨基酸
MUTATION_TARGET_SINGLE = 'G'  # 单字母代码

# 三字母到单字母氨基酸代码转换
AMINO_ACIDS_THREE_TO_ONE = {
    'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C',
    'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
    'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P',
    'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V'
}

# 单字母到三字母代码转换
AMINO_ACIDS_ONE_TO_THREE = {v: k for k, v in AMINO_ACIDS_THREE_TO_ONE.items()}

# 序列缓存（避免重复解析同一CIF文件）
_SEQUENCE_CACHE = {}

# ==================== 日志配置 ====================
def setup_logging(log_level: str = 'INFO', log_file: Optional[str] = None) -> None:
    """
    配置日志系统
    
    Args:
        log_level: 日志级别 (DEBUG, INFO, WARNING, ERROR)
        log_file: 日志文件路径，如果为None则只输出到控制台
    """
    level = getattr(logging, log_level.upper(), logging.INFO)
    
    handlers = [logging.StreamHandler(sys.stdout)]
    if log_file:
        handlers.append(logging.FileHandler(log_file, encoding='utf-8'))
    
    logging.basicConfig(
        level=level,
        format='%(asctime)s - %(name)s - %(levelname)s - %(message)s',
        datefmt='%Y-%m-%d %H:%M:%S',
        handlers=handlers
    )

logger = logging.getLogger(__name__)

# ==================== 序列提取 ====================
def parse_cif_sequence(cif_file: Path, chain_id: str = 'B') -> Optional[Dict[str, Any]]:
    """
    直接从CIF文件中解析指定链的序列（方法1：速度快）
    从_entity_poly_seq部分提取序列
    
    Args:
        cif_file: CIF文件路径
        chain_id: 链标识符
    
    Returns:
        包含序列信息的字典，失败时返回None
    """
    try:
        with open(cif_file, 'r', encoding='utf-8') as f:
            lines = f.readlines()
        
        # 步骤1：从_entity_poly找到chain_id对应的entity_id
        entity_id = None
        in_entity_poly = False
        
        for line in lines:
            line_stripped = line.strip()
            
            if line_stripped.startswith('_entity_poly.'):
                in_entity_poly = True
                continue
            
            if in_entity_poly:
                if line_stripped.startswith('#') or (line_stripped.startswith('_') and not line_stripped.startswith('_entity_poly')):
                    break
                
                if line_stripped and not line_stripped.startswith('loop_') and not line_stripped.startswith('_'):
                    parts = line_stripped.split()
                    if len(parts) >= 2:
                        ent_id = parts[0]
                        strand_id = parts[1]
                        if strand_id == chain_id:
                            entity_id = ent_id
                            break
        
        if not entity_id:
            logger.debug(f"Could not find entity_id for chain {chain_id} in {cif_file.name}")
            return None
        
        logger.debug(f"Found entity_id {entity_id} for chain {chain_id}")
        
        # 步骤2：从_entity_poly_seq提取该entity_id的序列
        sequence_data = []
        in_poly_seq = False
        
        for line in lines:
            line_stripped = line.strip()
            
            if line_stripped.startswith('_entity_poly_seq.'):
                in_poly_seq = True
                continue
            
            if in_poly_seq:
                if line_stripped.startswith('#') or (line_stripped.startswith('_') and not line_stripped.startswith('_entity_poly_seq')):
                    break
                
                if line_stripped and not line_stripped.startswith('loop_') and not line_stripped.startswith('_'):
                    parts = line_stripped.split()
                    if len(parts) >= 4:
                        ent_id = parts[0]
                        hetero = parts[1]
                        mon_id = parts[2]
                        num_str = parts[3]
                        
                        if ent_id == entity_id:
                            try:
                                num = int(num_str)
                                sequence_data.append((num, mon_id))
                            except ValueError:
                                continue
        
        if not sequence_data:
            logger.debug(f"No sequence data found for entity_id {entity_id} in {cif_file.name}")
            return None
        
        # 步骤3：排序并构建序列
        sequence_data.sort(key=lambda x: x[0])
        
        sequence = ""
        residue_numbers = []
        for num, mon_id in sequence_data:
            single_letter = AMINO_ACIDS_THREE_TO_ONE.get(mon_id, 'X')
            sequence += single_letter
            residue_numbers.append(num)
        
        logger.debug(f"Successfully parsed sequence for chain {chain_id}: {len(sequence)} residues")
        
        return {
            'sequence': sequence,
            'residue_numbers': residue_numbers,
            'chain_id': chain_id,
            'method': 'cif_parse'
        }
        
    except Exception as e:
        logger.debug(f"Error parsing CIF file {cif_file.name}: {e}")
        return None

def get_chain_sequence_pymol(cif_file: Path, chain_id: str = 'B', timeout: int = DEFAULT_TIMEOUT) -> Optional[Dict[str, Any]]:
    """
    使用PyMOL从CIF文件中提取指定链的序列（方法2：备用，更可靠但慢）
    
    Args:
        cif_file: CIF文件路径
        chain_id: 链标识符
        timeout: 超时时间（秒）
    
    Returns:
        包含序列信息的字典，失败时返回None
    """
    try:
        # 创建临时输出文件
        temp_output = tempfile.NamedTemporaryFile(suffix='.json', delete=False)
        temp_output.close()
        
        cif_file_escaped = str(cif_file).replace('\\', '/')
        
        pymol_script = f"""
import json
import sys

try:
    # 加载CIF文件
    cmd.load(r'{cif_file_escaped}')
    
    # 获取所有对象名称
    objects = cmd.get_names()
    if not objects:
        print("Error: No objects loaded", file=sys.stderr)
        sys.exit(1)
    
    complex_obj = objects[0]
    
    # 获取所有链
    chains = cmd.get_chains(complex_obj)
    if '{chain_id}' not in chains:
        print(f"Error: Chain {chain_id} not found", file=sys.stderr)
        sys.exit(1)
    
    # 提取指定链的序列
    stored.sequence_data = []
    cmd.iterate(f"{{complex_obj}} and chain {chain_id}", 
               "stored.sequence_data.append((resi, resn))")
    
    # 去重并排序
    unique_residues = {{}}
    for resi, resn in stored.sequence_data:
        if resi not in unique_residues:
            unique_residues[resi] = resn
    
    sorted_residues = sorted(unique_residues.items(), key=lambda x: int(x[0]))
    
    # 构建序列
    sequence = ""
    residue_numbers = []
    for resi, resn in sorted_residues:
        # 三字母代码转单字母
        aa_map = {AMINO_ACIDS_THREE_TO_ONE}
        single = aa_map.get(resn, 'X')
        sequence += single
        residue_numbers.append(int(resi))
    
    result = {{
        'sequence': sequence,
        'residue_numbers': residue_numbers,
        'chain_id': '{chain_id}',
        'method': 'pymol'
    }}
    
    with open(r'{temp_output.name}', 'w') as f:
        json.dump(result, f)
    
    cmd.quit()
    
except Exception as e:
    print(f"Error: {{e}}", file=sys.stderr)
    import traceback
    traceback.print_exc()
    sys.exit(1)
"""
        
        # 写入临时脚本文件
        script_file = tempfile.NamedTemporaryFile(mode='w', suffix='.py', delete=False, encoding='utf-8')
        script_file.write(pymol_script)
        script_file.close()
        
        try:
            # 运行PyMOL脚本
            result = subprocess.run(['pymol', '-c', script_file.name],
                                  capture_output=True, text=True, timeout=timeout)
            
            if result.returncode != 0:
                logger.debug(f"PyMOL error for {cif_file.name}: {result.stderr}")
                return None
            
            # 读取结果
            if os.path.exists(temp_output.name):
                with open(temp_output.name, 'r') as f:
                    return json.load(f)
            else:
                return None
                
        except subprocess.TimeoutExpired:
            logger.warning(f"PyMOL timeout for {cif_file.name}")
            return None
        except Exception as e:
            logger.debug(f"Error running PyMOL for {cif_file.name}: {e}")
            return None
        finally:
            # 清理临时文件
            if os.path.exists(script_file.name):
                os.unlink(script_file.name)
            if os.path.exists(temp_output.name):
                os.unlink(temp_output.name)
                
    except Exception as e:
        logger.error(f"Error in get_chain_sequence_pymol for {cif_file.name}: {e}")
        return None

def get_chain_sequence(cif_file: Path, chain_id: str = 'B', timeout: int = DEFAULT_TIMEOUT) -> Optional[Dict[str, Any]]:
    """
    获取指定链的序列（统一接口，优先使用CIF解析，失败时使用PyMOL）
    使用缓存机制避免重复解析
    
    Args:
        cif_file: CIF文件路径
        chain_id: 链标识符
        timeout: PyMOL超时时间（秒）
    
    Returns:
        包含序列信息的字典，失败时返回None
    """
    # 检查缓存
    cache_key = (str(cif_file), chain_id)
    if cache_key in _SEQUENCE_CACHE:
        logger.debug(f"Using cached sequence for {cif_file.name} chain {chain_id}")
        return _SEQUENCE_CACHE[cache_key]
    
    # 方法1：直接解析CIF文件
    logger.debug(f"Attempting CIF parse for {cif_file.name} chain {chain_id}")
    sequence_info = parse_cif_sequence(cif_file, chain_id)
    
    if sequence_info:
        logger.debug(f"Successfully parsed CIF file for {cif_file.name}")
        _SEQUENCE_CACHE[cache_key] = sequence_info
        return sequence_info
    
    # 方法2：使用PyMOL（备用）
    logger.debug(f"CIF parse failed, attempting PyMOL for {cif_file.name}")
    sequence_info = get_chain_sequence_pymol(cif_file, chain_id, timeout)
    
    if sequence_info:
        logger.debug(f"Successfully extracted sequence using PyMOL for {cif_file.name}")
        _SEQUENCE_CACHE[cache_key] = sequence_info
        return sequence_info
    
    logger.error(f"Failed to extract sequence for {cif_file.name} chain {chain_id}")
    return None

# ==================== 数据验证 ====================
def validate_csv_format(csv_file: Path) -> Tuple[bool, str]:
    """
    验证CSV文件格式
    
    Args:
        csv_file: CSV文件路径
    
    Returns:
        (是否有效, 错误消息)
    """
    required_columns = {'binder_id', 'chain', 'residue_number', 'residue_type', 'dASA'}
    
    try:
        with open(csv_file, 'r', encoding='utf-8') as f:
            reader = csv.DictReader(f)
            columns = set(reader.fieldnames or [])
            
            if not required_columns.issubset(columns):
                missing = required_columns - columns
                return False, f"Missing required columns: {missing}"
            
            # 检查至少有一行数据
            first_row = next(reader, None)
            if first_row is None:
                return False, "CSV file is empty"
            
            # 验证第一行数据格式
            try:
                int(first_row['residue_number'])
                float(first_row['dASA'])
            except (ValueError, KeyError) as e:
                return False, f"Invalid data format: {e}"
            
        return True, ""
        
    except Exception as e:
        return False, f"Error reading CSV: {e}"

def validate_residue_in_sequence(residue_number: int, residue_type: str, 
                                 sequence_info: Dict[str, Any]) -> Tuple[bool, str]:
    """
    验证残基是否在序列中存在，以及类型是否匹配
    
    Args:
        residue_number: 残基编号
        residue_type: 残基类型（三字母代码）
        sequence_info: 序列信息字典
    
    Returns:
        (是否有效, 错误消息)
    """
    try:
        residue_numbers = sequence_info['residue_numbers']
        sequence = sequence_info['sequence']
        
        # 检查残基编号是否存在
        if residue_number not in residue_numbers:
            return False, f"Residue {residue_number} not found in sequence"
        
        # 获取残基在序列中的位置
        seq_index = residue_numbers.index(residue_number)
        
        # 检查残基类型是否匹配
        expected_single = AMINO_ACIDS_THREE_TO_ONE.get(residue_type, 'X')
        actual_single = sequence[seq_index]
        
        if expected_single != actual_single:
            return False, f"Residue type mismatch at position {residue_number}: expected {expected_single}, found {actual_single}"
        
        return True, ""
        
    except Exception as e:
        return False, f"Validation error: {e}"

# ==================== 突变生成 ====================
def generate_single_mutations(binder_id: str, chain_id: str, 
                              interface_residues: List[Tuple[int, str]], 
                              sequence_info: Dict[str, Any]) -> List[Dict[str, Any]]:
    """
    为单个binder生成所有界面残基的单点突变
    
    Args:
        binder_id: Binder标识符
        chain_id: 链标识符
        interface_residues: 界面残基列表 [(残基编号, 残基类型), ...]
        sequence_info: 序列信息字典
    
    Returns:
        突变结果列表
    """
    mutations = []
    
    original_sequence = sequence_info['sequence']
    residue_numbers = sequence_info['residue_numbers']
    
    for residue_number, residue_type in interface_residues:
        try:
            # 验证残基
            is_valid, error_msg = validate_residue_in_sequence(residue_number, residue_type, sequence_info)
            if not is_valid:
                logger.warning(f"{binder_id}: {error_msg}")
                continue
            
            # 找到残基在序列中的位置
            seq_index = residue_numbers.index(residue_number)
            
            # 创建突变序列
            mutated_sequence = list(original_sequence)
            original_aa = mutated_sequence[seq_index]
            mutated_sequence[seq_index] = MUTATION_TARGET_SINGLE
            
            # 生成突变ID: binder_id_原始残基类型残基编号突变目标
            # 例如: shp2_6crf_0005_0_D1G
            original_aa_three = AMINO_ACIDS_ONE_TO_THREE.get(original_aa, 'UNK')
            mutation_id = f"{binder_id}_{original_aa_three}{residue_number}{MUTATION_TARGET_SINGLE}"
            
            mutations.append({
                'mutation_id': mutation_id,
                'binder_id': binder_id,
                'chain': chain_id,
                'original_residue_type': residue_type,
                'residue_number': residue_number,
                'mutated_to': MUTATION_TARGET,
                'mutated_sequence': ''.join(mutated_sequence)
            })
            
        except Exception as e:
            logger.warning(f"{binder_id}: Error generating mutation for {residue_type}{residue_number}: {e}")
            continue
    
    return mutations

def process_single_binder(args: Tuple[str, List[Tuple[str, int, str]], Path, int, int]) -> Tuple[Optional[List[Dict[str, Any]]], Optional[str]]:
    """
    处理单个binder（用于并行处理）
    
    Args:
        args: (binder_id, residue_data, cif_dir, process_id, timeout)
            residue_data: [(chain, residue_number, residue_type), ...]
    
    Returns:
        (突变结果列表, 错误消息)
    """
    binder_id, residue_data, cif_dir, process_id, timeout = args
    
    try:
        logger.info(f"[进程 {process_id}] 处理 {binder_id}...")
        
        # 按链分组
        chain_residues = defaultdict(list)
        for chain, residue_number, residue_type in residue_data:
            chain_residues[chain].append((residue_number, residue_type))
        
        # 查找CIF文件
        cif_file = None
        cif_file_name = f"{binder_id}_model.cif"
        
        # 在cif_dir及其子目录中查找
        for item in cif_dir.iterdir():
            if item.is_file() and item.name == cif_file_name:
                cif_file = item
                break
            elif item.is_dir() and not item.name.startswith('seed-'):
                potential_file = item / cif_file_name
                if potential_file.exists():
                    cif_file = potential_file
                    break
        
        if not cif_file:
            error_msg = f"CIF file not found: {cif_file_name}"
            logger.warning(f"[进程 {process_id}] {binder_id}: {error_msg}")
            return None, error_msg
        
        # 处理每条链的突变
        all_mutations = []
        for chain_id, interface_residues in chain_residues.items():
            # 获取序列
            sequence_info = get_chain_sequence(cif_file, chain_id, timeout)
            
            if not sequence_info:
                error_msg = f"Failed to extract sequence for chain {chain_id}"
                logger.warning(f"[进程 {process_id}] {binder_id}: {error_msg}")
                continue
            
            # 生成突变
            mutations = generate_single_mutations(binder_id, chain_id, interface_residues, sequence_info)
            all_mutations.extend(mutations)
        
        if not all_mutations:
            error_msg = "No mutations generated"
            logger.warning(f"[进程 {process_id}] {binder_id}: {error_msg}")
            return None, error_msg
        
        logger.info(f"[进程 {process_id}] {binder_id}: 生成 {len(all_mutations)} 个突变")
        return all_mutations, None
        
    except Exception as e:
        error_msg = f"Error: {str(e)}"
        logger.error(f"[进程 {process_id}] {binder_id}: {error_msg}")
        logger.debug(traceback.format_exc())
        return None, error_msg

# ==================== 并行处理 ====================
def process_binders_parallel(interface_data: Dict[str, List[Tuple[str, int, str]]], 
                             cif_dir: Path, 
                             max_workers: int = DEFAULT_MAX_WORKERS,
                             timeout: int = DEFAULT_TIMEOUT) -> Tuple[List[Dict[str, Any]], Dict[str, str]]:
    """
    并行处理所有binders
    
    Args:
        interface_data: {binder_id: [(chain, residue_number, residue_type), ...]}
        cif_dir: CIF文件目录
        max_workers: 最大并行进程数
        timeout: 每个binder的超时时间
    
    Returns:
        (所有突变结果, 失败的binder及错误消息)
    """
    logger.info(f"开始并行处理，使用 {max_workers} 个进程...")
    logger.info(f"需要处理 {len(interface_data)} 个binders")
    
    # 准备参数列表
    args_list = [
        (binder_id, residues, cif_dir, i % max_workers + 1, timeout)
        for i, (binder_id, residues) in enumerate(interface_data.items())
    ]
    
    all_mutations = []
    failed_binders = {}
    start_time = time.time()
    
    with Pool(processes=max_workers) as pool:
        results = pool.map(process_single_binder, args_list)
        
        for (binder_id, _), (mutations, error) in zip(interface_data.items(), results):
            if mutations:
                all_mutations.extend(mutations)
            else:
                failed_binders[binder_id] = error or "Unknown error"
    
    end_time = time.time()
    total_time = end_time - start_time
    
    logger.info(f"\n并行处理完成！")
    logger.info(f"总耗时: {total_time:.2f}秒")
    logger.info(f"平均每个binder: {total_time/len(interface_data):.2f}秒")
    logger.info(f"成功: {len(interface_data) - len(failed_binders)} 个")
    if failed_binders:
        logger.warning(f"失败: {len(failed_binders)} 个")
    
    return all_mutations, failed_binders

# ==================== 输出 ====================
def save_mutations_to_csv(mutations: List[Dict[str, Any]], output_file: Path) -> None:
    """
    保存突变结果到CSV文件
    
    Args:
        mutations: 突变结果列表
        output_file: 输出文件路径
    """
    if not mutations:
        logger.warning("没有突变数据需要保存")
        return
    
    fieldnames = ['mutation_id', 'binder_id', 'chain', 'original_residue_type', 
                  'residue_number', 'mutated_to', 'mutated_sequence']
    
    with open(output_file, 'w', newline='', encoding='utf-8') as csvfile:
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        writer.writeheader()
        for mutation in mutations:
            writer.writerow(mutation)
    
    logger.info(f"结果已保存到: {output_file}")

def generate_statistics(mutations: List[Dict[str, Any]], failed_binders: Dict[str, str]) -> None:
    """
    生成并显示统计信息
    
    Args:
        mutations: 突变结果列表
        failed_binders: 失败的binder字典
    """
    if not mutations:
        logger.warning("没有突变数据可统计")
        return
    
    # 统计
    binder_count = len(set(m['binder_id'] for m in mutations))
    chain_stats = defaultdict(int)
    residue_type_stats = defaultdict(int)
    
    for m in mutations:
        chain_stats[m['chain']] += 1
        residue_type_stats[m['original_residue_type']] += 1
    
    # 显示统计
    logger.info(f"\n" + "="*60)
    logger.info("统计信息")
    logger.info("="*60)
    logger.info(f"成功处理的binder数量: {binder_count}")
    logger.info(f"失败的binder数量: {len(failed_binders)}")
    logger.info(f"生成的突变总数: {len(mutations)}")
    logger.info(f"平均每个binder的突变数: {len(mutations)/binder_count:.1f}")
    
    logger.info(f"\n各链突变统计:")
    for chain, count in sorted(chain_stats.items()):
        logger.info(f"  Chain {chain}: {count} 个突变")
    
    logger.info(f"\n原始残基类型分布 (突变为 {MUTATION_TARGET}):")
    for res_type, count in sorted(residue_type_stats.items(), key=lambda x: x[1], reverse=True):
        logger.info(f"  {res_type} → {MUTATION_TARGET}: {count}")

# ==================== 主函数 ====================
def parse_arguments() -> argparse.Namespace:
    """
    解析命令行参数
    
    Returns:
        解析后的参数对象
    """
    parser = argparse.ArgumentParser(
        description='基于界面残基分析结果生成单点突变序列（突变为Glycine）',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
示例:
  # 基础用法（使用默认输入输出文件）
  python generate_mutations_v2.py
  
  # 指定输入输出文件
  python generate_mutations_v2.py -i interface.csv -o mutations.csv
  
  # 使用8个进程并行处理
  python generate_mutations_v2.py --workers 8
  
  # 指定CIF文件目录，保存失败列表
  python generate_mutations_v2.py --cif-dir ./structures/ --save-failed failed.txt
  
  # 完整示例
  python generate_mutations_v2.py \\
      -i interface_residues_analysis_parallel.csv \\
      -o interface_mutations_fixed.csv \\
      --cif-dir ./ \\
      --workers 8 \\
      --log-file mutations.log \\
      --log-level INFO
        """
    )
    
    parser.add_argument(
        '--input-csv', '-i',
        type=str,
        default=DEFAULT_INPUT_CSV,
        help=f'输入的界面残基CSV文件路径。默认: {DEFAULT_INPUT_CSV}'
    )
    
    parser.add_argument(
        '--output-csv', '-o',
        type=str,
        default=DEFAULT_OUTPUT_CSV,
        help=f'输出的突变CSV文件路径。默认: {DEFAULT_OUTPUT_CSV}'
    )
    
    parser.add_argument(
        '--cif-dir',
        type=str,
        default=None,
        help='CIF文件所在目录。默认: 脚本所在目录'
    )
    
    parser.add_argument(
        '--workers', '-w',
        type=int,
        default=DEFAULT_MAX_WORKERS,
        help=f'并行进程数。默认: {DEFAULT_MAX_WORKERS}'
    )
    
    parser.add_argument(
        '--timeout',
        type=int,
        default=DEFAULT_TIMEOUT,
        help=f'每个binder处理超时时间（秒）。默认: {DEFAULT_TIMEOUT}'
    )
    
    parser.add_argument(
        '--log-level',
        choices=['DEBUG', 'INFO', 'WARNING', 'ERROR'],
        default='INFO',
        help='日志级别。默认: INFO'
    )
    
    parser.add_argument(
        '--log-file',
        type=str,
        default=None,
        help='日志文件路径。如果不指定，只输出到控制台'
    )
    
    parser.add_argument(
        '--save-failed',
        type=str,
        default=None,
        help='保存失败的binder列表到指定文件'
    )
    
    return parser.parse_args()

def main() -> None:
    """
    主函数
    """
    args = parse_arguments()
    
    # 配置日志
    setup_logging(args.log_level, args.log_file)
    
    logger.info("=" * 60)
    logger.info("界面残基突变序列生成工具")
    logger.info("=" * 60)
    logger.info(f"突变目标: {MUTATION_TARGET} ({MUTATION_TARGET_SINGLE})")
    
    # 验证输入文件
    input_csv = Path(args.input_csv)
    if not input_csv.exists():
        logger.error(f"输入文件不存在: {input_csv}")
        sys.exit(1)
    
    logger.info(f"输入文件: {input_csv}")
    
    # 验证CSV格式
    is_valid, error_msg = validate_csv_format(input_csv)
    if not is_valid:
        logger.error(f"CSV格式验证失败: {error_msg}")
        sys.exit(1)
    
    logger.info("CSV格式验证通过")
    
    # 设置CIF目录
    if args.cif_dir:
        cif_dir = Path(args.cif_dir)
    else:
        cif_dir = Path(__file__).parent
    
    if not cif_dir.exists():
        logger.error(f"CIF目录不存在: {cif_dir}")
        sys.exit(1)
    
    logger.info(f"CIF文件目录: {cif_dir}")
    
    # 读取界面残基数据
    logger.info("读取界面残基数据...")
    interface_data = defaultdict(list)
    
    with open(input_csv, 'r', encoding='utf-8') as f:
        reader = csv.DictReader(f)
        for row in reader:
            binder_id = row['binder_id']
            chain = row['chain']
            residue_number = int(row['residue_number'])
            residue_type = row['residue_type']
            
            interface_data[binder_id].append((chain, residue_number, residue_type))
    
    logger.info(f"读取完成: {len(interface_data)} 个binders")
    
    # 检测CPU核心数
    available_cores = cpu_count()
    max_workers = min(args.workers, available_cores)
    logger.info(f"检测到 {available_cores} 个CPU核心，将使用 {max_workers} 个进程")
    
    # 并行处理
    mutations, failed_binders = process_binders_parallel(
        interface_data, 
        cif_dir, 
        max_workers, 
        args.timeout
    )
    
    # 保存结果
    if mutations:
        output_csv = Path(args.output_csv)
        save_mutations_to_csv(mutations, output_csv)
        
        # 显示统计信息
        generate_statistics(mutations, failed_binders)
        
        logger.info(f"\n突变生成完成！")
        logger.info(f"结果已保存到: {output_csv}")
    else:
        logger.warning("没有生成任何突变数据")
    
    # 保存失败列表
    if failed_binders and args.save_failed:
        failed_file = Path(args.save_failed)
        with open(failed_file, 'w', encoding='utf-8') as f:
            f.write("binder_id,error\n")
            for binder_id, error in failed_binders.items():
                f.write(f"{binder_id},{error}\n")
        logger.info(f"失败的binder列表已保存到: {failed_file}")
    elif failed_binders:
        logger.warning(f"有 {len(failed_binders)} 个binder处理失败")
        logger.warning("使用 --save-failed 参数可保存失败列表")

if __name__ == "__main__":
    main()
