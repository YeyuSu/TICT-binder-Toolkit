#!/usr/bin/env python3
"""
并行生成界面残基突变序列
从CSV文件中读取界面残基信息，解析对应的CIF文件，生成突变序列

【专用脚本 - BoltzGen生成+Filter后的结构】
本脚本专门用于分析BoltzGen生成并经过Filter筛选后的蛋白质-配体复合物结构。
从界面残基分析结果生成突变序列。

使用方法：
  python generate_mutations_chainB_5A_chainA_residues_boltz2.py --input-csv chainA_near_chainB_5A_parallel.csv
"""

import os
import csv
import sys
import argparse
import logging
import time
from pathlib import Path
from typing import List, Dict, Optional, Tuple, Any
from multiprocessing import Pool, cpu_count

# ==================== 常量定义 ====================
DEFAULT_INPUT_CSV = 'chainA_near_chainB_5A_parallel.csv'
DEFAULT_OUTPUT_CSV = 'interface_mutations_fixed.csv'
DEFAULT_INPUT_DIR = None  # None表示使用脚本所在目录
DEFAULT_ENTITY_ID = '1'  # 默认提取的entity_id，通常是Chain A
DEFAULT_MUTATION_TARGET = 'G'  # 默认突变目标残基
DEFAULT_MAX_WORKERS = 48  # 默认最大并行进程数

# CIF文件标签
TAG_ENTITY = '_entity_poly_seq.entity_id'
TAG_NUM = '_entity_poly_seq.num'
TAG_MON = '_entity_poly_seq.mon_id'

# 氨基酸三字母到单字母映射
AMINO_ACID_3TO1 = {
    'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C',
    'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
    'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P',
    'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V'
}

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

# ==================== CIF解析函数 ====================
def parse_cif_sequence_robust(
    cif_file: Path,
    entity_id: str = DEFAULT_ENTITY_ID
) -> Optional[Dict[str, Any]]:
    """
    更稳健的 CIF 解析：自动识别列索引，避免 int() 转换错误
    
    Args:
        cif_file: CIF文件路径
        entity_id: 要提取的entity_id（默认：'1'，通常是Chain A）
    
    Returns:
        包含 'sequence' 和 'residue_numbers' 的字典，失败时返回None
    """
    try:
        with open(cif_file, 'r', encoding='utf-8') as f:
            lines = f.readlines()
        
        headers = []
        sequence_data = []
        in_loop = False
        in_seq_section = False
        
        col_entity, col_num, col_mon = -1, -1, -1
        
        for line in lines:
            line = line.strip()
            if not line:
                continue
            
            if line.startswith('loop_'):
                in_loop = True
                headers = []
                continue
            
            if in_loop and line.startswith('_entity_poly_seq.'):
                in_seq_section = True
                headers.append(line)
                continue
            
            if in_seq_section and line.startswith('_'):
                # 还在定义 header，但不是我们关心的
                headers.append(line)
                continue

            if in_seq_section and not line.startswith('_'):
                # 开始进入数据行，先确定索引
                if col_entity == -1:
                    for i, h in enumerate(headers):
                        if h == TAG_ENTITY:
                            col_entity = i
                        elif h == TAG_NUM:
                            col_num = i
                        elif h == TAG_MON:
                            col_mon = i
                
                if line.startswith('#'):
                    in_loop = False
                    in_seq_section = False
                    continue
                
                parts = line.split()
                if len(parts) >= max(col_entity, col_num, col_mon) + 1:
                    # 只提取指定entity_id的残基
                    if parts[col_entity] == entity_id:
                        try:
                            res_num = int(parts[col_num])
                            res_name = parts[col_mon]
                            sequence_data.append((res_num, res_name))
                        except (ValueError, IndexError):
                            continue
        
        if not sequence_data:
            logger.warning(f"未找到entity_id={entity_id}的序列数据: {cif_file}")
            return None

        sequence_data.sort(key=lambda x: x[0])
        
        sequence = "".join([AMINO_ACID_3TO1.get(x[1], 'X') for x in sequence_data])
        residue_numbers = [x[0] for x in sequence_data]
        
        return {'sequence': sequence, 'residue_numbers': residue_numbers}
    except Exception as e:
        logger.error(f"解析 CIF 失败 {cif_file}: {e}")
        logger.debug(f"异常详情: {e}", exc_info=True)
        return None

# ==================== 文件查找函数 ====================
def find_cif_file(
    binder_id: str,
    base_path: Path,
    input_dir: Optional[Path] = None
) -> Optional[Path]:
    """
    查找与binder_id对应的CIF文件
    
    Args:
        binder_id: binder标识符
        base_path: 基础搜索路径
        input_dir: 输入目录，如果为None则使用base_path
    
    Returns:
        找到的CIF文件路径，未找到时返回None
    """
    if input_dir is None:
        search_path = base_path
    else:
        search_path = input_dir
    
    # 处理 ID：去掉结尾的 _0
    clean_id = binder_id[:-2] if binder_id.endswith('_0') else binder_id
    
    # 方法1: 精确匹配文件名
    for subdir in search_path.iterdir():
        if subdir.is_dir() and not subdir.name.startswith('.'):
            potential_path = subdir / f"{clean_id}_model_0.cif"
            if potential_path.exists():
                return potential_path
    
    # 方法2: 递归查找，文件名包含clean_id
    for subdir in search_path.iterdir():
        if subdir.is_dir() and not subdir.name.startswith('.'):
            for f in subdir.rglob("*.cif"):
                if clean_id in f.stem:
                    return f
    
    # 方法3: 检查文件夹名是否匹配
    folder_path = search_path / clean_id
    if folder_path.is_dir():
        for f in folder_path.glob("*.cif"):
            if clean_id in f.stem:
                return f
    
    return None

# ==================== CSV加载函数 ====================
def load_interface_data(csv_file: Path) -> Dict[str, List[Tuple[int, str]]]:
    """
    从CSV文件中加载界面残基数据
    
    Args:
        csv_file: CSV文件路径
    
    Returns:
        字典，键为binder_id，值为(残基编号, 残基类型)的列表
    """
    interface_data = {}
    
    try:
        with open(csv_file, 'r', encoding='utf-8') as f:
            reader = csv.DictReader(f)
            
            if reader.fieldnames:
                logger.debug(f"CSV文件包含列：{', '.join(reader.fieldnames)}")
            
            for row in reader:
                b_id = row.get('binder_id', '').strip()
                if not b_id:
                    continue
                
                try:
                    res_num = int(row.get('residue_number', 0))
                    res_type = row.get('residue_type', '').strip()
                    
                    if b_id not in interface_data:
                        interface_data[b_id] = []
                    interface_data[b_id].append((res_num, res_type))
                except (ValueError, KeyError) as e:
                    logger.warning(f"跳过无效行: {row}, 错误: {e}")
                    continue
        
        logger.info(f"成功加载 {len(interface_data)} 个binder的界面信息")
        return interface_data
        
    except FileNotFoundError:
        logger.error(f"CSV文件不存在: {csv_file}")
        return {}
    except Exception as e:
        logger.error(f"读取CSV文件失败: {e}")
        logger.debug(f"异常详情: {e}", exc_info=True)
        return {}

# ==================== 突变生成函数 ====================
def generate_mutations_for_binder(
    binder_id: str,
    interface_residues: List[Tuple[int, str]],
    cif_file: Path,
    mutation_target: str = DEFAULT_MUTATION_TARGET,
    entity_id: str = DEFAULT_ENTITY_ID
) -> List[Dict[str, Any]]:
    """
    为单个binder生成突变序列
    
    Args:
        binder_id: binder标识符
        interface_residues: 界面残基列表，每个元素为(残基编号, 残基类型)
        cif_file: CIF文件路径
        mutation_target: 突变目标残基（默认：'G'）
        entity_id: 要提取的entity_id（默认：'1'）
    
    Returns:
        突变结果列表，每个元素包含mutation_id, original_residue_type, residue_number, mutated_sequence
    """
    mutation_results = []
    
    # 解析序列
    seq_info = parse_cif_sequence_robust(cif_file, entity_id)
    if not seq_info:
        logger.warning(f"解析失败，跳过binder: {binder_id}, CIF文件: {cif_file}")
        return []
    
    orig_seq = seq_info['sequence']
    res_nums = seq_info['residue_numbers']
    
    # 生成突变
    for res_no, res_type in interface_residues:
        if res_no in res_nums:
            idx = res_nums.index(res_no)
            mut_list = list(orig_seq)
            mut_list[idx] = mutation_target
            
            mutation_results.append({
                'mutation_id': f"{binder_id}_{res_type}{res_no}",
                'original_residue_type': res_type,
                'residue_number': res_no,
                'mutated_sequence': "".join(mut_list)
            })
    
    if mutation_results:
        logger.info(f"{binder_id}: 生成了 {len(mutation_results)} 个突变")
    
    return mutation_results

# ==================== 并行处理包装函数 ====================
def process_single_binder(args: Tuple[str, List[Tuple[int, str]], Path, Optional[Path], str, str, int]) -> Tuple[List[Dict[str, Any]], Optional[str]]:
    """
    处理单个binder的包装函数，用于多进程
    
    Args:
        args: 元组包含 (binder_id, interface_residues, base_path, input_dir, mutation_target, entity_id, process_id)
    
    Returns:
        (突变结果列表, binder_id) 或 (空列表, binder_id) 如果失败
    """
    binder_id, interface_residues, base_path, input_dir, mutation_target, entity_id, process_id = args
    
    logger.info(f"[进程 {process_id}] 开始处理: {binder_id}")
    start_time = time.time()
    
    # 查找CIF文件
    cif_file = find_cif_file(binder_id, base_path, input_dir)
    
    if not cif_file:
        logger.warning(f"[进程 {process_id}] 跳过：找不到对应的CIF文件 (ID: {binder_id})")
        return [], binder_id
    
    # 生成突变
    mutations = generate_mutations_for_binder(
        binder_id, interface_residues, cif_file, mutation_target, entity_id
    )
    
    end_time = time.time()
    if mutations:
        logger.info(f"[进程 {process_id}] 完成: {binder_id} - 生成 {len(mutations)} 个突变 (耗时: {end_time-start_time:.2f}秒)")
        return mutations, None
    else:
        logger.warning(f"[进程 {process_id}] 失败: {binder_id} (耗时: {end_time-start_time:.2f}秒)")
        return [], binder_id

# ==================== 主处理函数 ====================
def generate_mutations(
    input_csv: Path,
    input_dir: Optional[Path] = None,
    mutation_target: str = DEFAULT_MUTATION_TARGET,
    entity_id: str = DEFAULT_ENTITY_ID,
    max_workers: int = DEFAULT_MAX_WORKERS
) -> Tuple[List[Dict[str, Any]], List[str]]:
    """
    生成所有binder的突变序列（支持并行处理）
    
    Args:
        input_csv: 输入CSV文件路径
        input_dir: 输入目录（CIF文件所在目录），如果为None则使用CSV文件所在目录
        mutation_target: 突变目标残基（默认：'G'）
        entity_id: 要提取的entity_id（默认：'1'）
        max_workers: 最大并行进程数（默认：48）
    
    Returns:
        (突变结果列表, 失败binder列表)
    """
    if input_dir is None:
        base_path = input_csv.parent
    else:
        base_path = input_dir
    
    # 加载界面数据
    interface_data = load_interface_data(input_csv)
    if not interface_data:
        logger.warning("未加载到任何界面数据")
        return [], []
    
    logger.info(f"开始并行处理，使用 {max_workers} 个进程...")
    logger.info(f"共需处理 {len(interface_data)} 个binder")
    
    # 准备参数列表
    args_list = [
        (binder_id, interface_residues, base_path, input_dir, mutation_target, entity_id, i % max_workers + 1)
        for i, (binder_id, interface_residues) in enumerate(interface_data.items())
    ]
    
    mutation_results = []
    failed_binders = []
    start_time = time.time()
    
    # 使用多进程池并行处理
    with Pool(processes=max_workers) as pool:
        logger.info(f"启动 {max_workers} 个进程...")
        results = pool.map(process_single_binder, args_list)
        
        # 收集结果
        for mutations, binder_id in results:
            if mutations:
                mutation_results.extend(mutations)
            elif binder_id:
                failed_binders.append(binder_id)
    
    end_time = time.time()
    total_time = end_time - start_time
    
    logger.info(f"\n并行处理完成！")
    logger.info(f"总耗时: {total_time:.2f}秒")
    logger.info(f"平均每个binder: {total_time/len(interface_data):.2f}秒")
    logger.info(f"总共生成 {len(mutation_results)} 个突变")
    if failed_binders:
        logger.warning(f"失败binder数量: {len(failed_binders)}")
    
    return mutation_results, failed_binders

# ==================== 结果保存函数 ====================
def save_mutations_to_csv(
    mutations: List[Dict[str, Any]],
    output_file: Path
) -> None:
    """
    保存突变结果到CSV文件
    
    Args:
        mutations: 突变结果列表
        output_file: 输出文件路径
    """
    if not mutations:
        logger.warning("没有结果需要保存")
        return
    
    try:
        with open(output_file, 'w', newline='', encoding='utf-8') as f:
            fieldnames = ['mutation_id', 'original_residue_type', 'residue_number', 'mutated_sequence']
            writer = csv.DictWriter(f, fieldnames=fieldnames)
            
            writer.writeheader()
            writer.writerows(mutations)
        
        logger.info(f"结果已保存到: {output_file}")
    except Exception as e:
        logger.error(f"保存CSV文件失败: {e}")
        logger.debug(f"异常详情: {e}", exc_info=True)

# ==================== 命令行参数解析 ====================
def parse_arguments() -> argparse.Namespace:
    """
    解析命令行参数
    
    Returns:
        解析后的参数对象
    """
    parser = argparse.ArgumentParser(
        description='从界面残基分析结果生成突变序列',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
示例:
  # 使用默认输入文件
  python generate_mutations_chainB_5A_chainA_residues_boltz2.py
  
  # 指定输入CSV文件
  python generate_mutations_chainB_5A_chainA_residues_boltz2.py --input-csv chainA_near_chainB_5A_parallel.csv
  
  # 指定输入目录和输出文件
  python generate_mutations_chainB_5A_chainA_residues_boltz2.py -i chainA_near_chainB_5A_parallel.csv -d ./data -o mutations.csv
  
  # 使用不同的突变目标残基
  python generate_mutations_chainB_5A_chainA_residues_boltz2.py --mutation-target A
  
  # 指定entity_id
  python generate_mutations_chainB_5A_chainA_residues_boltz2.py --entity-id 2
  
  # 使用8个进程并行处理
  python generate_mutations_chainB_5A_chainA_residues_boltz2.py --workers 8
        """
    )
    
    parser.add_argument(
        '--input-csv', '-i',
        type=str,
        default=None,
        help=f'输入CSV文件路径（界面残基文件）。默认: {DEFAULT_INPUT_CSV}'
    )
    
    parser.add_argument(
        '--input-dir', '-d',
        type=str,
        default=None,
        help='输入目录（CIF文件所在目录）。默认: CSV文件所在目录'
    )
    
    parser.add_argument(
        '--output', '-o',
        type=str,
        default=None,
        help=f'输出CSV文件路径。默认: {DEFAULT_OUTPUT_CSV}'
    )
    
    parser.add_argument(
        '--mutation-target', '-m',
        type=str,
        default=DEFAULT_MUTATION_TARGET,
        help=f'突变目标残基（单字母代码）。默认: {DEFAULT_MUTATION_TARGET}'
    )
    
    parser.add_argument(
        '--entity-id',
        type=str,
        default=DEFAULT_ENTITY_ID,
        help=f'要提取的entity_id（通常是Chain A）。默认: {DEFAULT_ENTITY_ID}'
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
        help='保存失败binder列表到指定文件'
    )
    
    parser.add_argument(
        '--workers', '-w',
        type=int,
        default=None,
        help=f'并行进程数。默认: 最多{DEFAULT_MAX_WORKERS}个，但不超过CPU核心数'
    )
    
    return parser.parse_args()

# ==================== 主函数 ====================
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
    
    # 检测可用CPU核心数
    available_cores = cpu_count()
    logger.info(f"检测到 {available_cores} 个CPU核心")
    
    # 设置并行进程数
    if args.workers is None:
        max_workers = min(DEFAULT_MAX_WORKERS, available_cores)
    else:
        max_workers = min(args.workers, available_cores)
    logger.info(f"将使用 {max_workers} 个进程进行并行处理")
    
    # 确定输入CSV文件路径
    if args.input_csv:
        input_csv = Path(args.input_csv)
    else:
        input_csv = Path(__file__).parent / DEFAULT_INPUT_CSV
    
    if not input_csv.exists():
        logger.error(f"输入CSV文件不存在: {input_csv}")
        logger.error("请使用 --input-csv 参数指定正确的CSV文件路径")
        return
    
    logger.info(f"输入CSV文件: {input_csv}")
    
    # 确定输入目录
    input_dir = Path(args.input_dir) if args.input_dir else None
    if input_dir:
        logger.info(f"输入目录: {input_dir}")
    else:
        logger.info(f"输入目录: {input_csv.parent} (CSV文件所在目录)")
    
    # 确定输出文件路径
    if args.output:
        output_file = Path(args.output)
    else:
        output_file = Path(__file__).parent / DEFAULT_OUTPUT_CSV
    
    logger.info(f"输出文件: {output_file}")
    logger.info(f"突变目标残基: {args.mutation_target}")
    logger.info(f"Entity ID: {args.entity_id}")
    
    # 生成突变
    mutations, failed_binders = generate_mutations(
        input_csv=input_csv,
        input_dir=input_dir,
        mutation_target=args.mutation_target,
        entity_id=args.entity_id,
        max_workers=max_workers
    )
    
    if mutations:
        # 保存结果
        save_mutations_to_csv(mutations, output_file)
        
        logger.info(f"\n分析完成！")
        logger.info(f"总共生成 {len(mutations)} 个突变")
        logger.info(f"结果已保存到: {output_file}")
        
        # 显示统计信息
        binder_count = len(set(m['mutation_id'].split('_')[0] for m in mutations))
        residue_types = {}
        for m in mutations:
            res_type = m['original_residue_type']
            residue_types[res_type] = residue_types.get(res_type, 0) + 1
        
        logger.info(f"涉及 {binder_count} 个binder")
        logger.info("残基类型统计:")
        for res_type, count in sorted(residue_types.items(), key=lambda x: x[1], reverse=True):
            logger.info(f"  {res_type}: {count}")
    else:
        logger.warning("没有生成任何突变数据")
    
    # 保存失败binder列表
    if failed_binders and args.save_failed:
        failed_file_path = Path(args.save_failed)
        with open(failed_file_path, 'w', encoding='utf-8') as f:
            for binder_id in failed_binders:
                f.write(f"{binder_id}\n")
        logger.info(f"失败binder列表已保存到: {failed_file_path}")
    elif failed_binders:
        logger.warning(f"有 {len(failed_binders)} 个binder处理失败，使用 --save-failed 参数可保存失败列表")


if __name__ == "__main__":
    main()
