#!/usr/bin/env python3
"""
并行分析top30文件夹中所有*_model.cif文件的界面残基
使用多进程并行处理，支持48核并行
统计指定链在界面的残基类型和编号，并生成CSV文件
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
import subprocess
import tempfile
import traceback

# 添加当前目录到Python路径，以便导入interfaceResidues模块
sys.path.append(os.path.dirname(os.path.abspath(__file__)))

# ==================== 常量定义 ====================
DEFAULT_MAX_WORKERS = 48
DEFAULT_CUTOFF = 1.0
DEFAULT_TIMEOUT = 300  # 秒
DEFAULT_INPUT_DIR = None  # None表示使用脚本所在目录
DEFAULT_OUTPUT_FILE = 'interface_residues_analysis_parallel.csv'
CHAIN_PREFIX_MAP = {'A': 'chA_', 'B': 'chB_', 'C': 'chC_', 'D': 'chD_'}  # interfaceResidues生成的链前缀映射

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

def run_pymol_script_single(cif_file: str, target_chains: List[str], cutoff: float = DEFAULT_CUTOFF) -> Optional[List[Dict[str, Any]]]:
    """
    使用PyMOL运行interfaceResidues分析单个文件
    
    Args:
        cif_file: CIF文件路径
        target_chains: 要分析的目标链列表，如 ['B'] 或 ['B', 'C']
        cutoff: 界面残基的dASA阈值
    
    Returns:
        结果字典列表或None（失败时）
    """
    try:
        # 创建临时输出文件
        temp_output = tempfile.NamedTemporaryFile(suffix='.json', delete=False)
        temp_output.close()
        
        # 创建临时PyMOL脚本
        script_dir = os.path.dirname(os.path.abspath(__file__))
        cif_file_escaped = cif_file.replace('\\', '/')  # PyMOL在Windows上更喜欢正斜杠
        
        # 生成唯一的 selection 名称（在 Python 中生成）
        import time
        unique_sel_id = f"{os.getpid()}_{int(time.time() * 1000000) % 1000000}"
        sel_name = f"interface_{unique_sel_id}"

        # 构建目标链的字符串表示（用于PyMOL选择）
        # 将链列表转换为Python列表字符串，如 "['B', 'C']"
        target_chains_python_list = '[' + ', '.join([f"'{ch.upper()}'" for ch in target_chains]) + ']'
        
        pymol_script = f"""
import sys
sys.path.append(r'{script_dir}')
try:
    from interfaceResidues_fixed import interfaceResidues
    import json
    print("Successfully imported interfaceResidues_fixed")
except ImportError as e:
    print(f"Import error: {{e}}")
    exit(1)

# 加载CIF文件
try:
    cmd.load(r'{cif_file_escaped}')
except Exception as e:
    print(f"Error loading CIF file: {{e}}")
    exit(1)

# 获取所有对象名称
objects = cmd.get_names()
print(f"Loaded objects: {{objects}}")

# 找到包含至少两个链的复合物
complex_obj = None
for obj in objects:
    chains = cmd.get_chains(obj)
    print(f"Object '{{obj}}' has chains: {{chains}}")
    if len(chains) >= 2:
        complex_obj = obj
        break

if complex_obj is None:
    print("Error: No complex with at least 2 chains found")
    exit(1)

print(f"Using complex object: {{complex_obj}}")

# 获取所有链标识符
all_chains = cmd.get_chains(complex_obj)
print(f"All chains in complex: {{all_chains}}")
if len(all_chains) < 2:
    print("Error: Less than 2 chains found")
    exit(1)

# 确定要分析的链：target_chains 和 其他链（用于界面分析）
target_chains_list = {target_chains_python_list}
print(f"Target chains list: {{target_chains_list}}")
other_chains = [ch for ch in all_chains if ch not in target_chains_list]
print(f"Other chains: {{other_chains}}")

if not other_chains:
    print("Error: No other chains found for interface analysis")
    exit(1)

# 使用第一个其他链作为对比链（用于界面分析）
chain_other = other_chains[0]
print(f"Using chain {{chain_other}} as comparison chain")

# 设置选择名称和相关变量
sel_name = '{sel_name}'
unique_sel_id = '{unique_sel_id}'
target_chain = '{target_chains[0]}'
print(f"Using selection name: {{sel_name}}")
print(f"Using unique ID: {{unique_sel_id}}")
print(f"Target chain: {{target_chain}}")

# 对每个目标链进行分析
all_interface_residues = []

for target_chain in target_chains_list:
    if target_chain not in all_chains:
        print(f"Warning: Chain {{target_chain}} not found in structure")
        continue
    
    # 运行interfaceResidues分析（目标链 vs 其他链）
    # interfaceResidues 会创建一个 selection，包含界面残基
    # 并将 dASA 值存储在每个原子的 b-factor 中
    try:
        interface_data = interfaceResidues(complex_obj, f"c. {{target_chain}}", f"c. {{chain_other}}", cutoff={cutoff}, selName='{sel_name}')
        
        # 方法：直接从 interfaceResidues 创建的 selection 中提取目标链的残基
        # 使用字典自动去重（每个残基编号只保留一条记录）
        # b-factor 中已经存储了 interfaceResidues 计算的 dASA 值
        stored.interface_residues = {{}}
        cmd.iterate(f'{{sel_name}} and chain {{target_chain}}',
                   'stored.interface_residues[resi] = (resn, b)')
        
        # 将字典转换为列表格式
        target_chain_residues = []
        
        for resi, (resn, dASA) in stored.interface_residues.items():
            # 提取残基编号（处理可能的插入码）
            try:
                residue_number = int(resi)
            except (ValueError, TypeError):
                # 如果 resi 包含插入码等，提取数字部分
                import re
                match = re.search(r'\d+', str(resi))
                residue_number = int(match.group()) if match else 0
            
            target_chain_residues.append({{
                'chain': target_chain,
                'residue_number': residue_number,
                'residue_type': resn,
                'dASA': abs(dASA)  # 取绝对值，因为 dASA 可能是负值
            }})

        # 清理临时 selection
        try:
            cmd.delete('{sel_name}')
        except:
            pass
        
        all_interface_residues.extend(target_chain_residues)
        print(f"Found {{len(target_chain_residues)}} interface residues in chain {{target_chain}}")
        
    except Exception as e:
        print(f"Error analyzing chain {{target_chain}}: {{e}}")
        import traceback
        traceback.print_exc()

# 保存结果到JSON文件
with open(r'{temp_output.name}', 'w') as f:
    json.dump(all_interface_residues, f, indent=2)

print(f"Total: Found {{len(all_interface_residues)}} interface residues in target chains")

cmd.quit()
"""
        
        # 写入临时脚本文件
        script_file = tempfile.NamedTemporaryFile(mode='w', suffix='.py', delete=False, encoding='utf-8')
        script_file.write(pymol_script)
        script_file.close()
        
        try:
            # 运行PyMOL脚本
            print(f"Running PyMOL command: pymol -c {script_file.name}")
            result = subprocess.run(['pymol', '-c', script_file.name],
                                  capture_output=True, text=True, timeout=DEFAULT_TIMEOUT)

            if result.returncode != 0:
                logger.error(f"PyMOL error for {Path(cif_file).name}: {result.stderr}")
                print(f"PyMOL stderr: {result.stderr}")
                return None
                
            # 读取结果
            if os.path.exists(temp_output.name):
                with open(temp_output.name, 'r') as f:
                    interface_data = json.load(f)
                
                # 提取binder_id
                binder_id = Path(cif_file).stem.replace('_model', '')
                
                # 转换数据格式
                results = []
                for residue in interface_data:
                    results.append({
                        'binder_id': binder_id,
                        'chain': residue.get('chain', 'UNKNOWN'),
                        'residue_number': residue['residue_number'],
                        'residue_type': residue['residue_type'],
                        'dASA': residue['dASA']
                    })
                
                return results
            else:
                logger.warning(f"Output file not created for {Path(cif_file).name}")
                return None
                
        except subprocess.TimeoutExpired:
            logger.error(f"PyMOL timeout for {Path(cif_file).name}")
            return None
        except Exception as e:
            logger.error(f"Error running PyMOL for {Path(cif_file).name}: {e}")
            return None
        finally:
            # 清理临时文件
            if os.path.exists(script_file.name):
                os.unlink(script_file.name)
            if os.path.exists(temp_output.name):
                os.unlink(temp_output.name)
                
    except Exception as e:
        logger.error(f"Error processing {Path(cif_file).name}: {e}")
        logger.debug(traceback.format_exc())
        return None

def get_all_cif_files(input_dir: Optional[Path] = None) -> List[str]:
    """
    获取所有需要处理的CIF文件列表
    只处理每个 binder 文件夹下的主 model.cif 文件，
    不处理 seed-* 子目录中的 sample 文件
    
    Args:
        input_dir: 输入目录，如果为None则使用脚本所在目录
    
    Returns:
        CIF文件路径列表
    """
    if input_dir is None:
        input_dir = Path(__file__).parent
    else:
        input_dir = Path(input_dir)
    
    if not input_dir.exists():
        logger.error(f"输入目录不存在: {input_dir}")
        return []
    
    cif_files = []
    
    # 如果输入目录本身包含*_model.cif文件（直接在顶层）
    cif_files.extend([str(f) for f in input_dir.glob('*_model.cif')])
    
    # 遍历所有子文件夹（一级子目录），查找每个 binder 文件夹下的主 model.cif
    for subdir in input_dir.iterdir():
        # 跳过特殊目录和以 "seed-" 开头的目录（这些是 sample 目录）
        if subdir.is_dir() and subdir.name != '__pycache__' and not subdir.name.startswith('seed-'):
            # 只查找该目录顶层的 *_model.cif 文件，不递归
            subdir_cif_files = list(subdir.glob('*_model.cif'))
            cif_files.extend([str(f) for f in subdir_cif_files])
    
    return sorted(cif_files)

def process_single_file(args: Tuple[str, int, List[str], float]) -> Optional[List[Dict[str, Any]]]:
    """
    处理单个文件的包装函数，用于多进程
    
    Args:
        args: 元组包含 (cif_file, process_id, target_chains, cutoff)
    
    Returns:
        结果列表或None
    """
    cif_file, process_id, target_chains, cutoff = args
    logger.info(f"[进程 {process_id}] 开始处理: {Path(cif_file).name}")
    
    start_time = time.time()
    result = run_pymol_script_single(cif_file, target_chains, cutoff)
    end_time = time.time()
    
    if result:
        logger.info(f"[进程 {process_id}] 完成: {Path(cif_file).name} - 找到 {len(result)} 个界面残基 (耗时: {end_time-start_time:.2f}秒)")
    else:
        logger.warning(f"[进程 {process_id}] 失败: {Path(cif_file).name} (耗时: {end_time-start_time:.2f}秒)")
    
    return result

def analyze_all_models_parallel(
    max_workers: int = DEFAULT_MAX_WORKERS,
    target_chains: List[str] = None,
    cutoff: float = DEFAULT_CUTOFF,
    input_dir: Optional[Path] = None
) -> Tuple[List[Dict[str, Any]], List[str]]:
    """
    并行分析所有模型文件
    
    Args:
        max_workers: 最大并行进程数
        target_chains: 要分析的目标链列表
        cutoff: 界面残基的dASA阈值
        input_dir: 输入目录
    
    Returns:
        (结果列表, 失败文件列表)
    """
    if target_chains is None:
        target_chains = ['B']  # 默认分析B链
    
    logger.info(f"开始并行分析，使用 {max_workers} 个进程...")
    logger.info(f"目标链: {', '.join(target_chains)}")
    logger.info(f"dASA阈值: {cutoff}")
    
    # 获取所有CIF文件
    cif_files = get_all_cif_files(input_dir)
    logger.info(f"找到 {len(cif_files)} 个CIF文件需要处理")
    
    if not cif_files:
        logger.warning("没有找到任何CIF文件")
        return [], []
    
    # 准备参数列表（文件路径 + 进程ID + 目标链 + cutoff）
    args_list = [
        (cif_file, i % max_workers + 1, target_chains, cutoff) 
        for i, cif_file in enumerate(cif_files)
    ]
    
    # 使用多进程池并行处理
    all_results = []
    failed_files = []
    start_time = time.time()
    
    with Pool(processes=max_workers) as pool:
        logger.info(f"启动 {max_workers} 个进程...")
        results = pool.map(process_single_file, args_list)
        
        # 收集所有结果和失败文件
        for i, result in enumerate(results):
            if result:
                all_results.extend(result)
            else:
                failed_files.append(cif_files[i])
    
    end_time = time.time()
    total_time = end_time - start_time
    
    logger.info(f"\n并行处理完成！")
    logger.info(f"总耗时: {total_time:.2f}秒")
    logger.info(f"平均每个文件: {total_time/len(cif_files):.2f}秒")
    logger.info(f"总共找到 {len(all_results)} 个界面残基")
    if failed_files:
        logger.warning(f"失败文件数: {len(failed_files)}")
    
    return all_results, failed_files

def save_results_to_csv(results: List[Dict[str, Any]], filename: Path) -> None:
    """
    保存结果到CSV文件
    
    Args:
        results: 结果列表
        filename: 输出文件路径
    """
    if not results:
        logger.warning("没有结果需要保存")
        return
    
    with open(filename, 'w', newline='', encoding='utf-8') as csvfile:
        fieldnames = ['binder_id', 'chain', 'residue_number', 'residue_type', 'dASA']
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        
        writer.writeheader()
        for result in results:
            writer.writerow(result)
    
    logger.info(f"结果已保存到: {filename}")

def parse_arguments() -> argparse.Namespace:
    """
    解析命令行参数
    
    Returns:
        解析后的参数对象
    """
    parser = argparse.ArgumentParser(
        description='并行分析CIF文件中指定链的界面残基',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
示例:
  # 分析B链（默认）
  python analyze_interface_residues_parallel.py
  
  # 分析A链
  python analyze_interface_residues_parallel.py --chains A
  
  # 分析B和C链
  python analyze_interface_residues_parallel.py --chains B C
  
  # 指定输入目录和输出文件
  python analyze_interface_residues_parallel.py --chains B --input-dir ./data --output output.csv
  
  # 使用8个进程，dASA阈值为2.0
  python analyze_interface_residues_parallel.py --chains B --workers 8 --cutoff 2.0
        """
    )
    
    parser.add_argument(
        '--chains', '-c',
        nargs='+',
        default=['B'],
        help='要分析的目标链（可以指定多个，用空格分隔）。默认: B'
    )
    
    parser.add_argument(
        '--workers', '-w',
        type=int,
        default=None,
        help=f'并行进程数。默认: 最多{DEFAULT_MAX_WORKERS}个，但不超过CPU核心数'
    )
    
    parser.add_argument(
        '--cutoff',
        type=float,
        default=DEFAULT_CUTOFF,
        help=f'dASA阈值，用于判断界面残基。默认: {DEFAULT_CUTOFF}'
    )
    
    parser.add_argument(
        '--input-dir', '-i',
        type=str,
        default=None,
        help='输入目录路径。默认: 脚本所在目录'
    )
    
    parser.add_argument(
        '--output', '-o',
        type=str,
        default=None,
        help='输出CSV文件路径。默认: interface_residues_analysis_parallel.csv'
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
        help='保存失败文件列表到指定文件'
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
    logger.info("并行界面残基分析工具")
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
    
    # 解析输入目录
    input_dir = Path(args.input_dir) if args.input_dir else None
    
    # 并行分析所有模型
    results, failed_files = analyze_all_models_parallel(
        max_workers=max_workers,
        target_chains=args.chains,
        cutoff=args.cutoff,
        input_dir=input_dir
    )
    
    if results:
        # 确定输出文件路径
        if args.output:
            output_file = Path(args.output)
        else:
            output_file = Path(__file__).parent / DEFAULT_OUTPUT_FILE
        
        # 保存结果到CSV
        save_results_to_csv(results, output_file)
        
        logger.info(f"\n分析完成！")
        logger.info(f"总共找到 {len(results)} 个界面残基")
        logger.info(f"结果已保存到: {output_file}")
        
        # 显示统计信息
        binder_count = len(set(r['binder_id'] for r in results))
        chain_stats = {}
        residue_types = {}
        
        for r in results:
            chain = r.get('chain', 'UNKNOWN')
            chain_stats[chain] = chain_stats.get(chain, 0) + 1
            
            res_type = r['residue_type']
            residue_types[res_type] = residue_types.get(res_type, 0) + 1
        
        logger.info(f"涉及 {binder_count} 个binder")
        logger.info("各链界面残基统计:")
        for chain, count in sorted(chain_stats.items()):
            logger.info(f"  Chain {chain}: {count} 个残基")
        
        logger.info("残基类型统计:")
        for res_type, count in sorted(residue_types.items(), key=lambda x: x[1], reverse=True):
            logger.info(f"  {res_type}: {count}")
    else:
        logger.warning("没有找到任何界面残基数据")
    
    # 保存失败文件列表
    if failed_files and args.save_failed:
        failed_file_path = Path(args.save_failed)
        with open(failed_file_path, 'w', encoding='utf-8') as f:
            for failed_file in failed_files:
                f.write(f"{failed_file}\n")
        logger.info(f"失败文件列表已保存到: {failed_file_path}")
    elif failed_files:
        logger.warning(f"有 {len(failed_files)} 个文件处理失败，使用 --save-failed 参数可保存失败文件列表")


if __name__ == "__main__":
    main()
