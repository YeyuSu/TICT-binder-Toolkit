#!/usr/bin/env python3
"""
并行分析当前目录下所有一级子文件夹中的*motif_scaffold*.cif文件
使用多进程并行处理，支持48核并行
统计chain B和chain C周围5A范围内的chain A残基（名称与编号），并生成CSV文件
"""

import os
import csv
import sys
import json
import time
from pathlib import Path
from multiprocessing import Pool, cpu_count
import subprocess
import tempfile
import traceback
import io

# 设置输出编码为UTF-8，避免Windows控制台编码问题
if sys.platform == 'win32':
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
    sys.stderr = io.TextIOWrapper(sys.stderr.buffer, encoding='utf-8', errors='replace')

# 添加当前目录到Python路径，以便导入interfaceResidues模块
sys.path.append(os.path.dirname(os.path.abspath(__file__)))

def run_pymol_script_single(cif_file):
    """
    使用PyMOL统计：B链和C链周围5A范围内的A链残基（名称与编号）
    返回结果字典或None
    """
    try:
        # 创建临时输出文件
        temp_output = tempfile.NamedTemporaryFile(suffix='.json', delete=False)
        temp_output.close()
        
        # 创建临时PyMOL脚本
        script_dir = os.path.dirname(os.path.abspath(__file__))
        cif_file_escaped = cif_file.replace('\\', '/')  # PyMOL在Windows上更喜欢正斜杠
        
        pymol_script = """
import sys
sys.path.append(r'{script_dir}')
try:
    import json
except ImportError as e:
    print(f"Import error: {{e}}")
    exit(1)

# 加载CIF文件
try:
    cmd.load(r'{cif_file}')
except Exception as e:
    print(f"Error loading CIF file: {{e}}")
    exit(1)

# 获取所有对象名称
objects = cmd.get_names()

# 找到包含至少两个链的复合物
complex_obj = None
for obj in objects:
    chains = cmd.get_chains(obj)
    if len(chains) >= 2:
        complex_obj = obj
        break

if complex_obj is None:
    print("Error: No complex with at least 2 chains found")
    exit(1)

# 获取链标识符
chains = cmd.get_chains(complex_obj)
if len(chains) < 2:
    print("Error: Less than 2 chains found")
    exit(1)

# 识别链：A链是蛋白质链（polypeptide），B和C链是DNA链
# 通过检查残基类型来识别蛋白质链
protein_residues = ['ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE', 
                    'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL']
chain_a = None
chain_b = None
chain_c = None

# 找到蛋白质链（chain A）
for chain in chains:
    # 检查该链的第一个残基类型
    stored.test_res = []
    cmd.iterate(f"{{complex_obj}} and chain {{chain}} and resi 1", "stored.test_res.append(resn)")
    if stored.test_res and stored.test_res[0] in protein_residues:
        chain_a = chain
        break

# 如果没找到，尝试检查所有残基
if chain_a is None:
    for chain in chains:
        stored.test_res = []
        cmd.iterate(f"{{complex_obj}} and chain {{chain}}", "stored.test_res.append(resn)")
        # 检查是否有蛋白质残基
        has_protein = any(resn in protein_residues for resn in stored.test_res)
        if has_protein:
            chain_a = chain
            break

if chain_a is None:
    print("Error: Could not identify protein chain (chain A)")
    exit(1)

# 其他链是DNA链
dna_chains = [ch for ch in chains if ch != chain_a]
chain_b = dna_chains[0] if len(dna_chains) > 0 else None
chain_c = dna_chains[1] if len(dna_chains) > 1 else None

try:
    # 收集所有A链中位于B链或C链5A范围内的残基
    stored.results = []
    
    # 分析B链周围的A链残基
    if chain_b:
        selection_b = f"byres (({{complex_obj}} and chain {{chain_a}}) within 5 of ({{complex_obj}} and chain {{chain_b}}))"
        cmd.iterate(selection_b, "stored.results.append((int(resi), resn))")
    
    # 分析C链周围的A链残基（如果存在）
    if chain_c:
        selection_c = f"byres (({{complex_obj}} and chain {{chain_a}}) within 5 of ({{complex_obj}} and chain {{chain_c}}))"
        cmd.iterate(selection_c, "stored.results.append((int(resi), resn))")
    
    # 去重与排序，并过滤掉DNA残基，只保留蛋白质残基
    protein_residues = ['ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE', 
                        'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL']
    unique_res = {{}}
    for resi, resn in stored.results:
        # 只保留蛋白质残基
        if resn in protein_residues:
            unique_res[resi] = resn
    
    chain_a_near_bc = [
        {{'residue_number': int(resi), 'residue_type': resn}}
        for resi, resn in sorted(unique_res.items(), key=lambda x: x[0])
    ]
    
    with open(r'{temp_output}', 'w') as f:
        json.dump(chain_a_near_bc, f, indent=2)
    
    chains_info = []
    if chain_b:
        chains_info.append("B")
    if chain_c:
        chains_info.append("C")
    chains_str = " and ".join(chains_info) if chains_info else "B"
    print(f"Found {{len(chain_a_near_bc)}} chain A residues within 5A of chain(s) {{chains_str}}")

except Exception as e:
    print(f"Error during 5A neighbor analysis: {{e}}")
    import traceback
    traceback.print_exc()
    exit(1)

cmd.quit()
""".format(script_dir=script_dir, cif_file=cif_file_escaped, temp_output=temp_output.name)
        
        # 写入临时脚本文件
        script_file = tempfile.NamedTemporaryFile(mode='w', suffix='.py', delete=False, encoding='utf-8')
        script_file.write(pymol_script)
        script_file.close()
        
        try:
            # 运行PyMOL脚本
            result = subprocess.run(['pymol', '-c', script_file.name], 
                                  capture_output=True, text=True, timeout=300)
            
            if result.returncode != 0:
                print(f"PyMOL error for {cif_file}: {result.stderr}")
                return None
                
            # 读取结果
            if os.path.exists(temp_output.name):
                with open(temp_output.name, 'r') as f:
                    neighbor_data = json.load(f)
                
                # 提取binder_id（适配motif_scaffold文件命名）
                binder_id = Path(cif_file).stem
                # 移除可能的_model后缀
                if binder_id.endswith('_model'):
                    binder_id = binder_id[:-6]
                
                # 转换数据格式
                results = []
                for residue in neighbor_data:
                    results.append({
                        'binder_id': binder_id,
                        'residue_number': residue['residue_number'],
                        'residue_type': residue['residue_type']
                    })
                
                return results
            else:
                print(f"Output file not created for {cif_file}")
                return None
                
        except subprocess.TimeoutExpired:
            print(f"PyMOL timeout for {cif_file}")
            return None
        except Exception as e:
            print(f"Error running PyMOL for {cif_file}: {e}")
            return None
        finally:
            # 清理临时文件
            if os.path.exists(script_file.name):
                os.unlink(script_file.name)
            if os.path.exists(temp_output.name):
                os.unlink(temp_output.name)
                
    except Exception as e:
        print(f"Error processing {cif_file}: {e}")
        traceback.print_exc()
        return None

def get_all_cif_files():
    """
    获取所有需要处理的CIF文件列表（*motif_scaffold*.cif）
    只查找一级子文件夹中的文件，不包括当前目录
    """
    top30_dir = Path(__file__).parent
    cif_files = []
    
    # 只遍历一级子文件夹
    for subdir in top30_dir.iterdir():
        if subdir.is_dir() and subdir.name != '__pycache__':
            # 查找*motif_scaffold*.cif文件
            subdir_cif_files = list(subdir.glob('*motif_scaffold*.cif'))
            cif_files.extend([str(f) for f in subdir_cif_files])
    
    return cif_files

def process_single_file(args):
    """
    处理单个文件的包装函数，用于多进程
    """
    cif_file, process_id = args
    print(f"[进程 {process_id}] 开始处理: {Path(cif_file).name}")
    
    start_time = time.time()
    result = run_pymol_script_single(cif_file)
    end_time = time.time()
    
    if result:
        print(f"[进程 {process_id}] 完成: {Path(cif_file).name} - 找到 {len(result)} 个A链残基位于B/C链5A内 (耗时: {end_time-start_time:.2f}秒)")
    else:
        print(f"[进程 {process_id}] 失败: {Path(cif_file).name} (耗时: {end_time-start_time:.2f}秒)")
    
    return result

def analyze_all_models_parallel(max_workers=48):
    """
    并行分析所有模型文件
    """
    print(f"开始并行分析，使用 {max_workers} 个进程...")
    
    # 获取所有CIF文件
    cif_files = get_all_cif_files()
    print(f"找到 {len(cif_files)} 个CIF文件需要处理")
    
    if not cif_files:
        print("没有找到任何CIF文件")
        return []
    
    # 准备参数列表（文件路径 + 进程ID）
    args_list = [(cif_file, i % max_workers + 1) for i, cif_file in enumerate(cif_files)]
    
    # 使用多进程池并行处理
    all_results = []
    start_time = time.time()
    
    with Pool(processes=max_workers) as pool:
        print(f"启动 {max_workers} 个进程...")
        results = pool.map(process_single_file, args_list)
        
        # 收集所有结果
        for result in results:
            if result:
                all_results.extend(result)
    
    end_time = time.time()
    total_time = end_time - start_time
    
    print(f"\n并行处理完成！")
    print(f"总耗时: {total_time:.2f}秒")
    print(f"平均每个文件: {total_time/len(cif_files):.2f}秒")
    print(f"总共找到 {len(all_results)} 个A链残基位于B/C链5A内")
    
    return all_results

def save_results_to_csv(results, filename):
    """
    保存结果到CSV文件
    """
    with open(filename, 'w', newline='', encoding='utf-8') as csvfile:
        fieldnames = ['binder_id', 'residue_number', 'residue_type']
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        
        writer.writeheader()
        for result in results:
            writer.writerow(result)

def main():
    """
    主函数
    """
    print("=" * 60)
    print("并行近邻残基分析工具（A链位于B链和C链5A范围内）")
    print("=" * 60)
    
    # 检测可用CPU核心数
    available_cores = cpu_count()
    print(f"检测到 {available_cores} 个CPU核心")
    
    # 设置并行进程数（最多48个，但不超过可用核心数）
    max_workers = min(48, available_cores)
    print(f"将使用 {max_workers} 个进程进行并行处理")
    
    # 并行分析所有模型
    results = analyze_all_models_parallel(max_workers)
    
    if results:
        # 保存结果到CSV
        output_file = Path(__file__).parent / 'chainA_near_chainB_chainC_5A_parallel.csv'
        save_results_to_csv(results, output_file)
        
        print(f"\n分析完成！")
        print(f"总共找到 {len(results)} 个A链残基位于B/C链5A内")
        print(f"结果已保存到: {output_file}")
        
        # 显示统计信息
        binder_count = len(set(r['binder_id'] for r in results))
        residue_types = {}
        for r in results:
            res_type = r['residue_type']
            residue_types[res_type] = residue_types.get(res_type, 0) + 1
        
        print(f"涉及 {binder_count} 个binder")
        print("残基类型统计:")
        for res_type, count in sorted(residue_types.items(), key=lambda x: x[1], reverse=True):
            print(f"  {res_type}: {count}")
    else:
        print("没有找到任何A链近邻（5A内）残基数据")

if __name__ == "__main__":
    main()

