#!/usr/bin/env python3
"""
基于界面残基分析结果，生成突变序列
将每个binder的界面残基（位于chain B和chain C周围5A范围内）分别替换为G，记录替换信息
"""

import os
import csv
import json
from pathlib import Path
import subprocess
import tempfile

def parse_cif_sequence(cif_file):
    """
    直接从CIF文件中解析chain A的序列
    自动识别polypeptide类型的entity作为chain A
    """
    try:
        with open(cif_file, 'r', encoding='utf-8') as f:
            lines = f.readlines()
        
        # 第一步：找到polypeptide类型的entity_id
        # 查找_entity_poly部分，找到polypeptide类型的entity
        polypeptide_entity_id = None
        
        # 查找包含_entity_poly.type的行，找到polypeptide
        for i, line in enumerate(lines):
            line_stripped = line.strip()
            # 查找_entity_poly.type行
            if '_entity_poly.type' in line_stripped:
                # 找到type字段的索引
                headers = []
                j = i
                while j < len(lines) and lines[j].strip().startswith('_entity_poly.'):
                    headers.append(lines[j].strip())
                    j += 1
                
                # 找到type字段的索引
                type_index = -1
                for idx, h in enumerate(headers):
                    if '_entity_poly.type' in h:
                        type_index = idx
                        break
                
                # 读取数据行
                if type_index >= 0:
                    while j < len(lines):
                        data_line = lines[j].strip()
                        if not data_line or data_line.startswith('#') or data_line.startswith('_') or data_line.startswith('loop_'):
                            if data_line.startswith('_') or data_line.startswith('loop_'):
                                break
                            j += 1
                            continue
                        
                        parts = data_line.split()
                        if len(parts) > type_index:
                            entity_id = parts[0]
                            poly_type = parts[type_index]
                            # 调试：打印所有找到的entity
                            print(f"DEBUG: entity_id={entity_id}, poly_type={poly_type}")
                            if 'polypeptide' in poly_type.lower():
                                polypeptide_entity_id = entity_id
                                print(f"DEBUG: Matched polypeptide entity_id = {polypeptide_entity_id}")
                                break
                        j += 1
                break
        
        # 如果还是没找到，默认使用entity_id=1（向后兼容）
        if polypeptide_entity_id is None:
            polypeptide_entity_id = '1'
        
        # 调试输出
        print(f"DEBUG: Found polypeptide entity_id = {polypeptide_entity_id} for {Path(cif_file).name}")
        
        # 第二步：读取该entity的序列
        in_seq_section = False
        sequence_data = []
        
        for line in lines:
            line = line.strip()
            
            if line.startswith('_entity_poly_seq.'):
                in_seq_section = True
                continue
            
            if in_seq_section:
                if line.startswith('#') or line.startswith('loop_') or line.startswith('_'):
                    break
                
                if line and not line.startswith('#'):
                    parts = line.split()
                    if len(parts) >= 4:
                        entity_id = parts[0]
                        hetero = parts[1]
                        mon_id = parts[2]
                        num = int(parts[3])
                        
                        # 处理找到的polypeptide entity
                        if entity_id == polypeptide_entity_id:
                            sequence_data.append((num, mon_id))
        
        # 调试输出
        print(f"DEBUG: Found {len(sequence_data)} residues for entity {polypeptide_entity_id}")
        
        # 按残基编号排序
        sequence_data.sort(key=lambda x: x[0])
        
        # 构建序列 - 使用单字母代码
        sequence = ""
        residue_numbers = []
        for num, mon_id in sequence_data:
            # 将三字母代码转换为单字母代码
            single_letter = convert_three_letter_to_single(mon_id)
            sequence += single_letter
            residue_numbers.append(num)
        
        return {
            'sequence': sequence,
            'residue_numbers': residue_numbers,
            'chain_id': 'A'
        }
        
    except Exception as e:
        print(f"Error parsing CIF file {cif_file}: {e}")
        import traceback
        traceback.print_exc()
        return None

def convert_three_letter_to_single(three_letter):
    """
    将三字母氨基酸代码转换为单字母代码
    """
    conversion_dict = {
        'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C',
        'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
        'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P',
        'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V'
    }
    return conversion_dict.get(three_letter, 'X')

def get_chain_a_sequence_from_pymol(cif_file):
    """
    使用PyMOL直接从CIF文件中提取chain A的序列
    """
    # 创建临时PyMOL脚本提取chain A序列
    cif_file_escaped = cif_file.replace('\\', '\\\\')
    
    pymol_script = f"""
import json

# 加载CIF文件
cmd.load('{cif_file_escaped}')

# 获取所有对象名称
objects = cmd.get_names()

# 找到包含两个链的复合物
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

# 提取chain A的序列
chain_a = chains[0]
sequence_data = []

# 获取chain A的所有残基，按残基编号排序
cmd.iterate(f"{{complex_obj}} and c. {{chain_a}}", "sequence_data.append((int(resi), resn))")

# 按残基编号排序
sequence_data.sort(key=lambda x: x[0])

# 构建序列字符串
sequence = ""
residue_numbers = []
for resi, resn in sequence_data:
    sequence += resn
    residue_numbers.append(resi)

# 保存结果
result = {{
    'sequence': sequence,
    'residue_numbers': residue_numbers,
    'chain_id': chain_a
}}

print(json.dumps(result))

cmd.quit()
"""
    
    # 写入临时脚本文件
    script_file = tempfile.NamedTemporaryFile(mode='w', suffix='.py', delete=False)
    script_file.write(pymol_script)
    script_file.close()
    
    try:
        # 运行PyMOL脚本
        result = subprocess.run(['pymol', '-c', script_file.name], 
                              capture_output=True, text=True, timeout=300)
        
        if result.returncode != 0:
            print(f"PyMOL error: {result.stderr}")
            return None
            
        # 解析JSON输出
        try:
            print(f"PyMOL stdout: {result.stdout}")
            print(f"PyMOL stderr: {result.stderr}")
            
            # 从stderr中提取JSON（PyMOL的输出在stderr中）
            output_lines = result.stderr.strip().split('\n')
            json_line = None
            for line in output_lines:
                if line.startswith('{') and line.endswith('}'):
                    json_line = line
                    break
            
            if json_line:
                return json.loads(json_line)
            else:
                print(f"No JSON output found in PyMOL stderr")
                return None
                
        except json.JSONDecodeError as e:
            print(f"JSON decode error: {e}")
            return None
            
    except subprocess.TimeoutExpired:
        print(f"PyMOL timeout for {cif_file}")
        return None
    except Exception as e:
        print(f"Error running PyMOL: {e}")
        return None
    finally:
        # 清理临时文件
        if os.path.exists(script_file.name):
            os.unlink(script_file.name)

def get_original_sequence(cif_file):
    """
    从CIF文件中提取chain A的原始序列
    """
    return parse_cif_sequence(cif_file)

def generate_mutations():
    """
    生成所有binder的突变序列
    """
    # 读取chain B和chain C范围内5A的chain A残基分析结果
    interface_file = Path(__file__).parent / 'chainA_near_chainB_chainC_5A_parallel.csv'
    
    if not interface_file.exists():
        print("界面残基分析文件不存在，请先运行analyze_chainB_chainC_5A_chainAresidues_parallel.py")
        return
    
    # 读取界面残基数据
    interface_data = {}
    with open(interface_file, 'r', encoding='utf-8') as f:
        reader = csv.DictReader(f)
        for row in reader:
            binder_id = row['binder_id']
            residue_number = int(row['residue_number'])
            residue_type = row['residue_type']
            
            if binder_id not in interface_data:
                interface_data[binder_id] = []
            interface_data[binder_id].append((residue_number, residue_type))
    
    # 生成突变结果
    mutation_results = []
    
    for binder_id, interface_residues in interface_data.items():
        print(f"Processing {binder_id}...")
        
        # 找到对应的CIF文件（支持motif_scaffold文件）
        cif_file = None
        parent_dir = Path(__file__).parent
        
        # 首先尝试在当前目录精确匹配
        current_dir_cif = parent_dir / f"{binder_id}.cif"
        if current_dir_cif.exists():
            cif_file = current_dir_cif
            print(f"Found CIF file with exact match in current directory: {cif_file}")
        
        # 如果当前目录没有，尝试在子文件夹中精确匹配
        if not cif_file:
            for subdir in parent_dir.iterdir():
                if subdir.is_dir() and subdir.name != '__pycache__':
                    # 尝试精确匹配文件名
                    cif_path = subdir / f"{binder_id}.cif"
                    if cif_path.exists():
                        cif_file = cif_path
                        print(f"Found CIF file with exact match: {cif_file}")
                        break
        
        # 如果精确匹配失败，尝试模糊匹配motif_scaffold文件
        # 先检查当前目录
        if not cif_file:
            current_motif_files = list(parent_dir.glob(f"*{binder_id}*motif_scaffold*.cif"))
            if not current_motif_files:
                # 也尝试反向匹配（binder_id可能包含在文件名中）
                current_motif_files = list(parent_dir.glob("*motif_scaffold*.cif"))
                for mf in current_motif_files:
                    # 检查文件名是否包含binder_id的关键部分
                    mf_stem = mf.stem.replace('_model', '')
                    if binder_id.lower() == mf_stem.lower() or binder_id.lower() in mf_stem.lower():
                        cif_file = mf
                        print(f"Found CIF file with fuzzy match in current directory: {cif_file}")
                        break
            else:
                cif_file = current_motif_files[0]
                print(f"Found CIF file with motif_scaffold pattern in current directory: {cif_file}")
        
        # 如果当前目录没有，再检查子文件夹
        if not cif_file:
            for subdir in parent_dir.iterdir():
                if subdir.is_dir() and subdir.name != '__pycache__':
                    # 查找包含binder_id的motif_scaffold文件
                    motif_files = list(subdir.glob(f"*{binder_id}*motif_scaffold*.cif"))
                    if not motif_files:
                        # 也尝试反向匹配（binder_id可能包含在文件名中）
                        motif_files = list(subdir.glob("*motif_scaffold*.cif"))
                        for mf in motif_files:
                            # 检查文件名是否包含binder_id的关键部分
                            mf_stem = mf.stem.replace('_model', '')
                            if binder_id.lower() in mf_stem.lower() or mf_stem.lower() in binder_id.lower():
                                cif_file = mf
                                print(f"Found CIF file with fuzzy match: {cif_file}")
                                break
                    else:
                        cif_file = motif_files[0]
                        print(f"Found CIF file with motif_scaffold pattern: {cif_file}")
                        break
                    if cif_file:
                        break
        
        if not cif_file:
            print(f"  CIF file not found for {binder_id}, skipping...")
            continue
        
        # 获取chain A的原始序列（从CIF文件解析）
        sequence_info = parse_cif_sequence(str(cif_file))
        if not sequence_info:
            print(f"  Failed to extract chain A sequence for {binder_id}")
            continue
        
        original_sequence = sequence_info['sequence']
        residue_numbers = sequence_info['residue_numbers']
        
        print(f"  Chain A sequence length: {len(original_sequence)}")
        print(f"  Interface residues: {len(interface_residues)}")
        
        # 为每个界面残基生成突变
        for residue_number, residue_type in interface_residues:
            # 找到残基在序列中的位置
            try:
                seq_index = residue_numbers.index(residue_number)
            except ValueError:
                print(f"    Residue {residue_number} not found in chain A sequence")
                continue
            
            # 创建突变序列
            mutated_sequence = list(original_sequence)
            mutated_sequence[seq_index] = 'G'  # 替换为甘氨酸（单字母代码）
            
            # 生成突变ID
            mutation_id = f"{binder_id}_{residue_type}{residue_number}"
            
            mutation_results.append({
                'mutation_id': mutation_id,
                'original_residue_type': residue_type,
                'residue_number': residue_number,
                'mutated_sequence': ''.join(mutated_sequence)
            })
            
            print(f"    Generated mutation: {mutation_id}")
    
    return mutation_results

def save_mutations_to_csv(mutations, filename):
    """
    保存突变结果到CSV文件
    """
    with open(filename, 'w', newline='', encoding='utf-8') as csvfile:
        fieldnames = ['mutation_id', 'original_residue_type', 'residue_number', 'mutated_sequence']
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        
        writer.writeheader()
        for mutation in mutations:
            writer.writerow(mutation)

def main():
    """
    主函数
    """
    print("开始生成突变序列...")
    
    # 生成突变
    mutations = generate_mutations()
    
    if mutations:
        # 保存结果到CSV
        output_file = Path(__file__).parent / 'interface_mutations_chainB_chainC_fixed.csv'
        save_mutations_to_csv(mutations, output_file)
        
        print(f"\n突变生成完成！")
        print(f"总共生成 {len(mutations)} 个突变")
        print(f"结果已保存到: {output_file}")
        
        # 显示统计信息
        binder_count = len(set('_'.join(m['mutation_id'].split('_')[:3]) for m in mutations))
        residue_types = {}
        for m in mutations:
            res_type = m['original_residue_type']
            residue_types[res_type] = residue_types.get(res_type, 0) + 1
        
        print(f"涉及 {binder_count} 个binder")
        print("突变残基类型统计:")
        for res_type, count in sorted(residue_types.items()):
            print(f"  {res_type} -> GLY: {count}")
    else:
        print("没有生成任何突变数据")

if __name__ == "__main__":
    main()

