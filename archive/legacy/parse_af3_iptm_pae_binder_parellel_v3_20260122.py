#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
遍历集群上当前文件夹下的所有子文件夹里面的*summary_confidences.json文件，
统计iptm、ptm、chain_pair_pae_min和ranking_score指标

修改版说明：
已优化多进程逻辑，将打印操作移至主进程，防止高并发下的IO死锁问题。

使用方法:
    python parse_af3_iptm_pae_binder_parallel.py                    # 默认并行处理
    python parse_af3_iptm_pae_binder_parallel.py --serial          # 串行处理
    python parse_af3_iptm_pae_binder_parallel.py --workers 16      # 指定16个进程
"""

import os
import json
import csv
import glob
import multiprocessing as mp
from concurrent.futures import ProcessPoolExecutor, as_completed
import time
import argparse
import re

def get_optimal_cpu_count():
    """
    检测可用的CPU数量，返回最优的进程数
    为了防止卡死，增加了最大进程数限制（硬上限50）
    """
    max_cpus = mp.cpu_count()
    # 逻辑：总核数-5，但最少1个，且为了稳定性，设置硬上限为50
    # 如果你的服务器非常强大且内存充足，可以调大这个 50
    optimal_cpus = min(max(1, max_cpus - 5), 50)
    
    print(f"检测到系统CPU核心数: {max_cpus}")
    print(f"将使用进程数: {optimal_cpus}")
    
    return optimal_cpus

def parse_single_file(file_info):
    """
    解析单个JSON文件的函数 (工作进程)
    注意：此函数内严禁使用 print，所有信息必须通过 return 返回
    
    Args:
        file_info (tuple): 包含(id, file_path)的元组
        
    Returns:
        dict: 解析结果或错误信息
    """
    id, file_path = file_info
    pid = os.getpid()
    
    try:
        # 读取JSON文件
        with open(file_path, 'r', encoding='utf-8') as f:
            data = json.load(f)
        
        # 提取iptm和ptm指标
        iptm = None
        ptm = None
        
        # 尝试直接获取
        if 'iptm' in data:
            iptm = data['iptm']
        if 'ptm' in data:
            ptm = data['ptm']
        
        # 递归搜索
        if iptm is None or ptm is None:
            def find_values(obj):
                found_iptm = None
                found_ptm = None
                if isinstance(obj, dict):
                    for k, v in obj.items():
                        if k == 'iptm' and iptm is None: found_iptm = v
                        elif k == 'ptm' and ptm is None: found_ptm = v
                        elif isinstance(v, (dict, list)):
                            s_i, s_p = find_values(v)
                            if s_i is not None and iptm is None: found_iptm = s_i
                            if s_p is not None and ptm is None: found_ptm = s_p
                elif isinstance(obj, list):
                    for item in obj:
                        s_i, s_p = find_values(item)
                        if s_i is not None and iptm is None: found_iptm = s_i
                        if s_p is not None and ptm is None: found_ptm = s_p
                return found_iptm, found_ptm
            
            found_iptm, found_ptm = find_values(data)
            if iptm is None: iptm = found_iptm
            if ptm is None: ptm = found_ptm
        
        # 提取其他指标
        pae_01, pae_10 = extract_chain_pair_pae_min(data)
        ranking_score = extract_ranking_score(data)
        
        # 返回成功数据，不打印！
        return {
            'status': 'success',
            'id': id,
            'iptm': iptm,
            'ptm': ptm,
            'pae_01': pae_01,
            'pae_10': pae_10,
            'ranking_score': ranking_score,
            'file_path': file_path,
            'filename': os.path.basename(file_path),
            'pid': pid
        }
        
    except Exception as e:
        # 返回错误信息，不打印！
        return {
            'status': 'error',
            'file_path': file_path,
            'error_msg': str(e),
            'pid': pid
        }

def extract_id_from_path(file_path):
    """
    从JSON文件路径中提取ID
    
    逻辑：
    1. 将路径拆分为目录列表
    2. 从文件所在目录向上查找，找到包含 seed-*_sample-* 模式的目录
    3. 返回该目录的父目录名作为ID
    
    Args:
        file_path: JSON文件的完整路径
        
    Returns:
        tuple: (id, error_msg)
        - 如果成功，返回 (id, None)
        - 如果失败，返回 (None, error_msg)
    """
    # 将路径标准化并拆分为目录列表
    normalized_path = os.path.normpath(file_path)
    path_parts = normalized_path.split(os.sep)
    
    # 从文件所在目录开始向上查找
    # 文件路径格式: .../seed-1_sample-0/summary_confidences.json
    # 我们需要找到包含 seed-*_sample-* 的目录，然后取它的父目录作为ID
    
    # 匹配 seed-*_sample-* 模式的正则表达式
    seed_pattern = re.compile(r'^seed-\d+_sample-\d+$')
    
    # 从后往前查找（从文件所在目录向上）
    for i in range(len(path_parts) - 1, -1, -1):
        dir_name = path_parts[i]
        # 检查当前目录名是否匹配 seed-*_sample-* 模式
        if seed_pattern.match(dir_name):
            # 找到了seed目录，取它的父目录作为ID
            if i > 0:
                id = path_parts[i - 1]
                return (id, None)
            else:
                # 如果seed目录已经是根目录，无法获取父目录
                return (None, f"错误：文件 {file_path} 的seed目录位于根目录，无法提取ID")
    
    # 如果没有找到seed-*_sample-*目录
    file_dir = os.path.dirname(file_path)
    return (None, f"错误：在文件路径中未找到 seed-*_sample-* 目录。文件路径: {file_path}")

def find_json_files(base_path):
    """
    递归查找所有匹配的JSON文件，并按ID分组
    
    逻辑：
    1. 递归查找所有 *summary_confidences.json 文件
    2. 对每个文件，通过 extract_id_from_path 提取ID
    3. 检测重复ID的情况，并报错
    4. 跳过不在 seed-*_sample-* 目录下的JSON文件
    
    Args:
        base_path: 基础搜索路径
        
    Returns:
        dict: {id: [file_paths]}
    """
    id_files = {}
    patterns = ["*summary_confidences.json"]
    
    # 递归查找所有JSON文件
    all_json_files = []
    for pattern in patterns:
        # 使用递归glob模式查找所有层级的JSON文件
        matches = glob.glob(os.path.join(base_path, "**", pattern), recursive=True)
        all_json_files.extend(matches)
    
    all_json_files = sorted(list(set(all_json_files)))
    
    if not all_json_files:
        print("未找到任何JSON文件")
        return {}
    
    print(f"找到 {len(all_json_files)} 个JSON文件，开始提取ID...")
    
    # 用于检测重复ID
    id_source_paths = {}  # {id: [file_paths]} 用于记录每个ID的来源文件
    errors = []
    skipped_files = []  # 记录跳过的文件（不在seed目录下的）
    
    # 对每个文件提取ID
    for file_path in all_json_files:
        id, error_msg = extract_id_from_path(file_path)
        
        if error_msg:
            # 如果是因为找不到seed目录而报错，这是正常的跳过情况
            if "未找到 seed-*_sample-* 目录" in error_msg:
                skipped_files.append(file_path)
            else:
                errors.append(error_msg)
            continue
        
        if id:
            # 记录ID的来源路径（用于检测重复）
            if id not in id_source_paths:
                id_source_paths[id] = []
            id_source_paths[id].append(file_path)
            
            # 添加到结果字典
            if id not in id_files:
                id_files[id] = []
            id_files[id].append(file_path)
    
    # 检测并报告重复ID
    duplicate_ids = []
    for id, paths in id_source_paths.items():
        # 检查这些路径是否来自不同的batch（一级目录）
        batch_dirs = set()
        for path in paths:
            # 提取一级目录名（base_path下的第一级子目录）
            rel_path = os.path.relpath(path, base_path)
            path_parts = rel_path.split(os.sep)
            if len(path_parts) > 0:
                batch_dirs.add(path_parts[0])
        
        if len(batch_dirs) > 1:
            duplicate_ids.append((id, batch_dirs, paths))
    
    # 报告跳过的文件（不在seed目录下的JSON文件）
    if skipped_files:
        print("\n" + "=" * 60)
        print(f"【提示】跳过了 {len(skipped_files)} 个不在 seed-*_sample-* 目录下的JSON文件")
        if len(skipped_files) <= 10:
            for f in skipped_files:
                print(f"  {f}")
        else:
            for f in skipped_files[:10]:
                print(f"  {f}")
            print(f"  ... 还有 {len(skipped_files) - 10} 个文件")
        print("=" * 60 + "\n")
    
    # 报告所有错误
    if errors:
        print("\n" + "=" * 60)
        print("【错误报告】以下文件无法提取ID：")
        for error in errors:
            print(f"  {error}")
        print("=" * 60 + "\n")
    
    if duplicate_ids:
        print("\n" + "=" * 60)
        print("【错误报告】检测到重复的ID（来自不同的batch）：")
        for id, batch_dirs, paths in duplicate_ids:
            print(f"  ID: {id}")
            print(f"  出现在以下batch中: {', '.join(sorted(batch_dirs))}")
            print(f"  涉及文件数量: {len(paths)}")
            print(f"  示例文件: {paths[0]}")
        print("=" * 60 + "\n")
    
    if errors or duplicate_ids:
        print("请修复上述错误后重新运行脚本。")
        return {}
    
    print(f"成功提取 {len(id_files)} 个唯一ID")
    return id_files

def extract_chain_pair_pae_min(data):
    """提取PAE矩阵非对角线值"""
    if 'chain_pair_pae_min' in data:
        pae_matrix = data['chain_pair_pae_min']
        if isinstance(pae_matrix, list) and len(pae_matrix) >= 2:
            if len(pae_matrix[0]) >= 2 and len(pae_matrix[1]) >= 2:
                return pae_matrix[0][1], pae_matrix[1][0]
    
    def find_pae_matrix(obj):
        if isinstance(obj, dict):
            for k, v in obj.items():
                if k == 'chain_pair_pae_min':
                    if isinstance(v, list) and len(v) >= 2:
                        if len(v[0]) >= 2 and len(v[1]) >= 2:
                            return v[0][1], v[1][0]
                elif isinstance(v, (dict, list)):
                    result = find_pae_matrix(v)
                    if result is not None: return result
        elif isinstance(obj, list):
            for item in obj:
                result = find_pae_matrix(item)
                if result is not None: return result
        return None, None
    
    result = find_pae_matrix(data)
    if result is not None: return result
    return None, None

def extract_ranking_score(data):
    """提取ranking_score"""
    if 'ranking_score' in data: return data['ranking_score']
    
    def find_ranking_score(obj):
        if isinstance(obj, dict):
            for k, v in obj.items():
                if k == 'ranking_score': return v
                elif isinstance(v, (dict, list)):
                    res = find_ranking_score(v)
                    if res is not None: return res
        elif isinstance(obj, list):
            for item in obj:
                res = find_ranking_score(item)
                if res is not None: return res
        return None
    
    return find_ranking_score(data)

def parse_json_files_parallel(id_files, max_workers=None):
    """
    并行解析 (主进程)
    在这里负责所有的打印工作
    """
    if max_workers is None:
        max_workers = get_optimal_cpu_count()
    
    all_file_infos = []
    for id, files in id_files.items():
        for file_path in files:
            all_file_infos.append((id, file_path))
    
    total_files = len(all_file_infos)
    print(f"开始并行处理 {total_files} 个文件，使用 {max_workers} 个进程")
    start_time = time.time()
    
    results = {}
    processed_count = 0
    
    # 使用ProcessPoolExecutor
    with ProcessPoolExecutor(max_workers=max_workers) as executor:
        future_to_file = {executor.submit(parse_single_file, info): info 
                         for info in all_file_infos}
        
        for future in as_completed(future_to_file):
            try:
                res = future.result()
                processed_count += 1
                
                # === 在这里统一打印，避免死锁 ===
                if res['status'] == 'success':
                    # 为了减少刷屏，可以注释掉下面详细的print，只保留进度条
                    print(f"[进程 {res['pid']}] 已处理: {res['filename']}")
                    print(f"   ID: {res['id']} | IPTM: {res['iptm']} | PTM: {res['ptm']}")
                    print(f"   PAE: {res['pae_01']}/{res['pae_10']} | Rank: {res['ranking_score']}")
                    print("-" * 50)
                    
                    id = res['id']
                    if id not in results:
                        results[id] = []
                    # 清理不需要保存到内存的临时字段
                    clean_res = {k: v for k, v in res.items() 
                               if k not in ['status', 'pid', 'filename', 'error_msg']}
                    results[id].append(clean_res)
                    
                else:
                    print(f"[错误] 进程 {res['pid']} 处理文件失败: {res['file_path']}")
                    print(f"       原因: {res['error_msg']}")
                
                # 简单的进度显示
                if processed_count % 50 == 0:
                    elapsed = time.time() - start_time
                    speed = processed_count / elapsed
                    print(f"【进度】: {processed_count}/{total_files} ({processed_count/total_files*100:.1f}%) | 速度: {speed:.1f} 文件/秒")
                        
            except Exception as e:
                print(f"主进程接收结果异常: {e}")
    
    elapsed_time = time.time() - start_time
    print(f"处理完成！耗时: {elapsed_time:.2f}秒")
    return results

def parse_json_files(id_files):
    """串行处理版本 (已更新以匹配新的无print函数逻辑)"""
    results = {}
    total = sum(len(f) for f in id_files.values())
    count = 0
    
    for id, files in id_files.items():
        results[id] = []
        for file_path in files:
            count += 1
            # 复用 parse_single_file 的逻辑
            res = parse_single_file((id, file_path))
            
            if res['status'] == 'success':
                print(f"[{count}/{total}] 已处理: {res['filename']}")
                print(f"   ID: {res['id']} | IPTM: {res['iptm']}")
                print("-" * 50)
                
                clean_res = {k: v for k, v in res.items() 
                           if k not in ['status', 'pid', 'filename', 'error_msg']}
                results[id].append(clean_res)
            else:
                print(f"处理出错 {file_path}: {res['error_msg']}")
                
    return results

def calculate_statistics(results):
    """计算统计数据"""
    statistics = {}
    for id, files in results.items():
        valid_files = [f for f in files if f['iptm'] is not None and f['ptm'] is not None]
        
        if not valid_files:
            continue
            
        iptm_vals = [f['iptm'] for f in valid_files]
        ptm_vals = [f['ptm'] for f in valid_files]
        pae_01_vals = [f['pae_01'] for f in valid_files if f['pae_01'] is not None]
        pae_10_vals = [f['pae_10'] for f in valid_files if f['pae_10'] is not None]
        rank_vals = [f['ranking_score'] for f in valid_files if f['ranking_score'] is not None]
        
        statistics[id] = {
            'file_count': len(files),
            'iptm_avg': sum(iptm_vals) / len(iptm_vals),
            'iptm_min': min(iptm_vals),
            'ptm_avg': sum(ptm_vals) / len(ptm_vals),
            'ptm_min': min(ptm_vals),
            'pae_01_avg': sum(pae_01_vals) / len(pae_01_vals) if pae_01_vals else None,
            'pae_10_avg': sum(pae_10_vals) / len(pae_10_vals) if pae_10_vals else None,
            'ranking_score_avg': sum(rank_vals) / len(rank_vals) if rank_vals else None
        }
    return statistics

def save_to_csv(statistics, output_file):
    """保存CSV"""
    try:
        with open(output_file, 'w', newline='', encoding='utf-8') as csvfile:
            fieldnames = [
                'id', 'iptm_avg', 'iptm_min', 'ptm_avg', 'ptm_min',
                'pae_01_avg', 'pae_10_avg', 'ranking_score_avg'
            ]
            writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
            writer.writeheader()
            for id, stats in statistics.items():
                row = {'id': id}
                row.update(stats)
                # 过滤掉不在 fieldnames 里的额外字段(如 file_count)
                row = {k: v for k, v in row.items() if k in fieldnames}
                writer.writerow(row)
        print(f"\n结果已保存到: {output_file}")
    except Exception as e:
        print(f"保存CSV出错: {e}")

def print_statistics(statistics):
    """打印统计概要"""
    if not statistics: return
    print("\n" + "=" * 60)
    print(f"统计完成，共处理 {len(statistics)} 个ID")
    
    # 简单展示前3个
    for i, (id, stats) in enumerate(list(statistics.items())[:3]):
        print(f"ID: {id} | Count: {stats['file_count']} | IPTM Avg: {stats['iptm_avg']:.3f}")

def main():
    parser = argparse.ArgumentParser(description='AF3 JSON解析工具 (优化防卡死版)')
    parser.add_argument('--parallel', action='store_true', default=True, help='并行处理')
    parser.add_argument('--serial', action='store_true', default=False, help='串行处理')
    parser.add_argument('--workers', type=int, default=None, help='进程数')
    parser.add_argument('--path', type=str, default='.', help='路径')
    parser.add_argument('--output', type=str, default='iptm_statistics.csv', help='输出文件')
    
    args = parser.parse_args()
    use_parallel = args.parallel and not args.serial
    
    print(f"模式: {'并行' if use_parallel else '串行'} | 路径: {args.path}")
    
    id_files = find_json_files(args.path)
    if not id_files:
        print("未找到JSON文件，请检查路径。")
        return

    if use_parallel:
        results = parse_json_files_parallel(id_files, max_workers=args.workers)
    else:
        results = parse_json_files(id_files)
    
    if results:
        stats = calculate_statistics(results)
        save_to_csv(stats, args.output)
        print_statistics(stats)

if __name__ == "__main__":
    main()