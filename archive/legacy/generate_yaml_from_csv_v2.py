#!/usr/bin/env python3
"""
根据CSV文件批量生成YAML文件
支持自定义CSV和YAML模板文件名，如果未指定则自动检测当前目录下的文件
工程化版本 - 参考analyze_interface_residues_parallel_new_20260122.py的设计模式
"""

import csv
import re
import sys
import io
import json
import time
import argparse
import logging
import traceback
from pathlib import Path
from typing import List, Dict, Optional, Tuple, Any

# 设置输出编码为UTF-8，避免Windows控制台编码问题
if sys.platform == 'win32':
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
    sys.stderr = io.TextIOWrapper(sys.stderr.buffer, encoding='utf-8', errors='replace')

# ==================== 常量定义 ====================
DEFAULT_OUTPUT_DIR = 'yaml_files'
DEFAULT_TARGET_CHAIN = 'B'
DEFAULT_EXPECTED_RESIDUE = 'G'
DEFAULT_CSV_ENCODING = 'utf-8'
DEFAULT_TEMPLATE_ENCODING = 'utf-8'
DEFAULT_TEST_LIMIT = 0  # 0表示处理全部
DEFAULT_BATCH_SIZE = 100
DEFAULT_BINDER_TYPE = 'smallmolecule_binder'  # 默认类型
VERSION = '2.1.0'

# Binder类型常量
BINDER_TYPE_SMALLMOLECULE = 'smallmolecule_binder'
BINDER_TYPE_PROTEIN = 'protein_binder'
BINDER_TYPE_DNA = 'DNA_binder'
VALID_BINDER_TYPES = [BINDER_TYPE_SMALLMOLECULE, BINDER_TYPE_PROTEIN, BINDER_TYPE_DNA]

# ==================== 日志配置 ====================
def setup_logging(log_level: str = 'INFO', log_file: Optional[str] = None, log_append: bool = False) -> None:
    """
    配置日志系统
    
    Args:
        log_level: 日志级别 (DEBUG, INFO, WARNING, ERROR)
        log_file: 日志文件路径，如果为None则只输出到控制台
        log_append: 是否追加模式写入日志文件
    """
    level = getattr(logging, log_level.upper(), logging.INFO)
    
    handlers = [logging.StreamHandler(sys.stdout)]
    if log_file:
        mode = 'a' if log_append else 'w'
        handlers.append(logging.FileHandler(log_file, mode=mode, encoding='utf-8'))
    
    logging.basicConfig(
        level=level,
        format='%(asctime)s - %(name)s - %(levelname)s - %(message)s',
        datefmt='%Y-%m-%d %H:%M:%S',
        handlers=handlers
    )

logger = logging.getLogger(__name__)

# ==================== 模板处理函数 ====================
def load_template(template_path: Path, encoding: str = DEFAULT_TEMPLATE_ENCODING) -> Optional[str]:
    """
    加载YAML模板文件
    
    Args:
        template_path: 模板文件路径
        encoding: 文件编码
    
    Returns:
        模板内容字符串，失败时返回None
    """
    try:
        with open(template_path, 'r', encoding=encoding) as f:
            content = f.read()
        logger.debug(f"成功加载模板: {template_path} (大小: {len(content)} 字节)")
        return content
    except FileNotFoundError:
        logger.error(f"模板文件不存在: {template_path}")
        return None
    except UnicodeDecodeError as e:
        logger.error(f"模板文件编码错误: {template_path}, 尝试使用 --template-encoding 参数")
        logger.debug(traceback.format_exc())
        return None
    except Exception as e:
        logger.error(f"加载模板文件失败: {template_path}, 错误: {e}")
        logger.debug(traceback.format_exc())
        return None

def detect_chains_in_template(template: str) -> List[str]:
    """
    检测模板中的所有蛋白链ID
    
    Args:
        template: YAML模板内容
    
    Returns:
        链ID列表（如 ['A', 'B']）
    """
    # 匹配 id: 后面的链ID
    pattern = re.compile(r'^\s*id:\s*([A-Z])\s*$', re.MULTILINE)
    chains = pattern.findall(template)
    unique_chains = list(dict.fromkeys(chains))  # 保持顺序的去重
    logger.debug(f"检测到链: {unique_chains}")
    return unique_chains


def verify_chain_exists(template: str, target_chain: str) -> bool:
    """
    验证目标链是否存在于模板中
    
    Args:
        template: YAML模板内容
        target_chain: 目标链ID
    
    Returns:
        True如果链存在，否则False
    """
    chains = detect_chains_in_template(template)
    exists = target_chain.upper() in chains
    if not exists:
        logger.warning(f"目标链 {target_chain} 不存在于模板中。可用的链: {chains}")
    return exists


def generate_yaml(
    template: str,
    mutated_sequence: str,
    residue_number: int,
    target_chain: str = DEFAULT_TARGET_CHAIN,
    residue_chain: Optional[str] = None
) -> Tuple[Optional[str], Optional[str]]:
    """
    根据模板生成YAML内容
    - 替换指定链的sequence字段
    - 替换atom1中的残基编号
    
    Args:
        template: YAML模板内容
        mutated_sequence: 要填充的序列
        residue_number: 残基编号
        target_chain: 目标链ID（默认: B）
        residue_chain: 约束条件中的残基链ID（默认: 与target_chain相同）
    
    Returns:
        (生成的YAML内容, 错误信息)，成功时错误信息为None
    """
    try:
        yaml_content = template
        
        if residue_chain is None:
            residue_chain = target_chain
        
        # 替换指定链的sequence字段
        # 匹配 id: {target_chain} 后面的 sequence: 字段
        # 首先尝试匹配包含 msa 字段的情况
        pattern_with_msa = re.compile(
            r'(id:\s*' + re.escape(target_chain) + r'\s*\n(?:\s*#.*?\n)?\s+sequence:\s*)(.*?)(\n\s+msa:)',
            re.DOTALL
        )
        
        if pattern_with_msa.search(yaml_content):
            yaml_content = pattern_with_msa.sub(
                lambda m: m.group(1) + mutated_sequence + m.group(3),
                yaml_content,
                count=1
            )
            logger.debug(f"使用带msa的模式替换链 {target_chain} 的序列")
        else:
            # 如果没有 msa 字段，匹配到下一个列表项或 constraints
            pattern_without_msa = re.compile(
                r'(id:\s*' + re.escape(target_chain) + r'\s*\n(?:\s*#.*?\n)?\s+sequence:\s*)(.*?)(\n\s+(?:#|[-]|constraints))',
                re.DOTALL
            )
            
            if pattern_without_msa.search(yaml_content):
                yaml_content = pattern_without_msa.sub(
                    lambda m: m.group(1) + mutated_sequence + m.group(3),
                    yaml_content,
                    count=1
                )
                logger.debug(f"使用不带msa的模式替换链 {target_chain} 的序列")
            else:
                error_msg = f"无法找到目标链 {target_chain} 的 sequence 字段"
                logger.error(error_msg)
                return None, error_msg
        
        # 替换atom1中的残基编号 [链, 编号, CA] -> [链, residue_number, CA]
        # 支持指定的residue_chain
        pattern_residue = re.compile(
            r'(atom1:\s*\[)' + re.escape(residue_chain) + r'(,\s*)\d+(\s*,\s*CA\])'
        )
        yaml_content = pattern_residue.sub(
            lambda m: m.group(1) + residue_chain + m.group(2) + str(residue_number) + m.group(3),
            yaml_content
        )
        
        logger.debug(f"成功生成YAML，序列长度: {len(mutated_sequence)}, 残基编号: {residue_number}")
        return yaml_content, None
        
    except Exception as e:
        error_msg = f"生成YAML时发生错误: {e}"
        logger.error(error_msg)
        logger.debug(traceback.format_exc())
        return None, error_msg

def count_protein_chains(template: str) -> int:
    """
    统计模板中蛋白质链的数量
    
    Args:
        template: YAML模板内容
    
    Returns:
        蛋白质链的数量
    """
    # 查找所有 protein: 条目
    pattern = re.compile(r'-\s+protein:|protein:', re.IGNORECASE)
    matches = pattern.findall(template)
    protein_count = len(matches)
    logger.debug(f"检测到 {protein_count} 条蛋白质链")
    return protein_count


def has_affinity_module(template: str) -> bool:
    """
    检查模板中是否包含affinity模块
    
    Args:
        template: YAML模板内容
    
    Returns:
        True如果包含affinity模块，否则False
    """
    # 检查是否包含properties和affinity关键字
    has_properties = 'properties:' in template or 'properties' in template.lower()
    has_affinity = 'affinity:' in template or 'affinity' in template.lower()
    
    # 更精确的检查：查找properties部分中的affinity
    if has_properties and has_affinity:
        # 使用正则表达式查找properties块中的affinity
        pattern = re.compile(r'properties:.*?affinity:', re.DOTALL | re.IGNORECASE)
        if pattern.search(template):
            logger.debug("检测到模板包含affinity模块")
            return True
    
    logger.debug("模板不包含affinity模块")
    return False


def has_msa_empty(template: str) -> bool:
    """
    检查模板中是否存在 msa: empty 的链
    
    Args:
        template: YAML模板内容
    
    Returns:
        True如果存在MSA为empty的链，否则False
    """
    # 匹配 msa: empty 或 msa: "empty" 或 msa: 'empty'
    pattern = re.compile(r'msa:\s*["\']?empty["\']?', re.IGNORECASE)
    if pattern.search(template):
        logger.debug("检测到模板包含 msa: empty")
        return True
    
    logger.debug("模板不包含 msa: empty")
    return False


def has_dna_chain(template: str) -> bool:
    """
    检查模板中是否包含DNA链
    
    Args:
        template: YAML模板内容
    
    Returns:
        True如果包含DNA链，否则False
    """
    # 查找 dna: 或 - dna: 条目
    pattern = re.compile(r'-?\s*dna:', re.IGNORECASE)
    if pattern.search(template):
        logger.debug("检测到模板包含DNA链")
        return True
    
    logger.debug("模板不包含DNA链")
    return False


def determine_output_suffix(
    binder_type: str,
    template: str,
    protein_count: int,
    has_affinity: bool,
    has_dna: bool,
    has_msa_empty_chain: bool
) -> str:
    """
    根据binder类型和模板特征决定输出文件名后缀
    
    Args:
        binder_type: Binder类型 (smallmolecule_binder/protein_binder/DNA_binder)
        template: YAML模板内容
        protein_count: 蛋白质链数量
        has_affinity: 是否包含affinity模块
        has_dna: 是否包含DNA链
        has_msa_empty_chain: 是否存在MSA为empty的链
    
    Returns:
        文件名后缀字符串（如 '', '_noligand', '_monomer'）
    
    命名逻辑:
        - smallmolecule_binder: 根据affinity模块判断
            - 有affinity: 无后缀
            - 无affinity: '_noligand'
        - protein_binder: 根据蛋白链数量和MSA
            - 2条蛋白链: complex，无后缀
            - 1条binder链 (MSA: empty): '_monomer'
        - DNA_binder: 根据DNA链存在和MSA
            - 有DNA链: complex，无后缀
            - 1条binder链 (MSA: empty): '_monomer'
    """
    if binder_type == BINDER_TYPE_SMALLMOLECULE:
        # 小分子binder：根据affinity模块判断
        if has_affinity:
            logger.debug(f"[{binder_type}] 检测到affinity模块，无后缀")
            return ''
        else:
            logger.debug(f"[{binder_type}] 无affinity模块，添加_noligand后缀")
            return '_noligand'
    
    elif binder_type == BINDER_TYPE_PROTEIN:
        # 蛋白质binder：根据蛋白链数量和MSA判断
        if protein_count >= 2:
            logger.debug(f"[{binder_type}] 检测到{protein_count}条蛋白链，识别为complex，无后缀")
            return ''
        elif has_msa_empty_chain:
            logger.debug(f"[{binder_type}] 只有1条binder链且MSA为empty，添加_monomer后缀")
            return '_monomer'
        else:
            logger.debug(f"[{binder_type}] 只有1条蛋白链但MSA非empty，无后缀")
            return ''
    
    elif binder_type == BINDER_TYPE_DNA:
        # DNA binder：根据DNA链存在和MSA判断
        if has_dna:
            logger.debug(f"[{binder_type}] 检测到DNA链，识别为complex，无后缀")
            return ''
        elif has_msa_empty_chain:
            logger.debug(f"[{binder_type}] 只有1条binder链且MSA为empty，添加_monomer后缀")
            return '_monomer'
        else:
            logger.debug(f"[{binder_type}] 无DNA链但MSA非empty，无后缀")
            return ''
    
    else:
        # 未知类型，默认无后缀
        logger.warning(f"未知的binder类型: {binder_type}，使用默认无后缀")
        return ''

# ==================== 验证函数 ====================
def verify_sequence(
    sequence: str,
    residue_number: int,
    expected_residue: str = DEFAULT_EXPECTED_RESIDUE
) -> Tuple[bool, Optional[str]]:
    """
    验证序列中指定位置的残基是否为期望的残基类型
    
    Args:
        sequence: 序列字符串
        residue_number: 残基编号（1-based）
        expected_residue: 期望的残基类型（默认: G）
    
    Returns:
        (是否通过验证, 实际残基)
    """
    # residue_number是1-based索引，需要转换为0-based
    if residue_number < 1 or residue_number > len(sequence):
        logger.warning(f"残基编号 {residue_number} 超出序列范围 (1-{len(sequence)})")
        return False, None
    
    actual_residue = sequence[residue_number - 1]
    is_valid = (actual_residue == expected_residue.upper())
    
    if is_valid:
        logger.debug(f"验证通过: 位置{residue_number}的残基是'{actual_residue}'")
    else:
        logger.debug(f"验证失败: 位置{residue_number}的残基是'{actual_residue}'，期望'{expected_residue}'")
    
    return is_valid, actual_residue


def validate_sequence_length(sequence: str, min_length: Optional[int] = None, max_length: Optional[int] = None) -> bool:
    """
    验证序列长度是否在指定范围内
    
    Args:
        sequence: 序列字符串
        min_length: 最小长度（None表示不限制）
        max_length: 最大长度（None表示不限制）
    
    Returns:
        True如果长度有效，否则False
    """
    seq_len = len(sequence)
    
    if min_length is not None and seq_len < min_length:
        logger.warning(f"序列长度 {seq_len} 小于最小长度 {min_length}")
        return False
    
    if max_length is not None and seq_len > max_length:
        logger.warning(f"序列长度 {seq_len} 大于最大长度 {max_length}")
        return False
    
    return True

# ==================== 文件查找函数 ====================
def find_csv_file(base_dir: Path, csv_name: Optional[str] = None) -> Optional[Path]:
    """
    查找CSV文件
    
    Args:
        base_dir: 基准目录
        csv_name: CSV文件名，如果为None则自动检测
    
    Returns:
        CSV文件路径，失败时返回None
    """
    if csv_name:
        csv_file = base_dir / csv_name
        if csv_file.exists():
            logger.info(f"使用指定的CSV文件: {csv_file.name}")
            return csv_file
        else:
            logger.warning(f"指定的CSV文件不存在: {csv_file}")
            return None
    else:
        # 自动查找CSV文件
        csv_files = list(base_dir.glob('*.csv'))
        if not csv_files:
            logger.error(f"当前目录下未找到CSV文件: {base_dir}")
            return None
        elif len(csv_files) == 1:
            logger.info(f"自动检测到CSV文件: {csv_files[0].name}")
            return csv_files[0]
        else:
            # 多个CSV文件，优先选择包含interface_mutations的
            preferred = [f for f in csv_files if 'interface_mutations' in f.name.lower()]
            if preferred:
                logger.info(f"自动检测到CSV文件: {preferred[0].name} (优先: interface_mutations)")
                return preferred[0]
            else:
                logger.info(f"发现多个CSV文件，使用第一个: {csv_files[0].name}")
                return csv_files[0]

def find_yaml_template(base_dir: Path, yaml_name: Optional[str] = None) -> Optional[Path]:
    """
    查找YAML模板文件
    
    Args:
        base_dir: 基准目录
        yaml_name: YAML文件名，如果为None则自动检测
    
    Returns:
        YAML文件路径，失败时返回None
    """
    if yaml_name:
        yaml_file = base_dir / yaml_name
        if yaml_file.exists():
            logger.info(f"使用指定的YAML模板文件: {yaml_file.name}")
            return yaml_file
        else:
            logger.warning(f"指定的YAML模板文件不存在: {yaml_file}")
            return None
    else:
        # 自动查找YAML文件
        yaml_files = list(base_dir.glob('*.yaml'))
        if not yaml_files:
            logger.error(f"当前目录下未找到YAML文件: {base_dir}")
            return None
        elif len(yaml_files) == 1:
            logger.info(f"自动检测到YAML模板文件: {yaml_files[0].name}")
            return yaml_files[0]
        else:
            # 多个YAML文件，优先选择包含template的
            preferred = [f for f in yaml_files if 'template' in f.name.lower()]
            if preferred:
                logger.info(f"自动检测到YAML模板文件: {preferred[0].name} (优先: template)")
                return preferred[0]
            else:
                logger.info(f"发现多个YAML文件，使用第一个: {yaml_files[0].name}")
                return yaml_files[0]


def list_available_files(base_dir: Path, file_type: str = 'csv') -> None:
    """
    列出当前目录下所有可用的指定类型文件
    
    Args:
        base_dir: 基准目录
        file_type: 文件类型（'csv' 或 'yaml'）
    """
    files = list(base_dir.glob(f'*.{file_type}'))
    if files:
        logger.info(f"在 {base_dir} 中找到 {len(files)} 个 {file_type.upper()} 文件:")
        for f in files:
            logger.info(f"  - {f.name}")
    else:
        logger.info(f"在 {base_dir} 中未找到 {file_type.upper()} 文件")


# ==================== CSV处理函数 ====================
def read_csv_data(
    csv_file: Path,
    encoding: str = DEFAULT_CSV_ENCODING,
    filter_ids: Optional[List[str]] = None,
    exclude_ids: Optional[List[str]] = None
) -> Tuple[List[Dict[str, Any]], Optional[str]]:
    """
    读取CSV文件数据
    
    Args:
        csv_file: CSV文件路径
        encoding: 文件编码
        filter_ids: 仅包含的mutation_id列表
        exclude_ids: 要排除的mutation_id列表
    
    Returns:
        (数据列表, 错误信息)，成功时错误信息为None
    """
    try:
        data = []
        with open(csv_file, 'r', encoding=encoding) as f:
            reader = csv.DictReader(f)
            
            # 检查必需的列
            required_columns = ['mutation_id', 'residue_number', 'mutated_sequence']
            if not all(col in reader.fieldnames for col in required_columns):
                missing = [col for col in required_columns if col not in reader.fieldnames]
                error_msg = f"CSV文件缺少必需的列: {missing}"
                logger.error(error_msg)
                return [], error_msg
            
            for row in reader:
                mutation_id = row['mutation_id']
                
                # 应用过滤器
                if filter_ids and mutation_id not in filter_ids:
                    continue
                if exclude_ids and mutation_id in exclude_ids:
                    continue
                
                data.append({
                    'mutation_id': mutation_id,
                    'residue_number': int(row['residue_number']),
                    'mutated_sequence': row['mutated_sequence']
                })
        
        logger.info(f"成功读取 {len(data)} 条记录")
        return data, None
        
    except FileNotFoundError:
        error_msg = f"CSV文件不存在: {csv_file}"
        logger.error(error_msg)
        return [], error_msg
    except UnicodeDecodeError as e:
        error_msg = f"CSV文件编码错误，请尝试使用 --csv-encoding 参数"
        logger.error(error_msg)
        logger.debug(traceback.format_exc())
        return [], error_msg
    except Exception as e:
        error_msg = f"读取CSV文件失败: {e}"
        logger.error(error_msg)
        logger.debug(traceback.format_exc())
        return [], error_msg


def save_yaml_file(
    yaml_content: str,
    output_path: Path,
    overwrite: bool = False,
    backup_existing: bool = False
) -> Tuple[bool, Optional[str]]:
    """
    保存YAML文件
    
    Args:
        yaml_content: YAML内容
        output_path: 输出文件路径
        overwrite: 是否覆盖已存在的文件
        backup_existing: 覆盖前是否备份
    
    Returns:
        (是否成功, 错误信息)
    """
    try:
        # 检查文件是否已存在
        if output_path.exists() and not overwrite:
            logger.debug(f"文件已存在，跳过: {output_path.name}")
            return False, "文件已存在"
        
        # 备份已存在的文件
        if output_path.exists() and backup_existing:
            backup_path = output_path.with_suffix(output_path.suffix + '.bak')
            output_path.rename(backup_path)
            logger.debug(f"已备份文件: {backup_path.name}")
        
        # 写入文件
        with open(output_path, 'w', encoding='utf-8') as f:
            f.write(yaml_content)
        
        logger.debug(f"成功保存: {output_path.name}")
        return True, None
        
    except Exception as e:
        error_msg = f"保存文件失败: {e}"
        logger.error(error_msg)
        logger.debug(traceback.format_exc())
        return False, error_msg


# ==================== 统计和报告函数 ====================
def save_failed_records(
    failed_records: List[Dict[str, Any]],
    output_file: Path
) -> None:
    """
    保存失败的记录到文件
    
    Args:
        failed_records: 失败记录列表
        output_file: 输出文件路径
    """
    try:
        if not failed_records:
            return
        
        with open(output_file, 'w', encoding='utf-8') as f:
            if output_file.suffix == '.csv':
                # 保存为CSV
                fieldnames = ['mutation_id', 'error_type', 'error_message']
                writer = csv.DictWriter(f, fieldnames=fieldnames)
                writer.writeheader()
                writer.writerows(failed_records)
            else:
                # 保存为文本
                for record in failed_records:
                    f.write(f"{record['mutation_id']}: {record['error_type']} - {record['error_message']}\n")
        
        logger.info(f"失败记录已保存到: {output_file}")
        
    except Exception as e:
        logger.error(f"保存失败记录时出错: {e}")
        logger.debug(traceback.format_exc())


def save_statistics(
    stats: Dict[str, Any],
    output_file: Path
) -> None:
    """
    保存统计信息到JSON文件
    
    Args:
        stats: 统计信息字典
        output_file: 输出文件路径
    """
    try:
        with open(output_file, 'w', encoding='utf-8') as f:
            json.dump(stats, f, indent=2, ensure_ascii=False)
        logger.info(f"统计信息已保存到: {output_file}")
    except Exception as e:
        logger.error(f"保存统计信息时出错: {e}")
        logger.debug(traceback.format_exc())


def print_summary(
    total_count: int,
    success_count: int,
    skip_count: int,
    verify_failed_count: int,
    error_count: int,
    processing_time: float,
    output_dir: Path
) -> None:
    """
    打印处理摘要
    
    Args:
        total_count: 总记录数
        success_count: 成功数
        skip_count: 跳过数
        verify_failed_count: 验证失败数
        error_count: 错误数
        processing_time: 处理耗时（秒）
        output_dir: 输出目录
    """
    logger.info("=" * 60)
    logger.info("处理完成！")
    logger.info("=" * 60)
    logger.info(f"总记录数: {total_count}")
    logger.info(f"成功生成: {success_count}")
    logger.info(f"跳过文件: {skip_count}")
    logger.info(f"验证失败: {verify_failed_count}")
    logger.info(f"错误数: {error_count}")
    logger.info(f"总耗时: {processing_time:.2f}秒")
    if total_count > 0:
        logger.info(f"平均耗时: {processing_time/total_count:.3f}秒/条")
        logger.info(f"成功率: {success_count/total_count*100:.1f}%")
    logger.info(f"输出目录: {output_dir}")

# ==================== 命令行参数解析 ====================
def parse_arguments() -> argparse.Namespace:
    """
    解析命令行参数
    
    Returns:
        解析后的参数对象
    """
    parser = argparse.ArgumentParser(
        description='根据CSV文件批量生成YAML文件（工程化版本）',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
示例:
  # 基本用法（自动检测CSV和YAML文件）
  python generate_yaml_from_csv_v2.py
  
  # 指定binder类型（影响后缀判断逻辑）
  python generate_yaml_from_csv_v2.py --type protein_binder
  python generate_yaml_from_csv_v2.py --type DNA_binder
  python generate_yaml_from_csv_v2.py --type smallmolecule_binder
  
  # 指定CSV和模板文件
  python generate_yaml_from_csv_v2.py --csv mutations.csv --template my_template.yaml
  
  # 填充到A链（默认是B链）
  python generate_yaml_from_csv_v2.py --target-chain A
  
  # 测试模式（只处理前10条）
  python generate_yaml_from_csv_v2.py --test-limit 10
  
  # 详细模式
  python generate_yaml_from_csv_v2.py --verbose
  
  # 列出可用的文件
  python generate_yaml_from_csv_v2.py --list-csv --list-yaml
  
  # 查看模板中的链
  python generate_yaml_from_csv_v2.py --template my_template.yaml --list-chains
  
  # 组合使用：protein_binder类型，填充到B链，测试10条
  python generate_yaml_from_csv_v2.py --type protein_binder --target-chain B --test-limit 10
        """
    )
    
    # ========== 输入文件组 ==========
    input_group = parser.add_argument_group('输入文件选项')
    input_group.add_argument(
        '--csv', '-c',
        type=str,
        default=None,
        help='CSV文件名（默认: 自动检测当前目录下的CSV文件）'
    )
    input_group.add_argument(
        '--template', '-t', '--yaml', '-y',
        type=str,
        default=None,
        dest='template',
        help='YAML模板文件名（默认: 自动检测当前目录下的YAML文件）'
    )
    input_group.add_argument(
        '--base-dir', '-b', '--input-dir', '-i',
        type=str,
        default=None,
        dest='base_dir',
        help='工作目录（默认: 脚本所在目录）'
    )
    input_group.add_argument(
        '--csv-encoding',
        type=str,
        default=DEFAULT_CSV_ENCODING,
        help=f'CSV文件编码（默认: {DEFAULT_CSV_ENCODING}）'
    )
    input_group.add_argument(
        '--template-encoding',
        type=str,
        default=DEFAULT_TEMPLATE_ENCODING,
        help=f'YAML模板文件编码（默认: {DEFAULT_TEMPLATE_ENCODING}）'
    )
    
    # ========== 输出控制组 ==========
    output_group = parser.add_argument_group('输出控制选项')
    output_group.add_argument(
        '--type',
        type=str,
        choices=VALID_BINDER_TYPES,
        default=DEFAULT_BINDER_TYPE,
        help=f'Binder类型，用于自动判断后缀 (默认: {DEFAULT_BINDER_TYPE})\n'
             f'  - {BINDER_TYPE_SMALLMOLECULE}: 根据affinity模块判断 (有->无后缀, 无->_noligand)\n'
             f'  - {BINDER_TYPE_PROTEIN}: 根据蛋白链数 (2条->无后缀, 1条MSA:empty->_monomer)\n'
             f'  - {BINDER_TYPE_DNA}: 根据DNA链 (有DNA->无后缀, 1条MSA:empty->_monomer)'
    )
    output_group.add_argument(
        '--output-dir', '-o',
        type=str,
        default=DEFAULT_OUTPUT_DIR,
        help=f'输出目录名称（默认: {DEFAULT_OUTPUT_DIR}）'
    )
    output_group.add_argument(
        '--output-prefix',
        type=str,
        default=None,
        help='输出文件名前缀'
    )
    output_group.add_argument(
        '--output-suffix',
        type=str,
        default=None,
        help='输出文件名后缀（在.yaml之前，如果不指定则根据--type自动判断）'
    )
    output_group.add_argument(
        '--force-suffix',
        type=str,
        default=None,
        help='强制指定后缀（覆盖自动判断，如: _noligand, _monomer）'
    )
    
    overwrite_group = output_group.add_mutually_exclusive_group()
    overwrite_group.add_argument(
        '--overwrite',
        action='store_true',
        help='覆盖已存在的YAML文件'
    )
    overwrite_group.add_argument(
        '--skip-existing',
        action='store_true',
        default=True,
        help='跳过已存在的YAML文件（默认）'
    )
    
    output_group.add_argument(
        '--backup-existing',
        action='store_true',
        help='覆盖前备份已存在的文件（添加.bak后缀）'
    )
    
    # ========== 链控制组 ==========
    chain_group = parser.add_argument_group('链填充控制选项')
    chain_group.add_argument(
        '--target-chain', '--chain',
        type=str,
        default=DEFAULT_TARGET_CHAIN,
        help=f'指定要填充序列的目标链ID（默认: {DEFAULT_TARGET_CHAIN}）'
    )
    chain_group.add_argument(
        '--residue-chain',
        type=str,
        default=None,
        help='指定约束条件中的残基编号所属的链（默认: 与target-chain相同）'
    )
    chain_group.add_argument(
        '--verify-chain-exists',
        action='store_true',
        default=True,
        help='验证目标链是否存在于模板中（默认: True）'
    )
    chain_group.add_argument(
        '--list-chains',
        action='store_true',
        help='列出模板中的所有链ID后退出'
    )
    
    # ========== 处理控制组 ==========
    process_group = parser.add_argument_group('处理控制选项')
    process_group.add_argument(
        '--test-limit', '--limit', '-l',
        type=int,
        default=DEFAULT_TEST_LIMIT,
        help=f'限制处理记录数（0表示处理全部，默认: {DEFAULT_TEST_LIMIT}）'
    )
    process_group.add_argument(
        '--start-from', '--offset',
        type=int,
        default=0,
        help='从第N条记录开始处理（默认: 0）'
    )
    process_group.add_argument(
        '--batch-size',
        type=int,
        default=DEFAULT_BATCH_SIZE,
        help=f'批量处理大小（每批后输出进度，默认: {DEFAULT_BATCH_SIZE}）'
    )
    process_group.add_argument(
        '--filter-ids',
        type=str,
        default=None,
        help='仅处理指定的mutation_id列表（逗号分隔）'
    )
    process_group.add_argument(
        '--exclude-ids',
        type=str,
        default=None,
        help='排除指定的mutation_id列表（逗号分隔）'
    )
    process_group.add_argument(
        '--filter-file',
        type=str,
        default=None,
        help='从文件读取要处理的mutation_id列表（每行一个）'
    )
    
    # ========== 验证组 ==========
    validation_group = parser.add_argument_group('验证和质量控制选项')
    validation_group.add_argument(
        '--verify', '--validate',
        action='store_true',
        default=True,
        help='启用序列验证（默认: True）'
    )
    validation_group.add_argument(
        '--no-verify', '--no-validate',
        action='store_true',
        help='禁用序列验证'
    )
    validation_group.add_argument(
        '--expected-residue',
        type=str,
        default=DEFAULT_EXPECTED_RESIDUE,
        help=f'验证时期望的突变后残基类型（默认: {DEFAULT_EXPECTED_RESIDUE}）'
    )
    validation_group.add_argument(
        '--min-sequence-length',
        type=int,
        default=None,
        help='最小序列长度要求'
    )
    validation_group.add_argument(
        '--max-sequence-length',
        type=int,
        default=None,
        help='最大序列长度限制'
    )
    
    # ========== 错误处理组 ==========
    error_group = parser.add_argument_group('错误处理选项')
    error_group.add_argument(
        '--continue-on-error',
        action='store_true',
        default=True,
        help='遇到错误时继续处理（默认: True）'
    )
    error_group.add_argument(
        '--stop-on-error',
        action='store_true',
        help='遇到第一个错误时停止处理'
    )
    error_group.add_argument(
        '--max-errors',
        type=int,
        default=None,
        help='允许的最大错误数（超过后停止）'
    )
    error_group.add_argument(
        '--save-errors', '--error-file',
        type=str,
        default=None,
        help='保存错误记录到指定文件'
    )
    error_group.add_argument(
        '--save-failed-csv',
        type=str,
        default=None,
        help='将失败的记录保存为CSV文件'
    )
    
    # ========== 日志组 ==========
    logging_group = parser.add_argument_group('日志和调试选项')
    logging_group.add_argument(
        '--log-level',
        choices=['DEBUG', 'INFO', 'WARNING', 'ERROR'],
        default='INFO',
        help='日志级别（默认: INFO）'
    )
    logging_group.add_argument(
        '--log-file',
        type=str,
        default=None,
        help='日志文件路径（同时输出到控制台和文件）'
    )
    logging_group.add_argument(
        '--log-append',
        action='store_true',
        help='追加模式写入日志文件（而非覆盖）'
    )
    
    log_level_group = logging_group.add_mutually_exclusive_group()
    log_level_group.add_argument(
        '--quiet', '-q',
        action='store_true',
        help='静默模式（仅输出ERROR级别日志）'
    )
    log_level_group.add_argument(
        '--verbose', '-v',
        action='store_true',
        help='详细模式（输出DEBUG级别日志）'
    )
    
    logging_group.add_argument(
        '--dry-run', '--test-run',
        action='store_true',
        help='干运行模式（只验证不生成文件）'
    )
    logging_group.add_argument(
        '--show-first',
        action='store_true',
        help='显示第一个生成的YAML内容（用于调试）'
    )
    
    # ========== 统计和报告组 ==========
    report_group = parser.add_argument_group('统计和报告选项')
    report_group.add_argument(
        '--save-statistics',
        type=str,
        default=None,
        help='保存详细统计信息到JSON文件'
    )
    report_group.add_argument(
        '--progress', '--show-progress',
        action='store_true',
        default=True,
        help='显示进度信息（默认: True）'
    )
    report_group.add_argument(
        '--no-progress',
        action='store_true',
        help='不显示进度信息'
    )
    
    # ========== 信息和帮助组 ==========
    info_group = parser.add_argument_group('信息和帮助选项')
    info_group.add_argument(
        '--version',
        action='version',
        version=f'%(prog)s {VERSION}'
    )
    info_group.add_argument(
        '--list-csv',
        action='store_true',
        help='列出当前目录下所有可用的CSV文件'
    )
    info_group.add_argument(
        '--list-yaml', '--list-templates',
        action='store_true',
        dest='list_yaml',
        help='列出当前目录下所有可用的YAML模板'
    )
    
    return parser.parse_args()


def main() -> None:
    """
    主函数
    """
    args = parse_arguments()
    
    # 确定日志级别
    if args.quiet:
        log_level = 'ERROR'
    elif args.verbose:
        log_level = 'DEBUG'
    else:
        log_level = args.log_level
    
    # 配置日志
    setup_logging(log_level, args.log_file, args.log_append)
    
    logger.info("=" * 60)
    logger.info(f"批量生成YAML文件工具 v{VERSION}")
    logger.info("=" * 60)
    
    # 获取工作目录
    if args.base_dir:
        base_dir = Path(args.base_dir).resolve()
    else:
        base_dir = Path(__file__).parent
    
    logger.info(f"工作目录: {base_dir}")
    
    # 处理信息查询参数（查询后退出）
    if args.list_csv:
        list_available_files(base_dir, 'csv')
        return
    
    if args.list_yaml:
        list_available_files(base_dir, 'yaml')
        return
    
    # 查找CSV文件
    csv_file = find_csv_file(base_dir, args.csv)
    if not csv_file:
        logger.error("无法找到CSV文件")
        sys.exit(1)
    
    # 查找YAML模板文件
    template_file = find_yaml_template(base_dir, args.template)
    if not template_file:
        logger.error("无法找到YAML模板文件")
        sys.exit(1)
    
    # 加载模板
    logger.info(f"加载模板: {template_file.name}")
    template = load_template(template_file, args.template_encoding)
    if template is None:
        logger.error("加载模板失败")
        sys.exit(1)
    
    # 检测模板中的链
    chains = detect_chains_in_template(template)
    logger.info(f"模板中检测到的链: {', '.join(chains) if chains else '无'}")
    
    # 如果只是列出链ID，则退出
    if args.list_chains:
        logger.info("=" * 60)
        logger.info(f"模板 {template_file.name} 中的链:")
        for chain in chains:
            logger.info(f"  - 链 {chain}")
        return
    
    # 验证目标链
    target_chain = args.target_chain.upper()
    if args.verify_chain_exists and not verify_chain_exists(template, target_chain):
        logger.error(f"目标链 {target_chain} 不存在于模板中")
        logger.error(f"可用的链: {chains}")
        sys.exit(1)
    
    logger.info(f"目标链: {target_chain}")
    
    # 确定残基链
    residue_chain = args.residue_chain.upper() if args.residue_chain else target_chain
    if residue_chain != target_chain:
        logger.info(f"残基约束链: {residue_chain}")
    
    # 检测模板特性
    protein_count = count_protein_chains(template)
    has_affinity = has_affinity_module(template)
    has_dna = has_dna_chain(template)
    has_msa_empty_chain = has_msa_empty(template)
    
    logger.info(f"Binder类型: {args.type}")
    logger.info(f"模板蛋白链数: {protein_count}")
    logger.info(f"包含affinity模块: {'是' if has_affinity else '否'}")
    logger.info(f"包含DNA链: {'是' if has_dna else '否'}")
    logger.info(f"包含MSA:empty: {'是' if has_msa_empty_chain else '否'}")
    
    # 确定输出后缀
    if args.force_suffix is not None:
        output_suffix = args.force_suffix
        logger.info(f"使用强制后缀: {output_suffix}")
    elif args.output_suffix is not None:
        output_suffix = args.output_suffix
        logger.info(f"使用指定后缀: {output_suffix}")
    else:
        # 根据binder类型自动判断后缀
        output_suffix = determine_output_suffix(
            args.type,
            template,
            protein_count,
            has_affinity,
            has_dna,
            has_msa_empty_chain
        )
        logger.info(f"自动判断后缀: {output_suffix if output_suffix else '(无)'}")
    
    # 创建输出目录
    output_dir = base_dir / args.output_dir
    try:
        output_dir.mkdir(exist_ok=True, parents=True)
        logger.info(f"输出目录: {output_dir}")
    except Exception as e:
        logger.error(f"创建输出目录失败: {e}")
        sys.exit(1)
    
    # 处理过滤器
    filter_ids = None
    exclude_ids = None
    
    if args.filter_ids:
        filter_ids = [id.strip() for id in args.filter_ids.split(',')]
        logger.info(f"仅处理指定ID: {len(filter_ids)} 个")
    
    if args.exclude_ids:
        exclude_ids = [id.strip() for id in args.exclude_ids.split(',')]
        logger.info(f"排除指定ID: {len(exclude_ids)} 个")
    
    if args.filter_file:
        try:
            with open(args.filter_file, 'r', encoding='utf-8') as f:
                filter_ids = [line.strip() for line in f if line.strip()]
            logger.info(f"从文件读取过滤ID: {len(filter_ids)} 个")
        except Exception as e:
            logger.error(f"读取过滤文件失败: {e}")
            sys.exit(1)
    
    logger.info("=" * 60)
    
    # 读取CSV数据
    logger.info(f"读取CSV文件: {csv_file.name}")
    csv_data, error = read_csv_data(csv_file, args.csv_encoding, filter_ids, exclude_ids)
    if error:
        logger.error(f"读取CSV失败: {error}")
        sys.exit(1)
    
    # 应用偏移和限制
    if args.start_from > 0:
        csv_data = csv_data[args.start_from:]
        logger.info(f"从第 {args.start_from + 1} 条开始处理")
    
    if args.test_limit > 0:
        csv_data = csv_data[:args.test_limit]
        logger.info(f"测试模式: 只处理前 {args.test_limit} 条")
    
    total_count = len(csv_data)
    logger.info(f"待处理记录数: {total_count}")
    logger.info("=" * 60)
    
    if total_count == 0:
        logger.warning("没有数据需要处理")
        return
    
    # 干运行模式检查
    if args.dry_run:
        logger.info("[干运行模式] 只验证不生成文件")
    
    # 初始化统计
    success_count = 0
    skip_count = 0
    verify_failed_count = 0
    error_count = 0
    failed_records = []
    
    start_time = time.time()
    show_first_done = False
    
    # 处理每条记录
    for idx, row in enumerate(csv_data, start=1):
        mutation_id = row['mutation_id']
        residue_number = row['residue_number']
        mutated_sequence = row['mutated_sequence']
        
        # 批量进度显示
        if args.progress and not args.no_progress and idx % args.batch_size == 0:
            progress = idx / total_count * 100
            logger.info(f"进度: {idx}/{total_count} ({progress:.1f}%)")
        
        logger.debug(f"\n处理 {idx}/{total_count}: {mutation_id}")
        logger.debug(f"  残基编号: {residue_number}")
        logger.debug(f"  序列长度: {len(mutated_sequence)}")
        
        # 验证序列长度
        if not validate_sequence_length(mutated_sequence, args.min_sequence_length, args.max_sequence_length):
            logger.warning(f"[{mutation_id}] 序列长度不符合要求，跳过")
            failed_records.append({
                'mutation_id': mutation_id,
                'error_type': 'length_validation',
                'error_message': f'序列长度 {len(mutated_sequence)} 不符合要求'
            })
            error_count += 1
            if args.stop_on_error or (args.max_errors and error_count >= args.max_errors):
                logger.error("达到错误限制，停止处理")
                break
            continue
        
        # 验证残基
        if args.verify and not args.no_verify:
            is_valid, actual_residue = verify_sequence(mutated_sequence, residue_number, args.expected_residue)
            if not is_valid:
                logger.warning(f"[{mutation_id}] 验证失败: 位置{residue_number}的残基是'{actual_residue}'，期望'{args.expected_residue}'")
                verify_failed_count += 1
                # 验证失败不算错误，继续处理
        
        # 生成YAML内容
        yaml_content, gen_error = generate_yaml(
            template,
            mutated_sequence,
            residue_number,
            target_chain,
            residue_chain
        )
        
        if gen_error:
            logger.error(f"[{mutation_id}] 生成YAML失败: {gen_error}")
            failed_records.append({
                'mutation_id': mutation_id,
                'error_type': 'generation_error',
                'error_message': gen_error
            })
            error_count += 1
            if args.stop_on_error or (args.max_errors and error_count >= args.max_errors):
                logger.error("达到错误限制，停止处理")
                break
            continue
        
        # 显示第一个生成的YAML（调试用）
        if args.show_first and not show_first_done:
            logger.info(f"\n{'='*60}")
            logger.info("第一个生成的YAML内容预览:")
            logger.info(f"{'='*60}")
            logger.info(yaml_content[:500] + "..." if len(yaml_content) > 500 else yaml_content)
            logger.info(f"{'='*60}\n")
            show_first_done = True
        
        # 构建输出文件名
        prefix = args.output_prefix if args.output_prefix else ''
        filename = f"{prefix}{mutation_id}{output_suffix}.yaml"
        yaml_path = output_dir / filename
        
        # 干运行模式：不保存文件
        if args.dry_run:
            logger.debug(f"  [干运行] 将生成: {filename}")
            success_count += 1
            continue
        
        # 保存YAML文件
        saved, save_error = save_yaml_file(
            yaml_content,
            yaml_path,
            args.overwrite,
            args.backup_existing
        )
        
        if saved:
            logger.debug(f"  [成功] 已生成: {filename}")
            success_count += 1
        elif save_error == "文件已存在":
            logger.debug(f"  [跳过] 文件已存在: {filename}")
            skip_count += 1
        else:
            logger.error(f"[{mutation_id}] 保存失败: {save_error}")
            failed_records.append({
                'mutation_id': mutation_id,
                'error_type': 'save_error',
                'error_message': save_error
            })
            error_count += 1
            if args.stop_on_error or (args.max_errors and error_count >= args.max_errors):
                logger.error("达到错误限制，停止处理")
                break
    
    end_time = time.time()
    processing_time = end_time - start_time
    
    # 保存失败记录
    if failed_records:
        if args.save_errors:
            save_failed_records(failed_records, Path(args.save_errors))
        if args.save_failed_csv:
            save_failed_records(failed_records, Path(args.save_failed_csv))
    
    # 保存统计信息
    if args.save_statistics:
        stats = {
            'total_count': total_count,
            'success_count': success_count,
            'skip_count': skip_count,
            'verify_failed_count': verify_failed_count,
            'error_count': error_count,
            'processing_time': processing_time,
            'average_time': processing_time / total_count if total_count > 0 else 0,
            'success_rate': success_count / total_count * 100 if total_count > 0 else 0,
            'output_dir': str(output_dir),
            'target_chain': target_chain,
            'residue_chain': residue_chain
        }
        save_statistics(stats, Path(args.save_statistics))
    
    # 打印摘要
    logger.info("")
    print_summary(total_count, success_count, skip_count, verify_failed_count, error_count, processing_time, output_dir)
    
    # 测试模式提示
    if args.test_limit > 0:
        logger.info(f"\n[注意] 测试模式: 只处理了前 {args.test_limit} 条")
        logger.info("如需处理全部，请使用 --test-limit 0")
    
    # 干运行提示
    if args.dry_run:
        logger.info("\n[干运行模式] 未生成实际文件")


if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        logger.warning("\n用户中断")
        sys.exit(130)
    except Exception as e:
        logger.error(f"程序异常退出: {e}")
        logger.debug(traceback.format_exc())
        sys.exit(1)
