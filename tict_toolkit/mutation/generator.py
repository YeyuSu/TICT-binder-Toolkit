"""
Mutation generation module

Generates mutation sequences by replacing interface residues with glycine (G).
"""

import csv
import logging
from pathlib import Path
from typing import Dict, List, Optional, Any, Tuple
from collections import defaultdict
from multiprocessing import Pool

from tict_toolkit.config import (
    DEFAULT_MUTATION_TARGET,
    AMINO_ACIDS_THREE_TO_ONE,
    AMINO_ACIDS_ONE_TO_THREE,
    DEFAULT_MAX_WORKERS
)
from tict_toolkit.mutation.sequence_parser import get_chain_sequence
from tict_toolkit.utils.file_utils import find_cif_files, validate_csv_format

logger = logging.getLogger(__name__)


def validate_residue_in_sequence(
    residue_number: int,
    residue_type: str,
    sequence_info: Dict[str, Any]
) -> Tuple[bool, Optional[str]]:
    """
    Validate that residue exists in sequence and type matches
    
    Args:
        residue_number: Residue number
        residue_type: Residue type (three-letter code)
        sequence_info: Sequence information dictionary
        
    Returns:
        Tuple of (is_valid, error_message)
    """
    try:
        residue_numbers = sequence_info['residue_numbers']
        sequence = sequence_info['sequence']
        
        # Check residue number exists
        if residue_number not in residue_numbers:
            return False, f"Residue {residue_number} not found in sequence"
        
        # Get residue position in sequence
        seq_index = residue_numbers.index(residue_number)
        
        # Check residue type matches
        expected_single = AMINO_ACIDS_THREE_TO_ONE.get(residue_type, 'X')
        actual_single = sequence[seq_index]
        
        if expected_single != actual_single:
            return False, f"Residue type mismatch at position {residue_number}: expected {expected_single}, found {actual_single}"
        
        return True, None
        
    except Exception as e:
        return False, f"Validation error: {e}"


def generate_single_mutations(
    binder_id: str,
    chain_id: str,
    interface_residues: List[Tuple[int, str]],
    sequence_info: Dict[str, Any]
) -> List[Dict[str, Any]]:
    """
    Generate single point mutations for all interface residues of a binder
    
    Args:
        binder_id: Binder identifier
        chain_id: Chain identifier
        interface_residues: List of (residue_number, residue_type) tuples
        sequence_info: Sequence information dictionary
        
    Returns:
        List of mutation result dictionaries
    """
    mutations = []
    
    original_sequence = sequence_info['sequence']
    residue_numbers = sequence_info['residue_numbers']
    
    for residue_number, residue_type in interface_residues:
        try:
            # Validate residue
            is_valid, error_msg = validate_residue_in_sequence(
                residue_number, residue_type, sequence_info
            )
            if not is_valid:
                logger.warning(f"{binder_id}: {error_msg}")
                continue
            
            # Find residue position in sequence
            seq_index = residue_numbers.index(residue_number)
            
            # Create mutated sequence
            mutated_sequence = list(original_sequence)
            original_aa = mutated_sequence[seq_index]
            mutated_sequence[seq_index] = DEFAULT_MUTATION_TARGET
            
            # Generate mutation ID: binder_id_原始残基类型残基编号突变目标
            original_aa_three = AMINO_ACIDS_ONE_TO_THREE.get(original_aa, 'UNK')
            mutation_id = f"{binder_id}_{original_aa_three}{residue_number}{DEFAULT_MUTATION_TARGET}"
            
            mutations.append({
                'mutation_id': mutation_id,
                'binder_id': binder_id,
                'chain': chain_id,
                'original_residue_type': residue_type,
                'residue_number': residue_number,
                'mutated_to': 'GLY',
                'mutated_sequence': ''.join(mutated_sequence)
            })
            
        except Exception as e:
            logger.warning(f"{binder_id}: Error generating mutation for {residue_type}{residue_number}: {e}")
            continue
    
    return mutations


def process_single_binder(
    args: Tuple[str, List[Tuple[str, int, str]], Path, int]
) -> Tuple[Optional[List[Dict[str, Any]]], Optional[str]]:
    """
    Process single binder (for parallel processing)
    
    Args:
        args: Tuple of (binder_id, residue_data, cif_dir, process_id)
            residue_data: [(chain, residue_number, residue_type), ...]
    
    Returns:
        Tuple of (mutation results list, error message)
    """
    binder_id, residue_data, cif_dir, process_id = args
    
    try:
        logger.info(f"[进程 {process_id}] 处理 {binder_id}...")
        
        # Group by chain
        chain_residues = defaultdict(list)
        for chain, residue_number, residue_type in residue_data:
            chain_residues[chain].append((residue_number, residue_type))
        
        # Find CIF file
        cif_file = None
        cif_file_name = f"{binder_id}_model_0.cif"
        
        # Search in cif_dir and subdirectories
        for item in cif_dir.iterdir():
            if item.is_file() and item.name == cif_file_name:
                cif_file = item
                break
            elif item.is_dir() and not item.name.startswith('seed-'):
                potential_file = item / cif_file_name
                if potential_file.exists():
                    cif_file = potential_file
                    break
        
        # Also try without _0 suffix
        if not cif_file:
            cif_file_name_alt = f"{binder_id}_model.cif"
            for item in cif_dir.iterdir():
                if item.is_file() and item.name == cif_file_name_alt:
                    cif_file = item
                    break
                elif item.is_dir() and not item.name.startswith('seed-'):
                    potential_file = item / cif_file_name_alt
                    if potential_file.exists():
                        cif_file = potential_file
                        break
        
        if not cif_file:
            error_msg = f"CIF file not found: {cif_file_name}"
            logger.warning(f"[进程 {process_id}] {binder_id}: {error_msg}")
            return None, error_msg
        
        # Process mutations for each chain
        all_mutations = []
        for chain_id, interface_residues in chain_residues.items():
            # Get sequence
            sequence_info = get_chain_sequence(cif_file, chain_id)
            
            if not sequence_info:
                error_msg = f"Failed to extract sequence for chain {chain_id}"
                logger.warning(f"[进程 {process_id}] {binder_id}: {error_msg}")
                continue
            
            # Generate mutations
            mutations = generate_single_mutations(
                binder_id, chain_id, interface_residues, sequence_info
            )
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
        return None, error_msg


def generate_mutations(
    input_csv: Path,
    cif_dir: Optional[Path] = None,
    output_csv: Optional[Path] = None,
    max_workers: Optional[int] = None
) -> Tuple[List[Dict[str, Any]], Dict[str, str]]:
    """
    Generate mutations from interface residue analysis CSV
    
    Args:
        input_csv: Path to interface residue CSV file
        cif_dir: Directory containing CIF files (default: input_csv parent)
        output_csv: Optional output CSV file path
        max_workers: Maximum number of parallel workers
        
    Returns:
        Tuple of (all mutation results, failed binders dict)
    """
    import csv
    
    # Validate CSV format
    required_columns = {'binder_id', 'chain', 'residue_number', 'residue_type'}
    is_valid, error_msg = validate_csv_format(input_csv, required_columns)
    if not is_valid:
        raise ValueError(f"CSV format validation failed: {error_msg}")
    
    # Set CIF directory
    if cif_dir is None:
        cif_dir = input_csv.parent
    
    # Load interface data
    interface_data = defaultdict(list)
    with open(input_csv, 'r', encoding='utf-8') as f:
        reader = csv.DictReader(f)
        for row in reader:
            binder_id = row['binder_id']
            chain = row['chain']
            residue_number = int(row['residue_number'])
            residue_type = row['residue_type']
            
            interface_data[binder_id].append((chain, residue_number, residue_type))
    
    logger.info(f"Loaded {len(interface_data)} binders from {input_csv}")
    
    # Set up parallel processing
    if max_workers is None:
        max_workers = min(DEFAULT_MAX_WORKERS, len(interface_data))
    
    logger.info(f"开始并行处理，使用 {max_workers} 个进程...")
    logger.info(f"需要处理 {len(interface_data)} 个binders")
    
    # Prepare arguments
    args_list = [
        (binder_id, residues, cif_dir, i % max_workers + 1)
        for i, (binder_id, residues) in enumerate(interface_data.items())
    ]
    
    # Process in parallel
    all_mutations = []
    failed_binders = {}
    import time
    start_time = time.time()
    
    with Pool(processes=max_workers) as pool:
        logger.info(f"启动 {max_workers} 个进程...")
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
    if len(interface_data) > 0:
        logger.info(f"平均每个binder: {total_time/len(interface_data):.2f}秒")
    logger.info(f"成功: {len(interface_data) - len(failed_binders)} 个")
    if failed_binders:
        logger.warning(f"失败: {len(failed_binders)} 个")
    logger.info(f"总共生成 {len(all_mutations)} 个突变")
    
    # Save to CSV if requested
    if output_csv:
        with open(output_csv, 'w', newline='', encoding='utf-8') as f:
            fieldnames = [
                'mutation_id', 'binder_id', 'chain', 'original_residue_type',
                'residue_number', 'mutated_to', 'mutated_sequence'
            ]
            writer = csv.DictWriter(f, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(all_mutations)
        logger.info(f"Mutations saved to {output_csv}")
    
    return all_mutations, failed_binders

