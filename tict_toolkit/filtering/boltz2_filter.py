"""
Boltz2 filtering module

Filters binders based on binding_probability_binary threshold.
"""

import os
import json
import logging
import csv
from pathlib import Path
from typing import Dict, List, Optional, Tuple
import multiprocessing as mp
from concurrent.futures import ProcessPoolExecutor, as_completed

from tict_toolkit.config import DEFAULT_BOLTZ2_BINDING_PROB_THRESHOLD

logger = logging.getLogger(__name__)


def parse_single_boltz2_file(file_info: Tuple[str, str]) -> Dict[str, any]:
    """
    Parse single Boltz2 affinity JSON file
    
    Args:
        file_info: Tuple of (binder_id, file_path)
        
    Returns:
        Dictionary with parsing results
    """
    binder_id, file_path = file_info
    
    try:
        with open(file_path, 'r', encoding='utf-8') as f:
            data = json.load(f)
        
        # Extract binding probability
        binding_prob = data.get('affinity_probability_binary')
        
        # Try alternative keys
        if binding_prob is None:
            binding_prob = data.get('binding_probability_binary')
        
        return {
            'status': 'success',
            'binder_id': binder_id,
            'binding_probability_binary': binding_prob,
            'file_path': file_path
        }
        
    except Exception as e:
        return {
            'status': 'error',
            'binder_id': binder_id,
            'file_path': file_path,
            'error_msg': str(e)
        }


def filter_boltz2_results(
    input_dir: Path,
    threshold: float = DEFAULT_BOLTZ2_BINDING_PROB_THRESHOLD,
    output_csv: Optional[Path] = None,
    max_workers: Optional[int] = None
) -> List[Dict[str, any]]:
    """
    Filter Boltz2 results based on binding_probability_binary threshold
    
    Args:
        input_dir: Directory containing Boltz2 results
        threshold: Binding probability threshold (default: 0.5)
        output_csv: Optional output CSV file path
        max_workers: Maximum number of parallel workers
        
    Returns:
        List of filtered results
    """
    import glob
    
    # Find all affinity JSON files
    pattern = os.path.join(str(input_dir), "**", "affinity_*.json")
    json_files = glob.glob(pattern, recursive=True)
    
    if not json_files:
        logger.warning("No Boltz2 JSON files found")
        return []
    
    logger.info(f"Found {len(json_files)} Boltz2 JSON files")
    
    # Extract binder IDs from file paths
    file_infos = []
    for file_path in json_files:
        # Extract binder_id from filename (e.g., affinity_binder123.json -> binder123)
        file_name = Path(file_path).stem
        if file_name.startswith('affinity_'):
            binder_id = file_name.replace('affinity_', '')
            file_infos.append((binder_id, file_path))
    
    # Parallel processing
    if max_workers is None:
        max_workers = max(1, mp.cpu_count() - 5)
    
    logger.info(f"Starting parallel processing of {len(file_infos)} files with {max_workers} worker(s)")
    import time
    start_time = time.time()
    
    results = []
    processed_count = 0
    
    with ProcessPoolExecutor(max_workers=max_workers) as executor:
        future_to_file = {executor.submit(parse_single_boltz2_file, info): info 
                         for info in file_infos}
        
        for future in as_completed(future_to_file):
            try:
                res = future.result()
                processed_count += 1
                
                if res['status'] == 'success':
                    results.append(res)
                    logger.debug(f"[Worker] Processed: {Path(res['file_path']).name} | ID: {res['binder_id']} | Prob: {res.get('binding_probability_binary', 'N/A')}")
                else:
                    logger.warning(f"[Error] Failed to process: {res['file_path']} | Reason: {res.get('error_msg', 'Unknown')}")
                
                # Progress display
                if processed_count % 50 == 0:
                    elapsed = time.time() - start_time
                    speed = processed_count / elapsed if elapsed > 0 else 0
                    logger.info(f"[Progress]: {processed_count}/{len(file_infos)} ({processed_count/len(file_infos)*100:.1f}%) | Speed: {speed:.1f} files/s")
                    
            except Exception as e:
                logger.error(f"Error processing file: {e}")
    
    elapsed_time = time.time() - start_time
    logger.info(f"Done! Elapsed: {elapsed_time:.2f}s")
    
    # Filter by threshold
    filtered_results = [
        r for r in results 
        if r.get('binding_probability_binary') is not None 
        and r['binding_probability_binary'] > threshold
    ]
    
    logger.info(f"Filtered {len(filtered_results)} binders with binding_probability_binary > {threshold}")
    
    # Save to CSV if requested
    if output_csv:
        with open(output_csv, 'w', newline='', encoding='utf-8') as f:
            fieldnames = ['binder_id', 'binding_probability_binary', 'file_path']
            writer = csv.DictWriter(f, fieldnames=fieldnames)
            writer.writeheader()
            for r in filtered_results:
                writer.writerow({
                    'binder_id': r['binder_id'],
                    'binding_probability_binary': r.get('binding_probability_binary'),
                    'file_path': r['file_path']
                })
        logger.info(f"Results saved to {output_csv}")
    
    return filtered_results

