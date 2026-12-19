"""
AF3 (AlphaFold3) filtering module

Filters binders based on ipTM (interface predicted TM-score) threshold.
"""

import os
import json
import logging
import csv
from pathlib import Path
from typing import Dict, List, Optional, Tuple
import multiprocessing as mp
from concurrent.futures import ProcessPoolExecutor, as_completed

from tict_toolkit.config import DEFAULT_AF3_IPTM_THRESHOLD

logger = logging.getLogger(__name__)


def extract_id_from_path(file_path: str) -> Tuple[Optional[str], Optional[str]]:
    """
    Extract binder ID from JSON file path
    
    Args:
        file_path: Path to JSON file
        
    Returns:
        Tuple of (id, error_message)
    """
    import re
    
    normalized_path = os.path.normpath(file_path)
    path_parts = normalized_path.split(os.sep)
    
    seed_pattern = re.compile(r'^seed-\d+_sample-\d+$')
    
    for i in range(len(path_parts) - 1, -1, -1):
        dir_name = path_parts[i]
        if seed_pattern.match(dir_name):
            if i > 0:
                binder_id = path_parts[i - 1]
                return binder_id, None
            else:
                return None, f"Error: seed directory at root for {file_path}"
    
    return None, f"Error: seed-*_sample-* directory not found in {file_path}"


def parse_single_af3_file(file_info: Tuple[str, str]) -> Dict[str, any]:
    """
    Parse single AF3 JSON file
    
    Args:
        file_info: Tuple of (id, file_path)
        
    Returns:
        Dictionary with parsing results
    """
    binder_id, file_path = file_info
    
    try:
        with open(file_path, 'r', encoding='utf-8') as f:
            data = json.load(f)
        
        # Extract ipTM and ptm
        iptm = data.get('iptm')
        ptm = data.get('ptm')
        
        # Recursive search if not found
        if iptm is None or ptm is None:
            def find_values(obj):
                found_iptm = None
                found_ptm = None
                if isinstance(obj, dict):
                    for k, v in obj.items():
                        if k == 'iptm' and iptm is None:
                            found_iptm = v
                        elif k == 'ptm' and ptm is None:
                            found_ptm = v
                        elif isinstance(v, (dict, list)):
                            s_i, s_p = find_values(v)
                            if s_i is not None and iptm is None:
                                found_iptm = s_i
                            if s_p is not None and ptm is None:
                                found_ptm = s_p
                elif isinstance(obj, list):
                    for item in obj:
                        s_i, s_p = find_values(item)
                        if s_i is not None and iptm is None:
                            found_iptm = s_i
                        if s_p is not None and ptm is None:
                            found_ptm = s_p
                return found_iptm, found_ptm
            
            found_iptm, found_ptm = find_values(data)
            if iptm is None:
                iptm = found_iptm
            if ptm is None:
                ptm = found_ptm
        
        return {
            'status': 'success',
            'binder_id': binder_id,
            'iptm': iptm,
            'ptm': ptm,
            'file_path': file_path
        }
        
    except Exception as e:
        return {
            'status': 'error',
            'binder_id': binder_id,
            'file_path': file_path,
            'error_msg': str(e)
        }


def filter_af3_results(
    input_dir: Path,
    threshold: float = DEFAULT_AF3_IPTM_THRESHOLD,
    output_csv: Optional[Path] = None,
    max_workers: Optional[int] = None
) -> List[Dict[str, any]]:
    """
    Filter AF3 results based on ipTM threshold
    
    Args:
        input_dir: Directory containing AF3 results
        threshold: ipTM threshold (default: 0.75)
        output_csv: Optional output CSV file path
        max_workers: Maximum number of parallel workers
        
    Returns:
        List of filtered results
    """
    import glob
    
    # Find all summary_confidences.json files
    pattern = os.path.join(str(input_dir), "**", "*summary_confidences.json")
    json_files = glob.glob(pattern, recursive=True)
    
    if not json_files:
        logger.warning("No AF3 JSON files found")
        return []
    
    logger.info(f"Found {len(json_files)} AF3 JSON files")
    
    # Extract IDs and group by binder
    id_files = {}
    for file_path in json_files:
        binder_id, error = extract_id_from_path(file_path)
        if binder_id:
            if binder_id not in id_files:
                id_files[binder_id] = []
            id_files[binder_id].append(file_path)
    
    logger.info(f"Found {len(id_files)} unique binders")
    
    # Prepare file info list
    file_infos = []
    for binder_id, files in id_files.items():
        for file_path in files:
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
        future_to_file = {executor.submit(parse_single_af3_file, info): info 
                         for info in file_infos}
        
        for future in as_completed(future_to_file):
            try:
                res = future.result()
                processed_count += 1
                
                if res['status'] == 'success':
                    results.append(res)
                    logger.debug(f"[Worker] Processed: {Path(res['file_path']).name} | ID: {res['binder_id']} | ipTM: {res['iptm']}")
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
        if r.get('iptm') is not None and r['iptm'] > threshold
    ]
    
    logger.info(f"Filtered {len(filtered_results)} binders with ipTM > {threshold}")
    
    # Save to CSV if requested
    if output_csv:
        with open(output_csv, 'w', newline='', encoding='utf-8') as f:
            fieldnames = ['binder_id', 'iptm', 'ptm', 'file_path']
            writer = csv.DictWriter(f, fieldnames=fieldnames)
            writer.writeheader()
            for r in filtered_results:
                writer.writerow({
                    'binder_id': r['binder_id'],
                    'iptm': r.get('iptm'),
                    'ptm': r.get('ptm'),
                    'file_path': r['file_path']
                })
        logger.info(f"Results saved to {output_csv}")
    
    return filtered_results

