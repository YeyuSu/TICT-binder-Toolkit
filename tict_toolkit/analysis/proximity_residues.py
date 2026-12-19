"""
Proximity residue analysis module

Analyzes residues within a certain distance (e.g., 5Å) of target chains or molecules.
Used for small molecule and DNA binders.
"""

import os
import json
import logging
import tempfile
from pathlib import Path
from typing import Dict, List, Optional, Any, Tuple
from multiprocessing import Pool

from tict_toolkit.config import DEFAULT_PROXIMITY_CUTOFF, DEFAULT_MAX_WORKERS, DEFAULT_TIMEOUT
from tict_toolkit.utils.file_utils import find_cif_files, structure_id_from_path
from tict_toolkit.utils.pymol_utils import run_pymol_script

logger = logging.getLogger(__name__)


def analyze_single_proximity(
    cif_file: Path,
    target_chain: str,
    query_chain: str,
    cutoff: float = DEFAULT_PROXIMITY_CUTOFF
) -> Optional[List[Dict[str, Any]]]:
    """
    Analyze residues in query_chain within cutoff distance of target_chain
    
    Args:
        cif_file: Path to CIF file
        target_chain: Target chain ID (e.g., 'B' for binder chain)
        query_chain: Query chain ID (e.g., 'A' for protein chain)
        cutoff: Distance cutoff in Angstroms
        
    Returns:
        List of proximity residue dictionaries or None if failed
    """
    try:
        # Create temporary output file
        temp_output = tempfile.NamedTemporaryFile(suffix='.json', delete=False)
        temp_output.close()
        
        cif_file_escaped = str(cif_file).replace('\\', '/')
        
        pymol_script = f"""
import json

# Load CIF file
try:
    cmd.load(r'{cif_file_escaped}')
except Exception as e:
    print(f"Error loading CIF file: {{e}}")
    exit(1)

# Get all object names
objects = cmd.get_names()

# Find complex with at least 2 chains
complex_obj = None
for obj in objects:
    chains = cmd.get_chains(obj)
    if len(chains) >= 2:
        complex_obj = obj
        break

if complex_obj is None:
    print("Error: No complex with at least 2 chains found")
    exit(1)

# Get chain identifiers
chains = cmd.get_chains(complex_obj)
if len(chains) < 2:
    print("Error: Less than 2 chains found")
    exit(1)

chain_a = '{query_chain}'
chain_b = '{target_chain}'

try:
    # Select residues in chain_a within cutoff of chain_b
    selection = f"byres (({{complex_obj}} and chain {{chain_a}}) within {cutoff} of ({{complex_obj}} and chain {{chain_b}}))"
    stored.results = []
    cmd.iterate(selection, "stored.results.append((int(resi), resn))")

    # Deduplicate and sort
    unique_res = {{}}
    for resi, resn in stored.results:
        unique_res[resi] = resn
    
    proximity_residues = []
    for resi, resn in sorted(unique_res.items(), key=lambda x: x[0]):
        dist_name = "tmpdist_" + str(resi)
        dist = cmd.distance(
            dist_name,
            "{{complex_obj}} and chain {{chain_a}} and resi " + str(resi),
            "{{complex_obj}} and chain {{chain_b}}",
        )
        cmd.delete(dist_name)
        proximity_residues.append({{
            'residue_number': int(resi),
            'residue_type': resn,
            'chain': chain_a,
            'distance': round(float(dist), 3),
        }})

    with open(r'{temp_output.name}', 'w') as f:
        json.dump(proximity_residues, f, indent=2)

    print(f"Found {{len(proximity_residues)}} chain {{chain_a}} residues within {cutoff}A of chain {{chain_b}}")

except Exception as e:
    print(f"Error during proximity analysis: {{e}}")
    import traceback
    traceback.print_exc()
    exit(1)

cmd.quit()
"""
        
        result = run_pymol_script(pymol_script, timeout=DEFAULT_TIMEOUT)
        
        if result is None:
            # Try reading from temp file directly
            if os.path.exists(temp_output.name):
                with open(temp_output.name, 'r') as f:
                    proximity_data = json.load(f)
            else:
                return None
        else:
            proximity_data = result
        
        # Extract binder_id
        binder_id = structure_id_from_path(cif_file)
        
        # Convert to result format
        results = []
        for residue in proximity_data:
            results.append({
                'binder_id': binder_id,
                'chain': residue.get('chain', query_chain),
                'residue_number': residue['residue_number'],
                'residue_type': residue['residue_type'],
                'distance': residue.get('distance'),
            })
        
        # Cleanup
        if os.path.exists(temp_output.name):
            os.unlink(temp_output.name)
        
        return results
        
    except Exception as e:
        logger.error(f"Error analyzing proximity residues for {cif_file.name}: {e}")
        return None


def process_single_file(args: Tuple[Path, str, str, float, int]) -> Optional[List[Dict[str, Any]]]:
    """
    Process single file wrapper for multiprocessing
    
    Args:
        args: Tuple of (cif_file, target_chain, query_chain, cutoff, process_id)
        
    Returns:
        List of results or None
    """
    cif_file, target_chain, query_chain, cutoff, process_id = args
    logger.info(f"[Worker {process_id}] Processing: {cif_file.name}")
    
    result = analyze_single_proximity(cif_file, target_chain, query_chain, cutoff)
    
    if result:
        logger.info(f"[Worker {process_id}] Done: {cif_file.name} - found {len(result)} proximity residues")
    else:
        logger.warning(f"[Worker {process_id}] Failed: {cif_file.name}")
    
    return result


def analyze_proximity_residues(
    input_dir: Path,
    target_chain: str = 'B',
    query_chain: str = 'A',
    cutoff: float = DEFAULT_PROXIMITY_CUTOFF,
    output_csv: Optional[Path] = None,
    max_workers: Optional[int] = None,
    filter_file: Optional[Path] = None
) -> List[Dict[str, Any]]:
    """
    Analyze proximity residues for all CIF files in directory
    
    Args:
        input_dir: Directory containing CIF files
        target_chain: Target chain ID (binder chain)
        query_chain: Query chain ID (protein chain to analyze)
        cutoff: Distance cutoff in Angstroms
        output_csv: Optional output CSV file path
        max_workers: Maximum number of parallel workers
        filter_file: Optional filter file to limit processing
        
    Returns:
        List of proximity residue analysis results
    """
    import csv
    
    # Find CIF files
    cif_files = find_cif_files(input_dir, pattern="*.cif", recursive=True)
    
    # Apply filter if provided
    if filter_file:
        from tict_toolkit.utils.file_utils import load_filter_names
        filter_names = load_filter_names(filter_file)
        cif_files = [
            f for f in cif_files
            if any(name in f.stem for name in filter_names)
        ]
    
    if not cif_files:
        logger.warning("No CIF files found")
        return []
    
    logger.info(f"Found {len(cif_files)} CIF files to process")
    
    # Set up parallel processing
    if max_workers is None:
        max_workers = min(DEFAULT_MAX_WORKERS, len(cif_files))
    
    logger.info(f"Starting parallel analysis with {max_workers} worker(s)...")
    logger.info(f"Target chain: {target_chain}, query chain: {query_chain}")
    logger.info(f"Distance cutoff: {cutoff} Å")
    
    # Prepare arguments
    args_list = [
        (cif_file, target_chain, query_chain, cutoff, i % max_workers + 1)
        for i, cif_file in enumerate(cif_files)
    ]
    
    # Process in parallel
    all_results = []
    failed_files = []
    import time
    start_time = time.time()
    
    with Pool(processes=max_workers) as pool:
        logger.info(f"Launching {max_workers} worker(s)...")
        results = pool.map(process_single_file, args_list)
        
        # Collect results and track failures
        for i, result in enumerate(results):
            if result:
                all_results.extend(result)
            else:
                failed_files.append(cif_files[i])
    
    end_time = time.time()
    total_time = end_time - start_time
    
    logger.info("\nParallel processing complete.")
    logger.info(f"Total time: {total_time:.2f}s")
    if len(cif_files) > 0:
        logger.info(f"Average per file: {total_time/len(cif_files):.2f}s")
    logger.info(f"Total proximity residues found: {len(all_results)}")
    if failed_files:
        logger.warning(f"Failed files: {len(failed_files)}")
    
    # Save to CSV if requested
    if output_csv:
        with open(output_csv, 'w', newline='', encoding='utf-8') as f:
            fieldnames = ['binder_id', 'chain', 'residue_number', 'residue_type', 'distance']
            writer = csv.DictWriter(f, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(all_results)
        logger.info(f"Results saved to {output_csv}")
    
    return all_results

