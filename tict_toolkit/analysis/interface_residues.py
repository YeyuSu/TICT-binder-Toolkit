"""
Interface residue analysis module

Analyzes interface residues for protein-protein binders using PyMOL interfaceResidues.
"""

import os
import json
import logging
import time
import tempfile
from pathlib import Path
from typing import Dict, List, Optional, Any, Tuple
from multiprocessing import Pool
from concurrent.futures import ProcessPoolExecutor

from tict_toolkit.config import DEFAULT_INTERFACE_DASA_CUTOFF, DEFAULT_MAX_WORKERS, DEFAULT_TIMEOUT
from tict_toolkit.utils.file_utils import find_cif_files, structure_id_from_path
from tict_toolkit.utils.pymol_utils import run_pymol_script

logger = logging.getLogger(__name__)


def interface_comparison_chains(partner_chains, other_chains):
    """Every named partner that is present. Otherwise the first other chain."""
    present = {str(chain).upper() for chain in other_chains}
    preferred = []
    for chain in partner_chains or []:
        name = str(chain).upper()
        if name in present and name not in preferred:
            preferred.append(name)
    if preferred:
        return preferred
    return [str(other_chains[0]).upper()] if other_chains else []


def analyze_single_interface(
    cif_file: Path,
    target_chains: List[str],
    cutoff: float = DEFAULT_INTERFACE_DASA_CUTOFF,
    partner_chains: Optional[List[str]] = None,
) -> Optional[List[Dict[str, Any]]]:
    """
    Analyze interface residues for a single CIF file
    
    Args:
        cif_file: Path to CIF file
        target_chains: List of target chain IDs to analyze (e.g., ['B'] or ['B', 'C'])
        cutoff: dASA threshold for interface residues
        
    Returns:
        List of interface residue dictionaries or None if failed
    """
    try:
        # Create temporary output file
        temp_output = tempfile.NamedTemporaryFile(suffix='.json', delete=False)
        temp_output.close()
        
        script_dir = os.path.dirname(os.path.abspath(__file__))
        cif_file_escaped = str(cif_file).replace('\\', '/')
        
        # Generate unique selection name
        unique_sel_id = f"{os.getpid()}_{int(time.time() * 1000000) % 1000000}"
        sel_name = f"interface_{unique_sel_id}"
        
        # Build target chains Python list string
        target_chains_python_list = '[' + ', '.join([f"'{ch.upper()}'" for ch in target_chains]) + ']'
        partner_chains_python_list = '[' + ', '.join([f"'{ch.upper()}'" for ch in (partner_chains or [])]) + ']'
        
        pymol_script = f"""
import sys
sys.path.append(r'{script_dir}')
try:
    from interfaceResidues_fixed import interfaceResidues
    import json
except ImportError as e:
    print(f"Import error: {{e}}")
    exit(1)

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

# Get all chain identifiers
all_chains = cmd.get_chains(complex_obj)
if len(all_chains) < 2:
    print("Error: Less than 2 chains found")
    exit(1)

# Determine chains to analyze
target_chains_list = {target_chains_python_list}
other_chains = [ch for ch in all_chains if ch not in target_chains_list]

if not other_chains:
    print("Error: No other chains found for interface analysis")
    exit(1)

# Every named partner chain. If none were named, keep the first other chain.
partner_chains_list = {partner_chains_python_list}
comparison_chains = [ch for ch in partner_chains_list if ch in all_chains] or other_chains[:1]

# Analyze each target chain against every comparison chain
all_interface_residues = []
seen_sites = set()
sel_name = '{sel_name}'

for target_chain in target_chains_list:
    if target_chain not in all_chains:
        continue
    for chain_other in comparison_chains:
        try:
            interface_data = interfaceResidues(complex_obj, f"c. {{target_chain}}", f"c. {{chain_other}}", cutoff={cutoff}, selName=sel_name)
            
            stored.interface_residues = {{}}
            cmd.iterate(f'{{sel_name}} and chain {{target_chain}}',
                       'stored.interface_residues[resi] = (resn, b)')
            
            for resi, (resn, dASA) in stored.interface_residues.items():
                try:
                    residue_number = int(resi)
                except (ValueError, TypeError):
                    import re
                    match = re.search(r'\\d+', str(resi))
                    residue_number = int(match.group()) if match else 0
                site_key = (target_chain, residue_number)
                if site_key in seen_sites:
                    continue
                seen_sites.add(site_key)
                all_interface_residues.append({{
                    'chain': target_chain,
                    'residue_number': residue_number,
                    'residue_type': resn,
                    'dASA': abs(dASA)
                }})
            
            try:
                cmd.delete(sel_name)
            except Exception:
                pass
        except Exception as e:
            print(f"Error analyzing chain {{target_chain}} against {{chain_other}}: {{e}}")

# Save results
with open(r'{temp_output.name}', 'w') as f:
    json.dump(all_interface_residues, f, indent=2)

cmd.quit()
"""
        
        result = run_pymol_script(pymol_script, timeout=DEFAULT_TIMEOUT)
        
        if result is None:
            # Try reading from temp file directly
            if os.path.exists(temp_output.name):
                with open(temp_output.name, 'r') as f:
                    interface_data = json.load(f)
            else:
                return None
        else:
            interface_data = result
        
        # Extract binder_id
        binder_id = structure_id_from_path(cif_file)
        
        # Convert to result format
        results = []
        for residue in interface_data:
            results.append({
                'binder_id': binder_id,
                'chain': residue.get('chain', 'UNKNOWN'),
                'residue_number': residue['residue_number'],
                'residue_type': residue['residue_type'],
                'dASA': residue.get('dASA', 0.0)
            })
        
        # Cleanup
        if os.path.exists(temp_output.name):
            os.unlink(temp_output.name)
        
        return results
        
    except Exception as e:
        logger.error(f"Error analyzing interface residues for {cif_file.name}: {e}")
        return None


def process_single_file(args: Tuple[Path, List[str], float, int]) -> Optional[List[Dict[str, Any]]]:
    """
    Process single file wrapper for multiprocessing
    
    Args:
        args: Tuple of (cif_file, target_chains, cutoff, process_id)
        
    Returns:
        List of results or None
    """
    cif_file, target_chains, cutoff, process_id = args
    logger.info(f"[Worker {process_id}] Processing: {cif_file.name}")
    
    result = analyze_single_interface(cif_file, target_chains, cutoff)
    
    if result:
        logger.info(f"[Worker {process_id}] Done: {cif_file.name} - found {len(result)} interface residues")
    else:
        logger.warning(f"[Worker {process_id}] Failed: {cif_file.name}")
    
    return result


def analyze_interface_residues(
    input_dir: Path,
    target_chains: List[str] = ['B'],
    cutoff: float = DEFAULT_INTERFACE_DASA_CUTOFF,
    output_csv: Optional[Path] = None,
    max_workers: Optional[int] = None,
    filter_file: Optional[Path] = None
) -> List[Dict[str, Any]]:
    """
    Analyze interface residues for all CIF files in directory
    
    Args:
        input_dir: Directory containing CIF files
        target_chains: List of target chain IDs to analyze
        cutoff: dASA threshold for interface residues
        output_csv: Optional output CSV file path
        max_workers: Maximum number of parallel workers
        filter_file: Optional filter file to limit processing
        
    Returns:
        List of interface residue analysis results
    """
    import csv
    
    # Find CIF files
    cif_files = find_cif_files(input_dir, pattern="*_model*.cif", recursive=True)
    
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
    logger.info(f"Target chains: {', '.join(target_chains)}")
    logger.info(f"dASA cutoff: {cutoff}")
    
    # Prepare arguments
    args_list = [
        (cif_file, target_chains, cutoff, i % max_workers + 1)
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
    logger.info(f"Total interface residues found: {len(all_results)}")
    if failed_files:
        logger.warning(f"Failed files: {len(failed_files)}")
    
    # Save to CSV if requested
    if output_csv:
        with open(output_csv, 'w', newline='', encoding='utf-8') as f:
            fieldnames = ['binder_id', 'chain', 'residue_number', 'residue_type', 'dASA']
            writer = csv.DictWriter(f, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(all_results)
        logger.info(f"Results saved to {output_csv}")
    
    return all_results

