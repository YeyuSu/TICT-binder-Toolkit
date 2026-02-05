"""
Sequence parsing utilities for mutation generation
"""

import logging
import tempfile
import subprocess
from pathlib import Path
from typing import Dict, Optional, Any

from tict_toolkit.config import AMINO_ACIDS_THREE_TO_ONE, DEFAULT_TIMEOUT
from tict_toolkit.utils.cif_parser import parse_cif_sequence, parse_cif_sequence_by_entity

logger = logging.getLogger(__name__)

# Sequence cache to avoid repeated parsing
_SEQUENCE_CACHE = {}


def get_chain_sequence_pymol(
    cif_file: Path,
    chain_id: str = 'B',
    timeout: int = DEFAULT_TIMEOUT
) -> Optional[Dict[str, Any]]:
    """
    Extract sequence from CIF file using PyMOL (fallback method)
    
    Args:
        cif_file: Path to CIF file
        chain_id: Chain identifier
        timeout: Timeout in seconds
        
    Returns:
        Dictionary with sequence information or None if failed
    """
    try:
        # Create temporary output file
        temp_output = tempfile.NamedTemporaryFile(suffix='.json', delete=False)
        temp_output.close()
        
        cif_file_escaped = str(cif_file).replace('\\', '/')
        
        pymol_script = f"""
import json
import sys

try:
    # Load CIF file
    cmd.load(r'{cif_file_escaped}')
    
    # Get all object names
    objects = cmd.get_names()
    if not objects:
        print("Error: No objects loaded", file=sys.stderr)
        sys.exit(1)
    
    complex_obj = objects[0]
    
    # Get all chains
    chains = cmd.get_chains(complex_obj)
    if '{chain_id}' not in chains:
        print(f"Error: Chain {chain_id} not found", file=sys.stderr)
        sys.exit(1)
    
    # Extract sequence for specified chain
    stored.sequence_data = []
    cmd.iterate(f"{{complex_obj}} and chain {chain_id}", 
               "stored.sequence_data.append((resi, resn))")
    
    # Deduplicate and sort
    unique_residues = {{}}
    for resi, resn in stored.sequence_data:
        if resi not in unique_residues:
            unique_residues[resi] = resn
    
    sorted_residues = sorted(unique_residues.items(), key=lambda x: int(x[0]))
    
    # Build sequence
    sequence = ""
    residue_numbers = []
    aa_map = {AMINO_ACIDS_THREE_TO_ONE}
    for resi, resn in sorted_residues:
        single = aa_map.get(resn, 'X')
        sequence += single
        residue_numbers.append(int(resi))
    
    result = {{
        'sequence': sequence,
        'residue_numbers': residue_numbers,
        'chain_id': '{chain_id}',
        'method': 'pymol'
    }}
    
    with open(r'{temp_output.name}', 'w') as f:
        json.dump(result, f)
    
    cmd.quit()
    
except Exception as e:
    print(f"Error: {{e}}", file=sys.stderr)
    import traceback
    traceback.print_exc()
    sys.exit(1)
"""
        
        # Write temporary script file
        script_file = tempfile.NamedTemporaryFile(mode='w', suffix='.py', delete=False, encoding='utf-8')
        script_file.write(pymol_script)
        script_file.close()
        
        try:
            # Run PyMOL script
            result = subprocess.run(
                ['pymol', '-c', script_file.name],
                capture_output=True,
                text=True,
                timeout=timeout
            )
            
            if result.returncode != 0:
                logger.debug(f"PyMOL error for {cif_file.name}: {result.stderr}")
                return None
            
            # Read results
            if Path(temp_output.name).exists():
                import json
                with open(temp_output.name, 'r') as f:
                    return json.load(f)
            else:
                return None
                
        except subprocess.TimeoutExpired:
            logger.warning(f"PyMOL timeout for {cif_file.name}")
            return None
        except Exception as e:
            logger.debug(f"Error running PyMOL for {cif_file.name}: {e}")
            return None
        finally:
            # Cleanup
            if Path(script_file.name).exists():
                Path(script_file.name).unlink()
            if Path(temp_output.name).exists():
                Path(temp_output.name).unlink()
                
    except Exception as e:
        logger.error(f"Error in get_chain_sequence_pymol for {cif_file.name}: {e}")
        return None


def get_chain_sequence(
    cif_file: Path,
    chain_id: str = 'B',
    entity_id: Optional[str] = None,
    timeout: int = DEFAULT_TIMEOUT
) -> Optional[Dict[str, Any]]:
    """
    Get sequence for specified chain (unified interface)
    Uses CIF parsing first, falls back to PyMOL if needed
    Uses caching to avoid repeated parsing
    
    Args:
        cif_file: Path to CIF file
        chain_id: Chain identifier
        entity_id: Optional entity ID (if known)
        timeout: PyMOL timeout in seconds
        
    Returns:
        Dictionary with sequence information or None if failed
    """
    # Check cache
    cache_key = (str(cif_file), chain_id, entity_id)
    if cache_key in _SEQUENCE_CACHE:
        logger.debug(f"Using cached sequence for {cif_file.name} chain {chain_id}")
        return _SEQUENCE_CACHE[cache_key]
    
    # Method 1: Direct CIF parsing
    logger.debug(f"Attempting CIF parse for {cif_file.name} chain {chain_id}")
    if entity_id:
        sequence_info = parse_cif_sequence_by_entity(cif_file, entity_id)
    else:
        sequence_info = parse_cif_sequence(cif_file, chain_id)
    
    if sequence_info:
        logger.debug(f"Successfully parsed CIF file for {cif_file.name}")
        _SEQUENCE_CACHE[cache_key] = sequence_info
        return sequence_info
    
    # Method 2: PyMOL (fallback)
    logger.debug(f"CIF parse failed, attempting PyMOL for {cif_file.name}")
    sequence_info = get_chain_sequence_pymol(cif_file, chain_id, timeout)
    
    if sequence_info:
        logger.debug(f"Successfully extracted sequence using PyMOL for {cif_file.name}")
        _SEQUENCE_CACHE[cache_key] = sequence_info
        return sequence_info
    
    logger.error(f"Failed to extract sequence for {cif_file.name} chain {chain_id}")
    return None

