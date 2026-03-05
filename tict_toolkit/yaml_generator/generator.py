"""
YAML generation module

Generates Boltz2-compatible YAML files from mutation sequences.
"""

import re
import logging
from pathlib import Path
from typing import Dict, List, Optional, Tuple, Any

from tict_toolkit.config import (
    BINDER_TYPE_SMALLMOLECULE,
    BINDER_TYPE_PROTEIN,
    BINDER_TYPE_DNA,
    DEFAULT_TARGET_CHAIN
)

logger = logging.getLogger(__name__)


def detect_chains_in_template(template: str) -> List[str]:
    """
    Detect all protein chain IDs in template
    
    Args:
        template: YAML template content
        
    Returns:
        List of chain IDs
    """
    pattern = re.compile(r'^\s*-?\s*id:\s*([A-Z])\s*$', re.MULTILINE)
    chains = pattern.findall(template)
    unique_chains = list(dict.fromkeys(chains))  # Preserve order, remove duplicates
    return unique_chains


def count_protein_chains(template: str) -> int:
    """
    Count number of protein chains in template
    
    Args:
        template: YAML template content
        
    Returns:
        Number of protein chains
    """
    pattern = re.compile(r'-\s+protein:|protein:', re.IGNORECASE)
    matches = pattern.findall(template)
    return len(matches)


def has_affinity_module(template: str) -> bool:
    """
    Check if template contains affinity module
    
    Args:
        template: YAML template content
        
    Returns:
        True if contains affinity module
    """
    has_properties = 'properties:' in template or 'properties' in template.lower()
    has_affinity = 'affinity:' in template or 'affinity' in template.lower()
    
    if has_properties and has_affinity:
        pattern = re.compile(r'properties:.*?affinity:', re.DOTALL | re.IGNORECASE)
        if pattern.search(template):
            return True
    
    return False


def has_msa_empty(template: str) -> bool:
    """
    Check if template contains msa: empty
    
    Args:
        template: YAML template content
        
    Returns:
        True if contains msa: empty
    """
    pattern = re.compile(r'msa:\s*["\']?empty["\']?', re.IGNORECASE)
    return bool(pattern.search(template))


def has_dna_chain(template: str) -> bool:
    """
    Check if template contains DNA chain
    
    Args:
        template: YAML template content
        
    Returns:
        True if contains DNA chain
    """
    pattern = re.compile(r'-?\s*dna:', re.IGNORECASE)
    return bool(pattern.search(template))


def determine_output_suffix(
    binder_type: str,
    template: str,
    protein_count: int,
    has_affinity: bool,
    has_dna: bool,
    has_msa_empty_chain: bool
) -> str:
    """
    Determine output filename suffix based on binder type and template features
    
    Args:
        binder_type: Binder type
        template: YAML template content
        protein_count: Number of protein chains
        has_affinity: Whether template has affinity module
        has_dna: Whether template has DNA chain
        has_msa_empty_chain: Whether template has msa: empty
        
    Returns:
        Filename suffix string
    """
    if binder_type == BINDER_TYPE_SMALLMOLECULE:
        if has_affinity:
            return ''
        else:
            return '_noligand'
    
    elif binder_type == BINDER_TYPE_PROTEIN:
        if protein_count >= 2:
            return ''
        elif has_msa_empty_chain:
            return '_monomer'
        else:
            return ''
    
    elif binder_type == BINDER_TYPE_DNA:
        if has_dna:
            return ''
        elif has_msa_empty_chain:
            return '_monomer'
        else:
            return ''
    
    else:
        return ''


def generate_yaml(
    template: str,
    mutated_sequence: str,
    residue_number: int,
    target_chain: str = DEFAULT_TARGET_CHAIN,
    residue_chain: Optional[str] = None
) -> Tuple[Optional[str], Optional[str]]:
    """
    Generate YAML content from template
    
    Args:
        template: YAML template content
        mutated_sequence: Mutated sequence to fill
        residue_number: Residue number for constraint
        target_chain: Target chain ID
        residue_chain: Residue chain ID for constraint (default: same as target_chain)
        
    Returns:
        Tuple of (generated YAML content, error message)
    """
    try:
        yaml_content = template
        
        if residue_chain is None:
            residue_chain = target_chain
        
        # Replace sequence field for target chain
        # Try pattern with msa field first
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
        else:
            # Try pattern without msa field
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
            else:
                error_msg = f"Cannot find sequence field for target chain {target_chain}"
                logger.error(error_msg)
                return None, error_msg
        
        # Replace residue number in atom1 constraint
        pattern_residue = re.compile(
            r'(atom1:\s*\[)' + re.escape(residue_chain) + r'(,\s*)\d+(\s*,\s*CA\])'
        )
        yaml_content = pattern_residue.sub(
            lambda m: m.group(1) + residue_chain + m.group(2) + str(residue_number) + m.group(3),
            yaml_content
        )
        
        logger.debug(f"Successfully generated YAML, sequence length: {len(mutated_sequence)}, residue: {residue_number}")
        return yaml_content, None
        
    except Exception as e:
        error_msg = f"Error generating YAML: {e}"
        logger.error(error_msg)
        return None, error_msg


def generate_yaml_from_mutations(
    mutations_csv: Path,
    template_file: Path,
    output_dir: Path,
    binder_type: str = BINDER_TYPE_SMALLMOLECULE,
    target_chain: str = DEFAULT_TARGET_CHAIN,
    residue_chain: Optional[str] = None,
    output_suffix: Optional[str] = None,
    overwrite: bool = False
) -> Tuple[int, int, List[Dict[str, str]]]:
    """
    Generate YAML files from mutations CSV
    
    Args:
        mutations_csv: Path to mutations CSV file
        template_file: Path to YAML template file
        output_dir: Output directory for YAML files
        binder_type: Binder type
        target_chain: Target chain ID
        residue_chain: Residue chain ID for constraint
        output_suffix: Optional output suffix (overrides auto-detection)
        overwrite: Whether to overwrite existing files
        
    Returns:
        Tuple of (success_count, error_count, error_list)
    """
    import csv
    
    # Load template
    with open(template_file, 'r', encoding='utf-8') as f:
        template = f.read()
    
    # Detect template features
    protein_count = count_protein_chains(template)
    has_affinity = has_affinity_module(template)
    has_dna = has_dna_chain(template)
    has_msa_empty_chain = has_msa_empty(template)
    
    # Determine output suffix
    if output_suffix is None:
        output_suffix = determine_output_suffix(
            binder_type, template, protein_count, has_affinity, has_dna, has_msa_empty_chain
        )
    
    # Create output directory
    output_dir.mkdir(parents=True, exist_ok=True)
    
    # Read mutations CSV
    success_count = 0
    error_count = 0
    error_list = []
    
    with open(mutations_csv, 'r', encoding='utf-8') as f:
        reader = csv.DictReader(f)
        
        required_columns = ['mutation_id', 'residue_number', 'mutated_sequence']
        if not all(col in reader.fieldnames for col in required_columns):
            raise ValueError(f"CSV missing required columns: {required_columns}")
        
        for row in reader:
            mutation_id = row['mutation_id']
            residue_number = int(row['residue_number'])
            mutated_sequence = row['mutated_sequence']
            
            # Generate YAML
            yaml_content, error = generate_yaml(
                template, mutated_sequence, residue_number, target_chain, residue_chain
            )
            
            if error:
                error_count += 1
                error_list.append({
                    'mutation_id': mutation_id,
                    'error': error
                })
                continue
            
            # Save YAML file
            filename = f"{mutation_id}{output_suffix}.yaml"
            yaml_path = output_dir / filename
            
            if yaml_path.exists() and not overwrite:
                logger.debug(f"Skipping existing file: {filename}")
                continue
            
            try:
                with open(yaml_path, 'w', encoding='utf-8') as f:
                    f.write(yaml_content)
                success_count += 1
                logger.debug(f"Generated: {filename}")
            except Exception as e:
                error_count += 1
                error_list.append({
                    'mutation_id': mutation_id,
                    'error': f"File write error: {e}"
                })
    
    logger.info(f"Generated {success_count} YAML files, {error_count} errors")
    return success_count, error_count, error_list


