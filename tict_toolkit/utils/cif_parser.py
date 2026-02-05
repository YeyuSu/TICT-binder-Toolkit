"""
CIF file parsing utilities
"""

import logging
from pathlib import Path
from typing import Dict, List, Optional, Any, Tuple

from tict_toolkit.config import AMINO_ACIDS_THREE_TO_ONE

logger = logging.getLogger(__name__)


def parse_cif_sequence(cif_file: Path, chain_id: str = 'B') -> Optional[Dict[str, Any]]:
    """
    Parse sequence from CIF file for specified chain
    
    Args:
        cif_file: Path to CIF file
        chain_id: Chain identifier
        
    Returns:
        Dictionary with sequence information or None if failed
    """
    try:
        with open(cif_file, 'r', encoding='utf-8') as f:
            lines = f.readlines()
        
        # Step 1: Find entity_id for chain_id from _entity_poly
        entity_id = None
        in_entity_poly = False
        
        for line in lines:
            line_stripped = line.strip()
            
            if line_stripped.startswith('_entity_poly.'):
                in_entity_poly = True
                continue
            
            if in_entity_poly:
                if line_stripped.startswith('#') or (line_stripped.startswith('_') and not line_stripped.startswith('_entity_poly')):
                    break
                
                if line_stripped and not line_stripped.startswith('loop_') and not line_stripped.startswith('_'):
                    parts = line_stripped.split()
                    if len(parts) >= 2:
                        ent_id = parts[0]
                        strand_id = parts[1]
                        if strand_id == chain_id:
                            entity_id = ent_id
                            break
        
        if not entity_id:
            logger.debug(f"Could not find entity_id for chain {chain_id} in {cif_file.name}")
            return None
        
        logger.debug(f"Found entity_id {entity_id} for chain {chain_id}")
        
        # Step 2: Extract sequence from _entity_poly_seq
        sequence_data = []
        in_poly_seq = False
        
        for line in lines:
            line_stripped = line.strip()
            
            if line_stripped.startswith('_entity_poly_seq.'):
                in_poly_seq = True
                continue
            
            if in_poly_seq:
                if line_stripped.startswith('#') or (line_stripped.startswith('_') and not line_stripped.startswith('_entity_poly_seq')):
                    break
                
                if line_stripped and not line_stripped.startswith('loop_') and not line_stripped.startswith('_'):
                    parts = line_stripped.split()
                    if len(parts) >= 4:
                        ent_id = parts[0]
                        hetero = parts[1]
                        mon_id = parts[2]
                        num_str = parts[3]
                        
                        if ent_id == entity_id:
                            try:
                                num = int(num_str)
                                sequence_data.append((num, mon_id))
                            except ValueError:
                                continue
        
        if not sequence_data:
            logger.debug(f"No sequence data found for entity_id {entity_id} in {cif_file.name}")
            return None
        
        # Step 3: Sort and build sequence
        sequence_data.sort(key=lambda x: x[0])
        
        sequence = ""
        residue_numbers = []
        for num, mon_id in sequence_data:
            single_letter = AMINO_ACIDS_THREE_TO_ONE.get(mon_id, 'X')
            sequence += single_letter
            residue_numbers.append(num)
        
        logger.debug(f"Successfully parsed sequence for chain {chain_id}: {len(sequence)} residues")
        
        return {
            'sequence': sequence,
            'residue_numbers': residue_numbers,
            'chain_id': chain_id,
            'method': 'cif_parse'
        }
        
    except Exception as e:
        logger.error(f"Error parsing CIF file {cif_file.name}: {e}")
        return None


def parse_cif_sequence_by_entity(cif_file: Path, entity_id: str = '1') -> Optional[Dict[str, Any]]:
    """
    Parse sequence from CIF file by entity_id
    
    Args:
        cif_file: Path to CIF file
        entity_id: Entity identifier
        
    Returns:
        Dictionary with sequence information or None if failed
    """
    try:
        with open(cif_file, 'r', encoding='utf-8') as f:
            lines = f.readlines()
        
        sequence_data = []
        in_poly_seq = False
        
        for line in lines:
            line_stripped = line.strip()
            
            if line_stripped.startswith('_entity_poly_seq.'):
                in_poly_seq = True
                continue
            
            if in_poly_seq:
                if line_stripped.startswith('#') or (line_stripped.startswith('_') and not line_stripped.startswith('_entity_poly_seq')):
                    break
                
                if line_stripped and not line_stripped.startswith('loop_') and not line_stripped.startswith('_'):
                    parts = line_stripped.split()
                    if len(parts) >= 4:
                        ent_id = parts[0]
                        hetero = parts[1]
                        mon_id = parts[2]
                        num_str = parts[3]
                        
                        if ent_id == entity_id:
                            try:
                                num = int(num_str)
                                sequence_data.append((num, mon_id))
                            except ValueError:
                                continue
        
        if not sequence_data:
            logger.debug(f"No sequence data found for entity_id {entity_id} in {cif_file.name}")
            return None
        
        sequence_data.sort(key=lambda x: x[0])
        
        sequence = ""
        residue_numbers = []
        for num, mon_id in sequence_data:
            single_letter = AMINO_ACIDS_THREE_TO_ONE.get(mon_id, 'X')
            sequence += single_letter
            residue_numbers.append(num)
        
        return {
            'sequence': sequence,
            'residue_numbers': residue_numbers,
            'entity_id': entity_id,
            'method': 'cif_parse'
        }
        
    except Exception as e:
        logger.error(f"Error parsing CIF file {cif_file.name}: {e}")
        return None


def parse_cif_file(cif_file: Path) -> Optional[Dict[str, Any]]:
    """
    Parse basic information from CIF file
    
    Args:
        cif_file: Path to CIF file
        
    Returns:
        Dictionary with basic CIF information or None if failed
    """
    try:
        with open(cif_file, 'r', encoding='utf-8') as f:
            lines = f.readlines()
        
        # Extract basic information
        info = {
            'file_path': str(cif_file),
            'file_name': cif_file.name,
            'chains': [],
            'entities': []
        }
        
        # Find chains and entities
        in_entity_poly = False
        for line in lines:
            line_stripped = line.strip()
            
            if line_stripped.startswith('_entity_poly.'):
                in_entity_poly = True
                continue
            
            if in_entity_poly:
                if line_stripped.startswith('#') or (line_stripped.startswith('_') and not line_stripped.startswith('_entity_poly')):
                    break
                
                if line_stripped and not line_stripped.startswith('loop_') and not line_stripped.startswith('_'):
                    parts = line_stripped.split()
                    if len(parts) >= 2:
                        ent_id = parts[0]
                        strand_id = parts[1]
                        if ent_id not in info['entities']:
                            info['entities'].append(ent_id)
                        if strand_id not in info['chains']:
                            info['chains'].append(strand_id)
        
        return info
        
    except Exception as e:
        logger.error(f"Error parsing CIF file {cif_file.name}: {e}")
        return None

