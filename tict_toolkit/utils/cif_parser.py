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
            return _parse_chain_fallback(lines, chain_id, cif_file)
        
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
            return _parse_chain_fallback(lines, chain_id, cif_file)
        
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


def _sequence_from_residues(residues: List[Tuple[int, str]], chain_id: str, method: str) -> Optional[Dict[str, Any]]:
    if not residues:
        return None
    ordered = sorted(residues, key=lambda item: item[0])
    sequence = ""
    residue_numbers = []
    for num, mon_id in ordered:
        sequence += AMINO_ACIDS_THREE_TO_ONE.get(mon_id, "X")
        residue_numbers.append(num)
    return {
        "sequence": sequence,
        "residue_numbers": residue_numbers,
        "chain_id": chain_id,
        "method": method,
    }


def _iter_cif_loops(lines: List[str]):
    index = 0
    while index < len(lines):
        if lines[index].strip() != "loop_":
            index += 1
            continue
        index += 1
        tags = []
        while index < len(lines) and lines[index].strip().startswith("_"):
            tags.append(lines[index].strip().split()[0])
            index += 1
        rows = []
        while index < len(lines):
            stripped = lines[index].strip()
            if not stripped or stripped == "#" or stripped == "loop_" or stripped.startswith("_"):
                break
            if stripped.startswith(";"):
                index += 1
                continue
            rows.append(stripped.split())
            index += 1
        yield tags, rows


def _parse_chain_fallback(lines: List[str], chain_id: str, cif_file: Path) -> Optional[Dict[str, Any]]:
    """Read a chain when the narrow entity_poly_seq layout is absent."""
    from_poly = _sequence_from_poly_loops(lines, chain_id)
    if from_poly:
        return from_poly
    from_atoms = _sequence_from_atom_site(lines, chain_id)
    if from_atoms:
        logger.debug(f"Parsed chain {chain_id} from atom_site in {cif_file.name}")
        return from_atoms
    return None


def _sequence_from_poly_loops(lines: List[str], chain_id: str) -> Optional[Dict[str, Any]]:
    entity_id = None
    for tags, rows in _iter_cif_loops(lines):
        if not tags or not tags[0].startswith("_entity_poly."):
            continue
        names = [tag.split(".", 1)[1] for tag in tags]
        if "entity_id" not in names or "pdbx_strand_id" not in names:
            continue
        entity_col = names.index("entity_id")
        strand_col = names.index("pdbx_strand_id")
        for row in rows:
            if max(entity_col, strand_col) >= len(row):
                continue
            strands = row[strand_col].strip("'\"").split(",")
            if chain_id in strands:
                entity_id = row[entity_col]
                break
        if entity_id:
            break
    if not entity_id:
        return None
    residues = []
    for tags, rows in _iter_cif_loops(lines):
        if not tags or not tags[0].startswith("_entity_poly_seq."):
            continue
        names = [tag.split(".", 1)[1] for tag in tags]
        needed = ("entity_id", "num", "mon_id")
        if not all(name in names for name in needed):
            continue
        entity_col = names.index("entity_id")
        num_col = names.index("num")
        mon_col = names.index("mon_id")
        for row in rows:
            if max(entity_col, num_col, mon_col) >= len(row):
                continue
            if row[entity_col] != entity_id:
                continue
            try:
                residues.append((int(row[num_col]), row[mon_col]))
            except ValueError:
                continue
    return _sequence_from_residues(residues, chain_id, "entity_poly_loop")


def _sequence_from_atom_site(lines: List[str], chain_id: str) -> Optional[Dict[str, Any]]:
    residues = {}
    for tags, rows in _iter_cif_loops(lines):
        if not tags or not tags[0].startswith("_atom_site."):
            continue
        names = [tag.split(".", 1)[1] for tag in tags]
        chain_col = _first_present(names, ("label_asym_id", "auth_asym_id"))
        seq_col = _first_present(names, ("label_seq_id", "auth_seq_id"))
        comp_col = _first_present(names, ("label_comp_id", "auth_comp_id"))
        if chain_col is None or seq_col is None or comp_col is None:
            continue
        for row in rows:
            if max(chain_col, seq_col, comp_col) >= len(row):
                continue
            if row[chain_col].strip("'\"") != chain_id:
                continue
            if row[seq_col] in (".", "?"):
                continue
            try:
                seq_id = int(row[seq_col])
            except ValueError:
                continue
            residues.setdefault(seq_id, row[comp_col])
    return _sequence_from_residues(list(residues.items()), chain_id, "atom_site")


def _first_present(names: List[str], options: Tuple[str, ...]) -> Optional[int]:
    for option in options:
        if option in names:
            return names.index(option)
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

