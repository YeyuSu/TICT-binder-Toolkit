"""
Configuration management for TICT-binder-Toolkit
"""

import os
from pathlib import Path
from typing import Optional

# Default thresholds
DEFAULT_AF3_IPTM_THRESHOLD = 0.75
DEFAULT_BOLTZ2_BINDING_PROB_THRESHOLD = 0.5

# Default cutoff distances (in Angstroms)
DEFAULT_PROXIMITY_CUTOFF = 5.0
DEFAULT_INTERFACE_DASA_CUTOFF = 1.0

# Default mutation target
DEFAULT_MUTATION_TARGET = 'G'  # Glycine

# Default chain settings
DEFAULT_TARGET_CHAIN = 'B'  # Default target chain for YAML generation

# Default paths
PACKAGE_ROOT = Path(__file__).parent.parent
DATA_DIR = PACKAGE_ROOT / 'data'
TEMPLATES_DIR = PACKAGE_ROOT / 'templates'
DEFAULT_PAPDL_PKL = DATA_DIR / 'PAPDL.pkl'

# Amino acid mappings
AMINO_ACIDS_THREE_TO_ONE = {
    'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C',
    'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
    'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P',
    'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V'
}

AMINO_ACIDS_ONE_TO_THREE = {v: k for k, v in AMINO_ACIDS_THREE_TO_ONE.items()}

# Binder types
BINDER_TYPE_PROTEIN = 'protein_binder'
BINDER_TYPE_SMALLMOLECULE = 'smallmolecule_binder'
BINDER_TYPE_DNA = 'dna_binder'

VALID_BINDER_TYPES = [
    BINDER_TYPE_PROTEIN,
    BINDER_TYPE_SMALLMOLECULE,
    BINDER_TYPE_DNA
]

# Default parallel processing
DEFAULT_MAX_WORKERS = 48
DEFAULT_TIMEOUT = 300  # seconds

def get_papdl_path() -> Path:
    """Get the path to PAPDL.pkl file"""
    if DEFAULT_PAPDL_PKL.exists():
        return DEFAULT_PAPDL_PKL
    raise FileNotFoundError(f"PAPDL.pkl not found at {DEFAULT_PAPDL_PKL}")

def get_template_path(binder_type: str) -> Optional[Path]:
    """Get the path to YAML template for given binder type"""
    template_name = f"{binder_type}.yaml"
    template_path = TEMPLATES_DIR / template_name
    if template_path.exists():
        return template_path
    return None

