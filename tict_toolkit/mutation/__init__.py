"""
Mutation generation module for TICT-binder-Toolkit

Provides functions to generate mutation sequences from interface residue analysis.
"""

from tict_toolkit.mutation.generator import generate_mutations
from tict_toolkit.mutation.sequence_parser import parse_cif_sequence

__all__ = ['generate_mutations', 'parse_cif_sequence']

