"""
Analysis module for TICT-binder-Toolkit

Provides functions for interface residue analysis, proximity analysis, and affinity analysis.
"""

from tict_toolkit.analysis.interface_residues import analyze_interface_residues
from tict_toolkit.analysis.proximity_residues import analyze_proximity_residues
from tict_toolkit.analysis.affinity_analysis import analyze_affinity_results

__all__ = [
    'analyze_interface_residues',
    'analyze_proximity_residues',
    'analyze_affinity_results'
]

