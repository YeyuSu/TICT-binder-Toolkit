"""
Filtering module for TICT-binder-Toolkit

Provides functions to filter binders based on AF3 ipTM or Boltz2 binding probability.
"""

from tict_toolkit.filtering.af3_filter import filter_af3_results
from tict_toolkit.filtering.boltz2_filter import filter_boltz2_results

__all__ = ['filter_af3_results', 'filter_boltz2_results']

