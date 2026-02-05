"""
Unit tests for analysis modules
"""

import unittest
from pathlib import Path
import sys
import tempfile

# Add parent directory to path
sys.path.insert(0, str(Path(__file__).parent.parent))

from tict_toolkit.analysis import interface_residues, proximity_residues, affinity_analysis


class TestInterfaceResidues(unittest.TestCase):
    """Test interface residue analysis functions"""
    
    def test_analyze_interface_residues_empty_dir(self):
        """Test analyzing empty directory"""
        temp_dir = Path(tempfile.mkdtemp())
        try:
            results = interface_residues.analyze_interface_residues(
                input_dir=temp_dir,
                target_chains=['B'],
                max_workers=1
            )
            self.assertEqual(len(results), 0)
        finally:
            import shutil
            shutil.rmtree(temp_dir, ignore_errors=True)


class TestProximityResidues(unittest.TestCase):
    """Test proximity residue analysis functions"""
    
    def test_analyze_proximity_residues_empty_dir(self):
        """Test analyzing empty directory"""
        temp_dir = Path(tempfile.mkdtemp())
        try:
            results = proximity_residues.analyze_proximity_residues(
                input_dir=temp_dir,
                target_chain='B',
                query_chain='A',
                max_workers=1
            )
            self.assertEqual(len(results), 0)
        finally:
            import shutil
            shutil.rmtree(temp_dir, ignore_errors=True)


class TestAffinityAnalysis(unittest.TestCase):
    """Test affinity analysis functions"""
    
    def test_analyze_affinity_results_empty_dir(self):
        """Test analyzing empty directory"""
        temp_dir = Path(tempfile.mkdtemp())
        try:
            import pandas as pd
            df = affinity_analysis.analyze_affinity_results(
                input_dir=temp_dir,
                max_workers=1
            )
            self.assertIsInstance(df, pd.DataFrame)
            self.assertEqual(len(df), 0)
        finally:
            import shutil
            shutil.rmtree(temp_dir, ignore_errors=True)


if __name__ == '__main__':
    unittest.main()

