"""
Unit tests for config module
"""

import unittest
from pathlib import Path
import sys

# Add parent directory to path
sys.path.insert(0, str(Path(__file__).parent.parent))

from tict_toolkit import config


class TestConfig(unittest.TestCase):
    """Test configuration constants and functions"""
    
    def test_version(self):
        """Test version is defined"""
        from tict_toolkit import __version__
        self.assertIsNotNone(__version__)
        self.assertIsInstance(__version__, str)
    
    def test_default_thresholds(self):
        """Test default thresholds are defined"""
        self.assertEqual(config.DEFAULT_AF3_IPTM_THRESHOLD, 0.75)
        self.assertEqual(config.DEFAULT_BOLTZ2_BINDING_PROB_THRESHOLD, 0.5)
    
    def test_default_cutoffs(self):
        """Test default cutoffs are defined"""
        self.assertEqual(config.DEFAULT_PROXIMITY_CUTOFF, 5.0)
        self.assertEqual(config.DEFAULT_INTERFACE_DASA_CUTOFF, 1.0)
    
    def test_amino_acid_mappings(self):
        """Test amino acid mappings"""
        self.assertEqual(config.AMINO_ACIDS_THREE_TO_ONE['GLY'], 'G')
        self.assertEqual(config.AMINO_ACIDS_ONE_TO_THREE['G'], 'GLY')
        self.assertEqual(len(config.AMINO_ACIDS_THREE_TO_ONE), 20)
        self.assertEqual(len(config.AMINO_ACIDS_ONE_TO_THREE), 20)
    
    def test_binder_types(self):
        """Test binder type constants"""
        self.assertIn(config.BINDER_TYPE_PROTEIN, config.VALID_BINDER_TYPES)
        self.assertIn(config.BINDER_TYPE_SMALLMOLECULE, config.VALID_BINDER_TYPES)
        self.assertIn(config.BINDER_TYPE_DNA, config.VALID_BINDER_TYPES)
    
    def test_default_target_chain(self):
        """Test default target chain"""
        self.assertEqual(config.DEFAULT_TARGET_CHAIN, 'B')
    
    def test_paths(self):
        """Test path constants"""
        self.assertTrue(config.PACKAGE_ROOT.exists())
        self.assertTrue(config.DATA_DIR.exists() or config.DATA_DIR.parent.exists())
        self.assertTrue(config.TEMPLATES_DIR.exists() or config.TEMPLATES_DIR.parent.exists())


if __name__ == '__main__':
    unittest.main()

