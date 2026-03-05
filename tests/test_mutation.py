"""
Unit tests for mutation generation modules
"""

import unittest
from pathlib import Path
import sys
import tempfile
import csv

# Add parent directory to path
sys.path.insert(0, str(Path(__file__).parent.parent))

from tict_toolkit.mutation import generator, sequence_parser


class TestMutationGenerator(unittest.TestCase):
    """Test mutation generation functions"""
    
    def setUp(self):
        """Set up test fixtures"""
        self.temp_dir = Path(tempfile.mkdtemp())
    
    def tearDown(self):
        """Clean up test fixtures"""
        import shutil
        shutil.rmtree(self.temp_dir, ignore_errors=True)
    
    def test_validate_residue_in_sequence(self):
        """Test residue validation"""
        sequence_info = {
            'sequence': 'MKLLVVVFCLAVLA',
            'residue_numbers': [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14]
        }
        
        # Valid residue: position 10 in sequence 'MKLLVVVFCLAVLA' is 'L' (LEU)
        is_valid, error = generator.validate_residue_in_sequence(
            10, 'LEU', sequence_info
        )
        self.assertTrue(is_valid)
        self.assertIsNone(error)
        
        # Invalid residue number
        is_valid, error = generator.validate_residue_in_sequence(
            100, 'ALA', sequence_info
        )
        self.assertFalse(is_valid)
        self.assertIsNotNone(error)
    
    def test_generate_single_mutations(self):
        """Test generating single mutations"""
        sequence_info = {
            'sequence': 'MKLLVVVFCLAVLA',
            'residue_numbers': [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14]
        }
        
        interface_residues = [(10, 'LEU'), (11, 'ALA')]
        mutations = generator.generate_single_mutations(
            'test_binder', 'B', interface_residues, sequence_info
        )
        
        self.assertEqual(len(mutations), 2)
        self.assertEqual(mutations[0]['residue_number'], 10)
        self.assertEqual(mutations[0]['mutated_to'], 'GLY')
        self.assertEqual(mutations[0]['mutated_sequence'][9], 'G')  # 0-based index


if __name__ == '__main__':
    unittest.main()

