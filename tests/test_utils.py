"""
Unit tests for utility modules
"""

import unittest
from pathlib import Path
import sys
import tempfile
import os

# Add parent directory to path
sys.path.insert(0, str(Path(__file__).parent.parent))

from tict_toolkit.utils import file_utils, cif_parser


class TestFileUtils(unittest.TestCase):
    """Test file utility functions"""
    
    def setUp(self):
        """Set up test fixtures"""
        self.temp_dir = Path(tempfile.mkdtemp())
        # Create test files
        (self.temp_dir / "test1.cif").touch()
        (self.temp_dir / "test2_model_0.cif").touch()
        (self.temp_dir / "subdir").mkdir()
        (self.temp_dir / "subdir" / "test3_model.cif").touch()
    
    def tearDown(self):
        """Clean up test fixtures"""
        import shutil
        shutil.rmtree(self.temp_dir, ignore_errors=True)
    
    def test_find_cif_files(self):
        """Test finding CIF files"""
        files = file_utils.find_cif_files(self.temp_dir, pattern="*.cif", recursive=False)
        self.assertGreaterEqual(len(files), 2)
        
        files_recursive = file_utils.find_cif_files(self.temp_dir, pattern="*.cif", recursive=True)
        self.assertGreaterEqual(len(files_recursive), 3)
    
    def test_validate_csv_format(self):
        """Test CSV format validation"""
        import csv
        
        # Create valid CSV
        valid_csv = self.temp_dir / "valid.csv"
        with open(valid_csv, 'w', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=['col1', 'col2', 'col3'])
            writer.writeheader()
            writer.writerow({'col1': '1', 'col2': '2', 'col3': '3'})
        
        is_valid, error = file_utils.validate_csv_format(valid_csv, {'col1', 'col2'})
        self.assertTrue(is_valid)
        self.assertIsNone(error)
        
        # Test invalid CSV
        invalid_csv = self.temp_dir / "invalid.csv"
        with open(invalid_csv, 'w', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=['col1'])
            writer.writeheader()
        
        is_valid, error = file_utils.validate_csv_format(invalid_csv, {'col1', 'col2'})
        self.assertFalse(is_valid)
        self.assertIsNotNone(error)


class TestCIFParser(unittest.TestCase):
    """Test CIF parser functions"""
    
    def test_parse_cif_file_nonexistent(self):
        """Test parsing non-existent file"""
        result = cif_parser.parse_cif_file(Path("nonexistent.cif"))
        self.assertIsNone(result)


if __name__ == '__main__':
    unittest.main()

