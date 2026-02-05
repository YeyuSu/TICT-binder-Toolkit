"""
Unit tests for filtering modules
"""

import unittest
from pathlib import Path
import sys
import tempfile
import json

# Add parent directory to path
sys.path.insert(0, str(Path(__file__).parent.parent))

from tict_toolkit.filtering import af3_filter, boltz2_filter


class TestAF3Filter(unittest.TestCase):
    """Test AF3 filtering functions"""
    
    def setUp(self):
        """Set up test fixtures"""
        self.temp_dir = Path(tempfile.mkdtemp())
        # Create test JSON structure
        test_dir = self.temp_dir / "binder1" / "seed-1_sample-0"
        test_dir.mkdir(parents=True)
        
        test_json = test_dir / "summary_confidences.json"
        with open(test_json, 'w') as f:
            json.dump({'iptm': 0.8, 'ptm': 0.85}, f)
    
    def tearDown(self):
        """Clean up test fixtures"""
        import shutil
        shutil.rmtree(self.temp_dir, ignore_errors=True)
    
    def test_extract_id_from_path(self):
        """Test ID extraction from path"""
        test_path = str(self.temp_dir / "binder1" / "seed-1_sample-0" / "summary_confidences.json")
        binder_id, error = af3_filter.extract_id_from_path(test_path)
        self.assertEqual(binder_id, "binder1")
        self.assertIsNone(error)
    
    def test_parse_single_af3_file(self):
        """Test parsing single AF3 file"""
        test_path = str(self.temp_dir / "binder1" / "seed-1_sample-0" / "summary_confidences.json")
        result = af3_filter.parse_single_af3_file(("binder1", test_path))
        self.assertEqual(result['status'], 'success')
        self.assertEqual(result['binder_id'], 'binder1')
        self.assertEqual(result['iptm'], 0.8)


class TestBoltz2Filter(unittest.TestCase):
    """Test Boltz2 filtering functions"""
    
    def setUp(self):
        """Set up test fixtures"""
        self.temp_dir = Path(tempfile.mkdtemp())
        test_json = self.temp_dir / "affinity_binder1.json"
        with open(test_json, 'w') as f:
            json.dump({'affinity_probability_binary': 0.6}, f)
    
    def tearDown(self):
        """Clean up test fixtures"""
        import shutil
        shutil.rmtree(self.temp_dir, ignore_errors=True)
    
    def test_parse_single_boltz2_file(self):
        """Test parsing single Boltz2 file"""
        test_path = str(self.temp_dir / "affinity_binder1.json")
        result = boltz2_filter.parse_single_boltz2_file(("binder1", test_path))
        self.assertEqual(result['status'], 'success')
        self.assertEqual(result['binder_id'], 'binder1')
        self.assertEqual(result['binding_probability_binary'], 0.6)


if __name__ == '__main__':
    unittest.main()

