"""
Integration tests for CLI scripts
"""

import unittest
import subprocess
import sys
from pathlib import Path

# Add parent directory to path
sys.path.insert(0, str(Path(__file__).parent.parent))


class TestCLIScripts(unittest.TestCase):
    """Test command-line interface scripts"""
    
    def test_filter_binders_help(self):
        """Test filter_binders.py --help"""
        script_path = Path(__file__).parent.parent / "scripts" / "filter_binders.py"
        result = subprocess.run(
            [sys.executable, str(script_path), "--help"],
            capture_output=True,
            text=True,
            timeout=10
        )
        self.assertEqual(result.returncode, 0)
        self.assertIn("Filter binders", result.stdout)
    
    def test_analyze_residues_help(self):
        """Test analyze_residues.py --help"""
        script_path = Path(__file__).parent.parent / "scripts" / "analyze_residues.py"
        result = subprocess.run(
            [sys.executable, str(script_path), "--help"],
            capture_output=True,
            text=True,
            timeout=10
        )
        self.assertEqual(result.returncode, 0)
        self.assertIn("Analyze", result.stdout)
    
    def test_generate_mutations_help(self):
        """Test generate_mutations.py --help"""
        script_path = Path(__file__).parent.parent / "scripts" / "generate_mutations.py"
        result = subprocess.run(
            [sys.executable, str(script_path), "--help"],
            capture_output=True,
            text=True,
            timeout=10
        )
        self.assertEqual(result.returncode, 0)
        self.assertIn("Generate mutation", result.stdout)
    
    def test_generate_yaml_help(self):
        """Test generate_yaml.py --help"""
        script_path = Path(__file__).parent.parent / "scripts" / "generate_yaml.py"
        result = subprocess.run(
            [sys.executable, str(script_path), "--help"],
            capture_output=True,
            text=True,
            timeout=10
        )
        self.assertEqual(result.returncode, 0)
        self.assertIn("Generate YAML", result.stdout)
    
    def test_analyze_results_help(self):
        """Test analyze_results.py --help"""
        script_path = Path(__file__).parent.parent / "scripts" / "analyze_results.py"
        result = subprocess.run(
            [sys.executable, str(script_path), "--help"],
            capture_output=True,
            text=True,
            timeout=10
        )
        self.assertEqual(result.returncode, 0)
        self.assertIn("Analyze", result.stdout)


if __name__ == '__main__':
    unittest.main()

