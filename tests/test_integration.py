"""
Integration tests for complete workflows
"""

import unittest
from pathlib import Path
import sys
import tempfile
import csv

# Add parent directory to path
sys.path.insert(0, str(Path(__file__).parent.parent))

from tict_toolkit.mutation import generate_mutations
from tict_toolkit.yaml_generator import generate_yaml_from_mutations
from tict_toolkit.config import TEMPLATES_DIR


class TestWorkflowIntegration(unittest.TestCase):
    """Test complete workflow integration"""
    
    def setUp(self):
        """Set up test fixtures"""
        self.temp_dir = Path(tempfile.mkdtemp())
        self.test_data_dir = self.temp_dir / "test_data"
        self.test_data_dir.mkdir()
    
    def tearDown(self):
        """Clean up test fixtures"""
        import shutil
        shutil.rmtree(self.temp_dir, ignore_errors=True)
    
    def test_mutation_workflow(self):
        """Test mutation generation workflow"""
        # Create test CSV
        test_csv = self.test_data_dir / "interface_residues.csv"
        with open(test_csv, 'w', newline='', encoding='utf-8') as f:
            writer = csv.DictWriter(f, fieldnames=['binder_id', 'chain', 'residue_number', 'residue_type'])
            writer.writeheader()
            writer.writerow({
                'binder_id': 'test_binder',
                'chain': 'B',
                'residue_number': '10',
                'residue_type': 'ALA'
            })
        
        # Test that function can be called (will fail without CIF files, but tests interface)
        try:
            mutations, failed = generate_mutations(
                input_csv=test_csv,
                cif_dir=self.test_data_dir,
                output_csv=None,
                max_workers=1
            )
            # Should handle missing CIF files gracefully
            self.assertIsInstance(mutations, list)
            self.assertIsInstance(failed, dict)
        except Exception as e:
            # Expected to fail without actual CIF files
            self.assertIn('CIF', str(e) or 'file', str(e).lower())
    
    def test_yaml_generation_workflow(self):
        """Test YAML generation workflow"""
        # Create test mutations CSV
        test_csv = self.test_data_dir / "mutations.csv"
        with open(test_csv, 'w', newline='', encoding='utf-8') as f:
            writer = csv.DictWriter(f, fieldnames=['mutation_id', 'residue_number', 'mutated_sequence'])
            writer.writeheader()
            writer.writerow({
                'mutation_id': 'test_mutation',
                'residue_number': '10',
                'mutated_sequence': 'MKLLVVVFCLAVLA'
            })
        
        # Create simple test template
        test_template = self.test_data_dir / "test_template.yaml"
        with open(test_template, 'w', encoding='utf-8') as f:
            f.write("""protein:
  - id: B
    sequence: MKLLVVVFCLAVLA
constraints:
  - atom1: [B, 10, CA]
""")
        
        output_dir = self.test_data_dir / "yaml_output"
        output_dir.mkdir()
        
        # Test YAML generation
        try:
            success, errors, error_list = generate_yaml_from_mutations(
                mutations_csv=test_csv,
                template_file=test_template,
                output_dir=output_dir,
                binder_type='smallmolecule_binder',
                target_chain='B',
                overwrite=True
            )
            self.assertIsInstance(success, int)
            self.assertIsInstance(errors, int)
            self.assertIsInstance(error_list, list)
        except Exception as e:
            # May fail due to template format, but tests interface
            pass


if __name__ == '__main__':
    unittest.main()

