"""
Unit tests for YAML generation modules
"""

import unittest
from pathlib import Path
import sys
import tempfile

# Add parent directory to path
sys.path.insert(0, str(Path(__file__).parent.parent))

from tict_toolkit.yaml_generator import generator


class TestYAMLGenerator(unittest.TestCase):
    """Test YAML generation functions"""
    
    def test_detect_chains_in_template(self):
        """Test chain detection in template"""
        template = """
sequences:
  - protein:
      id: A
      sequence: MKLLVVVFCLAVLA
  - protein:
      id: B
      sequence: MKLLVVVFCLAVLA
"""
        chains = generator.detect_chains_in_template(template)
        self.assertIn('A', chains)
        self.assertIn('B', chains)

    def test_count_protein_chains(self):
        """Test protein chain counting"""
        template = """
sequences:
  - protein:
      id: A
  - protein:
      id: B
"""
        count = generator.count_protein_chains(template)
        self.assertEqual(count, 2)
    
    def test_has_affinity_module(self):
        """Test affinity module detection"""
        template_with = """
properties:
  affinity:
    enabled: true
"""
        template_without = """
properties:
  other: value
"""
        self.assertTrue(generator.has_affinity_module(template_with))
        self.assertFalse(generator.has_affinity_module(template_without))
    
    def test_generate_yaml(self):
        """Test YAML generation"""
        template = """
protein:
  - id: B
    sequence: MKLLVVVFCLAVLA
constraints:
  - atom1: [B, 10, CA]
"""
        mutated_sequence = "MKLLVVVFCLGVLA"
        yaml_content, error = generator.generate_yaml(
            template, mutated_sequence, 10, 'B'
        )
        self.assertIsNotNone(yaml_content)
        self.assertIsNone(error)
        self.assertIn(mutated_sequence, yaml_content)


if __name__ == '__main__':
    unittest.main()

