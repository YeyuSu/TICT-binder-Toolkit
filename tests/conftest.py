"""
Pytest configuration and fixtures
"""

import pytest
import tempfile
from pathlib import Path
import sys

# Add parent directory to path
sys.path.insert(0, str(Path(__file__).parent.parent))


@pytest.fixture
def temp_dir():
    """Create a temporary directory for testing"""
    temp_path = Path(tempfile.mkdtemp())
    yield temp_path
    import shutil
    shutil.rmtree(temp_path, ignore_errors=True)


@pytest.fixture
def sample_cif_content():
    """Sample CIF file content for testing"""
    return """
data_test
#
_entity_poly.entity_id   1
_entity_poly.type        'polypeptide(L)'
_entity_poly.pdbx_strand_id   A
#
_entity_poly_seq.entity_id   1
_entity_poly_seq.hetero       .
_entity_poly_seq.mon_id       MET
_entity_poly_seq.num          1
_entity_poly_seq.entity_id   1
_entity_poly_seq.hetero       .
_entity_poly_seq.mon_id       LYS
_entity_poly_seq.num          2
"""


@pytest.fixture
def sample_interface_csv():
    """Sample interface residues CSV content"""
    return """binder_id,chain,residue_number,residue_type,dASA
test_binder1,B,10,ALA,5.2
test_binder1,B,11,LEU,3.8
test_binder2,B,20,GLY,2.1
"""


@pytest.fixture
def sample_mutations_csv():
    """Sample mutations CSV content"""
    return """mutation_id,binder_id,chain,original_residue_type,residue_number,mutated_to,mutated_sequence
test_binder1_ALA10G,test_binder1,B,ALA,10,GLY,MKLLVVVFCLGVLA
"""

