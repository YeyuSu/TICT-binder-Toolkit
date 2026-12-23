"""Contract tests for site ids, the covalent YAML, and Pareto selection."""

import json
import shutil
import numpy as np
import sys
import tempfile
import unittest
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent.parent))

from tict_toolkit.analysis.interface_residues import interface_comparison_chains
from tict_toolkit.mutation import generate_mutations
from tict_toolkit.pipeline import (
    AF3_VERSION,
    ligand_chain_id,
    load_chains,
    partner_sequences,
    render_af3_job,
    render_covalent_template,
    sequence_index,
)
from tict_toolkit.utils.cif_parser import parse_cif_sequence
from tict_toolkit.scoring.unified_analysis_runner import find_json_files, find_valid_folders, list_model_cifs
from tict_toolkit.scoring.join_metrics import join_af3_runs
from tict_toolkit.scoring.weighted_sigmoid import WEIGHTS, score_frame
from tict_toolkit.utils.file_utils import structure_id_from_path
from tict_toolkit.yaml_generator import generate_yaml_from_mutations


def np_allclose_weights():
    return bool(np.allclose(WEIGHTS, np.full(6, 1.0 / 6.0)))


ROOT = Path(__file__).parent.parent
EXAMPLE = ROOT / "examples" / "input"


class TestAf3Template(unittest.TestCase):
    def test_job_keeps_userccd_and_sets_the_site(self):
        self.assertEqual(AF3_VERSION, "3.0.1")
        template = ROOT / "templates" / "template_PAPdscan.json"
        original = json.loads(template.read_text(encoding="utf-8"))
        job = json.loads(render_af3_job(template, "MKLLVVVFCGAVLA", 10, "example_model_0_LEU10G", "B"))
        self.assertEqual(job["userCCD"], original["userCCD"])
        self.assertEqual(job["sequences"][1]["ligand"]["ccdCodes"], ["PAPDGLY"])
        self.assertEqual(job["sequences"][0]["protein"]["sequence"], "MKLLVVVFCGAVLA")
        self.assertEqual(job["bondedAtomPairs"][0][0], ["B", 10, "CA"])
        self.assertEqual(job["bondedAtomPairs"][0][1], ["C", 1, "C13"])
        self.assertEqual(job["name"], "example_model_0_LEU10G")
        complex_job = json.loads(render_af3_job(
            template, "MKLLVVVFCGAVLA", 10, "example_model_0_LEU10G", "B",
            partners=[{"id": "A", "sequence": "MAG"}],
        ))
        self.assertEqual(complex_job["userCCD"], original["userCCD"])
        self.assertEqual(complex_job["sequences"][0]["protein"]["id"], "A")
        self.assertEqual(complex_job["sequences"][0]["protein"]["sequence"], "MAG")
        self.assertEqual(complex_job["sequences"][1]["protein"]["sequence"], "MKLLVVVFCGAVLA")
        self.assertEqual(complex_job["bondedAtomPairs"][0][0], ["B", 10, "CA"])


class TestScorePredictions(unittest.TestCase):
    def test_existing_tables_are_not_recomputed(self):
        work = Path(tempfile.mkdtemp())
        try:
            columns = "folder_name,avg_sasa,avg_rmsd,dihedral1_mean_final\n"
            (work / "complex").mkdir()
            (work / "monomer").mkdir()
            (work / "complex" / "combined_analysis_results.csv").write_text(
                columns + "site1,40,0.8,10\n", encoding="utf-8")
            (work / "monomer" / "combined_analysis_results.csv").write_text(
                columns + "site1,120,3,20\n", encoding="utf-8")
            out = work / "sites.csv"
            result = __import__("subprocess").run(
                [sys.executable, str(ROOT / "scripts" / "score_predictions.py"),
                 "--complex-dir", str(work / "complex"),
                 "--monomer-dir", str(work / "monomer"),
                 "--n", "1", "--output", str(out), "--binder-chain", "B"],
                capture_output=True, text=True, cwd=ROOT,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            text = out.read_text(encoding="utf-8")
            self.assertIn("site1:B", text)
            self.assertIn("True", text)
        finally:
            shutil.rmtree(work, ignore_errors=True)


class TestUserEntry(unittest.TestCase):
    def test_missing_pymol_does_not_use_the_example_table(self):
        script = ROOT / "scripts" / "propose_sites.py"
        work = Path(tempfile.mkdtemp())
        try:
            result = __import__("subprocess").run(
                [sys.executable, str(script), str(EXAMPLE / "17_100_6m3myellow_model.cif"),
                 str(EXAMPLE / "chains.yaml"), "--output-dir", str(work)],
                capture_output=True, text=True, cwd=ROOT,
                env={**__import__("os").environ, "PATH": "/usr/bin:/bin"},
            )
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("PyMOL", result.stderr + result.stdout)
            self.assertFalse((work / "mutations.csv").exists())
        finally:
            shutil.rmtree(work, ignore_errors=True)


class TestStructureId(unittest.TestCase):
    def test_stem_is_kept(self):
        self.assertEqual(structure_id_from_path(Path("design_model_0.cif")), "design_model_0")


class TestProposeExample(unittest.TestCase):
    def test_example_cif_has_coordinates_and_chain_roles(self):
        cif = EXAMPLE / "17_100_6m3myellow_model.cif"
        text = cif.read_text(encoding="utf-8")
        self.assertIn("\nATOM ", text)
        chains = load_chains(EXAMPLE / "chains.yaml")
        binder = parse_cif_sequence(cif, chains["binder_chain"])
        partner = parse_cif_sequence(cif, chains["partner_chains"])
        self.assertEqual(len(binder["sequence"]), 100)
        self.assertEqual(len(partner["sequence"]), 138)
        self.assertEqual(partner_sequences(cif, chains), [{"id": "A", "sequence": partner["sequence"]}])
        citation = (ROOT / "CITATION.cff").read_text(encoding="utf-8")
        self.assertIn("De novo design of target-activated fluorogenic proteins with an expanded amino acid alphabet", citation)
        self.assertIn('doi: "10.64898/2026.12.19.775462"', citation)
        self.assertIn("family-names:", citation)

    def test_example_mutation_and_yaml_share_the_site(self):
        work = Path(tempfile.mkdtemp())
        try:
            chains = load_chains(EXAMPLE / "chains.yaml")
            self.assertEqual(chains["structure_id"], "17_100_6m3myellow_model")
            self.assertEqual(chains["binder_chain"], "B")
            self.assertEqual(chains["partner_chains"], "A")
            candidates = work / "candidates.csv"
            candidates.write_text(
                "binder_id,chain,residue_number,residue_type,dASA\n"
                "17_100_6m3myellow_model,B,11,TRP,2.4\n",
                encoding="utf-8",
            )
            mutations_csv = work / "mutations.csv"
            mutations, failed = generate_mutations(
                input_csv=candidates,
                cif_dir=EXAMPLE,
                output_csv=mutations_csv,
                max_workers=1,
            )
            self.assertEqual(failed, {})
            self.assertEqual(len(mutations), 1)
            site = mutations[0]["site"]
            self.assertEqual(site, "17_100_6m3myellow_model:B:11:TRP>G")
            self.assertEqual(mutations[0]["mutated_sequence"][10], "G")

            template = work / "template.yaml"
            template.write_text(
                render_covalent_template(ROOT / "templates" / "papd_covalent.yaml", chains["binder_chain"]),
                encoding="utf-8",
            )
            self.assertNotIn("__BINDER__", template.read_text(encoding="utf-8"))
            success, errors, error_list = generate_yaml_from_mutations(
                mutations_csv=mutations_csv,
                template_file=template,
                output_dir=work / "yaml",
                target_chain="B",
                residue_chain="B",
                overwrite=True,
            )
            self.assertEqual(errors, 0, error_list)
            self.assertEqual(success, 1)
            yaml_text = next((work / "yaml").glob("*.yaml")).read_text(encoding="utf-8")
            self.assertIn("17_100_6m3myellow_model", mutations[0]["mutation_id"])
            self.assertIn(mutations[0]["mutated_sequence"], yaml_text)
            self.assertIn("[B, 11, CA]", yaml_text)
            self.assertIn("ccd: PAPDL", yaml_text)
        finally:
            shutil.rmtree(work, ignore_errors=True)


class TestWeightedSigmoid(unittest.TestCase):
    def _rows(self):
        return pd.DataFrame([
            {"folder_name": "A", "monomer_avg_sasa": 400, "avg_sasa": 5,
             "monomer_avg_rmsd": 8, "avg_rmsd": 0.2,
             "monomer_dihedral1_mean_final": 80, "dihedral1_mean": 2},
            {"folder_name": "B", "monomer_avg_sasa": 150, "avg_sasa": 40,
             "monomer_avg_rmsd": 3, "avg_rmsd": 0.8,
             "monomer_dihedral1_mean_final": 40, "dihedral1_mean": 10},
            {"folder_name": "C", "monomer_avg_sasa": 80, "avg_sasa": 20,
             "monomer_avg_rmsd": 1.5, "avg_rmsd": 2.5,
             "monomer_dihedral1_mean_final": 20, "dihedral1_mean": 40},
        ])

    def test_top_n_follows_the_mean_of_six_sigmoids(self):
        self.assertTrue(np_allclose_weights())
        scored = score_frame(self._rows(), 2)
        self.assertEqual(scored.loc[scored["folder_name"] == "A", "rank"].iloc[0], 1)
        selected = set(scored.loc[scored["selected"], "folder_name"])
        top = set(scored.nsmallest(2, "rank")["folder_name"])
        self.assertEqual(selected, top)
        self.assertEqual(len(selected), 2)

    def test_join_uses_folded_dihedral_for_both_sides(self):
        complex_df = pd.DataFrame([{
            "folder_name": "site1",
            "avg_sasa": 40,
            "avg_rmsd": 0.8,
            "dihedral1_mean": 170,
            "dihedral1_mean_final": 10,
        }])
        monomer_df = pd.DataFrame([{
            "folder_name": "site1",
            "avg_sasa": 120,
            "avg_rmsd": 3,
            "dihedral1_mean": 20,
            "dihedral1_mean_final": 20,
        }])
        joined = join_af3_runs(complex_df, monomer_df)
        self.assertEqual(joined.loc[0, "dihedral1_mean"], 10)
        self.assertEqual(joined.loc[0, "monomer_dihedral1_mean_final"], 20)
        self.assertNotIn("dihedral1_mean_final", joined.columns)


class TestSequenceAndAf3Layout(unittest.TestCase):
    def _atom_cif(self, directory: Path) -> Path:
        path = directory / "offset_complex.cif"
        path.write_text(
            """data_offset
#
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
ATOM 1 N MET A 5
ATOM 2 CA MET A 5
ATOM 3 N ALA A 8
ATOM 4 CA ALA A 8
ATOM 5 N GLY B 10
ATOM 6 CA GLY B 10
ATOM 7 N LEU B 12
ATOM 8 CA LEU B 12
#
""",
            encoding="utf-8",
        )
        return path

    def test_partner_sequence_comes_from_atom_site(self):
        work = Path(tempfile.mkdtemp())
        try:
            cif = self._atom_cif(work)
            chains = {"partner_chains": "A", "binder_chain": "B"}
            partners = partner_sequences(cif, chains)
            self.assertEqual(partners, [{"id": "A", "sequence": "MA"}])
        finally:
            shutil.rmtree(work, ignore_errors=True)

    def test_bond_uses_sequence_index_not_cif_number(self):
        work = Path(tempfile.mkdtemp())
        try:
            cif = self._atom_cif(work)
            self.assertEqual(sequence_index(cif, "B", 12), 2)
            template = ROOT / "templates" / "template_PAPdscan.json"
            job = json.loads(render_af3_job(template, "GL", sequence_index(cif, "B", 12), "site", "B"))
            self.assertEqual(job["bondedAtomPairs"][0][0], ["B", 2, "CA"])
        finally:
            shutil.rmtree(work, ignore_errors=True)

    def test_af3_output_layout_needs_no_five_seed1_samples(self):
        work = Path(tempfile.mkdtemp())
        try:
            sample = work / "job_a" / "seed-2_sample-0"
            sample.mkdir(parents=True)
            (sample / "job_a_model.cif").write_text("data_x\n", encoding="utf-8")
            found = list_model_cifs(str(work / "job_a"))
            self.assertEqual(len(found), 1)
            folders = find_valid_folders(str(work))
            self.assertEqual([Path(path).name for path in folders], ["job_a"])
            one_job = find_valid_folders(str(work / "job_a"))
            self.assertEqual([Path(path).name for path in one_job], ["job_a"])
            # Summary JSONs: prefer per-sample files without double-counting top-level copy
            (work / "job_a" / "job_a_summary_confidences.json").write_text("{}", encoding="utf-8")
            (sample / "job_a_seed-2_sample-0_summary_confidences.json").write_text("{}", encoding="utf-8")
            multi = find_json_files(str(work))
            single = find_json_files(str(work / "job_a"))
            self.assertEqual(list(multi.keys()), ["job_a"])
            self.assertEqual(list(single.keys()), ["job_a"])
            self.assertEqual(len(multi["job_a"]), 1)
            self.assertEqual(len(single["job_a"]), 1)
        finally:
            shutil.rmtree(work, ignore_errors=True)

    def test_ligand_chain_avoids_binder_and_partners(self):
        self.assertEqual(ligand_chain_id(["B", "A"]), "C")
        self.assertEqual(ligand_chain_id(["C", "A"]), "B")
        template = ROOT / "templates" / "template_PAPdscan.json"
        job = json.loads(render_af3_job(
            template, "GL", 2, "site", "C",
            partners=[{"id": "A", "sequence": "M"}],
            ligand_chain="B",
        ))
        protein_ids = [item["protein"]["id"] for item in job["sequences"] if "protein" in item]
        ligand_ids = [item["ligand"]["id"] for item in job["sequences"] if "ligand" in item]
        self.assertEqual(ligand_ids, ["B"])
        self.assertNotIn("B", protein_ids)
        self.assertEqual(job["bondedAtomPairs"][0][0], ["C", 2, "CA"])
        self.assertEqual(job["bondedAtomPairs"][0][1], ["B", 1, "C13"])

    def test_interface_uses_every_partner_chain(self):
        self.assertEqual(interface_comparison_chains(["A", "D"], ["D", "A", "E"]), ["A", "D"])
        self.assertEqual(interface_comparison_chains([], ["A", "D"]), ["A"])


if __name__ == "__main__":
    unittest.main()
