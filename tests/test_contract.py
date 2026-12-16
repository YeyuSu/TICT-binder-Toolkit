"""Contract tests for site ids, the covalent YAML, and Pareto selection."""

import json
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent.parent))

from tict_toolkit.mutation import generate_mutations
from tict_toolkit.pipeline import AF3_VERSION, load_chains, render_af3_job, render_covalent_template
from tict_toolkit.scoring.join_metrics import join_af3_runs
from tict_toolkit.scoring.select_n import select_top_n
from tict_toolkit.utils.file_utils import structure_id_from_path
from tict_toolkit.yaml_generator import generate_yaml_from_mutations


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
                [sys.executable, str(script), str(EXAMPLE / "example_model_0.cif"),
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
    def test_example_mutation_and_yaml_share_the_site(self):
        work = Path(tempfile.mkdtemp())
        try:
            chains = load_chains(EXAMPLE / "chains.yaml")
            mutations_csv = work / "mutations.csv"
            mutations, failed = generate_mutations(
                input_csv=EXAMPLE / "candidates.csv",
                cif_dir=EXAMPLE,
                output_csv=mutations_csv,
                max_workers=1,
            )
            self.assertEqual(failed, {})
            self.assertEqual(len(mutations), 1)
            site = mutations[0]["site"]
            self.assertEqual(site, "example_model_0:B:10:LEU>G")
            self.assertEqual(mutations[0]["mutated_sequence"][9], "G")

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
            self.assertIn("example_model_0", mutations[0]["mutation_id"])
            self.assertIn(mutations[0]["mutated_sequence"], yaml_text)
            self.assertIn("[B, 10, CA]", yaml_text)
            self.assertIn("ccd: PAPDL", yaml_text)
        finally:
            shutil.rmtree(work, ignore_errors=True)


class TestParetoSelection(unittest.TestCase):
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

    def test_layers_fill_to_n(self):
        scored = select_top_n(self._rows(), 2)
        self.assertEqual(int(scored.loc[scored["folder_name"] == "A", "pareto_layer"].iloc[0]), 1)
        selected = scored.loc[scored["selected"], "folder_name"].tolist()
        self.assertEqual(len(selected), 2)
        self.assertIn("A", selected)
        layer2 = scored.loc[scored["pareto_layer"] == 2].copy()
        self.assertGreaterEqual(len(layer2), 1)
        layer2["score_sum"] = layer2["SASA"] + layer2["RMSD"] + layer2["Dihedral"]
        best_layer2 = layer2.sort_values("score_sum", ascending=False).iloc[0]["folder_name"]
        self.assertIn(best_layer2, selected)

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


if __name__ == "__main__":
    unittest.main()
