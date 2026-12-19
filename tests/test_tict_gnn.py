"""Lightweight tests for the integrated TICT_GNN module (no PyTorch required)."""

import sys
import unittest
from pathlib import Path

import numpy as np

TICT_GNN_SRC = Path(__file__).resolve().parent.parent / "tict_gnn" / "src"
sys.path.insert(0, str(TICT_GNN_SRC))

from tict_gnn.graph import construct_topk_graph, make_graph_record
from tict_gnn.metrics import kfold_indices, spearman_rho


class TestTICT_GNNCore(unittest.TestCase):
    def test_construct_topk_graph_shapes_and_no_self_loops(self):
        rng = np.random.default_rng(0)
        length = 12
        single = rng.normal(size=(length, 16)).astype(np.float32)
        pair = rng.normal(size=(length, length, 8)).astype(np.float32)

        edge_index, edge_features = construct_topk_graph(pair, k=4)
        self.assertEqual(edge_index.shape[0], 2)
        self.assertEqual(edge_features.shape, (edge_index.shape[1], 8))
        self.assertTrue(np.all(edge_index[0] != edge_index[1]))

        record = make_graph_record(
            name="demo_variant",
            single_embedding=single,
            pair_embedding=pair,
            activity=1.5,
            top_k=4,
        )
        self.assertEqual(record["name"], "demo_variant")
        self.assertEqual(record["num_nodes"], length)
        self.assertEqual(record["num_edges"], edge_index.shape[1])
        self.assertEqual(record["node_features"].shape, (length, 16))
        self.assertAlmostEqual(record["activity"], 1.5)

    def test_spearman_rho_and_kfold(self):
        y_true = np.array([1.0, 2.0, 3.0, 4.0, 5.0])
        y_pred = np.array([10.0, 20.0, 30.0, 40.0, 50.0])
        self.assertAlmostEqual(spearman_rho(y_true, y_pred), 1.0, places=6)
        self.assertAlmostEqual(spearman_rho(y_true, y_pred[::-1]), -1.0, places=6)

        folds = kfold_indices(n_samples=10, n_splits=5, seed=42)
        self.assertEqual(len(folds), 5)
        all_val = sorted(int(i) for _, val in folds for i in val)
        self.assertEqual(all_val, list(range(10)))


if __name__ == "__main__":
    unittest.main()
