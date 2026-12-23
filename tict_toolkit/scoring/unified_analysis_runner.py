#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Unified structure analysis runner (v5)

v3 changes (over v2):
1. Replaced PyMOL RMSD with BioPython + NumPy Kabsch alignment
   - Added helpers: _extract_ca_coords, _extract_ligand_heavy_coords, _kabsch_rmsd
   - Rewrote _calculate_optimized_rmsd_matrix without any PyMOL calls
2. Added sequence column: extracts Chain B sequence from a CIF in the folder,
   marking the residue number at the end of folder_name with '*'

v4 changes (over v3):
3. Added dihedral3: angle between plane(C9,C8,N14) and plane(C4,C5,C17)

v5 changes (over v4, 2026-05-07):
4. Removed dihedral2 and added dihedral_donor:
   - dihedral_donor is the 4-atom torsion C17-C5-C6-C7 computed with the same
     calculate_dihedral_angle helper (per-sample stores signed angle)
   - Aggregated as mean(abs(sample)) under column dihedral_donor_mean
   - Appended to combined_analysis_results.csv during merge
     dihedral_donor_final = min(dihedral_donor_mean, abs(180 - dihedral_donor_mean))
5. No longer outputs dihedral2 / dihedral2_mean columns.
"""

import os
import sys
import glob
import json
import csv
import re
import time
import gc
import tempfile
import logging
import argparse
import subprocess
from pathlib import Path
from multiprocessing import Pool, cpu_count
from concurrent.futures import ProcessPoolExecutor, as_completed
import pandas as pd
import numpy as np
from tqdm import tqdm
from datetime import datetime, timedelta
from typing import List, Tuple, Optional, Dict

# BioPython
try:
    from Bio.PDB import MMCIFParser, PDBParser, PDBIO
    from Bio.PDB.SASA import ShrakeRupley
    from Bio.PDB.Polypeptide import protein_letters_3to1
    def three_to_one(resname: str) -> str:
        """Convert 3-letter residue code to 1-letter; raises KeyError if unknown."""
        return protein_letters_3to1[resname.upper()]
    HAS_BIOPYTHON = True
except ImportError:
    HAS_BIOPYTHON = False
    print("Warning: BioPython is not installed; SASA/RMSD calculations will be skipped")

import psutil

logger = logging.getLogger(__name__)


# ===========================================================================
# Timeline manager
# ===========================================================================

class TimelineManager:
    """Tracks and prints analysis step timings and progress."""

    def __init__(self):
        self.start_time = datetime.now()
        self.checkpoints = []
        self.current_step = 0
        self.total_steps = 3

    def add_checkpoint(self, message, step_name=None):
        current_time = datetime.now()
        elapsed = current_time - self.start_time
        self.checkpoints.append({'time': current_time, 'elapsed': elapsed,
                                  'message': message, 'step': step_name})
        print(f"[{self._fmt(elapsed)}] {message}")

    def start_step(self, step_name, total_items=None):
        self.current_step += 1
        suffix = f" ({total_items} items)" if total_items else ""
        self.add_checkpoint(f"Step {self.current_step}/{self.total_steps}: Starting {step_name}{suffix}", step_name)

    def update_progress(self, current, total, item_name="items"):
        if total > 0:
            pct = current / total * 100
            elapsed = datetime.now() - self.start_time
            if current > 0:
                eta = timedelta(seconds=int(elapsed.total_seconds() / current * (total - current)))
                print(f"[{self._fmt(elapsed)}] {item_name}: {current}/{total} ({pct:.1f}%) - ETA: {self._fmt(eta)}")
            else:
                print(f"[{self._fmt(elapsed)}] {item_name}: {current}/{total} ({pct:.1f}%)")

    def complete_step(self, step_name, success_count=None, total_count=None):
        suffix = f" ({success_count}/{total_count} succeeded)" if success_count is not None else ""
        self.add_checkpoint(f"Step {self.current_step}/{self.total_steps}: Completed {step_name}{suffix}", step_name)

    def get_summary(self):
        total = datetime.now() - self.start_time
        print("\n" + "=" * 60)
        print("Timeline Summary")
        print("=" * 60)
        for i, cp in enumerate(self.checkpoints):
            print(f"{i+1:2d}. [{self._fmt(cp['elapsed'])}] {cp['message']}")
        print(f"\nTotal time: {self._fmt(total)}")

    @staticmethod
    def _fmt(td):
        s = int(td.total_seconds())
        h, m, sec = s // 3600, (s % 3600) // 60, s % 60
        return f"{h:02d}:{m:02d}:{sec:02d}" if h > 0 else f"{m:02d}:{sec:02d}"


# ===========================================================================
# NumPy dihedral angle helpers
# ===========================================================================

def calculate_dihedral_angle(p1: np.ndarray, p2: np.ndarray,
                              p3: np.ndarray, p4: np.ndarray) -> float:
    """Compute the dihedral angle (degrees) defined by 4 atomic coordinates."""
    try:
        b1 = p2 - p1
        b2 = p3 - p2
        b3 = p4 - p3
        b2_norm = b2 / np.linalg.norm(b2)
        n1 = np.cross(b1, b2)
        n2 = np.cross(b2, b3)
        n1 = n1 / np.linalg.norm(n1)
        n2 = n2 / np.linalg.norm(n2)
        m1 = np.cross(n1, b2_norm)
        x = np.dot(n1, n2)
        y = np.dot(m1, n2)
        return round(float(np.degrees(np.arctan2(y, x))), 2)
    except Exception as e:
        logger.warning(f"Failed to compute dihedral angle: {e}")
        return float('nan')


def calculate_plane_dihedral(plane1_points: List[np.ndarray],
                              plane2_points: List[np.ndarray]) -> float:
    """Compute the angle (degrees) between two plane normals."""
    try:
        v1 = plane1_points[1] - plane1_points[0]
        v2 = plane1_points[2] - plane1_points[0]
        n1 = np.cross(v1, v2)
        n1 = n1 / np.linalg.norm(n1)
        v3 = plane2_points[1] - plane2_points[0]
        v4 = plane2_points[2] - plane2_points[0]
        n2 = np.cross(v3, v4)
        n2 = n2 / np.linalg.norm(n2)
        cos_angle = np.clip(np.dot(n1, n2), -1.0, 1.0)
        return round(float(np.degrees(np.arccos(np.abs(cos_angle)))), 2)
    except Exception as e:
        logger.warning(f"Failed to compute plane angle: {e}")
        return float('nan')


# ===========================================================================
# CIF atom coordinate extraction (BioPython, no PyMOL)
# ===========================================================================

def _get_ligand_atom_coords(cif_file: str, ligand_name: str,
                             atom_name: str) -> Optional[np.ndarray]:
    """
    Extract coordinates for a specific atom of a ligand residue from a CIF file.

    Args:
        cif_file: Path to CIF file
        ligand_name: Ligand residue name (e.g. 'PAPDGLY')
        atom_name: Atom name (e.g. 'C15')

    Returns:
        ndarray of shape (3,), or None if not found
    """
    if not HAS_BIOPYTHON:
        return None
    try:
        parser = MMCIFParser(QUIET=True)
        structure = parser.get_structure('s', cif_file)
        for model in structure:
            for chain in model:
                for residue in chain:
                    if residue.resname.strip() == ligand_name:
                        if atom_name in residue:
                            return np.array(residue[atom_name].coord)
        logger.warning(f"{ligand_name}/{atom_name} not found in {Path(cif_file).name}")
        return None
    except Exception as e:
        logger.warning(f"Failed to extract atom coordinates ({cif_file}): {e}")
        return None


# ===========================================================================
# Kabsch RMSD helpers (pure NumPy, no PyMOL)
# ===========================================================================

def _extract_ca_coords(cif_file: str) -> Optional[np.ndarray]:
    """
    Extract protein CA coordinates ordered by chain and residue.

    Returns:
        ndarray of shape (N, 3), or None on failure
    """
    if not HAS_BIOPYTHON:
        return None
    try:
        parser = MMCIFParser(QUIET=True)
        structure = parser.get_structure('s', cif_file)
        coords = []
        for model in structure:
            for chain in model:
                for residue in chain:
                    # Keep standard polymer residues only (exclude HETATM ligands)
                    if residue.id[0] == ' ' and 'CA' in residue:
                        coords.append(residue['CA'].coord)
            break  # First model only
        if len(coords) == 0:
            logger.warning(f"No CA atoms found in {Path(cif_file).name}")
            return None
        return np.array(coords, dtype=float)
    except Exception as e:
        logger.warning(f"Failed to extract CA coordinates ({cif_file}): {e}")
        return None


def _extract_ligand_heavy_coords(cif_file: str,
                                  ligand_name: str = "PAPDGLY") -> Optional[np.ndarray]:
    """
    Extract all ligand heavy-atom coordinates (excluding hydrogens) from a CIF file.

    Returns:
        ndarray of shape (M, 3), or None on failure
    """
    if not HAS_BIOPYTHON:
        return None
    try:
        parser = MMCIFParser(QUIET=True)
        structure = parser.get_structure('s', cif_file)
        coords = []
        for model in structure:
            for chain in model:
                for residue in chain:
                    if residue.resname.strip() == ligand_name:
                        for atom in residue:
                            if not atom.element or atom.element.upper() != 'H':
                                coords.append(atom.coord)
            break  # First model only
        if len(coords) == 0:
            logger.warning(f"No heavy atoms found for ligand {ligand_name} in {Path(cif_file).name}")
            return None
        return np.array(coords, dtype=float)
    except Exception as e:
        logger.warning(f"Failed to extract ligand coordinates ({cif_file}): {e}")
        return None


def _kabsch_rmsd(mobile_ca: np.ndarray, ref_ca: np.ndarray,
                 mobile_lig: np.ndarray, ref_lig: np.ndarray) -> float:
    """
    Kabsch alignment:
    1. Fit optimal rotation R from mobile_ca onto ref_ca.
    2. Apply R to mobile_lig and compute RMSD against ref_lig.

    mobile_ca and ref_ca must have identical shapes (matching residue count).
    mobile_lig and ref_lig must have identical shapes (matching ligand heavy atoms).

    Returns:
        RMSD value (float), or nan on failure
    """
    try:
        # Center CA coordinates
        ref_ca_c = ref_ca - ref_ca.mean(axis=0)
        mob_ca_c = mobile_ca - mobile_ca.mean(axis=0)

        # SVD for optimal rotation
        H = mob_ca_c.T @ ref_ca_c
        U, S, Vt = np.linalg.svd(H)
        # Correct improper rotation (reflection)
        d = np.linalg.det(Vt.T @ U.T)
        D = np.diag([1.0, 1.0, d])
        R = Vt.T @ D @ U.T

        # Transform mobile_lig using CA centroids and rotation
        mob_lig_c = mobile_lig - mobile_ca.mean(axis=0)
        mob_lig_rot = (R @ mob_lig_c.T).T + ref_ca.mean(axis=0)

        # Compute ligand RMSD
        diff = mob_lig_rot - ref_lig
        rmsd = float(np.sqrt(np.mean(np.sum(diff ** 2, axis=1))))
        return rmsd
    except Exception as e:
        logger.warning(f"Kabsch RMSD failed: {e}")
        return float('nan')


# ===========================================================================
# SASA calculation (pure BioPython)
# ===========================================================================

def _calculate_sasa_biopython(cif_file: str, ligand_name: str = "PAPDGLY") -> float:
    """
    Compute ligand SASA in the protein context using BioPython ShrakeRupley.

    Args:
        cif_file: Path to CIF file
        ligand_name: Ligand residue name

    Returns:
        SASA value (Å²), or nan on failure
    """
    if not HAS_BIOPYTHON:
        return float('nan')
    try:
        parser = MMCIFParser(QUIET=True)
        structure = parser.get_structure('s', cif_file)
        sr = ShrakeRupley()
        sr.compute(structure, level="R")
        total = 0.0
        found = False
        for model in structure:
            for chain in model:
                for residue in chain:
                    if residue.resname.strip() == ligand_name:
                        total += residue.sasa
                        found = True
        if not found:
            logger.warning(f"Ligand residue {ligand_name} not found in {Path(cif_file).name}")
            return 0.0
        return round(total, 2)
    except Exception as e:
        logger.warning(f"SASA calculation failed ({cif_file}): {e}")
        return float('nan')


# ===========================================================================
# Dihedral calculations (pure NumPy, no PyMOL)
# ===========================================================================

def _calculate_dihedrals_numpy(cif_file: str,
                                ligand_name: str = "PAPDGLY") -> Tuple[float, float, float]:
    """
    Extract ligand atom coordinates from CIF and compute three dihedral angles with NumPy.

    dihedral1:       C15-C7-C8-C9 (4-atom torsion)
    dihedral_donor:  C17-C5-C6-C7 (4-atom torsion, same algorithm as dihedral1)
    dihedral3:       angle between plane(C9,C8,N14) and plane(C4,C5,C17)

    Returns:
        (dihedral1, dihedral_donor, dihedral3); missing values are nan
    """
    atom_names = ['C4', 'C5', 'C6', 'C7', 'C8', 'C9', 'C15', 'C17', 'N14']
    coords: Dict[str, Optional[np.ndarray]] = {}
    for name in atom_names:
        coords[name] = _get_ligand_atom_coords(cif_file, ligand_name, name)

    # dihedral1: C15-C7-C8-C9
    if all(coords[a] is not None for a in ['C15', 'C7', 'C8', 'C9']):
        dihedral1 = calculate_dihedral_angle(coords['C15'], coords['C7'],
                                              coords['C8'], coords['C9'])
    else:
        logger.warning(f"Missing atom coordinates for dihedral1: {cif_file}")
        dihedral1 = float('nan')

    # dihedral_donor: C17-C5-C6-C7 (same algorithm as dihedral1)
    if all(coords[a] is not None for a in ['C17', 'C5', 'C6', 'C7']):
        dihedral_donor = calculate_dihedral_angle(coords['C17'], coords['C5'],
                                                   coords['C6'], coords['C7'])
    else:
        logger.warning(f"Missing atom coordinates for dihedral_donor: {cif_file}")
        dihedral_donor = float('nan')

    # dihedral3: plane(C9,C8,N14) vs plane(C4,C5,C17)
    if all(coords[a] is not None for a in ['C9', 'C8', 'N14', 'C4', 'C5', 'C17']):
        dihedral3 = calculate_plane_dihedral(
            [coords['C9'], coords['C8'], coords['N14']],
            [coords['C4'], coords['C5'], coords['C17']]
        )
    else:
        logger.warning(f"Missing atom coordinates for dihedral3: {cif_file}")
        dihedral3 = float('nan')

    return dihedral1, dihedral_donor, dihedral3


# ===========================================================================
# SASA + dihedral calculation (BioPython + NumPy, no PyMOL)
# ===========================================================================

def _calculate_sasa_and_dihedrals(cif_files: List[str],
                                   best_fixed_idx: int,
                                   ligand_name: str = "PAPDGLY"):
    """
    Compute SASA and dihedral angles for all CIF files without PyMOL.

    Args:
        cif_files: List of CIF file paths
        best_fixed_idx: Best reference sample index (informational only; SASA/dihedrals are alignment-independent)
        ligand_name: Ligand residue name

    Returns:
        (sasa_list, dihedral_list)
        dihedral_list[i] = (dihedral1, dihedral_donor, dihedral3)
    """
    sasa_results = []
    dihedral_results = []

    for i, cif_file in enumerate(cif_files):
        print(f"Computing SASA + dihedrals [{i+1}/{len(cif_files)}]: {Path(cif_file).name}")

        sasa = _calculate_sasa_biopython(cif_file, ligand_name)
        d1, d_donor, d3 = _calculate_dihedrals_numpy(cif_file, ligand_name)

        sasa_results.append(sasa)
        dihedral_results.append((d1, d_donor, d3))

    return sasa_results, dihedral_results


# ===========================================================================
# RMSD matrix (pure NumPy Kabsch, replacing PyMOL)
# ===========================================================================

def _calculate_optimized_rmsd_matrix(cif_files: List[str],
                                      ligand_name: str = "PAPDGLY") -> Dict:
    """
    Compute symmetric RMSD matrix using BioPython + NumPy Kabsch alignment.
    Aligns on protein CA coordinates and computes ligand heavy-atom RMSD.
    Initialized with None to distinguish uncomputed entries from RMSD=0.

    Returns:
        {'matrix': ..., 'best_fixed_idx': ..., 'fixed_sample_results': ...}
    """
    n = len(cif_files)
    rmsd_matrix = [[None] * n for _ in range(n)]
    for i in range(n):
        rmsd_matrix[i][i] = 0.0

    # Pre-extract all CA and ligand heavy-atom coordinates
    print("Extracting CA and ligand coordinates...")
    ca_coords_list = []
    lig_coords_list = []
    for cif_file in cif_files:
        ca = _extract_ca_coords(cif_file)
        lig = _extract_ligand_heavy_coords(cif_file, ligand_name)
        ca_coords_list.append(ca)
        lig_coords_list.append(lig)

    fixed_sample_results = []

    for fixed_idx in range(n):
        print(f"Reference sample {fixed_idx}: {Path(cif_files[fixed_idx]).name}")
        ref_ca = ca_coords_list[fixed_idx]
        ref_lig = lig_coords_list[fixed_idx]

        for mobile_idx in range(fixed_idx + 1, n):
            mob_ca = ca_coords_list[mobile_idx]
            mob_lig = lig_coords_list[mobile_idx]

            # Validate coordinates and atom counts
            if (ref_ca is None or mob_ca is None or
                    ref_lig is None or mob_lig is None):
                rmsd = float('nan')
            elif ref_ca.shape[0] != mob_ca.shape[0]:
                logger.warning(
                    f"CA atom count mismatch: fixed={ref_ca.shape[0]}, mobile={mob_ca.shape[0]}"
                    f" ({Path(cif_files[mobile_idx]).name} vs {Path(cif_files[fixed_idx]).name})"
                )
                rmsd = float('nan')
            elif ref_lig.shape[0] != mob_lig.shape[0]:
                logger.warning(
                    f"Ligand atom count mismatch: fixed={ref_lig.shape[0]}, mobile={mob_lig.shape[0]}"
                )
                rmsd = float('nan')
            else:
                rmsd = _kabsch_rmsd(mob_ca, ref_ca, mob_lig, ref_lig)

            rmsd_matrix[fixed_idx][mobile_idx] = rmsd
            rmsd_matrix[mobile_idx][fixed_idx] = rmsd  # Fill symmetric entry
            print(f"  sample_{mobile_idx} vs sample_{fixed_idx}: RMSD = "
                  f"{rmsd:.4f}" if not (isinstance(rmsd, float) and np.isnan(rmsd)) else
                  f"  sample_{mobile_idx} vs sample_{fixed_idx}: RMSD = nan")

        # Summarize current reference sample
        row = [rmsd_matrix[fixed_idx][j] for j in range(n) if j != fixed_idx]
        valid = [r for r in row if r is not None and not np.isnan(r)]
        if valid:
            avg_rmsd = float(np.mean(valid))
            max_rmsd = float(np.max(valid))
        else:
            # One AlphaFold 3 sample has no pair to compare. Leave the pairwise
            # mean unchanged whenever two or more models exist.
            avg_rmsd = 0.0 if n == 1 else float('nan')
            max_rmsd = 0.0 if n == 1 else float('nan')
        fixed_sample_results.append({
            'fixed_sample': fixed_idx,
            'avg_rmsd': avg_rmsd,
            'max_rmsd': max_rmsd,
            'valid_rmsds': valid
        })
        print(f"  Mean RMSD: {avg_rmsd:.4f}, Max RMSD: {max_rmsd:.4f}")

    # Choose reference sample with lowest mean RMSD
    best_fixed_idx = None
    min_avg = float('inf')
    for res in fixed_sample_results:
        if not np.isnan(res['avg_rmsd']) and res['avg_rmsd'] < min_avg:
            min_avg = res['avg_rmsd']
            best_fixed_idx = res['fixed_sample']

    if best_fixed_idx is None:
        logger.warning("All RMSD values are invalid; falling back to best_fixed_idx=0")
        best_fixed_idx = 0

    return {
        'matrix': rmsd_matrix,
        'best_fixed_idx': best_fixed_idx,
        'fixed_sample_results': fixed_sample_results
    }


# ===========================================================================
# Chain B sequence extraction and mutation site marking
# ===========================================================================

def _extract_chain_b_sequence(cif_file: str, binder_chain: str = 'B') -> str:
    """
    Extract one-letter amino acid sequence for the binder chain from a CIF file.

    Uses ``binder_chain`` (default ``'B'``). If that chain is absent (for example
    in a single-chain monomer prediction), falls back to the first polymer chain.
    Sorted by residue sequence number; unknown residues are marked 'X'.

    Returns:
        Sequence string, or '' on failure
    """
    if not HAS_BIOPYTHON:
        return ''
    try:
        parser = MMCIFParser(QUIET=True)
        structure = parser.get_structure('s', cif_file)
        chain_residues = {}
        for model in structure:
            for chain in model:
                extracted = []
                for residue in chain:
                    if residue.id[0] == ' ':  # Standard amino acids only
                        resseq = residue.id[1]
                        resname = residue.resname.strip()
                        try:
                            aa = three_to_one(resname)
                        except Exception:
                            aa = 'X'
                        extracted.append((resseq, aa))
                if extracted:
                    extracted.sort(key=lambda x: x[0])
                    chain_residues[chain.id] = ''.join(aa for _, aa in extracted)
            break  # First model only

        if not chain_residues:
            logger.warning(f"No standard protein residues found in {Path(cif_file).name}")
            return ''
        if binder_chain in chain_residues:
            return chain_residues[binder_chain]
        fallback_id = next(iter(chain_residues))
        return chain_residues[fallback_id]
    except Exception as e:
        logger.warning(f"Failed to extract binder sequence ({cif_file}): {e}")
        return ''


def _mark_mutation_site(sequence: str, folder_name: str) -> str:
    r"""
    Parse the trailing residue number from folder_name and mark that 1-based position with '*'.

    Expected suffix format: ..._<res3letter><resnum>, e.g. 'ile53', 'leu24'
    Regex: trailing _[a-zA-Z]+(\d+)$

    Returns:
        Marked sequence string (original sequence on failure)
    """
    if not sequence:
        return sequence
    m = re.search(r'_[a-zA-Z]+(\d+)$', folder_name)
    if not m:
        logger.warning(f"Could not parse residue number from folder_name: {folder_name}")
        return sequence
    resnum = int(m.group(1))
    idx = resnum - 1  # Convert to 0-based index
    if idx < 0 or idx >= len(sequence):
        logger.warning(
            f"Residue number {resnum} exceeds sequence length {len(sequence)} (folder: {folder_name})"
        )
        return sequence
    return sequence[:idx] + '*' + sequence[idx + 1:]


# ===========================================================================
# Result helpers
# ===========================================================================

def _create_error_result(folder_path: str, error_msg: str) -> Dict:
    return {
        'folder_name': Path(folder_path).name,
        'status': 'error',
        'error': error_msg,
        'avg_rmsd': float('nan'),
        'rmsd_max': float('nan'),
        'avg_sasa': float('nan'),
        'sasa_max': float('nan'),
        'dihedral1_mean': float('nan'),
        'dihedral_donor_mean': float('nan'),
        'dihedral3_mean': float('nan'),
        'sequence': '',
    }


def _save_results(results: List[Dict], fixed_sample_results: List[Dict],
                  output_dir: str) -> None:
    """Save per-folder analysis results to output_dir using absolute paths."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    detail_path = output_dir / 'results_biopython_final.csv'
    with open(detail_path, 'w', newline='', encoding='utf-8') as f:
        f.write("Sample,File,RMSD,SASA,Dihedral1,Dihedral_donor,Dihedral3\n")
        for res in results:
            f.write(f"{res['sample']},{res['file']},{res['rmsd']},"
                    f"{res['sasa']},{res['dihedral1']},{res['dihedral_donor']},{res['dihedral3']}\n")

    rmsd_path = output_dir / 'rmsd_analysis.csv'
    with open(rmsd_path, 'w', newline='', encoding='utf-8') as f:
        f.write("Fixed_Sample,Avg_RMSD,Max_RMSD\n")
        for res in fixed_sample_results:
            if not np.isnan(res['avg_rmsd']):
                f.write(f"sample_{res['fixed_sample']},"
                        f"{res['avg_rmsd']:.4f},{res['max_rmsd']:.4f}\n")


# ===========================================================================
# Single-folder analysis (no os.chdir, no PyMOL)
# ===========================================================================

def analyze_single_folder(folder_path: str) -> Dict:
    """
    Analyze a single prediction folder (top-level function for multiprocessing safety).
    Uses absolute paths only; does not call os.chdir or PyMOL.
    """
    folder_path = str(Path(folder_path).resolve())

    try:
        cif_files = list_model_cifs(folder_path)
        if not cif_files:
            return _create_error_result(
                folder_path,
                "No model CIF files found under seed-*_sample-*",
            )

        # RMSD matrix (pure NumPy Kabsch, no PyMOL)
        rmsd_results = _calculate_optimized_rmsd_matrix(cif_files)

        # SASA + dihedral calculation (BioPython + NumPy, no PyMOL)
        sasa_results, dihedral_results = _calculate_sasa_and_dihedrals(
            cif_files, rmsd_results['best_fixed_idx']
        )

        # Combine results
        best_idx = rmsd_results['best_fixed_idx']
        results = []
        for i, cif_file in enumerate(cif_files):
            rmsd_val = rmsd_results['matrix'][best_idx][i]
            rmsd_val = 0.0 if i == best_idx else (rmsd_val if rmsd_val is not None else float('nan'))
            results.append({
                'sample': Path(Path(cif_file).parent).name,
                'file': Path(cif_file).name,
                'rmsd': round(rmsd_val, 4) if not np.isnan(rmsd_val) else float('nan'),
                'sasa': round(sasa_results[i], 2) if not np.isnan(sasa_results[i]) else float('nan'),
                'dihedral1': dihedral_results[i][0],
                'dihedral_donor': dihedral_results[i][1],
                'dihedral3': dihedral_results[i][2],
            })

        # Save inside the folder
        _save_results(results, rmsd_results['fixed_sample_results'], folder_path)

        # Extract Chain B sequence and mark the mutated position
        folder_name = Path(folder_path).name
        sequence = _extract_chain_b_sequence(cif_files[0])
        sequence = _mark_mutation_site(sequence, folder_name)

        valid_sasa = [r['sasa'] for r in results if not np.isnan(r['sasa'])]
        valid_d1 = [abs(r['dihedral1']) for r in results if not np.isnan(r['dihedral1'])]
        valid_d_donor = [abs(r['dihedral_donor']) for r in results if not np.isnan(r['dihedral_donor'])]
        valid_d3 = [abs(r['dihedral3']) for r in results if not np.isnan(r['dihedral3'])]

        return {
            'folder_name': folder_name,
            'status': 'success',
            'avg_rmsd': rmsd_results['fixed_sample_results'][best_idx]['avg_rmsd'],
            'rmsd_max': rmsd_results['fixed_sample_results'][best_idx]['max_rmsd'],
            'avg_sasa': float(np.mean(valid_sasa)) if valid_sasa else float('nan'),
            'sasa_max': float(np.max(valid_sasa)) if valid_sasa else float('nan'),
            'dihedral1_mean': float(np.mean(valid_d1)) if valid_d1 else float('nan'),
            'dihedral_donor_mean': float(np.mean(valid_d_donor)) if valid_d_donor else float('nan'),
            'dihedral3_mean': float(np.mean(valid_d3)) if valid_d3 else float('nan'),
            'sequence': sequence,
        }

    except Exception as e:
        return _create_error_result(folder_path, str(e))


# ===========================================================================
# JSON parsing (AF3)
# ===========================================================================

def parse_single_json_file(file_info: Tuple[str, str]) -> Optional[Dict]:
    """Parse a single AF3 summary JSON file."""
    id_, file_path = file_info
    try:
        with open(file_path, 'r', encoding='utf-8') as f:
            data = json.load(f)
        iptm = _find_value(data, 'iptm')
        ptm = _find_value(data, 'ptm')
        pae_01, pae_10 = _extract_chain_pair_pae_min(data)
        ranking_score = _find_value(data, 'ranking_score')
        return {
            'id': id_,
            'iptm': iptm,
            'ptm': ptm,
            'pae_01': pae_01,
            'pae_10': pae_10,
            'ranking_score': ranking_score,
            'file_path': file_path,
        }
    except Exception as e:
        logger.warning(f"Error processing {file_path}: {e}")
        return None


def _find_value(obj, key):
    """Recursively search for a key in nested dicts/lists."""
    if isinstance(obj, dict):
        if key in obj:
            return obj[key]
        for v in obj.values():
            if isinstance(v, (dict, list)):
                result = _find_value(v, key)
                if result is not None:
                    return result
    elif isinstance(obj, list):
        for item in obj:
            if isinstance(item, (dict, list)):
                result = _find_value(item, key)
                if result is not None:
                    return result
    return None


def _extract_chain_pair_pae_min(data) -> Tuple[Optional[float], Optional[float]]:
    pae_matrix = _find_value(data, 'chain_pair_pae_min')
    if pae_matrix and isinstance(pae_matrix, list) and len(pae_matrix) >= 2:
        if len(pae_matrix[0]) >= 2 and len(pae_matrix[1]) >= 2:
            return pae_matrix[0][1], pae_matrix[1][0]
    return None, None


# ===========================================================================
# Folder discovery
# ===========================================================================

def find_valid_folders(base_path: str) -> List[str]:
    """Site folders under base_path, or base_path itself when it is one job.

    A single AlphaFold 3 job directory has seed-*_sample-* children. That
    directory is one site. A parent directory is a set of those job folders.
    """
    if _check_folder_structure(base_path):
        return [base_path]
    folders = []
    for item in os.listdir(base_path):
        item_path = os.path.join(base_path, item)
        if os.path.isdir(item_path) and not item.startswith('.'):
            if _check_folder_structure(item_path):
                folders.append(item_path)
    return folders


def list_model_cifs(folder_path: str) -> List[str]:
    """Model CIFs from the lab layout or from AlphaFold 3.0.1.

    AlphaFold 3 writes ``seed-<seed>_sample-<sample>/<name>_model.cif``.
    One or more samples are enough. The older ``seed-1_sample*/*_model.cif``
    layout is included by the same pattern.
    """
    folder = Path(folder_path)
    found = []
    for sample_dir in sorted(folder.glob("seed-*_sample-*")):
        if not sample_dir.is_dir():
            continue
        models = sorted(sample_dir.glob("*_model.cif")) or sorted(sample_dir.glob("model.cif"))
        if models:
            found.append(str(models[0]))
    return found


def _check_folder_structure(folder_path: str) -> bool:
    return bool(list_model_cifs(folder_path))


def _collect_job_summary_jsons(job_dir: str) -> List[str]:
    """Collect per-sample summary_confidences.json files for one AF3 job.

    Prefers files under ``seed-*_sample-*`` subdirectories so the top-level
    best-model copy is not double-counted in averages. Falls back to top-level
    ``*summary_confidences.json`` if no per-sample JSONs are present.
    """
    sample_jsons: List[str] = []
    for sample_dir in sorted(Path(job_dir).glob("seed-*_sample-*")):
        if sample_dir.is_dir():
            sample_jsons.extend(str(p) for p in sorted(sample_dir.glob("*summary_confidences.json")))
    if sample_jsons:
        return sample_jsons
    return sorted(glob.glob(os.path.join(job_dir, '*summary_confidences.json')))


def find_json_files(base_path: str) -> Dict[str, List[str]]:
    id_files: Dict[str, List[str]] = {}
    base = os.path.abspath(base_path)
    if _check_folder_structure(base):
        jsons = _collect_job_summary_jsons(base)
        if jsons:
            id_files[os.path.basename(base)] = jsons
        return id_files
    for dir_name in sorted(os.listdir(base)):
        dir_path = os.path.join(base, dir_name)
        if not os.path.isdir(dir_path) or dir_name.startswith('.'):
            continue
        jsons = _collect_job_summary_jsons(dir_path)
        if jsons:
            id_files[dir_name] = jsons
    return id_files


# ===========================================================================
# PAPDscan workflow
# ===========================================================================

def run_papdscan_analysis(base_path: str, output_dir: str, max_workers: int,
                           timeout: int, batch_size: int,
                           timeline: Optional[TimelineManager] = None):
    valid_folders = find_valid_folders(base_path)
    if not valid_folders:
        if timeline:
            timeline.add_checkpoint("No valid prediction folders found")
        print("No valid prediction folders found")
        return None

    if timeline:
        timeline.start_step("PAPDscan structure analysis", len(valid_folders))
    print(f"Found {len(valid_folders)} valid folders")

    all_results = []
    successful_count = 0
    failed_count = 0
    total_batches = (len(valid_folders) + batch_size - 1) // batch_size

    for i in range(0, len(valid_folders), batch_size):
        batch = valid_folders[i:i + batch_size]
        batch_num = i // batch_size + 1
        if timeline:
            timeline.update_progress(batch_num, total_batches, "batches")
        print(f"\nProcessing batch {batch_num}/{total_batches} (size: {len(batch)})")

        with ProcessPoolExecutor(max_workers=min(max_workers, len(batch))) as executor:
            futures = [executor.submit(analyze_single_folder, f) for f in batch]
            for future in as_completed(futures):
                try:
                    result = future.result(timeout=timeout)
                    all_results.append(result)
                    if result['status'] == 'success':
                        successful_count += 1
                    else:
                        failed_count += 1
                        print(f"  {result['folder_name']} failed: {result.get('error', 'unknown error')}")
                except Exception as e:
                    failed_count += 1
                    logger.error(f"Batch processing error: {e}")
                    all_results.append(_create_error_result('unknown', str(e)))
        gc.collect()

    _save_papdscan_results(all_results, output_dir)
    if timeline:
        timeline.complete_step("PAPDscan structure analysis", successful_count, len(valid_folders))
    print(f"\nPAPDscan complete: {successful_count}/{len(valid_folders)} succeeded, {failed_count} failed")
    return all_results


def _save_papdscan_results(results: List[Dict], output_dir: str) -> None:
    output_path = Path(output_dir) / 'batch_analysis_results.csv'
    output_path.parent.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(results)
    column_order = ['folder_name', 'avg_rmsd', 'rmsd_max',
                    'avg_sasa', 'sasa_max', 'dihedral1_mean', 'dihedral_donor_mean',
                    'dihedral3_mean', 'sequence']
    # Keep only columns that exist
    existing_cols = [c for c in column_order if c in df.columns]
    df[existing_cols].to_csv(output_path, index=False, float_format='%.4f')
    print(f"PAPDscan results saved to: {output_path}")


# ===========================================================================
# AF3 workflow
# ===========================================================================

def run_af3_analysis(base_path: str, output_dir: str, max_workers: int,
                     timeline: Optional[TimelineManager] = None):
    id_files = find_json_files(base_path)
    if not id_files:
        if timeline:
            timeline.add_checkpoint("No AlphaFold 3 JSON files found")
        print("No AlphaFold 3 JSON files found")
        return None

    all_file_infos = [(id_, fp) for id_, files in id_files.items() for fp in files]
    if timeline:
        timeline.start_step("AlphaFold 3 confidence analysis", len(all_file_infos))
    print(f"Found {len(all_file_infos)} JSON files")

    results: Dict[str, List[Dict]] = {}
    processed = 0
    with ProcessPoolExecutor(max_workers=max_workers) as executor:
        futures = [executor.submit(parse_single_json_file, fi) for fi in all_file_infos]
        for future in as_completed(futures):
            try:
                result = future.result(timeout=300)
                processed += 1
                if timeline and processed % 10 == 0:
                    timeline.update_progress(processed, len(all_file_infos), "JSON files")
                if result is not None:
                    results.setdefault(result['id'], []).append(result)
            except Exception as e:
                processed += 1
                logger.warning(f"JSON processing error: {e}")

    statistics = _calculate_af3_statistics(results)
    _save_af3_results(statistics, output_dir)
    if timeline:
        timeline.complete_step("AlphaFold 3 confidence analysis", len(results), len(id_files))
    return statistics


def _calculate_af3_statistics(results: Dict) -> Dict:
    statistics = {}
    for id_, files in results.items():
        def _avg(key):
            vals = [f[key] for f in files if f.get(key) is not None]
            return sum(vals) / len(vals) if vals else None
        def _min(key):
            vals = [f[key] for f in files if f.get(key) is not None]
            return min(vals) if vals else None

        iptm_vals = [f['iptm'] for f in files if f.get('iptm') is not None]
        ptm_vals = [f['ptm'] for f in files if f.get('ptm') is not None]
        if iptm_vals and ptm_vals:
            statistics[id_] = {
                'file_count': len(files),
                'iptm_avg': _avg('iptm'),
                'iptm_min': _min('iptm'),
                'ptm_avg': _avg('ptm'),
                'ptm_min': _min('ptm'),
                'pae_01_avg': _avg('pae_01'),
                'pae_10_avg': _avg('pae_10'),
                'ranking_score_avg': _avg('ranking_score'),
            }
    return statistics


def _save_af3_results(statistics: Dict, output_dir: str) -> None:
    output_path = Path(output_dir) / 'iptm_ptm_pae_ranking_statistics.csv'
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = ['id', 'iptm_avg', 'iptm_min', 'ptm_avg', 'ptm_min',
                  'pae_01_avg', 'pae_10_avg', 'ranking_score_avg']
    with open(output_path, 'w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for id_, stats in statistics.items():
            writer.writerow({'id': id_, **{k: stats.get(k) for k in fieldnames[1:]}})
    print(f"AlphaFold 3 results saved to: {output_path}")


# ===========================================================================
# Merge results
# ===========================================================================

def merge_results(output_dir: str,
                  timeline: Optional[TimelineManager] = None) -> Optional[str]:
    if timeline:
        timeline.start_step("Merge results")

    papdscan_file = Path(output_dir) / 'batch_analysis_results.csv'
    af3_file = Path(output_dir) / 'iptm_ptm_pae_ranking_statistics.csv'
    final_output = Path(output_dir) / 'combined_analysis_results.csv'

    try:
        if not papdscan_file.exists():
            if timeline:
                timeline.add_checkpoint("PAPDscan results file not found")
            print("PAPDscan results file not found")
            return None

        df_papdscan = pd.read_csv(papdscan_file)
        print(f"PAPDscan table shape: {df_papdscan.shape}")
        if 'dihedral1_mean' in df_papdscan.columns:
            df_papdscan['dihedral1_mean_final'] = df_papdscan['dihedral1_mean'].apply(
                lambda x: min(x, 180 - x) if pd.notna(x) else float('nan')
            )

        if 'dihedral_donor_mean' in df_papdscan.columns:
            df_papdscan['dihedral_donor_final'] = df_papdscan['dihedral_donor_mean'].apply(
                lambda x: min(x, abs(180 - x)) if pd.notna(x) else float('nan')
            )

        if af3_file.exists():
            df_af3 = pd.read_csv(af3_file)
            print(f"AlphaFold 3 table shape: {df_af3.shape}")
            af3_merge = df_af3[['id', 'iptm_avg', 'ranking_score_avg']].rename(
                columns={'id': 'folder_name'})
            df_merged = pd.merge(df_papdscan, af3_merge, on='folder_name', how='left')
        else:
            print("AlphaFold 3 results file not found; saving PAPDscan results only")
            df_merged = df_papdscan

        df_merged.to_csv(final_output, index=False, float_format='%.4f')
        print(f"Merged results saved to: {final_output}")

        if timeline:
            matched = df_merged.get('iptm_avg', pd.Series()).notna().sum()
            timeline.complete_step("Merge results", matched, len(df_merged))

        return str(final_output)

    except Exception as e:
        if timeline:
            timeline.add_checkpoint(f"Error merging results: {e}")
        logger.error(f"Error merging results: {e}")
        return None


def check_existing_results(output_dir: str) -> Dict:
    papdscan_file = Path(output_dir) / 'batch_analysis_results.csv'
    af3_file = Path(output_dir) / 'iptm_ptm_pae_ranking_statistics.csv'
    return {
        'papdscan_exists': papdscan_file.exists(),
        'af3_exists': af3_file.exists(),
        'papdscan_file': str(papdscan_file),
        'af3_file': str(af3_file),
    }


# ===========================================================================
# CLI
# ===========================================================================

def main():
    parser = argparse.ArgumentParser(description='Unified structure analysis runner (v5)')
    parser.add_argument('--max-workers', type=int, default=None,
                        help='Maximum number of parallel workers (auto-detected by default)')
    parser.add_argument('--timeout', type=int, default=3600,
                        help='Per-task timeout in seconds')
    parser.add_argument('--batch-size', type=int, default=50,
                        help='Batch size')
    parser.add_argument('--path', type=str, default='.',
                        help='Input base directory')
    parser.add_argument('--output-dir', type=str, default=None,
                        help='Output directory (defaults to --path)')
    parser.add_argument('--skip-papdscan', action='store_true',
                        help='Skip PAPDscan structure analysis')
    parser.add_argument('--skip-af3', action='store_true',
                        help='Skip AlphaFold 3 confidence analysis')
    parser.add_argument('--force', action='store_true',
                        help='Force rerun of all steps')
    args = parser.parse_args()

    max_workers = args.max_workers or max(1, cpu_count() - 5)
    base_path = str(Path(args.path).resolve())
    output_dir = str(Path(args.output_dir).resolve()) if args.output_dir else base_path
    Path(output_dir).mkdir(parents=True, exist_ok=True)

    logging.basicConfig(level=logging.INFO,
                        format='%(asctime)s %(levelname)s %(message)s')

    timeline = TimelineManager()

    print("=" * 80)
    print("Unified structure analysis runner (v5)")
    print("=" * 80)
    print(f"Input path : {base_path}")
    print(f"Output dir : {output_dir}")
    print(f"Max workers: {max_workers}")
    print(f"Timeout    : {args.timeout}s")
    print(f"Batch size : {args.batch_size}")
    print("=" * 80)

    timeline.add_checkpoint("Starting unified analysis pipeline")

    if not args.force:
        existing = check_existing_results(output_dir)
        if existing['papdscan_exists']:
            print(f"Existing PAPDscan results found: {existing['papdscan_file']}; skipping")
            args.skip_papdscan = True
            timeline.add_checkpoint("Existing PAPDscan results found; skipping")
        if existing['af3_exists']:
            print(f"Existing AF3 results found: {existing['af3_file']}; skipping")
            args.skip_af3 = True
            timeline.add_checkpoint("Existing AF3 results found; skipping")
    else:
        print("Force mode: rerunning all steps")
        timeline.add_checkpoint("Force mode enabled")

    try:
        if not args.skip_papdscan:
            run_papdscan_analysis(base_path, output_dir, max_workers,
                                  args.timeout, args.batch_size, timeline)
        else:
            timeline.add_checkpoint("Skipping PAPDscan analysis")

        if not args.skip_af3:
            run_af3_analysis(base_path, output_dir, max_workers, timeline)
        else:
            timeline.add_checkpoint("Skipping AlphaFold 3 analysis")

        merged = merge_results(output_dir, timeline)
        timeline.get_summary()

        print("\n" + "=" * 80)
        if merged:
            print(f"Analysis complete. Final output: {merged}")
            timeline.add_checkpoint("Analysis pipeline completed successfully")
            sys.exit(0)
        else:
            print("Some steps failed")
            timeline.add_checkpoint("Analysis pipeline failed")
            sys.exit(1)

    except KeyboardInterrupt:
        timeline.add_checkpoint("Interrupted by user")
        print("\nInterrupted by user")
        timeline.get_summary()
        sys.exit(1)
    except Exception as e:
        timeline.add_checkpoint(f"Execution error: {e}")
        logger.error(f"Execution error: {e}", exc_info=True)
        timeline.get_summary()
        sys.exit(1)


if __name__ == "__main__":
    main()
