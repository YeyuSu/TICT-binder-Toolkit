"""
Affinity analysis module

Analyzes Boltz2 affinity results, including:
- Affinity prediction values and probabilities
- SASA (Solvent Accessible Surface Area)
- Dihedral angles
- Confidence scores
"""

import json
import time
import logging
import numpy as np
import pandas as pd
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple
import multiprocessing as mp

from tict_toolkit.config import DEFAULT_MAX_WORKERS
from tict_toolkit.utils.pymol_utils import run_pymol_script

logger = logging.getLogger(__name__)

# BioPython imports
try:
    from Bio.PDB import MMCIFParser, SASA
    HAS_BIOPYTHON = True
except ImportError:
    HAS_BIOPYTHON = False
    logger.warning("BioPython not installed, SASA calculation will be skipped")

# PyMOL imports
try:
    import pymol
    from pymol import cmd
    HAS_PYMOL = True
except ImportError:
    HAS_PYMOL = False
    logger.warning("PyMOL not installed, dihedral calculation will be skipped")


def calculate_sasa_biopython(cif_file: Path, ligand_residue_name: str = "PAPDL") -> float:
    """
    Calculate ligand SASA using BioPython
    
    Args:
        cif_file: Path to CIF file
        ligand_residue_name: Ligand residue name
        
    Returns:
        SASA value in Å²
    """
    if not HAS_BIOPYTHON:
        return np.nan
    
    try:
        parser = MMCIFParser(QUIET=True)
        structure = parser.get_structure("complex", str(cif_file))
        
        # Calculate SASA using Shrake-Rupley algorithm
        sr = SASA.ShrakeRupley()
        sr.compute(structure, level="R")
        
        # Find ligand residue and get SASA
        total_sasa = 0.0
        found = False
        for model in structure:
            for chain in model:
                for residue in chain:
                    if residue.resname == ligand_residue_name:
                        total_sasa += residue.sasa
                        found = True
        
        if not found:
            logger.warning(f"Ligand residue {ligand_residue_name} not found")
            return 0.0
        
        return round(total_sasa, 2)
        
    except Exception as e:
        logger.error(f"Error calculating SASA: {e}")
        return np.nan


def calculate_dihedral_angle(p1: np.ndarray, p2: np.ndarray, p3: np.ndarray, p4: np.ndarray) -> float:
    """
    Calculate dihedral angle defined by 4 points
    
    Args:
        p1, p2, p3, p4: 4 point coordinates (3D vectors)
        
    Returns:
        Dihedral angle in degrees
    """
    try:
        # Calculate 3 vectors
        b1 = p2 - p1
        b2 = p3 - p2
        b3 = p4 - p3
        
        # Normalize b2
        b2_norm = b2 / np.linalg.norm(b2)
        
        # Calculate normal vectors
        n1 = np.cross(b1, b2)
        n2 = np.cross(b2, b3)
        
        # Normalize normal vectors
        n1 = n1 / np.linalg.norm(n1)
        n2 = n2 / np.linalg.norm(n2)
        
        # Calculate dihedral angle
        m1 = np.cross(n1, b2_norm)
        x = np.dot(n1, n2)
        y = np.dot(m1, n2)
        
        angle = np.degrees(np.arctan2(y, x))
        
        return round(angle, 2)
        
    except Exception as e:
        logger.error(f"Error calculating dihedral angle: {e}")
        return np.nan


def calculate_plane_dihedral(plane1_points: List[np.ndarray], plane2_points: List[np.ndarray]) -> float:
    """
    Calculate dihedral angle between two planes
    
    Args:
        plane1_points: 3 points defining plane 1
        plane2_points: 3 points defining plane 2
        
    Returns:
        Dihedral angle in degrees
    """
    try:
        # Calculate normal vector of plane 1
        v1 = plane1_points[1] - plane1_points[0]
        v2 = plane1_points[2] - plane1_points[0]
        normal1 = np.cross(v1, v2)
        normal1 = normal1 / np.linalg.norm(normal1)
        
        # Calculate normal vector of plane 2
        v3 = plane2_points[1] - plane2_points[0]
        v4 = plane2_points[2] - plane2_points[0]
        normal2 = np.cross(v3, v4)
        normal2 = normal2 / np.linalg.norm(normal2)
        
        # Calculate angle between normal vectors
        cos_angle = np.dot(normal1, normal2)
        cos_angle = np.clip(cos_angle, -1.0, 1.0)
        angle = np.degrees(np.arccos(np.abs(cos_angle)))
        
        return round(angle, 2)
        
    except Exception as e:
        logger.error(f"Error calculating plane dihedral: {e}")
        return np.nan


def calculate_dihedrals_pymol(cif_file: Path, ligand_residue_name: str = "PAPDL") -> Tuple[float, float]:
    """
    Calculate dihedral angles using PyMOL
    
    Args:
        cif_file: Path to CIF file
        ligand_residue_name: Ligand residue name
        
    Returns:
        Tuple of (dihedral1, dihedral3)
    """
    if not HAS_PYMOL:
        return np.nan, np.nan
    
    try:
        # Initialize PyMOL (silent mode)
        pymol.finish_launching(['pymol', '-c'])
        
        # Load CIF file
        obj_name = cif_file.stem
        cmd.load(str(cif_file), obj_name)
        
        # Calculate dihedral1: C15-C7-C8-C9
        try:
            dihedral1 = cmd.get_dihedral(
                f"{obj_name} and resn {ligand_residue_name} and name C15",
                f"{obj_name} and resn {ligand_residue_name} and name C7",
                f"{obj_name} and resn {ligand_residue_name} and name C8",
                f"{obj_name} and resn {ligand_residue_name} and name C9"
            )
            dihedral1 = round(dihedral1, 2)
        except Exception as e:
            logger.warning(f"Error calculating dihedral1: {e}")
            dihedral1 = np.nan
        
        # Calculate dihedral3: plane C4C5C6 vs plane C7C8C9
        try:
            coords_c4 = cmd.get_coords(f"{obj_name} and resn {ligand_residue_name} and name C4")[0]
            coords_c5 = cmd.get_coords(f"{obj_name} and resn {ligand_residue_name} and name C5")[0]
            coords_c6 = cmd.get_coords(f"{obj_name} and resn {ligand_residue_name} and name C6")[0]
            coords_c7 = cmd.get_coords(f"{obj_name} and resn {ligand_residue_name} and name C7")[0]
            coords_c8 = cmd.get_coords(f"{obj_name} and resn {ligand_residue_name} and name C8")[0]
            coords_c9 = cmd.get_coords(f"{obj_name} and resn {ligand_residue_name} and name C9")[0]
            
            plane1_points = [coords_c4, coords_c5, coords_c6]
            plane2_points = [coords_c7, coords_c8, coords_c9]
            
            dihedral3 = calculate_plane_dihedral(plane1_points, plane2_points)
            
        except Exception as e:
            logger.warning(f"Error calculating dihedral3: {e}")
            dihedral3 = np.nan
        
        # Cleanup
        cmd.delete(obj_name)
        
        return dihedral1, dihedral3
        
    except Exception as e:
        logger.error(f"Error in PyMOL processing: {e}")
        return np.nan, np.nan


def process_single_folder(folder_path: Path) -> Optional[Dict[str, Any]]:
    """
    Process a single result folder
    
    Args:
        folder_path: Path to result folder
        
    Returns:
        Result dictionary or None if failed
    """
    folder_name = folder_path.name
    logger.info(f"Processing: {folder_name}")
    
    result = {
        'folder_name': folder_name,
        'affinity_value_mean': np.nan,
        'affinity_value_std': np.nan,
        'binding_prob_mean': np.nan,
        'binding_prob_std': np.nan,
        'SASA': np.nan,
        'dihedral1': np.nan,
        'dihedral1_final': np.nan,
        'dihedral3': np.nan,
        'confidence_score': np.nan
    }
    
    try:
        # 1. Read affinity JSON
        affinity_file = folder_path / f"affinity_{folder_name}.json"
        if affinity_file.exists():
            with open(affinity_file, 'r') as f:
                affinity_data = json.load(f)
            
            # Extract affinity_pred_value
            pred_values = [
                affinity_data.get('affinity_pred_value', np.nan),
                affinity_data.get('affinity_pred_value1', np.nan),
                affinity_data.get('affinity_pred_value2', np.nan)
            ]
            pred_values = [v for v in pred_values if not np.isnan(v)]
            
            if pred_values:
                result['affinity_value_mean'] = round(np.mean(pred_values), 4)
                result['affinity_value_std'] = round(np.std(pred_values, ddof=1), 4) if len(pred_values) > 1 else 0.0
            
            # Extract affinity_probability_binary
            prob_values = [
                affinity_data.get('affinity_probability_binary', np.nan),
                affinity_data.get('affinity_probability_binary1', np.nan),
                affinity_data.get('affinity_probability_binary2', np.nan)
            ]
            prob_values = [v for v in prob_values if not np.isnan(v)]
            
            if prob_values:
                result['binding_prob_mean'] = round(np.mean(prob_values), 4)
                result['binding_prob_std'] = round(np.std(prob_values, ddof=1), 4) if len(prob_values) > 1 else 0.0
        
        # 2. Read CIF file and calculate SASA and dihedrals
        cif_file = folder_path / f"{folder_name}_model_0.cif"
        if cif_file.exists():
            # Calculate SASA
            result['SASA'] = calculate_sasa_biopython(cif_file, "PAPDL")
            
            # Calculate dihedrals
            dihedral1, dihedral3 = calculate_dihedrals_pymol(cif_file, "PAPDL")
            result['dihedral1'] = dihedral1
            if not np.isnan(dihedral1):
                dihedral1_final = min(abs(dihedral1), 180 - abs(dihedral1))
                result['dihedral1_final'] = round(dihedral1_final, 2)
            result['dihedral3'] = dihedral3
        
        # 3. Read confidence JSON
        confidence_file = folder_path / f"confidence_{folder_name}_model_0.json"
        if confidence_file.exists():
            with open(confidence_file, 'r') as f:
                confidence_data = json.load(f)
            
            result['confidence_score'] = round(confidence_data.get('confidence_score', np.nan), 4)
        
        return result
        
    except Exception as e:
        logger.error(f"Error processing {folder_name}: {e}")
        return result


def analyze_affinity_results(
    input_dir: Path,
    output_csv: Optional[Path] = None,
    max_workers: Optional[int] = None
) -> pd.DataFrame:
    """
    Analyze affinity results for all folders in directory
    
    Args:
        input_dir: Directory containing result folders
        output_csv: Optional output CSV file path
        max_workers: Maximum number of parallel workers
        
    Returns:
        DataFrame with analysis results
    """
    # Get all subfolders
    subfolders = [f for f in input_dir.iterdir() 
                  if f.is_dir() and not f.name.startswith('.')]
    
    if not subfolders:
        logger.warning("No subfolders found")
        return pd.DataFrame()
    
    logger.info(f"Found {len(subfolders)} folders to process")
    
    # Set up parallel processing
    if max_workers is None:
        max_workers = max(1, mp.cpu_count() - 5)
    
    logger.info(f"Starting parallel processing with {max_workers} worker(s)...")
    start_time = time.time()
    
    # Process in parallel
    with mp.Pool(processes=max_workers) as pool:
        logger.info(f"Launching {max_workers} worker(s)...")
        results = pool.map(process_single_folder, subfolders)
    
    # Filter out None results
    results = [r for r in results if r is not None]
    
    end_time = time.time()
    total_time = end_time - start_time
    
    logger.info("\nParallel processing complete.")
    logger.info(f"Total time: {total_time:.2f}s")
    if len(subfolders) > 0:
        logger.info(f"Average per folder: {total_time/len(subfolders):.2f}s")
    
    # Convert to DataFrame
    df = pd.DataFrame(results)
    df = df.sort_values('folder_name')
    
    # Save to CSV if requested
    if output_csv:
        df.to_csv(output_csv, index=False)
        logger.info(f"Results saved to {output_csv}")
    
    return df

