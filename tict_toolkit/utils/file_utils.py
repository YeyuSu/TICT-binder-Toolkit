"""
File utility functions
"""

import csv
import logging
from pathlib import Path
from typing import List, Optional, Set, Tuple

logger = logging.getLogger(__name__)


def structure_id_from_path(cif_file: Path) -> str:
    """Use the CIF stem as the structure id. Do not strip _model or _0."""
    return Path(cif_file).stem


def find_cif_files(
    base_dir: Path,
    pattern: str = "*_model*.cif",
    recursive: bool = True,
    exclude_seed_dirs: bool = True
) -> List[Path]:
    """
    Find all CIF files matching pattern
    
    Args:
        base_dir: Base directory to search
        pattern: File pattern to match
        recursive: Whether to search recursively
        exclude_seed_dirs: Whether to exclude seed-* directories
        
    Returns:
        List of CIF file paths
    """
    if not base_dir.exists():
        logger.warning(f"Directory does not exist: {base_dir}")
        return []
    
    cif_files = []
    
    if recursive:
        for cif_file in base_dir.rglob(pattern):
            # Exclude seed directories if requested
            if exclude_seed_dirs and 'seed-' in str(cif_file):
                continue
            cif_files.append(cif_file)
    else:
        for cif_file in base_dir.glob(pattern):
            if exclude_seed_dirs and 'seed-' in str(cif_file):
                continue
            cif_files.append(cif_file)
    
    return sorted(cif_files)


def validate_csv_format(csv_file: Path, required_columns: Set[str]) -> Tuple[bool, Optional[str]]:
    """
    Validate CSV file format
    
    Args:
        csv_file: Path to CSV file
        required_columns: Set of required column names
        
    Returns:
        Tuple of (is_valid, error_message)
    """
    try:
        with open(csv_file, 'r', encoding='utf-8') as f:
            reader = csv.DictReader(f)
            columns = set(reader.fieldnames or [])
            
            if not required_columns.issubset(columns):
                missing = required_columns - columns
                return False, f"Missing required columns: {missing}"
            
            # Check at least one row
            first_row = next(reader, None)
            if first_row is None:
                return False, "CSV file is empty"
            
            return True, None
            
    except FileNotFoundError:
        return False, f"CSV file not found: {csv_file}"
    except Exception as e:
        return False, f"Error reading CSV: {e}"


def load_filter_names(filter_file: Path) -> Set[str]:
    """
    Load filter names from CSV or Excel file
    
    Args:
        filter_file: Path to filter file (CSV or Excel)
        
    Returns:
        Set of filter names
    """
    names = set()
    
    try:
        if filter_file.suffix.lower() == '.xlsx':
            try:
                import pandas as pd
                df = pd.read_excel(filter_file)
                
                # Try common column names
                name_column = None
                for col in ['name', 'folder_name', 'binder_id', 'id', 'Name', 'Folder_Name', 'Binder_ID', 'ID']:
                    if col in df.columns:
                        name_column = col
                        break
                
                if name_column is None:
                    name_column = df.columns[0]
                
                for name in df[name_column].dropna():
                    name_str = str(name).strip()
                    if name_str:
                        names.add(Path(name_str).stem)
                        
            except ImportError:
                raise ImportError("pandas is required to read xlsx files. Install with: pip install pandas openpyxl")
        
        elif filter_file.suffix.lower() == '.csv':
            with open(filter_file, 'r', encoding='utf-8') as f:
                reader = csv.DictReader(f)
                
                # Try common column names
                name_column = None
                for col in ['name', 'folder_name', 'binder_id', 'id', 'Name', 'Folder_Name', 'Binder_ID', 'ID']:
                    if col in reader.fieldnames:
                        name_column = col
                        break
                
                if name_column is None:
                    name_column = reader.fieldnames[0] if reader.fieldnames else None
                
                if name_column:
                    for row in reader:
                        name_str = str(row[name_column]).strip()
                        if name_str:
                            names.add(Path(name_str).stem)
        
        else:
            raise ValueError(f"Unsupported file format: {filter_file.suffix}")
        
        logger.info(f"Loaded {len(names)} names from filter file: {filter_file}")
        return names
        
    except Exception as e:
        logger.error(f"Error loading filter file {filter_file}: {e}")
        raise

