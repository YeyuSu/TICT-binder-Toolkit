#!/usr/bin/env python3
"""
Generate YAML files from mutation sequences
"""

import argparse
import logging
import sys
from pathlib import Path

# Add parent directory to path
sys.path.insert(0, str(Path(__file__).parent.parent))

from tict_toolkit.yaml_generator import generate_yaml_from_mutations
from tict_toolkit.config import (
    BINDER_TYPE_SMALLMOLECULE,
    BINDER_TYPE_PROTEIN,
    BINDER_TYPE_DNA,
    DEFAULT_TARGET_CHAIN
)

logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s'
)
logger = logging.getLogger(__name__)


def main():
    parser = argparse.ArgumentParser(
        description='Generate YAML files from mutation sequences'
    )
    
    parser.add_argument(
        '--input-csv', '-i',
        type=str,
        required=True,
        help='Input CSV file with mutations'
    )
    
    parser.add_argument(
        '--template', '-t',
        type=str,
        required=True,
        help='YAML template file path'
    )
    
    parser.add_argument(
        '--output-dir', '-o',
        type=str,
        default='yaml_files',
        help='Output directory for YAML files (default: yaml_files)'
    )
    
    parser.add_argument(
        '--type',
        choices=['smallmolecule_binder', 'protein_binder', 'dna_binder'],
        default=BINDER_TYPE_SMALLMOLECULE,
        help='Binder type (default: smallmolecule_binder)'
    )
    
    parser.add_argument(
        '--target-chain',
        type=str,
        default=DEFAULT_TARGET_CHAIN,
        help=f'Target chain ID (default: {DEFAULT_TARGET_CHAIN})'
    )
    
    parser.add_argument(
        '--residue-chain',
        type=str,
        default=None,
        help='Residue chain ID for constraint (default: same as target-chain)'
    )
    
    parser.add_argument(
        '--suffix',
        type=str,
        default=None,
        help='Output filename suffix (overrides auto-detection)'
    )
    
    parser.add_argument(
        '--overwrite',
        action='store_true',
        help='Overwrite existing YAML files'
    )
    
    args = parser.parse_args()
    
    mutations_csv = Path(args.input_csv)
    if not mutations_csv.exists():
        logger.error(f"Input CSV file does not exist: {mutations_csv}")
        sys.exit(1)
    
    template_file = Path(args.template)
    if not template_file.exists():
        logger.error(f"Template file does not exist: {template_file}")
        sys.exit(1)
    
    output_dir = Path(args.output_dir)
    
    logger.info(f"Generating YAML files from {mutations_csv}")
    logger.info(f"Using template: {template_file}")
    logger.info(f"Output directory: {output_dir}")
    
    # Generate YAML files
    success_count, error_count, error_list = generate_yaml_from_mutations(
        mutations_csv=mutations_csv,
        template_file=template_file,
        output_dir=output_dir,
        binder_type=args.type,
        target_chain=args.target_chain,
        residue_chain=args.residue_chain,
        output_suffix=args.suffix,
        overwrite=args.overwrite
    )
    
    logger.info(f"Generated {success_count} YAML files")
    if error_count > 0:
        logger.warning(f"Encountered {error_count} errors")
        if len(error_list) <= 10:
            for err in error_list:
                logger.warning(f"  {err['mutation_id']}: {err['error']}")


if __name__ == '__main__':
    main()

