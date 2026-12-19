#!/usr/bin/env python3
"""
Generate mutation sequences from interface residue analysis
"""

import argparse
import logging
import sys
from pathlib import Path

# Add parent directory to path
sys.path.insert(0, str(Path(__file__).parent.parent))

from tict_toolkit.mutation import generate_mutations

logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s'
)
logger = logging.getLogger(__name__)


def main():
    parser = argparse.ArgumentParser(
        description='Generate mutation sequences from interface residue analysis'
    )
    
    parser.add_argument(
        '--input-csv', '-i',
        type=str,
        required=True,
        help='Input CSV file with interface residues'
    )
    
    parser.add_argument(
        '--cif-dir', '-d',
        type=str,
        default=None,
        help='Directory containing CIF files (default: input CSV directory)'
    )
    
    parser.add_argument(
        '--output', '-o',
        type=str,
        default=None,
        help='Output CSV file path'
    )
    
    parser.add_argument(
        '--workers', '-w',
        type=int,
        default=None,
        help='Number of parallel workers'
    )
    
    args = parser.parse_args()
    
    input_csv = Path(args.input_csv)
    if not input_csv.exists():
        logger.error(f"Input CSV file does not exist: {input_csv}")
        sys.exit(1)
    
    cif_dir = Path(args.cif_dir) if args.cif_dir else input_csv.parent
    
    # Set output file
    if args.output:
        output_csv = Path(args.output)
    else:
        output_csv = input_csv.parent / 'mutations.csv'
    
    logger.info("=" * 60)
    logger.info("Generating mutated sequences")
    logger.info(f"Input file: {input_csv}")
    logger.info(f"CIF directory: {cif_dir}")
    logger.info("=" * 60)
    
    # Generate mutations
    mutations, failed_binders = generate_mutations(
        input_csv=input_csv,
        cif_dir=cif_dir,
        output_csv=output_csv,
        max_workers=args.workers
    )
    
    logger.info("=" * 60)
    logger.info(f"Done! Generated {len(mutations)} mutations")
    if failed_binders:
        logger.warning(f"Failed: {len(failed_binders)} binder(s)")
    logger.info(f"Results saved to: {output_csv}")
    logger.info("=" * 60)


if __name__ == '__main__':
    main()

