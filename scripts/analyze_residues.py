#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Analyze interface or proximity residues
"""

import argparse
import logging
import sys
import io
from pathlib import Path

# Fix Windows console encoding
if sys.platform == 'win32':
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
    sys.stderr = io.TextIOWrapper(sys.stderr.buffer, encoding='utf-8', errors='replace')

# Add parent directory to path
sys.path.insert(0, str(Path(__file__).parent.parent))

from tict_toolkit.analysis import analyze_interface_residues, analyze_proximity_residues
from tict_toolkit.config import (
    DEFAULT_INTERFACE_DASA_CUTOFF,
    DEFAULT_PROXIMITY_CUTOFF
)

logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s'
)
logger = logging.getLogger(__name__)


def main():
    parser = argparse.ArgumentParser(
        description='Analyze interface or proximity residues'
    )
    
    parser.add_argument(
        '--type',
        choices=['interface', 'proximity'],
        required=True,
        help='Analysis type: interface (protein-protein) or proximity (small molecule/DNA)'
    )
    
    parser.add_argument(
        '--input-dir', '-i',
        type=str,
        required=True,
        help='Input directory containing CIF files'
    )
    
    parser.add_argument(
        '--chains',
        nargs='+',
        default=['B'],
        help='Target chain IDs for interface analysis (default: B)'
    )
    
    parser.add_argument(
        '--target-chain',
        type=str,
        default='B',
        help='Target chain ID for proximity analysis (default: B)'
    )
    
    parser.add_argument(
        '--query-chain',
        type=str,
        default='A',
        help='Query chain ID for proximity analysis (default: A)'
    )
    
    parser.add_argument(
        '--cutoff',
        type=float,
        default=None,
        help='Cutoff value (dASA for interface, distance in Å for proximity)'
    )
    
    parser.add_argument(
        '--output', '-o',
        type=str,
        default=None,
        help='Output CSV file path'
    )
    
    parser.add_argument(
        '--filter',
        type=str,
        default=None,
        help='Filter file (CSV or Excel) to limit processing'
    )
    
    parser.add_argument(
        '--workers', '-w',
        type=int,
        default=None,
        help='Number of parallel workers'
    )
    
    args = parser.parse_args()
    
    input_dir = Path(args.input_dir)
    if not input_dir.exists():
        logger.error(f"Input directory does not exist: {input_dir}")
        sys.exit(1)
    
    # Set default cutoff
    if args.cutoff is None:
        if args.type == 'interface':
            cutoff = DEFAULT_INTERFACE_DASA_CUTOFF
        else:
            cutoff = DEFAULT_PROXIMITY_CUTOFF
    else:
        cutoff = args.cutoff
    
    # Set output file
    if args.output:
        output_csv = Path(args.output)
    else:
        if args.type == 'interface':
            output_csv = input_dir / 'interface_residues.csv'
        else:
            output_csv = input_dir / 'proximity_residues.csv'
    
    filter_file = Path(args.filter) if args.filter else None
    
    logger.info("=" * 60)
    logger.info(f"Starting {args.type} residue analysis")
    logger.info("=" * 60)
    
    # Analyze residues
    if args.type == 'interface':
        results = analyze_interface_residues(
            input_dir=input_dir,
            target_chains=args.chains,
            cutoff=cutoff,
            output_csv=output_csv,
            max_workers=args.workers,
            filter_file=filter_file
        )
    else:
        results = analyze_proximity_residues(
            input_dir=input_dir,
            target_chain=args.target_chain,
            query_chain=args.query_chain,
            cutoff=cutoff,
            output_csv=output_csv,
            max_workers=args.workers,
            filter_file=filter_file
        )
    
    logger.info("=" * 60)
    logger.info(f"Done! Found {len(results)} residues")
    logger.info(f"Results saved to: {output_csv}")
    logger.info("=" * 60)


if __name__ == '__main__':
    main()

