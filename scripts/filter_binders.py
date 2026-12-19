#!/usr/bin/env python3
"""
Filter binders based on AF3 ipTM or Boltz2 binding probability
"""

import argparse
import logging
import sys
from pathlib import Path

# Add parent directory to path
sys.path.insert(0, str(Path(__file__).parent.parent))

from tict_toolkit.filtering import filter_af3_results, filter_boltz2_results
from tict_toolkit.config import (
    DEFAULT_AF3_IPTM_THRESHOLD,
    DEFAULT_BOLTZ2_BINDING_PROB_THRESHOLD
)

logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s'
)
logger = logging.getLogger(__name__)


def main():
    parser = argparse.ArgumentParser(
        description='Filter binders based on AF3 ipTM or Boltz2 binding probability'
    )
    
    parser.add_argument(
        '--type',
        choices=['af3', 'boltz2'],
        required=True,
        help='Filter type: af3 or boltz2'
    )
    
    parser.add_argument(
        '--input-dir', '-i',
        type=str,
        required=True,
        help='Input directory containing results'
    )
    
    parser.add_argument(
        '--threshold', '-t',
        type=float,
        default=None,
        help='Threshold value (default: 0.75 for AF3, 0.5 for Boltz2)'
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
    
    input_dir = Path(args.input_dir)
    if not input_dir.exists():
        logger.error(f"Input directory does not exist: {input_dir}")
        sys.exit(1)
    
    # Set default threshold
    if args.threshold is None:
        if args.type == 'af3':
            threshold = DEFAULT_AF3_IPTM_THRESHOLD
        else:
            threshold = DEFAULT_BOLTZ2_BINDING_PROB_THRESHOLD
    else:
        threshold = args.threshold
    
    # Set output file
    if args.output:
        output_csv = Path(args.output)
    else:
        if args.type == 'af3':
            output_csv = input_dir / 'filtered_af3_results.csv'
        else:
            output_csv = input_dir / 'filtered_boltz2_results.csv'
    
    logger.info("=" * 60)
    logger.info(f"Filtering {args.type} results with threshold: {threshold}")
    logger.info("=" * 60)
    
    # Filter results
    if args.type == 'af3':
        results = filter_af3_results(
            input_dir=input_dir,
            threshold=threshold,
            output_csv=output_csv,
            max_workers=args.workers
        )
    else:
        results = filter_boltz2_results(
            input_dir=input_dir,
            threshold=threshold,
            output_csv=output_csv,
            max_workers=args.workers
        )
    
    logger.info("=" * 60)
    logger.info(f"Done! Selected {len(results)} binders")
    logger.info(f"Results saved to: {output_csv}")
    logger.info("=" * 60)


if __name__ == '__main__':
    main()

