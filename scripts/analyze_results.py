#!/usr/bin/env python3
"""
Analyze Boltz2 affinity results
"""

import argparse
import logging
import sys
from pathlib import Path

# Add parent directory to path
sys.path.insert(0, str(Path(__file__).parent.parent))

from tict_toolkit.analysis import analyze_affinity_results

logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s'
)
logger = logging.getLogger(__name__)


def main():
    parser = argparse.ArgumentParser(
        description='Analyze Boltz2 affinity results'
    )
    
    parser.add_argument(
        '--input-dir', '-i',
        type=str,
        required=True,
        help='Input directory containing result folders'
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
    
    # Set output file
    if args.output:
        output_csv = Path(args.output)
    else:
        output_csv = input_dir / 'affinity_analysis.csv'
    
    logger.info("=" * 60)
    logger.info("Starting affinity results analysis")
    logger.info(f"Input directory: {input_dir}")
    logger.info("=" * 60)
    
    # Analyze results
    df = analyze_affinity_results(
        input_dir=input_dir,
        output_csv=output_csv,
        max_workers=args.workers
    )
    
    logger.info("=" * 60)
    logger.info(f"Done! Analyzed {len(df)} results")
    logger.info(f"Results saved to: {output_csv}")
    
    # Print summary statistics
    if len(df) > 0:
        logger.info("\nSummary statistics:")
        logger.info(f"  Total results: {len(df)}")
        logger.info(f"  Mean affinity: {df['affinity_value_mean'].mean():.4f}")
        logger.info(f"  Mean binding probability: {df['binding_prob_mean'].mean():.4f}")
        logger.info(f"  Mean confidence score: {df['confidence_score'].mean():.4f}")
    logger.info("=" * 60)


if __name__ == '__main__':
    main()

