#!/usr/bin/env python3
"""
IBEX Ribbon Distance Analysis - Main Pipeline

This script runs the complete IBEX ribbon analysis pipeline:
1. Coordinate transformation to center the ribbon
2. Temporal flux analysis across years and energy channels
3. Distance estimation via cross-correlation with solar wind data

Usage:
    python run_analysis.py [--skip-transform] [--skip-flux] [--skip-distance]

Author: Adam Ratka
"""

import argparse
import sys
import os

# Add src directory to path
sys.path.append('src')


def run_coordinate_transformation():
    """Run coordinate transformation step."""
    print("\n" + "=" * 70)
    print("STEP 1: COORDINATE TRANSFORMATION")
    print("=" * 70)

    from coordinate_transformation import batch_transform_directory, create_ribbon_centering_quaternion

    quaternion = create_ribbon_centering_quaternion(40.38, 218.13)

    input_dir = 'Data/some-data'
    output_dir = 'Data/remapped_data'

    if os.path.exists(input_dir):
        n_files = batch_transform_directory(input_dir, output_dir, quaternion)
        print(f"Transformed {n_files} files")
    else:
        print(f"Warning: Input directory {input_dir} not found. Skipping.")


def run_flux_analysis():
    """Run temporal flux analysis."""
    print("\n" + "=" * 70)
    print("STEP 2: TEMPORAL FLUX ANALYSIS")
    print("=" * 70)

    from ribbon_analysis import analyze_temporal_variation

    results = analyze_temporal_variation()
    print("Flux analysis complete!")
    return results


def run_distance_estimation():
    """Run distance estimation."""
    print("\n" + "=" * 70)
    print("STEP 3: DISTANCE ESTIMATION")
    print("=" * 70)

    from distance_estimation import estimate_ribbon_distance
    import numpy as np

    results = estimate_ribbon_distance(
        distance_range_au=np.arange(75, 375, 25)
    )
    print(f"\nBest-fit distance: {results['best_distance']} AU")
    return results


def main():
    """Main analysis pipeline."""
    parser = argparse.ArgumentParser(
        description='Run IBEX ribbon distance analysis pipeline'
    )
    parser.add_argument('--skip-transform', action='store_true',
                       help='Skip coordinate transformation step')
    parser.add_argument('--skip-flux', action='store_true',
                       help='Skip flux analysis step')
    parser.add_argument('--skip-distance', action='store_true',
                       help='Skip distance estimation step')

    args = parser.parse_args()

    print("\n" + "=" * 70)
    print(" " * 15 + "IBEX RIBBON DISTANCE ANALYSIS")
    print(" " * 20 + "Full Analysis Pipeline")
    print("=" * 70)

    # Step 1: Coordinate Transformation
    if not args.skip_transform:
        try:
            run_coordinate_transformation()
        except Exception as e:
            print(f"Error in coordinate transformation: {e}")
            print("Continuing to next step...")

    # Step 2: Flux Analysis
    if not args.skip_flux:
        try:
            flux_results = run_flux_analysis()
        except Exception as e:
            print(f"Error in flux analysis: {e}")
            print("Continuing to next step...")

    # Step 3: Distance Estimation
    if not args.skip_distance:
        try:
            distance_results = run_distance_estimation()
        except Exception as e:
            print(f"Error in distance estimation: {e}")

    print("\n" + "=" * 70)
    print(" " * 20 + "ANALYSIS COMPLETE!")
    print("=" * 70)
    print("\nResults have been saved to the 'outputs/' directory.")
    print("Check outputs/flux_analysis/ and outputs/distance_correlation/")
    print("\n")


if __name__ == '__main__':
    main()
