#!/usr/bin/env python3
"""
Coordinate Transformation Script for IBEX Data

This script transforms IBEX data files from standard ecliptic coordinates
to ribbon-centered coordinates using quaternion rotations.

Author: Adam Ratka
"""

import os
import numpy as np
import pandas as pd
from pyquaternion import Quaternion

import sys
sys.path.append(os.path.join(os.path.dirname(__file__), '..'))
from utils import xyz, j2000, create_ribbon_centering_quaternion


def transform_data_file(input_path, output_path, quaternion):
    """
    Transform a single IBEX data file to ribbon-centered coordinates.

    Parameters
    ----------
    input_path : str
        Path to input data file
    output_path : str
        Path for output transformed file
    quaternion : Quaternion
        Quaternion representing the rotation

    Returns
    -------
    pd.DataFrame
        Transformed data
    """
    # Read data file (skip header rows)
    df = pd.read_csv(
        input_path,
        sep='\t',
        names=['latitude', 'longitude', 'energy_1', 'uncert_1',
               'energy_2', 'uncert_2', 'energy_3', 'uncert_3',
               'energy_4', 'uncert_4', 'energy_5', 'uncert_5',
               'energy_6', 'uncert_6'],
        skiprows=13
    )

    # Convert lat/lon to Cartesian vectors
    vectors = [xyz(df.latitude[i], df.longitude[i]) for i in range(len(df))]

    # Apply quaternion rotation
    transformed_vectors = [quaternion.rotate(v) for v in vectors]

    # Convert back to spherical coordinates
    new_coords = [j2000(v[0], v[1], v[2]) for v in transformed_vectors]

    # Create DataFrame with transformed coordinates
    df_transformed = pd.DataFrame(new_coords, columns=['rc_lat', 'rc_long'])

    # Add to original data
    df['rc_lat'] = df_transformed['rc_lat']
    df['rc_long'] = df_transformed['rc_long']

    # Save transformed data
    df.to_csv(output_path, sep='\t', float_format='%.6f', index=False)

    return df


def batch_transform_directory(input_dir, output_dir, quaternion):
    """
    Transform all data files in a directory.

    Parameters
    ----------
    input_dir : str
        Directory containing input files
    output_dir : str
        Directory for output files
    quaternion : Quaternion
        Quaternion for transformation

    Returns
    -------
    int
        Number of files processed
    """
    os.makedirs(output_dir, exist_ok=True)

    files = [f for f in os.listdir(input_dir) if not f.startswith('.')]
    print(f"Found {len(files)} files to transform")

    for i, filename in enumerate(files, 1):
        input_path = os.path.join(input_dir, filename)
        output_path = os.path.join(output_dir, f'rc_{filename}')

        print(f"  [{i}/{len(files)}] Processing {filename}...")

        try:
            transform_data_file(input_path, output_path, quaternion)
        except Exception as e:
            print(f"    Error: {e}")

    return len(files)


if __name__ == '__main__':
    print("=" * 60)
    print("IBEX Coordinate Transformation")
    print("=" * 60)

    # Create quaternion for ribbon centering
    print("\nCreating ribbon-centering quaternion...")
    quaternion = create_ribbon_centering_quaternion(
        center_lat=40.38,
        center_lon=218.13
    )

    # Transform data files
    input_directory = 'Data/some-data'
    output_directory = 'Data/remapped_data'

    if os.path.exists(input_directory):
        print(f"\nTransforming files from {input_directory}...")
        n_processed = batch_transform_directory(
            input_directory,
            output_directory,
            quaternion
        )
        print(f"\nComplete! Processed {n_processed} files.")
    else:
        print(f"\nInput directory not found: {input_directory}")
        print("Skipping transformation.")
