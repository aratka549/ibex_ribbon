#!/usr/bin/env python3
"""
IBEX Ribbon Flux Analysis

This script analyzes IBEX ribbon data across multiple years and energy channels,
performing coordinate transformations to center the ribbon and computing
temporal flux variations.

Author: Adam Ratka
"""

import numpy as np
import pandas as pd
import os
import matplotlib.pyplot as plt
from pyquaternion import Quaternion

# Import shared utilities
import sys
sys.path.append(os.path.join(os.path.dirname(__file__), '..'))
from utils import (
    xyz, j2000, create_ribbon_centering_quaternion,
    transform_sky_coordinates, bin_sky_map
)


# Configuration
RIBBON_CENTER = (40.38, 218.13)  # (lat, lon) in degrees
NOSE_DIRECTION = (5, 183)  # (lat, lon) in degrees
ESA_CHANNELS = [2, 3, 4, 5, 6]  # Energy channel numbers
YEARS = range(2009, 2020)
LAT_BINS = 30  # 6° bins
LON_BINS = 60  # 6° bins


def load_ribbon_data(year, data_dir='Data/ribbon_seperated_data/CG_Ram_Map_Data_2009_2019/Ribbon'):
    """
    Load IBEX ribbon data for a specific year.

    Parameters
    ----------
    year : int
        Year of data to load
    data_dir : str
        Directory containing data files

    Returns
    -------
    pd.DataFrame
        DataFrame with columns for latitude, longitude, and ESA fluxes/uncertainties
    """
    filename = f'{year}_CG_Ecliptic_RIBBON_v10.txt'
    filepath = os.path.join(data_dir, filename)

    column_names = ['latitude', 'longitude']
    for esa in ESA_CHANNELS:
        column_names.extend([f'esa_{esa}', f'esa_{esa}_unc'])

    data = pd.read_csv(filepath, sep=r'\s+', names=column_names, skiprows=9)
    return data


def create_sky_maps(data, quaternion, esa_channel):
    """
    Create original and ribbon-centered sky maps for a given ESA channel.

    Parameters
    ----------
    data : pd.DataFrame
        IBEX data
    quaternion : Quaternion
        Rotation quaternion for centering
    esa_channel : int
        ESA channel number (2-6)

    Returns
    -------
    tuple of (ndarray, ndarray)
        (original_map, centered_map) - both shape (LAT_BINS, LON_BINS)
    """
    value_col = f'esa_{esa_channel}'
    unc_col = f'esa_{esa_channel}_unc'

    # Original sky map
    original_map = bin_sky_map(data, value_col=value_col, unc_col=unc_col,
                               lat_bins=LAT_BINS, lon_bins=LON_BINS)

    # Transform coordinates
    data_transformed = transform_sky_coordinates(data, quaternion)

    # Centered sky map
    centered_map = bin_sky_map(data_transformed,
                               lat_col='remapped_lat',
                               lon_col='remapped_long',
                               value_col=value_col,
                               unc_col=unc_col,
                               lat_bins=LAT_BINS,
                               lon_bins=LON_BINS)

    return original_map, centered_map


def compute_longitudinal_flux(sky_map):
    """
    Sum flux across latitudes to get longitudinal profile.

    Parameters
    ----------
    sky_map : ndarray, shape (lat_bins, lon_bins)
        2D sky map

    Returns
    -------
    ndarray, shape (lon_bins,)
        Flux summed over latitude bins
    """
    return np.nansum(sky_map, axis=0)


def extract_nose_flux(longitudinal_flux, lon_range=(4, 13)):
    """
    Extract mean flux in the nose direction from longitudinal profile.

    Parameters
    ----------
    longitudinal_flux : ndarray
        1D array of flux vs longitude bin
    lon_range : tuple of int
        (start_bin, end_bin) for nose region

    Returns
    -------
    float
        Mean flux in nose direction
    """
    return np.mean(longitudinal_flux[lon_range[0]:lon_range[1]+1])


def plot_sky_map(sky_map, title, output_path):
    """
    Create and save a 2D sky map plot.

    Parameters
    ----------
    sky_map : ndarray, shape (lat_bins, lon_bins)
        2D sky map data
    title : str
        Plot title
    output_path : str
        Full path where to save the plot
    """
    fig, ax = plt.subplots(figsize=(12, 6))

    # Create a masked array to handle NaN values
    masked_data = np.ma.masked_invalid(sky_map)

    # Get dimensions
    lat_bins, lon_bins = sky_map.shape

    # Set extent to show degrees: longitude [0, 360], latitude [-90, 90]
    # With origin='upper', extent is [left, right, bottom, top]
    # bottom=-90 (at bottom of image), top=90 (at top of image)
    extent = [0, 360, -90, 90]

    # Plot with color scale using degree coordinates
    im = ax.imshow(masked_data, origin='upper', aspect='auto', cmap='viridis',
                   interpolation='nearest', extent=extent)

    # Set background color for NaN values
    ax.set_facecolor('#440154')  # Dark purple (viridis colormap low value)

    # Add colorbar
    cbar = plt.colorbar(im, ax=ax, label='Flux (counts)')

    # Labels and title
    ax.set_xlabel('Longitude (degrees)', fontsize=12)
    ax.set_ylabel('Latitude (degrees)', fontsize=12)
    ax.set_title(title, fontsize=14)
    ax.grid(True, alpha=0.3, linestyle='--', color='white', linewidth=0.5)

    plt.tight_layout()
    plt.savefig(output_path, dpi=150, bbox_inches='tight')
    plt.close()


def analyze_temporal_variation(data_dir='Data/ribbon_seperated_data/CG_Ram_Map_Data_2009_2019/Ribbon',
                               output_dir='outputs/flux_analysis'):
    """
    Analyze temporal variation of ribbon flux across all years and ESA channels.

    Parameters
    ----------
    data_dir : str
        Directory containing input data
    output_dir : str
        Directory for output plots

    Returns
    -------
    dict
        Dictionary containing analysis results
    """
    print("Creating ribbon centering quaternion...")
    quaternion = create_ribbon_centering_quaternion(
        center_lat=RIBBON_CENTER[0],
        center_lon=RIBBON_CENTER[1],
        additional_rotation=-176
    )

    # Store results
    all_maps = {esa: {'original': [], 'centered': [], 'longitudinal': []}
                for esa in ESA_CHANNELS}
    nose_brightness = {esa: [] for esa in ESA_CHANNELS}

    # Create directory structure for sky maps
    maps_base_dir = 'outputs/maps'
    os.makedirs(maps_base_dir, exist_ok=True)

    print("Processing data by year...")
    for year in YEARS:
        print(f"  Year {year}...")
        data = load_ribbon_data(year, data_dir)

        # Create year directories
        year_orig_dir = os.path.join(maps_base_dir, 'new_original', str(year))
        year_cent_dir = os.path.join(maps_base_dir, 'new_centered', str(year))
        os.makedirs(year_orig_dir, exist_ok=True)
        os.makedirs(year_cent_dir, exist_ok=True)

        for esa in ESA_CHANNELS:
            orig_map, cent_map = create_sky_maps(data, quaternion, esa)
            long_flux = compute_longitudinal_flux(cent_map)
            nose_flux = extract_nose_flux(long_flux)

            all_maps[esa]['original'].append(orig_map)
            all_maps[esa]['centered'].append(cent_map)
            all_maps[esa]['longitudinal'].append(long_flux)
            nose_brightness[esa].append(nose_flux)

            # Save sky map plots
            orig_path = os.path.join(year_orig_dir, f'esa_{esa}.png')
            cent_path = os.path.join(year_cent_dir, f'esa_{esa}.png')

            plot_sky_map(orig_map, f'{year} ESA {esa} - Original Coordinates', orig_path)
            plot_sky_map(cent_map, f'{year} ESA {esa} - Ribbon Centered', cent_path)

    # Create output directory if needed
    os.makedirs(output_dir, exist_ok=True)

    # Plot temporal variation for each ESA
    print("Generating temporal variation plots...")
    years_array = np.array(list(YEARS))

    plt.figure(figsize=(10, 6))
    for esa in ESA_CHANNELS:
        plt.plot(years_array, nose_brightness[esa], 'o-', label=f'ESA {esa}')

    plt.title('Mean Ribbon Flux vs Time\n(Nose Direction)', fontsize=14)
    plt.xlabel('Year', fontsize=12)
    plt.ylabel('Flux (counts)', fontsize=12)
    plt.legend(title='ESA', loc='upper right')
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, 'temporal_variation_all_esa.png'), dpi=150)
    plt.close()

    print(f"\nResults saved:")
    print(f"  - Temporal variation plot: {output_dir}")
    print(f"  - Sky maps: {maps_base_dir}/")
    print(f"    - Original coordinates: {maps_base_dir}/new_original/")
    print(f"    - Ribbon-centered: {maps_base_dir}/new_centered/")
    print(f"  - Total maps saved: {len(YEARS) * len(ESA_CHANNELS) * 2}")

    return {
        'nose_brightness': nose_brightness,
        'all_maps': all_maps,
        'quaternion': quaternion
    }


if __name__ == '__main__':
    print("=" * 60)
    print("IBEX Ribbon Flux Analysis")
    print("=" * 60)

    results = analyze_temporal_variation()

    print("\nAnalysis complete!")
    print(f"Processed {len(YEARS)} years of data across {len(ESA_CHANNELS)} ESA channels")
