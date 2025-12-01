"""
Quaternion-based coordinate transformations for centering the IBEX ribbon.

This module provides functions to rotate sky coordinates so that the ribbon
center is positioned at the north pole, simplifying analysis.
"""

import numpy as np
import pandas as pd
from pyquaternion import Quaternion
from .coordinate_utils import xyz, j2000, crossp, dotp, d2r


def create_ribbon_centering_quaternion(center_lat=40.38, center_lon=218.13,
                                       additional_rotation=None):
    """
    Create a quaternion to rotate the ribbon center to the north pole.

    Parameters
    ----------
    center_lat : float, optional
        Latitude of ribbon center in degrees (default: 40.38)
    center_lon : float, optional
        Longitude of ribbon center in degrees (default: 218.13)
    additional_rotation : float, optional
        Additional rotation angle around the centered axis in degrees

    Returns
    -------
    Quaternion
        Quaternion representing the rotation
    """
    # Ribbon center in Cartesian coordinates
    center_xyz = xyz(center_lat, center_lon)

    # Target position (north pole)
    north_xyz = xyz(90, 0)

    # Find rotation axis and angle
    rot_axis = crossp(center_xyz, north_xyz)
    rot_angle = np.arccos(dotp(center_xyz, north_xyz))

    # Create primary quaternion
    q1 = Quaternion(axis=rot_axis, angle=rot_angle)

    # Apply additional rotation if specified
    if additional_rotation is not None:
        transformed_center = q1.rotate(center_xyz)
        q2 = Quaternion(axis=transformed_center, angle=d2r(additional_rotation))
        return q1 * q2

    return q1


def transform_sky_coordinates(data, quaternion, lat_col='latitude', lon_col='longitude',
                              output_lat_col='remapped_lat', output_lon_col='remapped_long'):
    """
    Apply quaternion transformation to sky coordinates in a DataFrame.

    Parameters
    ----------
    data : pd.DataFrame
        DataFrame containing latitude and longitude columns
    quaternion : Quaternion
        Quaternion representing the rotation to apply
    lat_col : str, optional
        Name of latitude column (default: 'latitude')
    lon_col : str, optional
        Name of longitude column (default: 'longitude')
    output_lat_col : str, optional
        Name for output latitude column (default: 'remapped_lat')
    output_lon_col : str, optional
        Name for output longitude column (default: 'remapped_long')

    Returns
    -------
    pd.DataFrame
        DataFrame with added remapped coordinate columns
    """
    # Convert lat/lon to Cartesian vectors
    vectors = []
    for i in range(len(data)):
        vectors.append(xyz(data[lat_col].iloc[i], data[lon_col].iloc[i]))

    # Apply quaternion rotation
    transformed_vectors = [quaternion.rotate(v) for v in vectors]

    # Convert back to spherical coordinates
    new_coords = []
    for v in transformed_vectors:
        new_coords.append(j2000(v[0], v[1], v[2]))

    # Create new DataFrame with transformed coordinates
    df_transformed = pd.DataFrame(new_coords, columns=[output_lat_col, output_lon_col])

    # Add to original data
    result = data.copy()
    result[output_lat_col] = df_transformed[output_lat_col]
    result[output_lon_col] = df_transformed[output_lon_col]

    return result


def bin_sky_map(data, lat_col='latitude', lon_col='longitude',
                value_col='esa_4', unc_col='esa_4_unc',
                lat_bins=30, lon_bins=60):
    """
    Bin sky map data into a 2D grid with uncertainty weighting.

    Parameters
    ----------
    data : pd.DataFrame
        DataFrame containing sky map data
    lat_col : str
        Name of latitude column
    lon_col : str
        Name of longitude column
    value_col : str
        Name of column containing flux values
    unc_col : str
        Name of column containing uncertainties
    lat_bins : int
        Number of latitude bins (default: 30 for 6° bins)
    lon_bins : int
        Number of longitude bins (default: 60 for 6° bins)

    Returns
    -------
    ndarray, shape (lat_bins, lon_bins)
        2D array of uncertainty-weighted average flux values
    """
    data_array = np.zeros((lat_bins, lon_bins))
    inv_var_array = np.zeros((lat_bins, lon_bins))

    for i in range(len(data)):
        lat_bin = int((data[lat_col].iloc[i] + 90) / (180 / lat_bins))
        lon_bin = int(data[lon_col].iloc[i] / (360 / lon_bins))

        # Ensure bins are within bounds
        lat_bin = min(lat_bin, lat_bins - 1)
        lon_bin = min(lon_bin, lon_bins - 1)

        flux = data[value_col].iloc[i]
        unc = data[unc_col].iloc[i]

        # Skip if flux is invalid
        if np.isnan(flux) or flux < 0:
            continue

        if unc > 0:
            # Uncertainty-weighted averaging
            weight = 1.0 / (unc ** 2)
        else:
            # Equal weighting when uncertainty is unavailable
            weight = 1.0

        data_array[lat_bin, lon_bin] += flux * weight
        inv_var_array[lat_bin, lon_bin] += weight

    # Calculate weighted averages
    avg_array = np.full((lat_bins, lon_bins), np.nan)
    for lat in range(lat_bins):
        for lon in range(lon_bins):
            if inv_var_array[lat, lon] > 0:
                avg_array[lat, lon] = data_array[lat, lon] / inv_var_array[lat, lon]

    return avg_array
