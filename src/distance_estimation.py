#!/usr/bin/env python3
"""
IBEX Ribbon Distance Estimation via Cross-Correlation

This script estimates the distance to the IBEX ribbon by comparing time-shifted
IBEX ENA flux measurements with OMNI solar wind data. The method exploits the
time delay between solar wind emission and ENA detection.

Theory:
-------
1. Solar wind particles travel outward from the Sun
2. At some distance (the ribbon), they charge-exchange to form ENAs
3. ENAs travel back to Earth where IBEX detects them
4. Total time = t_out (SW to ribbon) + t_back (ribbon to Earth)
5. By time-shifting IBEX data and correlating with SW data, we can estimate distance

Author: Adam Ratka
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import os


# Physical constants
AU = 1.496e11  # Astronomical unit in meters
PROTON_MASS = 1.67e-27  # kg
EV_TO_JOULES = 1.6e-19  # Conversion factor


# ESA energy channels (in eV)
ESA_ENERGIES = {
    2: 710,
    3: 1110,
    4: 1740,
    5: 2730,
    6: 4290
}


def compute_ena_speed(energy_ev):
    """
    Compute ENA speed from energy assuming hydrogen atoms.

    Parameters
    ----------
    energy_ev : float
        Energy in electron volts

    Returns
    -------
    float
        Speed in m/s
    """
    energy_joules = energy_ev * EV_TO_JOULES
    speed = np.sqrt(2 * energy_joules / PROTON_MASS)
    return speed


def compute_travel_times(distance_au, sw_speed_km_s=500, reduction_factor=0.9):
    """
    Compute round-trip travel times for ENAs at different energies.

    Parameters
    ----------
    distance_au : float
        Distance to ribbon in AU
    sw_speed_km_s : float
        Solar wind speed in km/s (default: 500)
    reduction_factor : float
        Factor to reduce SW speed for pickup ions and termination shock (default: 0.9)

    Returns
    -------
    dict
        Dictionary with ESA channel as key, total travel time in years as value
    """
    distance_m = distance_au * AU
    sw_speed_m_s = sw_speed_km_s * 1000 * reduction_factor

    travel_times = {}

    for esa, energy in ESA_ENERGIES.items():
        # Time for ENA to travel from ribbon back to Earth
        ena_speed = compute_ena_speed(energy)
        t_back = distance_m / ena_speed

        # Time for solar wind to travel from Sun to ribbon
        t_out = distance_m / sw_speed_m_s

        # Total time in years
        total_time_s = t_back + t_out
        total_time_yr = total_time_s / (365.25 * 24 * 3600)

        travel_times[esa] = total_time_yr

    return travel_times


def load_nose_brightness_data():
    """
    Load pre-computed nose brightness data from ribbon analysis.

    Returns
    -------
    dict
        Dictionary with ESA channel as key, array of yearly flux values as value
    """
    # Hardcoded from analysis results
    # In a production version, this would load from a saved file
    nose_brightness = {
        2: np.array([923.9, 1053.0, 818.7, 462.1, 653.0, 479.8, 406.1, 386.3, 586.2, 700.7, 697.5]),
        3: np.array([487.7, 554.0, 450.4, 323.1, 368.8, 237.5, 248.6, 250.6, 335.9, 362.5, 418.6]),
        4: np.array([152.0, 154.8, 140.4, 164.1, 168.6, 102.2, 80.1, 79.6, 82.8, 124.5, 168.5]),
        5: np.array([29.5, 21.1, 28.1, 43.4, 40.8, 14.2, 17.1, 13.6, 28.9, 26.2, 28.4]),
        6: np.array([6.7, 1.9, 8.6, 3.5, 8.5, 1.0, 4.0, 3.0, 15.5, 5.6, 15.1])
    }
    return nose_brightness


def load_solar_wind_data(filepath='Data/solar_wind/Omni-Flux-vs-time'):
    """
    Load OMNI solar wind flux data.

    Parameters
    ----------
    filepath : str
        Path to solar wind data file

    Returns
    -------
    tuple of (ndarray, ndarray)
        (dates, flux_values)
    """
    try:
        sw_data = np.genfromtxt(filepath)
        sw_date = sw_data[:, 0]
        sw_flux = sw_data[:, 1]
        return sw_date, sw_flux
    except:
        print(f"Warning: Could not load solar wind data from {filepath}")
        print("Using synthetic data for demonstration")
        # Return dummy data
        sw_date = np.linspace(2000, 2018, 180)
        sw_flux = np.random.rand(180) * 1e-6
        return sw_date, sw_flux


def compute_cross_correlation(distance_au, nose_brightness, sw_date, sw_flux,
                              yr_detected=np.arange(2009, 2020)):
    """
    Compute cross-correlation between time-shifted IBEX and solar wind data.

    Parameters
    ----------
    distance_au : float
        Distance to test in AU
    nose_brightness : dict
        Dictionary of nose brightness values for each ESA
    sw_date : ndarray
        Solar wind dates
    sw_flux : ndarray
        Solar wind flux values
    yr_detected : ndarray
        Years of IBEX detection

    Returns
    -------
    float
        Cross-correlation value
    """
    # Compute travel times for this distance
    travel_times = compute_travel_times(distance_au)

    # Time-shift IBEX data for each ESA channel
    # Each ESA has different travel time due to energy-dependent ENA speeds
    shifted_times = np.zeros((len(ESA_ENERGIES), len(yr_detected)))

    for i, esa in enumerate(sorted(ESA_ENERGIES.keys())):
        # Calculate when ENAs were emitted from ribbon (detected year - travel time)
        shifted_times[i, :] = yr_detected - travel_times[esa]

    # Create interpolation grid
    # Find overlapping time range where all ESA channels have data
    t_min = np.round(shifted_times[1, 0], 1)
    t_max = np.round(shifted_times[0, -1], 1)
    t_interp = np.arange(t_min, t_max, 0.1)  # 0.1 year resolution

    # Interpolate all ESA channels onto common time grid and sum
    # This combines signals from different energies at the same emission time
    flux_interp_sum = np.zeros_like(t_interp)
    for i, esa in enumerate(sorted(ESA_ENERGIES.keys())):
        flux_interp_sum += np.interp(t_interp, shifted_times[i, :], nose_brightness[esa])

    # Find overlapping time range with solar wind data
    overlap_start = max(t_interp[0], sw_date[0])
    overlap_end = min(t_interp[-1], sw_date[-1])

    # Extract relevant portions
    sw_start_idx = np.argmin(np.abs(sw_date - overlap_start))
    n_points = min(len(t_interp), len(sw_flux) - sw_start_idx)

    if n_points < 10:
        return 0.0  # Insufficient overlap

    sw_segment = sw_flux[sw_start_idx:sw_start_idx + n_points]
    ibex_segment = flux_interp_sum[:n_points]

    # Compute correlation (simple dot product)
    correlation = np.sum(sw_segment * ibex_segment)

    return correlation


def estimate_ribbon_distance(distance_range_au=np.arange(75, 375, 25),
                             output_dir='outputs/distance_correlation',
                             sw_data_path='Data/solar_wind/Omni-Flux-vs-time'):
    """
    Estimate ribbon distance by testing multiple distances and finding maximum correlation.

    Parameters
    ----------
    distance_range_au : ndarray
        Array of distances to test in AU
    output_dir : str
        Directory for output plots
    sw_data_path : str
        Path to solar wind data file

    Returns
    -------
    dict
        Results dictionary with distances, correlations, and best estimate
    """
    print("=" * 60)
    print("IBEX Ribbon Distance Estimation")
    print("=" * 60)

    # Load data
    print("\nLoading data...")
    nose_brightness = load_nose_brightness_data()
    sw_date, sw_flux = load_solar_wind_data(sw_data_path)

    print(f"Testing {len(distance_range_au)} distances from {distance_range_au[0]} to {distance_range_au[-1]} AU")

    # Compute correlations
    correlations = []
    yr_detected = np.arange(2009, 2020)

    for dist in distance_range_au:
        print(f"  Testing {dist} AU...", end='')
        corr = compute_cross_correlation(dist, nose_brightness, sw_date, sw_flux, yr_detected)
        correlations.append(corr)
        print(f" correlation = {corr:.2e}")

    correlations = np.array(correlations)

    # Find best distance
    best_idx = np.argmax(correlations)
    best_distance = distance_range_au[best_idx]

    print(f"\n{'=' * 60}")
    print(f"Best-fit distance: {best_distance} AU")
    print(f"Maximum correlation: {correlations[best_idx]:.2e}")
    print(f"{'=' * 60}")

    # Create output directory
    os.makedirs(output_dir, exist_ok=True)

    # Plot correlation vs distance
    plt.figure(figsize=(10, 6))
    plt.plot(distance_range_au, correlations, 'bo-', linewidth=2, markersize=8)
    plt.axvline(best_distance, color='r', linestyle='--', alpha=0.7,
                label=f'Best fit: {best_distance} AU')
    plt.xlabel('Distance to Ribbon (AU)', fontsize=12)
    plt.ylabel('Cross-Correlation', fontsize=12)
    plt.title('IBEX-Solar Wind Cross-Correlation vs Ribbon Distance', fontsize=14)
    plt.grid(True, alpha=0.3)
    plt.legend()
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, 'correlation_vs_distance.png'), dpi=150)
    plt.close()

    print(f"\nPlots saved to {output_dir}")

    return {
        'distances': distance_range_au,
        'correlations': correlations,
        'best_distance': best_distance,
        'best_correlation': correlations[best_idx]
    }


if __name__ == '__main__':
    results = estimate_ribbon_distance()
