"""
Coordinate transformation and vector math utilities for IBEX data analysis.

This module provides functions for converting between spherical (latitude/longitude)
and Cartesian coordinate systems, as well as basic vector operations.
"""

import numpy as np


def d2r(degrees):
    """
    Convert degrees to radians.

    Parameters
    ----------
    degrees : float or array-like
        Angle(s) in degrees

    Returns
    -------
    float or ndarray
        Angle(s) in radians
    """
    return degrees / 180. * np.pi


def r2d(radians):
    """
    Convert radians to degrees.

    Parameters
    ----------
    radians : float or array-like
        Angle(s) in radians

    Returns
    -------
    float or ndarray
        Angle(s) in degrees
    """
    return radians * 180. / np.pi


def dotp(a, b):
    """
    Compute dot product of two 3D vectors.

    Parameters
    ----------
    a : array-like, shape (3,)
        First vector
    b : array-like, shape (3,)
        Second vector

    Returns
    -------
    float
        Dot product a · b
    """
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def crossp(a, b):
    """
    Compute cross product of two 3D vectors.

    Parameters
    ----------
    a : array-like, shape (3,)
        First vector
    b : array-like, shape (3,)
        Second vector

    Returns
    -------
    ndarray, shape (3,)
        Cross product a × b
    """
    x = a[1] * b[2] - a[2] * b[1]
    y = a[2] * b[0] - a[0] * b[2]
    z = a[0] * b[1] - a[1] * b[0]
    return np.array((x, y, z))


def magv(a):
    """
    Compute magnitude (length) of a 3D vector.

    Parameters
    ----------
    a : array-like, shape (3,)
        Input vector

    Returns
    -------
    float
        Vector magnitude ||a||
    """
    return np.sqrt(dotp(a, a))


def normalize(a):
    """
    Normalize a 3D vector to unit length.

    Parameters
    ----------
    a : array-like, shape (3,)
        Input vector

    Returns
    -------
    ndarray, shape (3,)
        Unit vector in direction of a
    """
    return a / magv(a)


def xyz(lat, lon):
    """
    Convert spherical coordinates (latitude, longitude) to Cartesian (x, y, z).

    Uses the convention where latitude is measured from the equator
    and longitude is measured from the +x axis.

    Parameters
    ----------
    lat : float
        Latitude in degrees
    lon : float
        Longitude in degrees

    Returns
    -------
    ndarray, shape (3,)
        Cartesian coordinates (x, y, z)
    """
    x = np.sin(d2r(90. - lat)) * np.cos(d2r(lon))
    y = np.sin(d2r(90. - lat)) * np.sin(d2r(lon))
    z = np.cos(d2r(90. - lat))
    return np.array((x, y, z))


def j2000(x, y, z):
    """
    Convert Cartesian coordinates (x, y, z) to ecliptic spherical (latitude, longitude).

    Handles numerical precision issues by treating very small values as zero.
    Ensures longitude is in range [0, 360).

    Parameters
    ----------
    x : float
        X coordinate
    y : float
        Y coordinate
    z : float
        Z coordinate

    Returns
    -------
    ndarray, shape (2,)
        Array containing [latitude, longitude] in degrees
    """
    # Handle numerical precision
    if abs(x) < 1e-10:
        x = 0
    if abs(y) < 1e-10:
        y = 0
    if abs(z) < 1e-10:
        z = 0

    # Calculate latitude (colatitude from north pole)
    r = np.sqrt(x**2 + y**2 + z**2)
    theta = 90 - r2d(np.arccos(z / r))

    # Calculate longitude
    phi = r2d(np.arctan2(y, x))
    if phi < 0:
        phi += 360

    return np.array((theta, phi))
