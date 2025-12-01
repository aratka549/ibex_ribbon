"""
IBEX Ribbon Analysis Utilities

This module contains shared utility functions used across the IBEX ribbon analysis pipeline.
"""

from .coordinate_utils import (
    d2r,
    r2d,
    dotp,
    crossp,
    magv,
    normalize,
    xyz,
    j2000
)

from .quaternion_transforms import (
    create_ribbon_centering_quaternion,
    transform_sky_coordinates,
    bin_sky_map
)

__all__ = [
    'd2r',
    'r2d',
    'dotp',
    'crossp',
    'magv',
    'normalize',
    'xyz',
    'j2000',
    'create_ribbon_centering_quaternion',
    'transform_sky_coordinates',
    'bin_sky_map'
]
