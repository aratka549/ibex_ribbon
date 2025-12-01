# IBEX Ribbon Distance Estimation - Detailed Methodology

**Project Mentor**: Dr. Paul Janzen

## Scientific Background

### The IBEX Ribbon
The Interstellar Boundary Explorer (IBEX) discovered an unexpected ribbon-like enhancement in energetic neutral atom (ENA) flux across the sky. The ribbon forms a near-circle centered approximately at ecliptic coordinates (40°, 218°), with enhanced flux compared to surrounding regions.

### Research Question
**What is the distance from Earth to the IBEX ribbon?**

## Approach

### Core Concept
If the ribbon is produced by charge-exchange of solar wind protons at some distance from the Sun, then:

1. Solar wind particles travel **outward** from the Sun to the ribbon location
2. At the ribbon, charge-exchange produces ENAs
3. ENAs travel **back** toward Earth where IBEX detects them
4. The energy of detected ENAs depends on their initial energy (related to solar wind)

By comparing **temporal variations** in:
- IBEX ENA flux (measured 2009-2019)
- Solar wind properties (measured near Earth)

We can potentially determine the **time delay** between solar wind emission and ENA detection, which gives us the round-trip distance.

### Key Assumptions

1. **Radial propagation**: Solar wind flows radially outward from the Sun
2. **Single-scattering**: ENAs are created by a single charge-exchange event
3. **Ribbon is stationary**: Distance doesn't change significantly over 11 years
4. **Solar wind speed**: Approximately constant at ~500 km/s (reduced by 10% for pickup ions and termination shock effects)
5. **H-atom ENAs**: Detected particles are neutral hydrogen atoms

## Implementation

### Step 1: Coordinate Transformation

**Goal**: Simplify analysis by centering the ribbon at the celestial north pole

**Method**: Quaternion rotation
- Input: Ecliptic coordinates (lat, lon)
- Transform: Rotate so ribbon center (40.38°, 218.13°) → (90°, 0°)
- Benefit: Can integrate flux over latitude to get clean longitudinal profiles

**Implementation**: `src/utils/quaternion_transforms.py`

#### Understanding Quaternions for 3D Rotations

**What are Quaternions?**

Quaternions are a mathematical extension of complex numbers to four dimensions, represented as:

```
q = w + xi + yj + zk
```

where `w, x, y, z` are real numbers, and `i, j, k` are imaginary units satisfying:
- i² = j² = k² = -1
- ij = k, jk = i, ki = j
- ji = -k, kj = -i, ik = -j

For rotations, we use **unit quaternions** where w² + x² + y² + z² = 1.

**Why Use Quaternions Instead of Euler Angles or Rotation Matrices?**

1. **No Gimbal Lock**: Euler angles (roll, pitch, yaw) suffer from gimbal lock where two rotation axes align, losing a degree of freedom. Quaternions avoid this entirely.

2. **Compact Representation**: Only 4 numbers vs. 9 for a 3×3 rotation matrix

3. **Efficient Computation**: Faster for successive rotations and smooth interpolation (SLERP)

4. **Numerical Stability**: Less susceptible to rounding errors than matrix multiplication

5. **Direct Physical Interpretation**: A quaternion encodes rotation as:
   - **Axis**: The vector (x, y, z) defines the rotation axis
   - **Angle**: w = cos(θ/2) where θ is the rotation angle

**How Quaternions Rotate Vectors**

To rotate a 3D point **p** = (px, py, pz) by quaternion **q**:

1. Represent the point as a pure quaternion: **p'** = 0 + pxi + pyj + pzk
2. Compute the rotation: **p'_rotated** = **q** × **p'** × **q***
   - where **q*** is the conjugate quaternion: w - xi - yj - zk
   - × represents quaternion multiplication
3. Extract the rotated coordinates from the imaginary part of **p'_rotated**

**Example**: Rotation by 90° around the z-axis
```
q = cos(45°) + 0i + 0j + sin(45°)k = 0.707 + 0.707k
Point (1, 0, 0) rotates to (0, 1, 0)
```

**Application to IBEX Ribbon Centering**

The ribbon appears as a curved arc in ecliptic coordinates, making flux integration difficult. We need to rotate the celestial sphere so the ribbon center (lat=40.38°, lon=218.13°) moves to the north pole (lat=90°, lon=0°).

**Step-by-step process:**

1. **Convert to 3D Cartesian**:
   - Ribbon center in ecliptic → 3D vector **v_ribbon**
   - North pole → 3D vector **v_pole** = (0, 0, 1)

2. **Find rotation axis**:
   - Axis = **v_ribbon** × **v_pole** (cross product)
   - This gives a vector perpendicular to both

3. **Find rotation angle**:
   - θ = arccos(**v_ribbon** · **v_pole**) (dot product)

4. **Construct quaternion**:
   ```python
   q = cos(θ/2) + sin(θ/2) × (axis_x i + axis_y j + axis_z k)
   ```

5. **Apply to all sky positions**: For each IBEX data point at (lat, lon):
   - Convert to 3D Cartesian vector
   - Rotate using q × p × q*
   - Convert back to spherical coordinates
   - Result: Ribbon is now centered at the pole!

6. **Additional alignment rotation**: Apply a -176° rotation around the new pole to align the ribbon's longitudinal structure

**Code Implementation** (from `src/utils/quaternion_transforms.py`):

```python
def create_ribbon_centering_quaternion(center_lat, center_lon, additional_rotation=-176):
    """Create quaternion to rotate ribbon center to north pole."""
    # Convert ribbon center to 3D vector
    ribbon_xyz = j2000(center_lat, center_lon)

    # North pole vector
    north_pole = np.array([0, 0, 1])

    # Rotation axis (perpendicular to both)
    axis = crossp(ribbon_xyz, north_pole)
    axis = normalize(axis)

    # Rotation angle
    angle = np.arccos(dotp(ribbon_xyz, north_pole))

    # Create quaternion
    q = Quaternion(axis=axis, angle=angle)

    # Additional rotation for alignment
    q_align = Quaternion(axis=[0, 0, 1], degrees=additional_rotation)

    return q_align * q  # Compose rotations
```

**Result**: After quaternion rotation, the ribbon appears as a symmetric band around the pole in the new coordinate system, making longitudinal integration straightforward.

**Additional Resources:**

For an intuitive, interactive introduction to quaternions with visual demonstrations:
- [Quaternions and 3D Rotation - Interactive Explanation](https://eater.net/quaternions) by Ben Eater
  - Comprehensive visual guide with interactive videos
  - Makes the mathematics more intuitive through geometric visualization
  - Highly recommended for understanding quaternion rotations

### Step 2: Data Binning and Averaging

**Goal**: Create sky maps from discrete IBEX observations

**Method**:
- Bin sky into 6° × 6° pixels (30 lat bins × 60 lon bins)
- Use uncertainty-weighted averaging:
  ```
  flux_avg[i,j] = Σ(flux_k / σ_k²) / Σ(1 / σ_k²)
  ```
- Process all 5 ESA energy channels (710, 1110, 1740, 2730, 4290 eV)

**Implementation**: `src/utils/quaternion_transforms.py::bin_sky_map()`

### Step 3: Extract Temporal Signal

**Goal**: Get time series of ribbon flux in the "nose" direction

**Method**:
- Sum flux across latitudes → longitudinal profile
- Extract mean flux in nose region (longitude bins 4-13, roughly 18-84°)
- Repeat for all years (2009-2019) and all ESA channels

**Result**: 5 time series (one per ESA) of 11 points each (one per year)

**Implementation**: `src/ribbon_analysis.py`

### Step 4: Distance Estimation via Cross-Correlation

**Goal**: Find distance that best aligns IBEX and solar wind temporal variations

**For each test distance D:**

1. **Compute travel times** for each ESA channel:
   ```
   t_back[ESA] = D / v_ENA[ESA]
   t_out = D / v_SW
   t_total[ESA] = t_back[ESA] + t_out
   ```

2. **Time-shift IBEX data** backward:
   ```
   t_ribbon[year, ESA] = year_detected - t_total[ESA]
   ```

3. **Interpolate** all 5 ESA channels onto common time grid

4. **Sum** interpolated fluxes to create composite signal

5. **Correlate** with solar wind flux measurements:
   ```
   correlation[D] = Σ(SW_flux[t] × IBEX_flux[t])
   ```

**Best distance** = distance with maximum correlation

**Implementation**: `src/distance_estimation.py`

## Physical Parameters

| Parameter | Value | Source |
|-----------|-------|--------|
| Ribbon center | (40.38°, 218.13°) | IBEX observations |
| ESA 2 energy | 710 eV | IBEX instrument |
| ESA 3 energy | 1110 eV | IBEX instrument |
| ESA 4 energy | 1740 eV | IBEX instrument |
| ESA 5 energy | 2730 eV | IBEX instrument |
| ESA 6 energy | 4290 eV | IBEX instrument |
| Solar wind speed | 500 km/s × 0.9 | Typical value, reduced for pickup ions |
| Proton mass | 1.67 × 10⁻²⁷ kg | Physical constant |
| AU | 1.496 × 10¹¹ m | Physical constant |

## Potential Improvements

### 1. Time-Varying Solar Wind Speed
**Current**: Uses constant 500 km/s
**Improvement**: Use actual measured solar wind speeds for each year
**Impact**: More accurate travel time calculations

### 2. Statistical Uncertainty Analysis
**Current**: No formal error bars on distance estimate
**Improvement**:
- Bootstrap resampling to estimate uncertainty
- Propagate IBEX flux uncertainties through analysis
- Quantify correlation significance

### 3. Multiple Correlation Metrics
**Current**: Uses simple cross-correlation (dot product)
**Improvement**: Try normalized correlation, Pearson coefficient, or more sophisticated metrics

### 4. Energy-Dependent Analysis
**Current**: Sums all ESA channels
**Improvement**:
- Analyze each ESA channel separately
- Check for energy-dependent distance (would indicate issue with assumptions)

### 5. Geometric Effects
**Current**: Assumes radial SW flow and single scattering
**Improvement**:
- Account for Earth's orbital motion
- Consider magnetic field geometry
- Model oblique trajectories

### 6. Seasonal/Solar Cycle Effects
**Current**: Annual averages
**Improvement**:
- Use higher time resolution (months)
- Account for solar cycle modulation

## Known Limitations

1. **Limited temporal baseline**: Only 11 years of data
2. **Coarse binning**: 6° pixels may smooth out fine structure
3. **Single longitude range**: Only analyzes "nose" direction
4. **Simplified physics**: Doesn't include full MHD or charge-exchange physics
5. **Correlation method**: Simple correlation may miss complex relationships

## Validation

Potential validation approaches:
1. Compare with independent ribbon distance estimates from literature
2. Check consistency across different sky regions
3. Verify time-shift makes physical sense (positive times, reasonable distances)
4. Test robustness to parameter variations

## References

- McComas et al. (2009) "Global Observations of the Interstellar Interaction from IBEX"
- Schwadron et al. (2011) "Ribbon Formation Theory"
- Zirnstein et al. (2019) "Investigating the IBEX Ribbon"
