# IBEX Ribbon Distance Estimation

A senior seminar project analyzing 11 years of NASA IBEX satellite data (2009-2019) to estimate the distance to the anomalous IBEX ribbon structure using energetic neutral atom (ENA) flux measurements and solar wind correlation analysis.

## Overview

The Interstellar Boundary Explorer (IBEX) satellite discovered an unexpected ribbon-like structure of enhanced energetic neutral atom emissions in the sky. This project attempts to determine the distance to this ribbon by exploiting the time delay between solar wind emissions and their detection as ENAs at IBEX.

### Scientific Background

The IBEX ribbon is a mysterious arc-shaped enhancement in the flux of energetic neutral atoms arriving from the edge of the heliosphere. The ribbon's origin and distance remain active areas of research. By comparing the temporal variations in:
- **IBEX ENA measurements** (particles traveling from the ribbon back to Earth)
- **Solar wind measurements** (OMNI data from near-Earth spacecraft)

we can potentially determine the round-trip time and thus estimate the ribbon's distance.

## Methodology

### 1. Coordinate Transformation
- The ribbon center is located at approximately (40.38°, 218.13°) in ecliptic coordinates
- Used quaternion rotations to transform sky maps, centering the ribbon at the north pole
- This simplifies analysis by allowing longitudinal integration of flux

**Example: 2009 ESA 2 Before and After Transformation**

<table>
<tr>
<td align="center"><b>Original Coordinates</b></td>
<td align="center"><b>Ribbon-Centered</b></td>
</tr>
<tr>
<td><img src="examples/maps/2009_esa2_original.png" width="400"/></td>
<td><img src="examples/maps/2009_esa2_centered.png" width="400"/></td>
</tr>
</table>

*The quaternion rotation centers the ribbon at the north pole, making it appear as a symmetric band that's easier to analyze.*

### 2. Data Processing
- Analyzed IBEX data across 5 energy channels (ESA 2-6: 710, 1110, 1740, 2730, 4290 eV)
- Binned sky maps into 6° × 6° latitude/longitude grids
- Applied uncertainty-weighted averaging for statistical robustness

### 3. Distance Estimation
- Tested distances from 75 to 375 AU in 25 AU increments
- For each distance:
  - Calculated ENA travel time based on particle energy
  - Calculated solar wind travel time (assumed 500 km/s, reduced by 10% for pickup ions)
  - Time-shifted IBEX measurements backward by total travel time
  - Computed cross-correlation with OMNI solar wind flux measurements
- The distance yielding maximum correlation represents the best estimate

## Project Structure

```
IBEX/
├── README.md                          # Project overview
├── requirements.txt                   # Python dependencies
├── .gitignore                        # Git ignore rules
├── run_analysis.py                   # Main pipeline script
├── src/                              # Source code
│   ├── utils/                        # Shared utility functions
│   │   ├── __init__.py              # Module initialization
│   │   ├── coordinate_utils.py      # Vector math and conversions
│   │   └── quaternion_transforms.py # Quaternion rotations and binning
│   ├── coordinate_transformation.py  # Batch data preprocessing
│   ├── ribbon_analysis.py           # Temporal flux analysis
│   └── distance_estimation.py       # Cross-correlation distance fitting
├── docs/                            # Documentation
│   ├── METHODOLOGY.md              # Scientific methodology & quaternion math
│   └── RESULTS.md                  # Analysis results and interpretation
├── examples/                        # Portfolio examples (in repo)
│   ├── maps/                       # Example sky maps
│   │   ├── 2009_esa2_original.png
│   │   └── 2009_esa2_centered.png
│   └── analysis/                   # Example analysis plots
│       ├── temporal_variation_all_esa.png
│       └── correlation_vs_distance.png
├── Data/                            # Input data (gitignored, not in repo)
│   ├── ribbon_seperated_data/      # IBEX ribbon flux maps 2009-2019
│   └── solar_wind/                 # OMNI solar wind data
└── outputs/                         # Generated results (gitignored, not in repo)
    ├── maps/                       # All generated sky maps
    ├── flux_analysis/             # Temporal flux plots
    └── distance_correlation/      # Distance correlation plots
```

**Note**: `Data/` and `outputs/` directories are excluded from version control. Example outputs are provided in `examples/` for portfolio demonstration.

## Requirements

- Python 3.7+
- numpy
- pandas
- matplotlib
- pyquaternion

Install dependencies:
```bash
pip install -r requirements.txt
```

## Usage

### Running the Full Analysis
```bash
python src/ribbon_analysis.py
```

### Individual Components

**Coordinate Transformation:**
```bash
python src/coordinate_transformation.py
```

**Distance Estimation:**
```bash
python src/distance_estimation.py
```

## Data Sources

- **IBEX Data**: CG Ram Map Data 2009-2019 from the IBEX mission (ribbon-separated flux maps)
- **Solar Wind Data**: OMNI high-resolution solar wind measurements from NASA

## Key Results

The analysis produces:
1. Ribbon-centered sky maps for all years and energy channels
2. Temporal evolution of ribbon flux in the nose direction
3. Cross-correlation analysis across tested distances
4. Best-fit distance estimate to the ribbon

## Scientific Context

### References
- IBEX Mission: McComas et al. (2009), Space Science Reviews
- Ribbon Discovery: McComas et al. (2009), Science
- Ribbon Formation Theories: Various mechanisms proposed including secondary ENA production

## Limitations and Future Work

1. **Solar Wind Model**: Current analysis assumes constant solar wind speed; could be improved with time-varying speeds
2. **Statistical Uncertainty**: Formal error analysis on distance estimate needed
3. **Geometric Effects**: Assumes radial solar wind flow; magnetic field effects not included
4. **Limited Temporal Coverage**: Only 11 years of data available for correlation analysis

## Author

Adam Ratka - Senior Seminar Project

## Acknowledgments

- Dr. Paul Janzen - Project mentor and advisor
- Ailey Robinson - Contributed ribbon centering methodology
- NASA IBEX Team - Data collection and processing
- OMNI Team - Solar wind data
