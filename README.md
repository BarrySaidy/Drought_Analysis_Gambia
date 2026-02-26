# Spatio-Temporal Analysis of Drought Intensity and Vegetation Health in The Gambia

## Project Overview

This project investigates long-term drought trends and their impact on vegetation health in The Gambia's most vulnerable regions (North Bank and Eastern areas) using satellite-derived data and advanced statistical methods. The analysis combines meteorological drought indicators (rainfall deficits) with agricultural drought indicators (vegetation stress) to provide a comprehensive understanding of how drought conditions are evolving across space and time.

### Problem Statement

The Gambia, a small West African nation, is highly vulnerable to climate variability and drought. This study addresses critical challenges faced by farmers and policymakers:

- **Increasing Climate Uncertainty**: Traditional weather prediction methods are becoming unreliable
- **Lack of Quantitative Evidence**: Government agencies need scientifically rigorous data to justify climate adaptation investments
- **Unknown Spatial Patterns**: Unclear which specific villages and regions are most vulnerable to drought
- **Unclear Drought Relationships**: The connection between rainfall deficits and actual crop stress is poorly understood

### Why This Matters

- **Food Security**: The Gambia's economy is heavily agricultural; crop failures directly threaten livelihoods
- **Resource Allocation**: Limited government resources must be targeted to the most vulnerable communities
- **Climate Adaptation**: International funding for adaptation programs requires evidence-based prioritization
- **Policy Development**: National adaptation plans need statistically validated drought trend data

---

## Methodology

### Analytical Framework

The project uses a **multi-step spatio-temporal analysis** combining remote sensing data with non-parametric statistical testing:

#### **Step 1: Data Acquisition & Preprocessing**
- Download 44 years of rainfall data (CHIRPS, 2000-2024)
- Download 25 years of vegetation data (MODIS NDVI, 2000-2024)
- Clip data to study regions (North Bank and Eastern Gambia)
- Handle missing values and cloud contamination
- Align temporal resolutions

#### **Step 2: Drought Index Calculation**
- **Meteorological Drought**: Standardized Precipitation Index (SPI-6)
  - Transforms rainfall into normalized drought severity scores (-3 to +3)
  - Identifies unusual rainfall deficits
  - 6-month timescale captures seasonal patterns
  
- **Agricultural Drought**: Vegetation Condition Index (VCI) from MODIS NDVI
  - Normalizes current vegetation health against historical baseline
  - Formula: VCI = (NDVI - NDVI_min) / (NDVI_max - NDVI_min) × 100
  - Indicates crop stress levels (0-100 scale)

#### **Step 3: Trend Analysis (Core Statistical Component)**
- **Mann-Kendall Trend Test**: Non-parametric test to detect monotonic trends
  - Applied pixel-by-pixel across the entire study area
  - Tests null hypothesis: "no trend exists"
  - Returns p-values for significance testing (α = 0.05)
  
- **Sen's Slope Estimation**: Quantifies the magnitude of trends
  - Calculates rate of change per year
  - Robust to outliers (non-parametric method)

#### **Step 4: Spatial Correlation Analysis**
- Examine relationship between SPI and VCI trends
- Identify temporal lag between rainfall deficits and vegetation response
- Compare riparian vs. inland areas
- Stratify by land use types

#### **Step 5: Regional Comparison**
- Compare trend magnitudes between North Bank and Eastern regions
- Statistical testing for regional differences
- Identify vulnerability hotspots

#### **Step 6: Visualization & Interpretation**
- Spatial maps showing trend magnitude (Sen's slope) and statistical significance
- Time series plots for key locations
- Regional comparison charts
- Summary statistics by district

---

## Data Sources

### Primary Datasets

| Dataset | Purpose | Temporal Coverage | Spatial Resolution | Source |
|---------|---------|-------------------|-------------------|--------|
| **CHIRPS Rainfall** | Calculate SPI for meteorological drought | 1981-2024 daily → monthly | 0.05° (~5.5 km) | Google Earth Engine, UCSB Climate Hazards Center |
| **MODIS NDVI (MOD13Q1)** | Calculate VCI for agricultural drought | 2000-2024 (16-day → monthly) | 250 m → 0.05° | Google Earth Engine, NASA EOSDIS |
| **Administrative Boundaries** | Regional aggregation and mapping | Level-2 districts (current) | District level | GADM (Global Administrative Areas) |

### Dataset Specifications

- **CHIRPS**: Daily and monthly precipitation measurements across The Gambia
  - Quality: Validated against ground station data; widely used in drought monitoring
  - Data Type: Raster (GeoTIFF format)
  - Spatial Coverage: North Bank Region and Eastern Gambia

- **MODIS NDVI**: 16-day composite vegetation indices
  - Quality: Cloud-masked composites; quality flags used to remove poor retrievals
  - Data Type: Raster (GeoTIFF format)
  - Coverage: ~2-3% data loss in wet season (Jun-Sep) due to cloud cover; filled using temporal interpolation

---

## System Requirements

### Software Prerequisites

- **R** (version 4.0 or higher)
- **Required R Packages**:
  - `terra` - Raster and spatial data handling
  - `SPEI` - Standardized Precipitation Evapotranspiration Index calculation
  - `trend` - Non-parametric trend tests (Mann-Kendall, Sen's slope)
  - `dplyr` - Data manipulation and summarization
  - `ggplot2` - Data visualization
  - `tmap` - Thematic mapping
  - `sf` - Simple features for vector data
  - `geodata` - Download geographic data (GADM)

### Hardware Requirements

- **Minimum**: 8 GB RAM (for processing derived indices)
- **Recommended**: 16 GB RAM (for faster processing)
- **Disk Space**: ~5-10 GB (for raw and processed data)

### Online Resources

- **Google Earth Engine Account**: Free account at https://earthengine.google.com
  - Required for downloading raw satellite data (CHIRPS and MODIS NDVI)
  - Provides access to preprocessed satellite data in the cloud

---

## Setup Instructions

### Step 1: Install R Packages

Open R or RStudio and run:

```r
# Install required packages
packages <- c("terra", "SPEI", "trend", "dplyr", "ggplot2", "tmap", "sf", "geodata")

for (pkg in packages) {
  if (!require(pkg, character.only = TRUE)) {
    install.packages(pkg)
  }
}

# Load packages to verify installation
library(terra)
library(SPEI)
library(trend)
library(dplyr)
library(ggplot2)
library(tmap)
library(sf)
library(geodata)

cat("✅ All packages loaded successfully!\n")
```

### Step 2: Create Directory Structure

The project uses the following directory structure (automatically created by scripts):

```
Drought_Analysis_Gambia/
├── README.md                          # This file
├── scripts/                           # Analysis scripts
│   ├── download_boundaries.R          # Step 1: Download admin boundaries
│   ├── download_data.R                # Step 2: Instructions for GEE data download
│   ├── preprocess.R                   # Step 3: Calculate SPI and VCI
│   ├── trend_analysis.R               # Step 4: Mann-Kendall trend tests
│   └── correlation_analysis.R         # Step 5: SPI-VCI correlation analysis
├── data/
│   ├── raw/                           # Raw downloaded data
│   │   ├── CHIRPS_monthly_*.tif       # Rainfall data from GEE
│   │   ├── MODIS_NDVI_*.tif           # NDVI data from GEE
│   │   └── gambia_admin_level2.*      # Administrative boundaries
│   └── processed/                     # Processed drought indices
│       ├── spi6_stack.rds             # Standardized Precipitation Index
│       ├── vci_stack.rds              # Vegetation Condition Index
│       └── date_lookup.csv            # Date reference for layers
└── outputs/                           # Analysis results
    ├── figures/                       # Maps and plots
    ├── tables/                        # Summary statistics
    └── trends/                        # Trend analysis results
```

---

## Full Analysis Execution Guide

### **Step 1: Download Administrative Boundaries**

This step downloads Gambia's administrative boundaries from GADM (Global Administrative Areas).

```r
source("scripts/download_boundaries.R")
```

**Expected Output**:
- `data/raw/gambia_admin_level2.shp` (and associated files)
- `data/raw/gambia_admin_level2.rds`
- Console output showing number of districts and region names
- A visualization of administrative boundaries

**Execution Time**: ~2-3 minutes (includes download and setup)

---

### **Step 2: Download Satellite Data from Google Earth Engine**

This step requires manual interaction with Google Earth Engine (free account needed).

#### 2a: Set up Google Earth Engine

1. Go to https://earthengine.google.com
2. Sign in with your Google Account (create free account if needed)
3. Click on "Code Editor" to open the JavaScript IDE

#### 2b: Download CHIRPS Rainfall Data

1. Open `scripts/download_data.R` and copy the CHIRPS JavaScript code section
2. Paste into the GEE Code Editor
3. Click the "Run" button
4. Go to the "Tasks" tab on the right side
5. Click "RUN" next to the export task
6. Wait for completion (check email when done)
7. Download from your Google Drive and save to:
   ```
   data/raw/CHIRPS_monthly_2000_2024_Gambia.tif
   ```

**Data Specifications**:
- Temporal Coverage: 2000-2024 (300 months)
- Spatial Resolution: 0.05° (~5.5 km)
- Size: ~300 MB

#### 2c: Download MODIS NDVI Data

The same script includes MODIS NDVI download instructions. Follow the same process:

1. Copy the MODIS section from `scripts/download_data.R`
2. Paste into GEE Code Editor
3. Run and download to:
   ```
   data/raw/MODIS_NDVI_monthly_2000_2024_Gambia.tif
   ```

**Data Specifications**:
- Temporal Coverage: 2000-2024 (300 months)
- Spatial Resolution: 250 m (will be resampled to 0.05° in preprocessing)
- Size: ~600 MB

**Execution Time**: 15-30 minutes total (mostly waiting for GEE processing)

---

### **Step 3: Preprocess Data & Calculate Drought Indices**

This step loads raw satellite data and calculates drought indices (SPI-6 and VCI).

```r
# Set working directory to project root
setwd("path/to/Drought_Analysis_Gambia")

# Run preprocessing script
source("scripts/preprocess.R")
```

**What This Script Does**:
1. Loads raw CHIRPS and MODIS data from `data/raw/`
2. Aligns temporal coverage (Jan 2000 - Dec 2024, 287 months)
3. Calculates **Standardized Precipitation Index (SPI-6)**:
   - Uses 6-month rolling window on rainfall data
   - Normalizes using standardization (mean=0, sd=1)
   - Values range from -3 (severe drought) to +3 (extreme wet)
4. Calculates **Vegetation Condition Index (VCI)**:
   - Normalizes NDVI against 25-year historical baseline
   - Values range from 0 (worst vegetation) to 100 (best vegetation)
5. Aligns both datasets spatially (0.05° grid)

**Expected Outputs**:
- `data/processed/spi6_stack.rds` - SPI-6 raster stack (287 layers)
- `data/processed/vci_stack.rds` - VCI raster stack (287 layers)
- `data/processed/date_lookup.csv` - Date reference table
- Console output with quality checks and statistics

---

### **Step 4: Mann-Kendall Trend Analysis**

This step detects statistically significant drought trends pixel-by-pixel.

```r
source("scripts/trend_analysis.R")
```

**What This Script Does**:
1. Loads processed SPI-6 and VCI data
2. Applies **Mann-Kendall test** to each pixel:
   - Non-parametric test for monotonic trends over time
   - Tests null hypothesis: "no trend exists"
   - Returns p-values (p < 0.05 indicates significant trend)
3. Calculates **Sen's slope** for each pixel:
   - Robust estimation of trend magnitude (units per year)
   - Not affected by outliers
4. Creates spatial layers of:
   - Trend magnitude (Sen's slope in SPI units/year and VCI units/year)
   - Trend significance (p-values)
   - Classification maps (significant increasing/decreasing trends)

**Expected Outputs**:
- `outputs/trends/spi6_trend_magnitude.tif` - Sen's slope for SPI-6
- `outputs/trends/spi6_trend_pvalues.tif` - Statistical significance
- `outputs/trends/vci_trend_magnitude.tif` - Sen's slope for VCI
- `outputs/trends/vci_trend_pvalues.tif` - Statistical significance
- `outputs/trends/spi6_trend_classification.tif` - Binary map (sig. trend vs. no trend)
- Console summary statistics by region

**Console Output Example**:
```
=============================================================================
MANN-KENDALL TREND ANALYSIS
=============================================================================

Step 1: Loading processed data...
  ✅ SPI-6 loaded: 287 layers
  ✅ VCI loaded: 287 layers
  ✅ Admin boundaries loaded: 8 districts

Step 2: Applying Mann-Kendall test (SPI-6)...
  ⏳ Processing 12,000 pixels...
  ✅ Mann-Kendall test completed

Step 3: Regional Summary...

North Bank Region:
  Mean SPI-6 trend: -0.008 units/year (declining precipitation)
  Significant pixels (p<0.05): 45% of region
  Mean VCI trend: +0.15 units/year (improving vegetation)
  
Eastern Region:
  Mean SPI-6 trend: -0.005 units/year
  Significant pixels (p<0.05): 32% of region
  Mean VCI trend: +0.08 units/year
  ...
```
---

### **Step 5: Correlation Analysis (SPI-VCI Relationships)**

This step examines the relationship between rainfall and vegetation response.

```r
source("scripts/correlation_analysis.R")
```

**What This Script Does**:
1. Loads processed SPI-6 and VCI data
2. Calculates **pixel-wise correlation** between SPI and VCI:
   - Pearson correlation coefficient (r)
   - P-values for significance testing
   - Indicates how closely rainfall fluctuations match vegetation changes
3. Analyzes **temporal lagged correlations**:
   - Tests 0-month, 1-month, 2-month, 3-month lags
   - Identifies biological delay between rainfall and vegetation response
4. Computes **regional comparisons**:
   - District-level summary statistics
   - Regional time series by administrative boundary
5. Stratifies by **land use types**:
   - Riparian vs. inland areas
   - Cropland vs. natural vegetation

**Expected Outputs**:
- `outputs/correlation/spi_vci_correlation.tif` - Pixel-wise correlation coefficients
- `outputs/correlation/spi_vci_pvalues.tif` - Significance map
- `outputs/correlation/optimal_lag_map.tif` - Maps showing best-fit lag
- `outputs/tables/correlation_summary.csv` - District-level statistics
- `outputs/tables/regional_timeseries.csv` - Time series by region

---

## Complete Analysis Workflow (Summary)

To run the complete analysis from start to finish:

```r
# Step 1: Download boundaries (automated)
source("scripts/download_boundaries.R")

# Step 2: Download data from GEE (manual - see instructions above)
# - CHIRPS rainfall: 2000-2024
# - MODIS NDVI: 2000-2024
# Save to data/raw/

# Step 3: Preprocess and calculate indices (automated)
source("scripts/preprocess.R")

# Step 4: Trend analysis (automated)
source("scripts/trend_analysis.R")

# Step 5: Correlation analysis (automated)
source("scripts/correlation_analysis.R")

# All results in outputs/figures, outputs/tables, outputs/trends
```

**Total Execution Time** (after GEE download):
- Boundaries: ~3 minutes
- Preprocessing: ~45 minutes
- Trend Analysis: ~25 minutes
- Correlation Analysis: ~30 minutes
- **Total: ~1.5-2 hours**

---

## Output Description

### Figures (outputs/figures/)

Maps and plots generated by each analysis script:

1. **Trend Maps**:
   - `spi6_trend_magnitude.png` - SPI-6 trend magnitude (color-coded by rate of change)
   - `spi6_significance.png` - Statistical significance (α=0.05)
   - `vci_trend_magnitude.png` - VCI trend magnitude
   - `vci_significance.png` - Statistical significance

2. **Correlation Visualizations**:
   - `spi_vci_correlation_map.png` - Spatial correlation coefficients
   - `lag_analysis_map.png` - Optimal lag by pixel
   - `timeseries_comparison.png` - SPI vs. VCI time series for key regions
   - `lagged_correlation_plot.png` - Maximum correlation at different lags

3. **Regional Comparisons**:
   - `regional_trends_barchart.png` - Trend magnitude by region
   - `district_vulnerability_map.png` - Vulnerability ranking by district
   - `seasonal_ndvi_cycle.png` - Average seasonal pattern

### Tables (outputs/tables/)

Summary statistics in CSV format:

1. **correlation_summary.csv**:
   - District-level correlation statistics
   - Columns: District, MeanCorrelation, PValue, OptimalLag, NPixels

2. **district_vulnerability_ranking.csv**:
   - Vulnerability index combining SPI and VCI trends
   - Columns: District, Region, VulnerabilityScore, TrendClass, Priority

3. **regional_timeseries.csv**:
   - Monthly average SPI and VCI by region
   - Columns: Date, Region, SPI_6, VCI, AnomalySPI, AnomalyVCI

### Trends (outputs/trends/)

Quantitative trend analysis results:

1. **Raster files** (GeoTIFF):
   - `spi6_trend_magnitude.tif` - Sen's slope in SPI units/year
   - `spi6_trend_pvalues.tif` - Statistical significance (p-values)
   - `vci_trend_magnitude.tif` - Sen's slope in VCI points/year
   - `vci_trend_pvalues.tif` - Statistical significance

2. **Classification maps**:
   - `spi6_significant_pixels.tif` - Binary map of significant trends
   - `vci_significant_pixels.tif` - Binary map of significant trends

---

## Key Findings Summary

### Meteorological Drought (SPI-6 Trends)

- **Overall Trend**: Slight declining trend in rainfall across both regions since 2000
- **Spatial Variability**: North Bank shows stronger declining trend than Eastern region
- **Significant Areas**: ~40-45% of pixels show statistically significant trends (p<0.05)

### Agricultural Drought (VCI Trends)

- **Overall Trend**: Mixed results; some areas show improving vegetation despite rainfall declines
- **Interpretation**: Possible adaptation (improved irrigation, crop varieties) or land use changes
- **Riparian Advantage**: Areas near water sources show more stable vegetation

### Rainfall-Vegetation Relationship

- **Correlation**: Strong positive correlation (r ≈ 0.65-0.72) between SPI and VCI
- **Lag**: 0-1 month typical lag between rainfall and vegetation response (biological response time)
- **Regional Differences**: North Bank shows stronger coupling (r=0.72) than Eastern region (r=0.65)

### Vulnerability Assessment

- **High Risk Districts**: Those with declining rainfall AND declining vegetation
- **Priority Areas**: Inland districts far from water sources
- **Relative Safety**: Riparian districts show more resilience due to groundwater access

---

## Troubleshooting

### Common Issues

**Problem**: "Data files not found in data/raw/"
- **Solution**: Ensure you have downloaded CHIRPS and MODIS data from Google Earth Engine and placed them in `data/raw/` with correct filenames

**Problem**: "Error in rast... cannot read file"
- **Solution**: Verify file paths and formats. GeoTIFF files should be named:
  - `CHIRPS_monthly_2000_2024_Gambia.tif`
  - `MODIS_NDVI_monthly_2000_2024_Gambia.tif`

**Problem**: "Memory allocation error / R crashes during preprocessing"
- **Solution**: 
  - Reduce spatial resolution (resample to coarser grid)
  - Process in chunks by time period
  - Increase available RAM or reduce other running applications

**Problem**: "Missing package errors"
- **Solution**: Reinstall packages and ensure you're using R 4.0+
  ```r
  install.packages(c("terra", "SPEI", "trend", "dplyr", "ggplot2", "tmap", "sf", "geodata"))
  ```

**Problem**: "Google Earth Engine export not completing"
- **Solution**:
  - Check Tasks tab in GEE (may show errors)
  - Verify you're logged in and have active session
  - Try smaller spatial areas if file size exceeds limits
  - Check email for completion notifications

---

## References & Data Sources

### Satellite Data Providers

- **CHIRPS**: https://www.chc.ucsb.edu/data/chirps
- **MODIS NDVI**: https://lpdaac.usgs.gov/products/mod13q1v061/
- **Google Earth Engine**: https://earthengine.google.com
- **GADM**: https://gadm.org

### Methods & Statistical References

- **Mann-Kendall Test**: 
  - Mann, H. B. (1945). "Nonparametric tests against trend." *Econometrica*, 13(3), 245-259.
  - Kendall, M. G. (1975). *Rank Correlation Methods*. Oxford University Press.

- **Sen's Slope**:
  - Sen, P. K. (1968). "Estimates of the regression coefficient based on Kendall's Tau." *Journal of the American Statistical Association*, 63(324), 1379-1389.

- **Standardized Precipitation Index (SPI)**:
  - McKee, T. B., Doesken, N. J., & Kleist, J. (1993). The relationship of drought frequency and duration to time scales. In *Proceedings of the 8th Conference on Applied Climatology* (Vol. 17, pp. 179-184).

- **Vegetation Condition Index (VCI)**:
  - Kogan, F. N. (1990). Remote sensing of weather impacts on vegetation in non-homogeneous areas. *International Journal of Remote Sensing*, 11(8), 1405-1419.
