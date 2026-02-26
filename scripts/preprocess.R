# =============================================================================
# PREPROCESSING & DROUGHT INDEX CALCULATION - PRODUCTION VERSION
# =============================================================================
# Purpose: Calculate SPI-6 and VCI from raw CHIRPS and MODIS data
# Input:    data/raw/CHIRPS*. tif, MODIS*.tif
# Output:  data/processed/spi6_stack.rds, vci_stack.rds
# =============================================================================

library(terra)
library(SPEI)
library(dplyr)

cat("=============================================================================\n")
cat("DROUGHT ANALYSIS PREPROCESSING: \n")
cat("=============================================================================\n\n")

# -----------------------------------------------------------------------------
# 1. LOAD RAW DATA
# -----------------------------------------------------------------------------

modis_file <- list.files("data/raw/", pattern = "MODIS.*\\.tif$", full.names = TRUE)[1]
chirps_file <- list.files("data/raw/", pattern = "CHIRPS.*\\.tif$", full.names = TRUE)[1]

if (is.na(modis_file) || is.na(chirps_file)) {
  stop("❌ Data files not found in data/raw/.  Please download data first.")
}

cat("  Loading:", basename(modis_file), "\n")
modis_raw <- rast(modis_file)

cat("  Loading:", basename(chirps_file), "\n")
chirps_raw <- rast(chirps_file)

cat("  ✅ MODIS loaded:", nlyr(modis_raw), "layers\n")
cat("  ✅ CHIRPS loaded:", nlyr(chirps_raw), "layers\n\n")

# -----------------------------------------------------------------------------
# 2. ALIGN TEMPORAL COVERAGE
# -----------------------------------------------------------------------------

cat("Step 2: Aligning temporal coverage...\n")

modis <- modis_raw

if (nlyr(chirps_raw) == 300) {
  cat("  ⚠️ CHIRPS has 300 layers (Jan 2000 start)\n")
  cat("  Trimming to layers 2-288 (Feb 2000 - Dec 2024)...\n")
  chirps <- chirps_raw[[2:288]]
} else if (nlyr(chirps_raw) == 287) {
  cat("  ✅ CHIRPS already has 287 layers\n")
  chirps <- chirps_raw
} else {
  cat("  ⚠️ CHIRPS has", nlyr(chirps_raw), "layers\n")
  cat("  Adjusting to match MODIS.. .\n")
  if (nlyr(chirps_raw) > nlyr(modis_raw)) {
    chirps <- chirps_raw[[1:nlyr(modis_raw)]]
  } else {
    chirps <- chirps_raw
  }
}

cat("  ✅ MODIS:", nlyr(modis), "layers\n")
cat("  ✅ CHIRPS:", nlyr(chirps), "layers\n\n")

# Verify spatial alignment
if (! compareGeom(modis, chirps, stopOnError = FALSE)) {
  cat("  ⚠️ Resampling CHIRPS to match MODIS grid...\n")
  chirps <- resample(chirps, modis, method = "bilinear")
  cat("  ✅ Resampled\n\n")
}

# -----------------------------------------------------------------------------
# 3. CALCULATE SPI-6
# -----------------------------------------------------------------------------

cat("Step 3: Calculating SPI-6 (Standardized Precipitation Index)...\n")
cat("  This may take 10-20 minutes...\n\n")

chirps_matrix <- as.matrix(chirps, wide = TRUE)
n_pixels <- nrow(chirps_matrix)
n_months <- ncol(chirps_matrix)

cat("  Processing", n_pixels, "pixels across", n_months, "months\n")

spi6_matrix <- matrix(NA, nrow = n_pixels, ncol = n_months)
progress_interval <- ceiling(n_pixels / 10)

for (i in 1:n_pixels) {
  if (i %% progress_interval == 0) {
    cat("    Progress:", round(100 * i / n_pixels), "%\n")
  }
  
  ts_data <- as.numeric(chirps_matrix[i, ])
  
  # Skip if too many NAs
  if (sum(! is.na(ts_data)) < 50) next
  
  # Calculate SPI-6
  tryCatch({
    spi_result <- spi(ts_data, scale = 6, na.rm = TRUE)
    spi6_matrix[i, ] <- spi_result$fitted
  }, error = function(e) {
    # Skip problematic pixels (usually zero rainfall)
  })
}

cat("  ✅ SPI-6 calculation complete\n\n")

# Convert back to raster
spi6_stack <- rast(chirps)
values(spi6_stack) <- spi6_matrix

# FIX: Replace infinite values (caused by zero rainfall periods)
cat("  Checking for infinite values.. .\n")
n_inf_neg <- sum(values(spi6_stack) == -Inf, na.rm = TRUE)
n_inf_pos <- sum(values(spi6_stack) == Inf, na.rm = TRUE)

if (n_inf_neg > 0 || n_inf_pos > 0) {
  cat("    Found", n_inf_neg, "-Inf and", n_inf_pos, "+Inf values\n")
  cat("    Replacing -Inf with -3 (extreme drought)\n")
  cat("    Replacing +Inf with +3 (extreme wet)\n")
  
  spi6_stack[spi6_stack == -Inf] <- -3
  spi6_stack[spi6_stack == Inf] <- 3
  
  cat("  ✅ Infinite values corrected\n")
} else {
  cat("  ✅ No infinite values found\n")
}

# Set layer names
n_layers_spi <- nlyr(spi6_stack)
dates_spi <- seq(as.Date("2000-02-01"), length.out = n_layers_spi, by = "month")

cat("  Setting", n_layers_spi, "layer names\n")
cat("  Date range:", as.character(dates_spi[1]), "to", as.character(dates_spi[n_layers_spi]), "\n")

names(spi6_stack) <- paste0("SPI6_", format(dates_spi, "%Y%m"))

spi_range <- range(values(spi6_stack), na.rm = TRUE)
cat("  SPI-6 range:", round(spi_range, 2), "\n")
cat("  (Expected:  -3 to +3)\n")

if (spi_range[1] < -3.5 || spi_range[2] > 3.5) {
  warning("  ⚠️ SPI-6 has extreme values outside typical range")
}

cat("\n")

# -----------------------------------------------------------------------------
# 4. CALCULATE VCI
# -----------------------------------------------------------------------------

cat("Step 4: Calculating VCI (Vegetation Condition Index)...\n")

cat("  Computing NDVI min/max across all", nlyr(modis), "months...\n")
ndvi_min <- min(modis, na.rm = TRUE)
ndvi_max <- max(modis, na.rm = TRUE)

cat("  NDVI min (mean):", round(mean(values(ndvi_min), na.rm=TRUE), 4), "\n")
cat("  NDVI max (mean):", round(mean(values(ndvi_max), na.rm=TRUE), 4), "\n")

# VCI formula: (NDVI - NDVI_min) / (NDVI_max - NDVI_min) × 100
vci_stack <- ((modis - ndvi_min) / (ndvi_max - ndvi_min)) * 100

# FIX: Clip VCI to valid range (0-100)
cat("  Clipping VCI to valid range (0-100)...\n")
vci_stack[vci_stack < 0] <- 0
vci_stack[vci_stack > 100] <- 100

# Set layer names
n_layers_vci <- nlyr(vci_stack)
dates_vci <- seq(as.Date("2000-02-01"), length.out = n_layers_vci, by = "month")

cat("  Setting", n_layers_vci, "layer names\n")
names(vci_stack) <- paste0("VCI_", format(dates_vci, "%Y%m"))

cat("  ✅ VCI calculation complete\n")
vci_range <- range(values(vci_stack), na.rm = TRUE)
cat("  VCI range:", round(vci_range, 1), "%\n")
cat("  (Expected: 0 to 100)\n\n")

# -----------------------------------------------------------------------------
# 5. QUALITY CONTROL
# -----------------------------------------------------------------------------

cat("Step 5: Quality control checks...\n")

# Check for unrealistic values
if (spi_range[1] < -5 || spi_range[2] > 5) {
  warning("  ⚠️ SPI-6 has extreme values (outside -5 to +5)")
}

if (vci_range[1] < -1 || vci_range[2] > 101) {
  warning("  ⚠️ VCI has values outside 0-100 range")
}

# Count NAs
na_spi <- sum(is.na(values(spi6_stack))) / length(values(spi6_stack)) * 100
na_vci <- sum(is.na(values(vci_stack))) / length(values(vci_stack)) * 100

cat("  SPI-6 NA%:", round(na_spi, 2), "%\n")
cat("  VCI NA%:", round(na_vci, 2), "%\n")

if (na_spi > 20 || na_vci > 20) {
  cat("  ⚠️ High proportion of NAs (>20%) - expected for Sahel region\n")
} else {
  cat("  ✅ NA levels acceptable\n")
}

# Sample statistics (middle layer)
mid_layer <- ceiling(n_layers_spi / 2)
cat("\n  Sample statistics (Layer", mid_layer, "~", format(dates_spi[mid_layer], "%b %Y"), "):\n")
cat("    SPI-6 mean:", round(mean(values(spi6_stack[[mid_layer]]), na.rm=TRUE), 3), "\n")
cat("    SPI-6 median:", round(median(values(spi6_stack[[mid_layer]]), na.rm=TRUE), 3), "\n")
cat("    VCI mean:", round(mean(values(vci_stack[[mid_layer]]), na.rm=TRUE), 1), "%\n")
cat("    VCI median:", round(median(values(vci_stack[[mid_layer]]), na.rm=TRUE), 1), "%\n\n")

# -----------------------------------------------------------------------------
# 6. SAVE PROCESSED DATA
# -----------------------------------------------------------------------------

cat("Step 6: Saving processed data.. .\n")

dir.create("data/processed", showWarnings = FALSE, recursive = TRUE)

cat("  Saving SPI-6 stack (RDS format - fast loading)...\n")
saveRDS(spi6_stack, "data/processed/spi6_stack.rds")

cat("  Saving VCI stack (RDS format - fast loading)...\n")
saveRDS(vci_stack, "data/processed/vci_stack.rds")

cat("  Saving SPI-6 as GeoTIFF (for external use)...\n")
writeRaster(spi6_stack, "data/processed/spi6_stack.tif", overwrite = TRUE)

cat("  Saving VCI as GeoTIFF (for external use)...\n")
writeRaster(vci_stack, "data/processed/vci_stack.tif", overwrite = TRUE)

# Save date lookup table
date_table <- data.frame(
  layer_num = 1:n_layers_spi,
  date = dates_spi,
  year = format(dates_spi, "%Y"),
  month = format(dates_spi, "%m"),
  year_month = format(dates_spi, "%Y-%m")
)
write.csv(date_table, "data/processed/date_lookup.csv", row.names = FALSE)

cat("  ✅ All files saved to data/processed/\n\n")

# List saved files with sizes
cat("  Output files created:\n")
files <- list.files("data/processed/", full.names = TRUE)
for (f in files) {
  size_mb <- file.size(f) / 1e6
  cat("    ", basename(f), "-", round(size_mb, 2), "MB\n")
}

cat("\n")

# -----------------------------------------------------------------------------
# 7. VERIFICATION PLOTS
# -----------------------------------------------------------------------------

cat("Step 7: Creating verification plots...\n")

# Sample 5 time points across the series
sample_layers <- round(seq(1, n_layers_spi, length.out = 5))
sample_dates <- format(dates_spi[sample_layers], "%b %Y")

par(mfrow=c(2,5), mar=c(2,2,2,1))

# SPI-6 plots (top row)
for (i in 1:5) {
  layer <- sample_layers[i]
  plot(spi6_stack[[layer]], 
       main = paste("SPI-6\n", sample_dates[i]),
       col = colorRampPalette(c("brown", "white", "blue"))(20),
       range = c(-3, 3))
}

# VCI plots (bottom row)
for (i in 1:5) {
  layer <- sample_layers[i]
  plot(vci_stack[[layer]], 
       main = paste("VCI\n", sample_dates[i]),
       col = terrain.colors(20),
       range = c(0, 100))
}

cat("  ✅ Verification plots created\n")
cat("     Check Plots pane for 5 time snapshots\n\n")

# -----------------------------------------------------------------------------
# 8. SUMMARY
# -----------------------------------------------------------------------------

cat("=============================================================================\n")
cat("PREPROCESSING COMPLETE!\n")
cat("=============================================================================\n\n")

cat("📊 DATASET SUMMARY:\n")
cat("  • Temporal coverage:", as.character(dates_spi[1]), "to", 
    as.character(dates_spi[n_layers_spi]), "(", n_layers_spi, "months)\n")
cat("  • Spatial coverage:", nrow(spi6_stack), "×", ncol(spi6_stack), "pixels\n")
cat("  • Total pixels per layer:", nrow(spi6_stack) * ncol(spi6_stack), "\n")
cat("  • SPI-6 range:", round(spi_range, 2), "\n")
cat("  • VCI range:", round(vci_range, 1), "%\n")
cat("  • Data completeness:  SPI-6", round(100 - na_spi, 1), "%, VCI", 
    round(100 - na_vci, 1), "%\n\n")

cat("📁 OUTPUT FILES:\n")
cat("  ✅ data/processed/spi6_stack.rds (recommended for R)\n")
cat("  ✅ data/processed/spi6_stack.tif (for GIS software)\n")
cat("  ✅ data/processed/vci_stack.rds (recommended for R)\n")
cat("  ✅ data/processed/vci_stack.tif (for GIS software)\n")
cat("  ✅ data/processed/date_lookup. csv (date reference table)\n\n")

cat("🎯 NEXT STEP:\n")
cat("  Run scripts/trend_analysis.R\n")
cat("  (Mann-Kendall trend test + Sen's slope estimation)\n\n")

cat("=============================================================================\n")

# Return summary for interactive use
invisible(list(
  spi6_stack = spi6_stack,
  vci_stack = vci_stack,
  dates = dates_spi,
  n_layers = n_layers_spi,
  spi_range = spi_range,
  vci_range = vci_range,
  na_percent = c(spi6 = na_spi, vci = na_vci)
))