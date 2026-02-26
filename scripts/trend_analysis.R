# =============================================================================
# SCRIPT 03: MANN-KENDALL TREND ANALYSIS - FIXED VERSION
# =============================================================================

library(terra)
library(trend)
library(dplyr)

# -----------------------------------------------------------------------------
# 1. LOAD PROCESSED DATA
# -----------------------------------------------------------------------------

cat("Step 1: Loading processed drought indices...\n")

spi6_stack <- readRDS("data/processed/spi6_stack.rds")
vci_stack <- readRDS("data/processed/vci_stack.rds")
dates <- read.csv("data/processed/date_lookup.csv")
dates$date <- as.Date(dates$date)

cat("  ✅ SPI-6 loaded:", nlyr(spi6_stack), "layers\n")
cat("  ✅ VCI loaded:", nlyr(vci_stack), "layers\n")
cat("  Date range:", as.character(min(dates$date)), "to", as.character(max(dates$date)), "\n\n")

# Load boundaries
admin_file <- list.files("data/raw/", pattern = "gambia.*\\.shp$", full.names = TRUE)[1]
if (!is.na(admin_file)) {
  admin <- vect(admin_file)
  cat("  ✅ Admin boundaries loaded:", nrow(admin), "districts\n\n")
} else {
  warning("  ⚠️ Admin boundaries not found\n\n")
  admin <- NULL
}

# -----------------------------------------------------------------------------
# 2. DEFINE MANN-KENDALL FUNCTION
# -----------------------------------------------------------------------------

cat("Step 2: Defining trend analysis function...\n")

mk_test_pixel <- function(x) {
  # Remove NAs
  x_clean <- x[!is.na(x) & !is.infinite(x)]

  # Need at least 10 observations
  if (length(x_clean) < 10) {
    return(list(tau = NA, slope = NA, pvalue = NA))
  }

  tryCatch({
    # Mann-Kendall test
    mk_result <- mk.test(x_clean)

    # Sen's slope
    sens_result <- sens.slope(x_clean)

    return(list(
      tau = as.numeric(mk_result$statistic),
      slope = as.numeric(sens_result$estimates),
      pvalue = as.numeric(mk_result$p.value)
    ))
  }, error = function(e) {
    return(list(tau = NA, slope = NA, pvalue = NA))
  })
}

# -----------------------------------------------------------------------------
# 3. SPI-6 TREND ANALYSIS
# -----------------------------------------------------------------------------

cat("Step 3: Analyzing SPI-6 trends...\n")
cat("  Processing", ncell(spi6_stack), "pixels\n")

# Apply Mann-Kendall test to each pixel
cat("  Running pixel-wise trend analysis...\n")

# Method: Apply function across layers for each pixel
spi6_trends <- app(spi6_stack, function(x) {
  result <- mk_test_pixel(x)
  return(c(result$tau, result$slope, result$pvalue))
})

# Split into separate rasters
spi6_tau_rast <- spi6_trends[[1]]
names(spi6_tau_rast) <- "SPI6_tau"

spi6_slope_rast <- spi6_trends[[2]] * 120  # Convert to per-decade
names(spi6_slope_rast) <- "SPI6_slope_per_decade"

spi6_pval_rast <- spi6_trends[[3]]
names(spi6_pval_rast) <- "SPI6_pvalue"

# Create significance mask
spi6_sig_rast <- spi6_pval_rast < 0.05
names(spi6_sig_rast) <- "SPI6_significant"

cat("  ✅ SPI-6 analysis complete\n\n")

# Summary statistics
spi6_slopes <- values(spi6_slope_rast)
spi6_pvals <- values(spi6_pval_rast)

cat("  SPI-6 Trend Summary:\n")
cat("    Median slope:", round(median(spi6_slopes, na.rm=TRUE), 4), "SPI units/decade\n")
cat("    Pixels with data:", sum(!is.na(spi6_slopes)), "\n")
cat("    Pixels declining (negative slope):", sum(spi6_slopes < 0, na.rm=TRUE),
    "(", round(100 * sum(spi6_slopes < 0, na.rm=TRUE) / sum(!is.na(spi6_slopes)), 1), "%)\n")
cat("    Significant trends (p<0.05):", sum(spi6_pvals < 0.05, na.rm=TRUE),
    "(", round(100 * sum(spi6_pvals < 0.05, na.rm=TRUE) / sum(!is.na(spi6_pvals)), 1), "%)\n")
cat("    Significant drying:", sum(spi6_slopes < 0 & spi6_pvals < 0.05, na.rm=TRUE), "\n\n")

# -----------------------------------------------------------------------------
# 4. VCI TREND ANALYSIS
# -----------------------------------------------------------------------------

cat("Step 4: Analyzing VCI trends...\n")
cat("  Processing", ncell(vci_stack), "pixels\n")

cat("  Running pixel-wise trend analysis...\n")

vci_trends <- app(vci_stack, function(x) {
  result <- mk_test_pixel(x)
  return(c(result$tau, result$slope, result$pvalue))
})

vci_tau_rast <- vci_trends[[1]]
names(vci_tau_rast) <- "VCI_tau"

vci_slope_rast <- vci_trends[[2]] * 120  # Per decade
names(vci_slope_rast) <- "VCI_slope_per_decade"

vci_pval_rast <- vci_trends[[3]]
names(vci_pval_rast) <- "VCI_pvalue"

vci_sig_rast <- vci_pval_rast < 0.05
names(vci_sig_rast) <- "VCI_significant"

cat("  ✅ VCI analysis complete\n\n")

# Summary statistics
vci_slopes <- values(vci_slope_rast)
vci_pvals <- values(vci_pval_rast)

cat("  VCI Trend Summary:\n")
cat("    Median slope:", round(median(vci_slopes, na.rm=TRUE), 4), "% VCI/decade\n")
cat("    Pixels with data:", sum(!is.na(vci_slopes)), "\n")
cat("    Pixels declining (negative slope):", sum(vci_slopes < 0, na.rm=TRUE),
    "(", round(100 * sum(vci_slopes < 0, na.rm=TRUE) / sum(!is.na(vci_slopes)), 1), "%)\n")
cat("    Significant trends (p<0.05):", sum(vci_pvals < 0.05, na.rm=TRUE),
    "(", round(100 * sum(vci_pvals < 0.05, na.rm=TRUE) / sum(!is.na(vci_pvals)), 1), "%)\n")
cat("    Significant vegetation decline:", sum(vci_slopes < 0 & vci_pvals < 0.05, na.rm=TRUE), "\n\n")

# -----------------------------------------------------------------------------
# 5. SAVE RESULTS
# -----------------------------------------------------------------------------

cat("Step 5: Saving trend analysis results...\n")

dir.create("outputs/trends", showWarnings = FALSE, recursive = TRUE)

writeRaster(spi6_slope_rast, "outputs/trends/spi6_slope.tif", overwrite = TRUE)
writeRaster(spi6_pval_rast, "outputs/trends/spi6_pvalue.tif", overwrite = TRUE)
writeRaster(spi6_sig_rast, "outputs/trends/spi6_significant.tif", overwrite = TRUE)

writeRaster(vci_slope_rast, "outputs/trends/vci_slope.tif", overwrite = TRUE)
writeRaster(vci_pval_rast, "outputs/trends/vci_pvalue.tif", overwrite = TRUE)
writeRaster(vci_sig_rast, "outputs/trends/vci_significant.tif", overwrite = TRUE)

cat("  ✅ Trend rasters saved\n\n")

# -----------------------------------------------------------------------------
# 6. DISTRICT VULNERABILITY RANKING
# -----------------------------------------------------------------------------

cat("Step 6: Creating district vulnerability ranking...\n")

if (!is.null(admin)) {
  # Extract trends by district
  spi6_slope_district <- terra::extract(spi6_slope_rast, admin, fun = mean, na.rm = TRUE)
  vci_slope_district <- terra::extract(vci_slope_rast, admin, fun = mean, na.rm = TRUE)
  spi6_sig_district <- terra::extract(spi6_sig_rast, admin, fun = mean, na.rm = TRUE)
  vci_sig_district <- terra::extract(vci_sig_rast, admin, fun = mean, na.rm = TRUE)

  # Create summary table
  district_summary <- data.frame(
    Region = admin$NAME_1,
    District = admin$NAME_2,
    SPI6_slope_per_decade = spi6_slope_district[, 2],
    VCI_slope_per_decade = vci_slope_district[, 2],
    SPI6_pct_significant = spi6_sig_district[, 2] * 100,
    VCI_pct_significant = vci_sig_district[, 2] * 100
  )

  # Vulnerability score (higher = more vulnerable)
  district_summary$Vulnerability_Score <- 
    (district_summary$SPI6_slope_per_decade * -1) + 
    (district_summary$VCI_slope_per_decade * -1 * 0.1)  # Scale VCI to match SPI range

  # Rank
  district_summary <- district_summary[order(district_summary$Vulnerability_Score, decreasing = TRUE), ]
  district_summary$Rank <- seq_len(nrow(district_summary))

  # Reorder columns
  district_summary <- district_summary[, c("Rank", "Region", "District",
                                           "SPI6_slope_per_decade", "VCI_slope_per_decade",
                                           "Vulnerability_Score")]

  # Save
  dir.create("outputs/tables", showWarnings = FALSE, recursive = TRUE)
  write.csv(district_summary, "outputs/tables/district_vulnerability_ranking.csv", row.names = FALSE)

  cat("  ✅ District ranking saved\n\n")
  cat("  📊 Top 10 Most Vulnerable Districts:\n")
  print(head(district_summary, 10))
  cat("\n")
}

# -----------------------------------------------------------------------------
# 7. VISUALIZATION
# -----------------------------------------------------------------------------

cat("Step 7: Creating trend maps...\n")

dir.create("outputs/figures", showWarnings = FALSE, recursive = TRUE)

# Figure 1: SPI-6 Trend
png("outputs/figures/figure1_spi6_trend_map.png", width = 3000, height = 1500, res = 300)
par(mar = c(4, 4, 3, 6))

plot(spi6_slope_rast,
     main = "SPI-6 Trend (2000-2023)\nSen's Slope (change per decade)",
     col = colorRampPalette(c("brown", "white", "blue"))(20),
     axes = TRUE)

dev.off()

# Figure 2: VCI Trend
png("outputs/figures/figure2_vci_trend_map.png", width = 3000, height = 1500, res = 300)
par(mar = c(4, 4, 3, 6))

plot(vci_slope_rast,
     main = "VCI Trend (2000-2023)\nSen's Slope (% change per decade)",
     col = colorRampPalette(c("red", "white", "green"))(20),
     axes = TRUE)

dev.off()

cat("  ✅ Trend maps saved\n\n")
