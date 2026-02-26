# =============================================================================
# SPI-VCI CORRELATION ANALYSIS SCRIPT
# -----------------------------------------------------------------------------
# This script performs a comprehensive correlation analysis between the
# Standardized Precipitation Index (SPI-6) and the Vegetation Condition Index (VCI).
# It calculates pixel-wise correlations, lagged correlations, and regional
# comparisons, and generates visualizations and summary tables.
# =============================================================================

library(terra)
library(dplyr)

# -----------------------------------------------------------------------------
# 1. LOAD DATA
# -----------------------------------------------------------------------------

cat("Step 1: Loading processed data...\n")

spi6_stack <- readRDS("data/processed/spi6_stack.rds")
vci_stack <- readRDS("data/processed/vci_stack.rds")
dates <- read.csv("data/processed/date_lookup.csv")
dates$date <- as.Date(dates$date)

admin_file <- list.files("data/raw/", pattern = "gambia.*\\.shp$", full.names = TRUE)[1]
if (!is.na(admin_file)) {
  admin <- vect(admin_file)
  cat("  ✅ Admin boundaries loaded\n")
} else {
  admin <- NULL
}

cat("  ✅ SPI-6 loaded:", nlyr(spi6_stack), "layers\n")
cat("  ✅ VCI loaded:", nlyr(vci_stack), "layers\n")
cat("  Date range:", as.character(min(dates$date)), "to", as.character(max(dates$date)), "\n\n")

# -----------------------------------------------------------------------------
# 2. PIXEL-WISE CORRELATION - FIXED METHOD
# -----------------------------------------------------------------------------

cat("Step 2: Calculating pixel-wise SPI-VCI correlation...\n")
cat("  Using terra::app for robust processing...\n\n")

# Stack both datasets together for paired processing
combined_stack <- c(spi6_stack, vci_stack)

# Function to calculate correlation for paired values
cor_function <- function(x) {
  n_layers <- length(x) / 2
  spi_vals <- x[1:n_layers]
  vci_vals <- x[(n_layers + 1):(2 * n_layers)]

  # Remove NAs and infinites
  valid <- !is.na(spi_vals) & !is.na(vci_vals) & 
    !is.infinite(spi_vals) & !is.infinite(vci_vals)

  if (sum(valid) < 20) {
    return(c(NA, NA))  # Return r and p-value
  }

  tryCatch({
    test <- cor.test(spi_vals[valid], vci_vals[valid], method = "pearson")
    return(c(test$estimate, test$p.value))
  }, error = function(e) {
    return(c(NA, NA))
  })
}

cat("  Processing", ncell(spi6_stack), "pixels...\n")

# Apply correlation function
cor_results <- app(combined_stack, fun = cor_function)

# Extract correlation and p-value layers
cor_r_rast <- cor_results[[1]]
names(cor_r_rast) <- "SPI6_VCI_correlation"

cor_p_rast <- cor_results[[2]]
names(cor_p_rast) <- "correlation_pvalue"

# Create significance mask
cor_sig_rast <- cor_p_rast < 0.05
names(cor_sig_rast) <- "correlation_significant"

cat("  ✅ Correlation analysis complete\n\n")

# Extract values for summary
cor_r_vals <- values(cor_r_rast)
cor_p_vals <- values(cor_p_rast)

# Summary statistics
cat("  Correlation Summary:\n")
cat("    Pixels analyzed:", sum(!is.na(cor_r_vals)), "\n")
cat("    Mean correlation:", round(mean(cor_r_vals, na.rm = TRUE), 3), "\n")
cat("    Median correlation:", round(median(cor_r_vals, na.rm = TRUE), 3), "\n")
cat("    Range:", round(range(cor_r_vals, na.rm = TRUE), 3), "\n")
cat("    Strong correlation (r>0.5):", sum(cor_r_vals > 0.5, na.rm = TRUE),
    "(", round(100 * mean(cor_r_vals > 0.5, na.rm = TRUE), 1), "%)\n")
cat("    Significant (p<0.05):", sum(cor_p_vals < 0.05, na.rm = TRUE),
    "(", round(100 * mean(cor_p_vals < 0.05, na.rm = TRUE), 1), "%)\n\n")

# -----------------------------------------------------------------------------
# 3. LAGGED CORRELATION
# -----------------------------------------------------------------------------

cat("Step 3: Analyzing lagged correlations...\n")

# Function for lagged correlation
calc_lagged_cor_pixel <- function(x, lag = 0) {
  n_layers <- length(x) / 2
  spi_vals <- x[1:n_layers]
  vci_vals <- x[(n_layers + 1):(2 * n_layers)]

  if (lag > 0) {
    if (lag >= n_layers) return(NA)
    spi_vals <- spi_vals[1:(n_layers - lag)]
    vci_vals <- vci_vals[(lag + 1):n_layers]
  }

  valid <- !is.na(spi_vals) & !is.na(vci_vals) & 
    !is.infinite(spi_vals) & !is.infinite(vci_vals)

  if (sum(valid) < 20) return(NA)

  tryCatch({
    cor(spi_vals[valid], vci_vals[valid], use = "complete.obs")
  }, error = function(e) NA)
}

# Calculate for lags 0-3
lags <- 0:3
lag_rasters <- list()

for (lag in lags) {
  cat("  Processing lag =", lag, "months...\n")
  lag_rasters[[lag + 1]] <- app(combined_stack, function(x) calc_lagged_cor_pixel(x, lag))
}

# Stack lag results
lag_stack <- rast(lag_rasters)
names(lag_stack) <- paste0("lag_", lags, "_months")

# Find optimal lag per pixel
optimal_lag_rast <- app(lag_stack, function(x) {
  if (all(is.na(x))) return(NA)
  which.max(x) - 1
})
names(optimal_lag_rast) <- "optimal_lag_months"

cat("  ✅ Lagged correlation complete\n\n")

# Optimal lag distribution
opt_lag_vals <- values(optimal_lag_rast)
cat("  Optimal Lag Distribution:\n")
for (lag in lags) {
  count <- sum(opt_lag_vals == lag, na.rm = TRUE)
  pct <- round(100 * count / sum(!is.na(opt_lag_vals)), 1)
  cat("    Lag", lag, "months:", count, "pixels (", pct, "%)\n")
}
cat("\n")

# -----------------------------------------------------------------------------
# 4. REGIONAL COMPARISON
# -----------------------------------------------------------------------------

cat("Step 4: Regional comparison...\n")

if (!is.null(admin)) {
  north_bank <- admin[admin$NAME_1 == "North Bank", ]
  upper_river <- admin[admin$NAME_1 == "Upper River", ]

  if (nrow(north_bank) > 0 && nrow(upper_river) > 0) {
    # Extract regional time series
    nb_spi <- terra::extract(spi6_stack, north_bank, fun = mean, na.rm = TRUE)
    nb_vci <- terra::extract(vci_stack, north_bank, fun = mean, na.rm = TRUE)
    ur_spi <- terra::extract(spi6_stack, upper_river, fun = mean, na.rm = TRUE)
    ur_vci <- terra::extract(vci_stack, upper_river, fun = mean, na.rm = TRUE)

    # Calculate mean time series
    nb_spi_mean <- colMeans(nb_spi[, -1, drop = FALSE], na.rm = TRUE)
    nb_vci_mean <- colMeans(nb_vci[, -1, drop = FALSE], na.rm = TRUE)
    ur_spi_mean <- colMeans(ur_spi[, -1, drop = FALSE], na.rm = TRUE)
    ur_vci_mean <- colMeans(ur_vci[, -1, drop = FALSE], na.rm = TRUE)

    # Regional correlations
    nb_valid <- !is.na(nb_spi_mean) & !is.na(nb_vci_mean)
    ur_valid <- !is.na(ur_spi_mean) & !is.na(ur_vci_mean)

    if (sum(nb_valid) >= 20) {
      nb_cor <- cor(nb_spi_mean[nb_valid], nb_vci_mean[nb_valid])
    } else {
      nb_cor <- NA
    }

    if (sum(ur_valid) >= 20) {
      ur_cor <- cor(ur_spi_mean[ur_valid], ur_vci_mean[ur_valid])
    } else {
      ur_cor <- NA
    }

    cat("  ✅ Regional analysis complete\n")
    cat("    North Bank correlation:", round(nb_cor, 3), "\n")
    cat("    Upper River correlation:", round(ur_cor, 3), "\n\n")

    # Save regional data
    regional_data <- data.frame(
      date = dates$date,
      NB_SPI6 = nb_spi_mean,
      NB_VCI = nb_vci_mean,
      UR_SPI6 = ur_spi_mean,
      UR_VCI = ur_vci_mean
    )

    dir.create("outputs/tables", showWarnings = FALSE, recursive = TRUE)
    write.csv(regional_data, "outputs/tables/regional_timeseries.csv", row.names = FALSE)
    
  } else {
    cat("Study regions not found\n\n")
    regional_data <- NULL
    nb_cor <- NA
    ur_cor <- NA
  }
} else {
  cat("Skipped\n\n")
  regional_data <- NULL
  nb_cor <- NA
  ur_cor <- NA
}

# -----------------------------------------------------------------------------
# 5. SAVE RESULTS
# -----------------------------------------------------------------------------

cat("Step 5: Saving correlation results...\n")

dir.create("outputs/correlation", showWarnings = FALSE, recursive = TRUE)

writeRaster(cor_r_rast, "outputs/correlation/spi6_vci_correlation.tif", overwrite = TRUE)
writeRaster(cor_p_rast, "outputs/correlation/correlation_pvalue.tif", overwrite = TRUE)
writeRaster(cor_sig_rast, "outputs/correlation/correlation_significant.tif", overwrite = TRUE)
writeRaster(optimal_lag_rast, "outputs/correlation/optimal_lag.tif", overwrite = TRUE)
writeRaster(lag_stack, "outputs/correlation/lagged_correlations.tif", overwrite = TRUE)

cat("Correlation rasters saved\n\n")

# -----------------------------------------------------------------------------
# 6. VISUALIZATIONS
# -----------------------------------------------------------------------------

cat("Step 6: Creating visualizations...\n")

dir.create("outputs/figures", showWarnings = FALSE, recursive = TRUE)

# Figure 3: Correlation map
png("outputs/figures/figure3_spi_vci_correlation_map.png", width = 3000, height = 1500, res = 300)
par(mar = c(4, 4, 3, 6))

plot(cor_r_rast,
     main = "SPI-6 and VCI Correlation (2000-2023)\nPearson's r",
     col = colorRampPalette(c("red", "white", "blue"))(20),
     range = c(-1, 1),
     axes = TRUE)

dev.off()

# Figure 4: Optimal lag
png("outputs/figures/figure4_optimal_lag_map.png", width = 3000, height = 1500, res = 300)
par(mar = c(4, 4, 3, 6))

plot(optimal_lag_rast,
     main = "Optimal Vegetation Response Time (Lag in months)",
     col = c("darkgreen", "green", "yellow", "orange"),
     axes = TRUE)

dev.off()

# Figure 5: Scatter plot
png("outputs/figures/figure5_spi_vci_scatter_overall.png", width = 2400, height = 2400, res = 300)

spi_all <- as.vector(values(spi6_stack))
vci_all <- as.vector(values(vci_stack))

valid_idx <- !is.na(spi_all) & !is.na(vci_all) & !is.infinite(spi_all)
spi_sample <- spi_all[valid_idx]
vci_sample <- vci_all[valid_idx]

if (length(spi_sample) > 10000) {
  sample_idx <- sample(1:length(spi_sample), 10000)
  spi_sample <- spi_sample[sample_idx]
  vci_sample <- vci_sample[sample_idx]
}

plot(spi_sample, vci_sample,
     pch = 16, cex = 0.3, col = rgb(0, 0, 1, 0.1),
     xlab = "SPI-6", ylab = "VCI (%)",
     main = paste0("SPI-6 vs VCI Relationship\n",
                   "Mean correlation: r=", round(mean(cor_r_vals, na.rm = TRUE), 3)))

abline(lm(vci_sample ~ spi_sample), col = "red", lwd = 2)
abline(v = 0, lty = 2, col = "gray")
abline(h = 50, lty = 2, col = "gray")

dev.off()

# Figure 6: Regional comparison
if (!is.null(regional_data) && !is.na(nb_cor) && !is.na(ur_cor)) {
  png("outputs/figures/figure6_regional_comparison.png", width = 3600, height = 2400, res = 300)

  par(mfrow = c(2, 2), mar = c(4, 4, 3, 2))

  # North Bank scatter
  plot(regional_data$NB_SPI6, regional_data$NB_VCI,
       pch = 16, col = "cyan3", cex = 1.5,
       xlab = "SPI-6", ylab = "VCI (%)",
       main = paste0("North Bank Region\nr=", round(nb_cor, 3)))
  abline(lm(regional_data$NB_VCI ~ regional_data$NB_SPI6), col = "darkblue", lwd = 2)

  # Upper River scatter
  plot(regional_data$UR_SPI6, regional_data$UR_VCI,
       pch = 16, col = "green3", cex = 1.5,
       xlab = "SPI-6", ylab = "VCI (%)",
       main = paste0("Upper River Region\nr=", round(ur_cor, 3)))
  abline(lm(regional_data$UR_VCI ~ regional_data$UR_SPI6), col = "darkgreen", lwd = 2)

  # North Bank time series
  plot(regional_data$date, regional_data$NB_SPI6, type = "l", col = "blue", lwd = 2,
       xlab = "Year", ylab = "Value", main = "North Bank Time Series")
  par(new = TRUE)
  plot(regional_data$date, regional_data$NB_VCI, type = "l", col = "green", lwd = 2,
       axes = FALSE, xlab = "", ylab = "")
  axis(4)
  legend("topright", legend = c("SPI-6 (left)", "VCI (right)"),
         col = c("blue", "green"), lwd = 2)
  
  # Upper River time series
  plot(regional_data$date, regional_data$UR_SPI6, type = "l", col = "blue", lwd = 2,
       xlab = "Year", ylab = "Value", main = "Upper River Time Series")
  par(new = TRUE)
  plot(regional_data$date, regional_data$UR_VCI, type = "l", col = "green", lwd = 2,
       axes = FALSE, xlab = "", ylab = "")
  axis(4)
  legend("topright", legend = c("SPI-6 (left)", "VCI (right)"),
         col = c("blue", "green"), lwd = 2)
  
  dev.off()
}

cat("  ✅ Visualizations saved\n\n")

# -----------------------------------------------------------------------------
# 7. SUMMARY TABLE
# -----------------------------------------------------------------------------

cat("Step 7: Creating summary table...\n")

summary_stats <- data.frame(
  Metric = c("Mean Correlation", "Median Correlation", "Range (min-max)",
             "Strong Correlation (r>0.5)", "Significant (p<0.05)",
             "Pixels Analyzed", "Most Common Lag"),
  Value = c(
    round(mean(cor_r_vals, na.rm = TRUE), 3),
    round(median(cor_r_vals, na.rm = TRUE), 3),
    paste(round(range(cor_r_vals, na.rm = TRUE), 3), collapse = " to "),
    paste0(sum(cor_r_vals > 0.5, na.rm = TRUE), " (",
           round(100 * mean(cor_r_vals > 0.5, na.rm = TRUE), 1), "%)"),
    paste0(sum(cor_p_vals < 0.05, na.rm = TRUE), " (",
           round(100 * mean(cor_p_vals < 0.05, na.rm = TRUE), 1), "%)"),
    sum(!is.na(cor_r_vals)),
    names(sort(table(opt_lag_vals), decreasing = TRUE))[1]
  )
)

write.csv(summary_stats, "outputs/tables/correlation_summary.csv", row.names = FALSE)

cat("  ✅ Summary saved\n\n")

# -----------------------------------------------------------------------------
# 8. FINAL SUMMARY
# -----------------------------------------------------------------------------

cat("=============================================================================\n")
cat("CORRELATION ANALYSIS COMPLETE!\n")
cat("=============================================================================\n\n")

cat("📊 KEY FINDINGS:\n")
cat("  • Pixels analyzed:", sum(!is.na(cor_r_vals)), "\n")
cat("  • Mean SPI-VCI correlation:", round(mean(cor_r_vals, na.rm = TRUE), 3), "\n")
cat("  • Median correlation:", round(median(cor_r_vals, na.rm = TRUE), 3), "\n")
cat("  • Strong positive correlation (r>0.5):",
    sum(cor_r_vals > 0.5, na.rm = TRUE), "pixels\n")
cat("  • Most common lag:", names(sort(table(opt_lag_vals), decreasing = TRUE))[1], "month(s)\n")

if (!is.na(nb_cor) && !is.na(ur_cor)) {
  cat("  • North Bank correlation:", round(nb_cor, 3), "\n")
  cat("  • Upper River correlation:", round(ur_cor, 3), "\n")
}

cat("\n📁 OUTPUT FILES:\n")
cat("  ✅ outputs/correlation/*.tif (5 files)\n")
cat("  ✅ outputs/figures/figure3-6 (correlation maps & plots)\n")
cat("  ✅ outputs/tables/correlation_summary.csv\n")
cat("  ✅ outputs/tables/regional_timeseries.csv\n\n")

cat("🎉 ALL ANALYSES COMPLETE!\n\n")
cat("=============================================================================\n")