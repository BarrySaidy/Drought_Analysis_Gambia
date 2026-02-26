# Download Gambia administrative boundaries using geodata package

if (!require("geodata")) {
  install.packages("geodata")
}

if (!require("terra")) {
  install.packages("terra")
}

library(geodata)
library(terra)

# Create directories if they don't exist
if (!dir.exists("data/raw")) {
  dir.create("data/raw", recursive = TRUE)
  cat("✅ Created data/raw/ directory\n")
}

cat("Downloading Gambia administrative boundaries...\n")

gambia_admin <- gadm(
  country = "GMB",     # ISO code for The Gambia
  level = 2,           # Level 2 = districts
  path = "data/raw"    # Save location
)

cat("✅ Downloaded successfully!\n\n")

# Display information
cat("Boundary information:\n")
cat("  Number of districts:", nrow(gambia_admin), "\n")
cat("  Region names:", unique(gambia_admin$NAME_1), "\n")
cat("  CRS:", crs(gambia_admin), "\n\n")

# Save as shapefile (multiple formats for compatibility)
writeVector(gambia_admin,
            "data/raw/gambia_admin_level2.shp",
            overwrite = TRUE)

cat("✅ Saved as shapefile: data/raw/gambia_admin_level2.shp\n")

# Also save as RDS for faster loading in R
saveRDS(gambia_admin, "data/raw/gambia_admin_level2.rds")
cat("✅ Saved as RDS: data/raw/gambia_admin_level2.rds\n\n")

# Quick visualization
plot(gambia_admin, "NAME_1", main = "The Gambia - Administrative Regions")

cat("🎉 Boundaries downloaded successfully!\n")
cat("Files saved to: data/raw/\n")