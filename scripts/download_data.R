# =============================================================================
# SCRIPT: DATA DOWNLOAD INSTRUCTIONS
# =============================================================================
# Purpose: Download CHIRPS and MODIS data from Google Earth Engine
# Method:   Manual download via GEE Code Editor (web interface)
# Output:  Raw Geo Tiff files saved to data/raw/
# =============================================================================

# STEP 1: DOWNLOAD CHIRPS RAINFALL DATA

var gambia = ee.Geometry.Rectangle([-16.8, 13.0, -13.8, 13.8]);

var chirps = ee.ImageCollection("UCSB-CHG/CHIRPS/DAILY")
.filterDate('2000-01-01', '2024-12-31')
.filterBounds(gambia);

var months = ee.List.sequence(0, 299); // 300 months (Jan 2000 - Dec 2024)

var monthlyRainfall = ee.ImageCollection. fromImages(
  months.map(function(m) {
    var start = ee.Date('2000-01-01').advance(m, 'month');
    var end = start.advance(1, 'month');
    
    return chirps. filterDate(start, end)
      .sum()
      .set('system:time_start', start. millis())
      .set('month', m);
  })
);

var chirpsMultiband = monthlyRainfall.toBands();

// Export to Google Drive
Export.image. toDrive({
  image:  chirpsMultiband,
  description: 'CHIRPS_monthly_2000_2024_Gambia',
  folder:  'GEE_Drought_Analysis',
  scale: 5000, // ~0.05 degrees
  region: gambia,
  maxPixels: 1e13,
  crs: 'EPSG: 4326'
});

print('✅ CHIRPS export task created.  Go to Tasks tab and click RUN.');
print('Export size: ~300 bands (monthly rainfall 2000-2024)');

# ------------------- END GEE SCRIPT -------------------

# =============================================================================
# STEP 2: DOWNLOAD MODIS NDVI DATA
# =============================================================================


var gambia = ee.Geometry.Rectangle([-16.8, 13.0, -13.8, 13.8]);

var modis = ee.ImageCollection("MODIS/061/MOD13Q1")
  .filterDate('2000-01-01', '2024-12-31')
  .filterBounds(gambia)
  .select('NDVI');

var months = ee.List.sequence(0, 299); // 300 months

var monthlyNDVI = ee.ImageCollection.fromImages(
  months.map(function(m) {
    var start = ee.Date('2000-01-01').advance(m, 'month');
    var end = start.advance(1, 'month');
    
    // Get images for this month
    var monthlyImages = modis.filterDate(start, end);
    
    // Calculate mean only if images exist
    var monthlyMean = ee. Algorithms.If(
      monthlyImages.size().gt(0),
      monthlyImages.mean()
        .multiply(0.0001)  // Apply scale factor
        .set('system:time_start', start. millis())
        .set('month', m)
        .set('date', start.format('YYYY-MM'))
        .set('num_images', monthlyImages.size()),
      // If no images, create empty image with same properties
      ee.Image. constant(-9999)  // Fill value for missing data
        .rename('NDVI')
        .set('system:time_start', start.millis())
        .set('month', m)
        .set('date', start.format('YYYY-MM'))
        .set('num_images', 0)
    );
    
    return ee.Image(monthlyMean);
  })
);

var bandNames = monthlyNDVI. aggregate_array('date');
var numImages = monthlyNDVI.aggregate_array('num_images');
print('Total months:', monthlyNDVI.size());
print('First 10 months:', bandNames.slice(0, 10));
print('Images per month (first 10):', numImages.slice(0, 10));

var missingMonths = monthlyNDVI.filter(ee.Filter.eq('num_images', 0)).size();
print('Months with no data:', missingMonths);

var modisMultiband = monthlyNDVI.toBands();

var firstLayer = ee.Image(monthlyNDVI.first());
Map.centerObject(gambia, 8);
Map.addLayer(firstLayer, {min: 0, max: 0.8, palette: ['brown', 'yellow', 'green']}, 'First Month NDVI');

// Export to Google Drive
Export.image.toDrive({
  image: modisMultiband,
  description: 'MODIS_NDVI_monthly_2000_2024_Gambia',
  folder: 'GEE_Drought_Analysis',
  scale: 5000, // ~0.05 degrees (match CHIRPS)
  region: gambia,
  maxPixels: 1e13,
  crs: 'EPSG: 4326',
  fileFormat: 'GeoTIFF'
});

print('✅ MODIS export task created.  Go to Tasks tab and click RUN.');
print('⚠️ Note:  Months with no data will have value -9999 (we will handle this in R)');

# ------------------- END GEE SCRIPT -------------------