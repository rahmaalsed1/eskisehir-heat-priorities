
/************************************************************
 URBLYS
 AI-Powered Urban Heat Resilience and Decision-Support Platform

 Study Area: Tepebasi and Odunpazari
 City: Eskisehir, Turkiye
 Data: Landsat 8 and Landsat 9
 Period: Summer 2026

 Analysis: Land Surface Temperature (LST)
************************************************************/


// ==========================================================
// 1. LOAD STUDY AREA
// ==========================================================

var aoi = ee.FeatureCollection(
  'projects/urblys-eskisehir/assets/URBLYS_AOI_Eskisehir'
);

// Display study boundary
Map.centerObject(aoi, 10);

Map.addLayer(
  aoi.style({
    color: 'red',
    fillColor: '00000000',
    width: 2
  }),
  {},
  'URBLYS Study Area'
);

print('Study Area:', aoi);
print('Number of study area features:', aoi.size());


// ==========================================================
// 2. DEFINE STUDY PERIOD
// ==========================================================

var startDate = '2026-06-01';
var endDate = '2026-09-01';


// ==========================================================
// 3. LOAD LANDSAT 8 AND LANDSAT 9
// ==========================================================

var landsat8 = ee.ImageCollection(
  'LANDSAT/LC08/C02/T1_L2'
);

var landsat9 = ee.ImageCollection(
  'LANDSAT/LC09/C02/T1_L2'
);

// Merge satellite collections
var collection = landsat8
  .merge(landsat9)
  .filterBounds(aoi)
  .filterDate(startDate, endDate);

print('Total Landsat scenes:', collection.size());

print('Available Landsat scenes:', collection);


// ==========================================================
// 4. CLOUD AND SHADOW MASKING
// ==========================================================

function maskClouds(image) {

  var qa = image.select('QA_PIXEL');

  // Remove fill, dilated cloud, cirrus,
  // cloud, cloud shadow and snow pixels

  var mask = qa.bitwiseAnd(1 << 0).eq(0)
    .and(qa.bitwiseAnd(1 << 1).eq(0))
    .and(qa.bitwiseAnd(1 << 2).eq(0))
    .and(qa.bitwiseAnd(1 << 3).eq(0))
    .and(qa.bitwiseAnd(1 << 4).eq(0))
    .and(qa.bitwiseAnd(1 << 5).eq(0));

  return image.updateMask(mask);
}


// ==========================================================
// 5. CALCULATE LAND SURFACE TEMPERATURE
// ==========================================================

function calculateLST(image) {

  // Landsat Collection 2 Level 2 ST_B10 scaling
  // Convert Kelvin to Celsius

  var lst = image.select('ST_B10')
    .multiply(0.00341802)
    .add(149.0)
    .subtract(273.15)
    .rename('LST_C');

  return lst.copyProperties(
    image,
    ['system:time_start', 'LANDSAT_PRODUCT_ID']
  );
}


// ==========================================================
// 6. PROCESS SATELLITE IMAGES
// ==========================================================

var processed = collection
  .map(maskClouds)
  .map(calculateLST);

print('Processed images:', processed.size());


// ==========================================================
// 7. CREATE SUMMER LST COMPOSITE
// ==========================================================

// Median composite reduces the influence of remaining
// abnormal observations after cloud masking.

var summerLST = processed
  .median()
  .clip(aoi);


// ==========================================================
// 8. VISUALIZATION SETTINGS
// ==========================================================

var lstVisualization = {
  min: 20,
  max: 50,
  palette: [
    '313695',
    '4575b4',
    '74add1',
    'abd9e9',
    'ffffbf',
    'fdae61',
    'f46d43',
    'd73027',
    'a50026'
  ]
};


// ==========================================================
// 9. DISPLAY LST MAP
// ==========================================================

Map.addLayer(
  summerLST,
  lstVisualization,
  'URBLYS - Summer 2026 LST (Celsius)'
);


// ==========================================================
// 10. CALCULATE BASIC STATISTICS
// ==========================================================

var lstStatistics = summerLST.reduceRegion({

  reducer: ee.Reducer.mean()
    .combine({
      reducer2: ee.Reducer.minMax(),
      sharedInputs: true
    }),

  geometry: aoi.geometry(),

  scale: 30,

  maxPixels: 1e10,

  bestEffort: true

});

print('Summer 2026 LST Statistics (Celsius):', lstStatistics);


// ==========================================================
// 11. FINAL INFORMATION
// ==========================================================

print('======================================');
print('URBLYS INITIAL ANALYSIS');
print('Study Area: Eskisehir, Turkiye');
print('Period: June - August 2026');
print('Satellite Data: Landsat 8 and Landsat 9');
print('Indicator: Land Surface Temperature');
print('Unit: Degrees Celsius');
print('======================================');

/************************************************************
 URBLYS - NDVI ANALYSIS
 Normalized Difference Vegetation Index
************************************************************/

// 1. Calculate NDVI from Landsat surface reflectance

function calculateNDVI(image) {

  // Apply Landsat Collection 2 reflectance scaling
  var nir = image.select('SR_B5')
    .multiply(0.0000275)
    .add(-0.2);

  var red = image.select('SR_B4')
    .multiply(0.0000275)
    .add(-0.2);

  // NDVI calculation
  var ndvi = nir.subtract(red)
    .divide(nir.add(red))
    .rename('NDVI');

  return ndvi.copyProperties(
    image,
    ['system:time_start']
  );
}

// 2. Process the satellite collection

var ndviCollection = collection
  .map(maskClouds)
  .map(calculateNDVI);

// 3. Create summer NDVI composite

var summerNDVI = ndviCollection
  .median()
  .clip(aoi);

// 4. NDVI visualization

var ndviVisualization = {
  min: -0.2,
  max: 0.8,
  palette: [
    '8c510a',
    'd8b365',
    'f6e8c3',
    'c7eae5',
    '5ab4ac',
    '01665e',
    '00441b'
  ]
};

// 5. Display NDVI map

Map.addLayer(
  summerNDVI,
  ndviVisualization,
  'URBLYS - Summer 2026 NDVI'
);

// 6. Calculate NDVI statistics

var ndviStatistics = summerNDVI.reduceRegion({

  reducer: ee.Reducer.mean()
    .combine({
      reducer2: ee.Reducer.minMax(),
      sharedInputs: true
    }),

  geometry: aoi.geometry(),
  scale: 30,
  maxPixels: 1e10,
  bestEffort: true

});

print('Summer 2026 NDVI Statistics:', ndviStatistics);
print('NDVI analysis completed.');

/************************************************************
 URBLYS - DISTRICT LEVEL COMPARISON
 LST + NDVI
************************************************************/

// Combine both indicators into one image
var combinedIndicators = summerLST.addBands(summerNDVI);

// Calculate mean values for each district
var districtComparison = combinedIndicators.reduceRegions({

  collection: aoi,

  reducer: ee.Reducer.mean(),

  scale: 30,

  tileScale: 4

});

// Display results
print(
  'URBLYS - District LST and NDVI Comparison:',
  districtComparison
);

// Display the two indicators together
Map.addLayer(
  summerLST,
  lstVisualization,
  'LST - Heat',
  false
);

Map.addLayer(
  summerNDVI,
  ndviVisualization,
  'NDVI - Vegetation',
  true
);

print('District comparison completed.');

// ==========================================
// URBLYS - DISPLAY NUMERICAL RESULTS
// ==========================================

// 1. Print LST statistics as readable values
print('===== LST RESULTS =====');

lstStatistics.evaluate(function(result) {
  if (result) {
    print('Mean LST (Celsius):', result.LST_C_mean);
    print('Minimum LST (Celsius):', result.LST_C_min);
    print('Maximum LST (Celsius):', result.LST_C_max);
  } else {
    print('LST statistics are unavailable.');
  }
});

// 2. Print NDVI statistics
print('===== NDVI RESULTS =====');

ndviStatistics.evaluate(function(result) {
  if (result) {
    print('Mean NDVI:', result.NDVI_mean);
    print('Minimum NDVI:', result.NDVI_min);
    print('Maximum NDVI:', result.NDVI_max);
  } else {
    print('NDVI statistics are unavailable.');
  }
});

// 3. Print district comparison
print('===== DISTRICT COMPARISON =====');

districtComparison.evaluate(function(result) {
  if (result) {
    result.features.forEach(function(feature) {
      print('District:', feature.properties);
    });
  }
});

/************************************************************
 URBLYS - DISTRICT LST PERCENTILE ANALYSIS
 P10, P50 (Median), P90
************************************************************/

// 1. Calculate temperature percentiles for each district

var lstPercentiles = summerLST.reduceRegions({

  collection: aoi,

  reducer: ee.Reducer.percentile([10, 50, 90]),

  scale: 30,

  tileScale: 4

});

// 2. Display percentile results

print('===== DISTRICT LST PERCENTILES =====');

print('Percentile Results:', lstPercentiles);

// 3. Display actual property names

print(
  'PROPERTY NAMES:',
  ee.Feature(lstPercentiles.first()).propertyNames()
);

// 4. Display first district results

print(
  'FIRST DISTRICT RESULTS:',
  ee.Feature(lstPercentiles.first()).toDictionary()
);

// 5. Display readable numerical results

lstPercentiles.evaluate(function(result) {

  if (result && result.features) {

    result.features.forEach(function(feature) {

      var p = feature.properties;

      print('------------------------------');

      print('District:', p.ilce_adi);

      print('All available properties:', p);

    });

  } else {

    print('Percentile results are unavailable.');

  }

});

print('URBLYS percentile analysis completed.');

// ==========================================
// EXPORT 1: District Mean LST and NDVI to CSV
// ==========================================

Export.table.toDrive({
  collection: districtComparison,
  description: 'URBLYS_District_LST_NDVI_Mean_2026',
  folder: 'URBLYS_Thesis_Data',
  fileNamePrefix: 'URBLYS_District_LST_NDVI_Mean_2026',
  fileFormat: 'CSV'
});

// ==========================================
// EXPORT 2: District LST Percentiles to CSV
// ==========================================

Export.table.toDrive({
  collection: lstPercentiles,
  description: 'URBLYS_District_LST_Percentiles_2026',
  folder: 'URBLYS_Thesis_Data',
  fileNamePrefix: 'URBLYS_District_LST_Percentiles_2026',
  fileFormat: 'CSV'
});

// ==========================================
// EXPORT 3: Summer Land Surface Temperature
// ==========================================

Export.image.toDrive({
  image: summerLST,
  description: 'URBLYS_Summer_2026_LST',
  folder: 'URBLYS_Thesis_Data',
  fileNamePrefix: 'URBLYS_Summer_2026_LST',
  region: aoi.geometry(),
  scale: 30,
  crs: 'EPSG:32636',
  maxPixels: 1e13,
  fileFormat: 'GeoTIFF'
});

// ==========================================
// EXPORT 4: Summer NDVI Map
// ==========================================

Export.image.toDrive({
  image: summerNDVI,
  description: 'URBLYS_Summer_2026_NDVI',
  folder: 'URBLYS_Thesis_Data',
  fileNamePrefix: 'URBLYS_Summer_2026_NDVI',
  region: aoi.geometry(),
  scale: 30,
  crs: 'EPSG:32636',
  maxPixels: 1e13,
  fileFormat: 'GeoTIFF'
});