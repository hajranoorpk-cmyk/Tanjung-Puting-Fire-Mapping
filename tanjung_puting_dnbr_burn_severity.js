
/* PROJECT: Forest Fire Assessment 2026
   STUDY AREA: Tanjung Puting National Park
*/

// Load protected areas dataset
var parks = ee.FeatureCollection(
  'WCMC/WDPA/current/polygons'
);

// Filter Tanjung Puting National Park
var studyArea = parks.filter(
  ee.Filter.stringContains(
    'NAME',
    'Tanjung Puting'
  )
);

// Display information
print('National Park:', studyArea);
print('Number of features:', studyArea.size());

// Display map
Map.centerObject(studyArea, 10);

Map.addLayer(
  studyArea,
  {color: 'red'},
  'Tanjung Puting National Park'
);

print('Park records and attributes:',
  studyArea.select([
    'NAME',
    'WDPAID',
    'DESIG',
    'IUCN_CAT',
    'GIS_AREA'
  ])
);

// Display transparent boundary
Map.addLayer(
  studyArea.style({
    color: 'red',
    fillColor: '00000000',
    width: 3
  }),
  {},
  'Park boundary outline'
);

var firstPark = ee.Feature(studyArea.first());

print('Available properties');
print(firstPark.propertyNames());

print('Park names');
print(studyArea.aggregate_array('NAME'));

print('Protected area IDs');
print(studyArea.aggregate_array('WDPAID'));

print('Individual feature areas');
var individualAreas = studyArea.map(function(feature) {
  var area = feature.geometry().area(1).divide(1e6);
  return feature.set('area_km2', area);
});

print(individualAreas);

var features = studyArea.toList(2);

var park1 = ee.Feature(features.get(0));
var park2 = ee.Feature(features.get(1));

print('Record 1 name');
print(park1.get('NAME'));

print('Record 1 area (km2)');
print(park1.geometry().area(1).divide(1e6));

print('Record 2 name');
print(park2.get('NAME'));

print('Record 2 area (km2)');
print(park2.geometry().area(1).divide(1e6));

// Calculate overlapping area
var overlap = park1.geometry().intersection(
  park2.geometry(), ee.ErrorMargin(1)
);

print('Overlapping area (km2)');
print(overlap.area(1).divide(1e6));

// Calculate combined area without double counting
var combined = park1.geometry().union(
  park2.geometry(), ee.ErrorMargin(1)
);

print('Combined area (km2)');
print(combined.area(1).divide(1e6));

var finalBoundary = studyArea.filter(
  ee.Filter.eq('NAME', 'Tanjung Puting National Park')
);

var parkGeometry = finalBoundary.geometry();

Map.layers().reset();

Map.centerObject(finalBoundary, 10);

Map.addLayer(
  finalBoundary.style({
    color: 'yellow',
    fillColor: '00000000',
    width: 2
  }),
  {},
  'Tanjung Puting Study Boundary'
);

print('Final study boundary area (km2)');
print(parkGeometry.area(1).divide(1e6));
// STEP 4: VIIRS ACTIVE FIRE DETECTION

var viirs = ee.ImageCollection('NASA/VIIRS/002/VNP14A1')
  .filterDate('2026-01-01', '2026-11-16')
  .filterBounds(parkGeometry);

print('VIIRS images available', viirs.size());

// FireMask classes:
// 7 = low confidence
// 8 = nominal confidence
// 9 = high confidence

var fireImages = viirs.map(function(image) {
  var fireMask = image.select('FireMask');
  var firePixels = fireMask.gte(8);

  return firePixels
    .selfMask()
    .copyProperties(image, ['system:time_start']);
});

// Maximum composite: pixels detected at least once
var fire2026 = fireImages.max().clip(parkGeometry);

Map.addLayer(
  fire2026,
  {palette: ['red']},
  'VIIRS Fire Detections 2026'
);

// Count unique detected fire pixels
var fireStats = fire2026.reduceRegion({
  reducer: ee.Reducer.count(),
  geometry: parkGeometry,
  scale: 1000,
  maxPixels: 1e9
});

print('Detected fire pixels', fireStats);
print(
  'First VIIRS image date',
  ee.Date(viirs.aggregate_min('system:time_start'))
    .format('YYYY-MM-dd')
);

print(
  'Latest VIIRS image date',
  ee.Date(viirs.aggregate_max('system:time_start'))
    .format('YYYY-MM-dd')
);
// STEP 5: MONTHLY FIRE DETECTION ANALYSIS

var viirsProjection = viirs.first()
  .select('FireMask')
  .projection();

var months = ee.List.sequence(1, 11);

var monthlyFireStats = ee.FeatureCollection(
  months.map(function(month) {

    var start = ee.Date.fromYMD(2026, month, 1);
    var end = start.advance(1, 'month');

    var monthlyImages = fireImages.filterDate(start, end);

    var monthlyFire = monthlyImages.sum();

    var stats = monthlyFire.reduceRegion({
      reducer: ee.Reducer.sum().unweighted(),
      geometry: parkGeometry,
      crs: viirsProjection,
      scale: 1000,
      maxPixels: 1e9
    });

    var detections = ee.Number(
      ee.Algorithms.If(
        stats.get('FireMask'),
        stats.get('FireMask'),
        0
      )
    );

    return ee.Feature(null, {
      'Month': month,
      'Fire_Detections': detections
    });
  })
);

print('Corrected Monthly Fire Detections', monthlyFireStats);


// STEP 6: SENTINEL-2 CLOUD MASKING AND NBR ANALYSIS

var s2 = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED');

// Cloud Score+ collection (better at removing haze and thin cloud)
var csPlus = ee.ImageCollection('GOOGLE/CLOUD_SCORE_PLUS/V1/S2_HARMONIZED');

// Function that builds a cloud-free median composite for a date range
function prep(start, end) {
  return s2.filterBounds(parkGeometry)
    .filterDate(start, end)
    .linkCollection(csPlus, ['cs_cdf'])
    .map(function(img) {
      return img.updateMask(img.select('cs_cdf').gte(0.65));
    })
    .median()
    .clip(parkGeometry);
}

// Wider date windows so there are enough clear images
var preComposite  = prep('2026-07-01', '2026-08-31');
var postComposite = prep('2026-11-01', '2026-11-15');


// Calculate pre-fire NBR
var preNBR = preComposite
  .normalizedDifference(['B8', 'B12'])
  .rename('Pre_NBR');

// Calculate post-fire NBR
var postNBR = postComposite
  .normalizedDifference(['B8', 'B12'])
  .rename('Post_NBR');

// Calculate dNBR
var dNBR = preNBR.subtract(postNBR)
  .rename('dNBR');

// Keep pixels with valid observations in both periods
var validMask = preNBR.mask().and(postNBR.mask());

dNBR = dNBR.updateMask(validMask);
// Mask permanent water (rivers, bay, blackwater areas)
// Stronger water mask
// 1. Water that appears even occasionally (JRC occurrence above 10%)
var jrcWater = ee.Image('JRC/GSW1_4/GlobalSurfaceWater')
  .select('occurrence').unmask(0).gt(10);

// 2. Water in either of your own images (MNDWI above 0)
var mndwiPre  = preComposite.normalizedDifference(['B3', 'B11']);
var mndwiPost = postComposite.normalizedDifference(['B3', 'B11']);
var imageWater = mndwiPre.gt(0).or(mndwiPost.gt(0)).unmask(0);

// 3. Land cover: permanent water (80)
var landcover = ee.ImageCollection('ESA/WorldCover/v200').first().select('Map');
var wcWater = landcover.eq(80);

var waterMask = jrcWater.or(imageWater).or(wcWater);
dNBR = dNBR.updateMask(waterMask.not());

// Display pre-fire NBR
Map.addLayer(
  preNBR,
  {min: -0.5, max: 1, palette: ['brown', 'yellow', 'green']},
  'Pre-fire NBR'
);

// Display post-fire NBR
Map.addLayer(
  postNBR,
  {min: -0.5, max: 1, palette: ['brown', 'yellow', 'green']},
  'Post-fire NBR'
);

// Display differenced NBR
Map.addLayer(
  dNBR,
  {min: -0.5, max: 1, palette: ['blue', 'white', 'red']},
  'Differenced NBR (dNBR)'
);

 // STEP 8: dNBR BURN SEVERITY CLASSIFICATION

var severity = dNBR.expression(
  "(b('dNBR') < -0.25) ? 1" +
  ": (b('dNBR') < -0.10) ? 2" +
  ": (b('dNBR') < 0.10) ? 3" +
  ": (b('dNBR') < 0.27) ? 4" +
  ": (b('dNBR') < 0.44) ? 5" +
  ": (b('dNBR') < 0.66) ? 6" +
  ": 7"
).rename('Burn_Severity').updateMask(dNBR.mask());

// Display severity only within the national park
Map.addLayer(
  severity.clip(parkGeometry),
  {
    min: 1,
    max: 7,
    palette: [
      '006400',
      '7FFF00',
      'FFFFFF',
      'FFFF00',
      'FFA500',
      'FF4500',
      '8B0000'
    ]
  },
  'Burn Severity Classification'
);
// STEP 9: CHECK dNBR VALUE RANGE

var dNBRStats = dNBR.reduceRegion({
  reducer: ee.Reducer.minMax()
    .combine({
      reducer2: ee.Reducer.mean(),
      sharedInputs: true
    }),
  geometry: parkGeometry,
  scale: 100,
  maxPixels: 1e10,
  bestEffort: true
});

print('dNBR statistics:', dNBRStats);
// Count pixels in each burn severity class

var severityStats = severity.reduceRegion({
  reducer: ee.Reducer.frequencyHistogram(),
  geometry: parkGeometry,
  scale: 100,
  maxPixels: 1e10,
  bestEffort: true
});

print('Burn severity pixel distribution:', severityStats);
print('Severity image footprint:', severity.geometry());

print('Valid severity pixels:', severity.reduceRegion({
  reducer: ee.Reducer.count(),
  geometry: parkGeometry,
  scale: 100,
  maxPixels: 1e10,
  bestEffort: true
}));
// DIAGNOSTIC CHECKS
Map.addLayer(postComposite, {bands:['B4','B3','B2'], min:0, max:3000}, 'Post true color', false);
Map.addLayer(postComposite, {bands:['B12','B8','B4'], min:0, max:4000}, 'Post SWIR false color', false);

var postCount = s2.filterBounds(parkGeometry)
  .filterDate('2026-11-01', '2026-11-15')
  .linkCollection(csPlus, ['cs_cdf'])
  .map(function(img) {
    return img.updateMask(img.select('cs_cdf').gte(0.65));
  })
  .select('B8').count().clip(parkGeometry);

Map.addLayer(postCount, {min:0, max:10, palette:['red','yellow','green']}, 'Post image count', false);
var areaByClass = ee.Image.pixelArea().divide(1e4).addBands(severity)
  .reduceRegion({
    reducer: ee.Reducer.sum().group({groupField: 1, groupName: 'class'}),
    geometry: parkGeometry, scale: 20, maxPixels: 1e13
  });
print('Area (ha) by class', areaByClass);
Map.addLayer(preComposite, {bands:['B4','B3','B2'], min:0, max:3000}, 'Pre true color', false);
// Compare dNBR near VIIRS detections vs elsewhere
var fireNear = fire2026.unmask(0).focalMax({radius: 1000, units: 'meters'});
var dNBRnear = dNBR.updateMask(fireNear.gt(0));
var dNBRfar  = dNBR.updateMask(fireNear.eq(0));

print('Mean dNBR near VIIRS fires', dNBRnear.reduceRegion({
  reducer: ee.Reducer.mean(), geometry: parkGeometry, scale: 100, maxPixels: 1e10, bestEffort: true}));
print('Mean dNBR away from fires', dNBRfar.reduceRegion({
  reducer: ee.Reducer.mean(), geometry: parkGeometry, scale: 100, maxPixels: 1e10, bestEffort: true}));
  // Background (non-fire) dNBR percentiles
var bg = dNBRfar.reduceRegion({
  reducer: ee.Reducer.percentile([50, 75, 90, 95]),
  geometry: parkGeometry, scale: 100, maxPixels: 1e10, bestEffort: true});
print('dNBR percentiles away from fires', bg);

// Burned area with an adjustable threshold
var burnThreshold = 0.44;   // edit this after reading the percentiles
var burned = dNBR.gte(burnThreshold).selfMask();

// Remove tiny specks (smaller than roughly 1 ha)
var burnedClean = burned.updateMask(burned.connectedPixelCount(128, true).gte(100));

Map.addLayer(burnedClean, {palette: ['red']}, 'Burned area (cleaned)');

var burnedArea = ee.Image.pixelArea().divide(1e4).updateMask(burnedClean)
  .reduceRegion({
    reducer: ee.Reducer.sum(),
    geometry: parkGeometry, scale: 20, maxPixels: 1e13});
print('Burned area (ha) at threshold', burnedArea);
Map.addLayer(landcover.eq(95).selfMask().clip(parkGeometry),
  {palette: ['00FFFF']}, 'Mangrove (ESA WorldCover)', false);
  // 1. VIIRS in black, drawn on top of everything
Map.addLayer(fire2026, {palette: ['black']}, 'VIIRS (black, on top)', true, 0.5);

// 2. VIIRS validation: how many fire cells contain burned pixels?
var fireSample = fire2026.sample({
  region: parkGeometry, projection: viirsProjection, scale: 1000, geometries: true
});
var cells = fireSample.map(function(f) { return f.buffer(500).bounds(); });

var withFrac = burnedClean.unmask(0).reduceRegions({
  collection: cells, reducer: ee.Reducer.mean(), scale: 20
});

print('VIIRS cells total', withFrac.size());
print('Cells with any burned area', withFrac.filter(ee.Filter.gt('mean', 0)).size());
print('Cells more than 50% burned', withFrac.filter(ee.Filter.gt('mean', 0.5)).size());

// 3. Burned area more than 1 km from any VIIRS fire (lighter version)
var burnedFar = ee.Image.pixelArea().divide(1e4)
  .updateMask(burnedClean).updateMask(fireNear.eq(0))
  .reduceRegion({
    reducer: ee.Reducer.sum(),
    geometry: parkGeometry,
    scale: 60,
    maxPixels: 1e13,
    tileScale: 8
  });
print('Burned area (ha) far from VIIRS', burnedFar);

// 4. Sensitivity of burned area to the threshold
var sens = ee.FeatureCollection(ee.List([0.27, 0.37, 0.44, 0.55]).map(function(t) {
  var b = dNBR.gte(ee.Number(t)).selfMask();
  var bc = b.updateMask(b.connectedPixelCount(128, true).gte(100));
  var a = ee.Image.pixelArea().divide(1e4).updateMask(bc).reduceRegion({
    reducer: ee.Reducer.sum(), geometry: parkGeometry, scale: 20, maxPixels: 1e13
  }).get('area');
  return ee.Feature(null, {threshold: t, burned_ha: a});
}));
print('Burned area by threshold', sens);
Map.addLayer(burnedClean.updateMask(fireNear.eq(0)), {palette: ['magenta']}, 'Burned far from VIIRS');
var validShare = ee.Image.pixelArea().divide(1e4)
  .updateMask(dNBR.mask())
  .reduceRegion({reducer: ee.Reducer.sum(), geometry: parkGeometry,
    scale: 60, maxPixels: 1e13, tileScale: 8});
print('Valid dNBR area (ha)', validShare);
var pa = ee.Image.pixelArea().divide(1e4);
function haOf(mask, label) {
  print(label, pa.updateMask(mask).reduceRegion({
    reducer: ee.Reducer.sum(), geometry: parkGeometry,
    scale: 60, maxPixels: 1e13, tileScale: 8}));
}
haOf(validMask.not(), 'No clear image (ha)');
haOf(jrcWater, 'JRC water >10% (ha)');
haOf(imageWater, 'MNDWI water in pre or post (ha)');
haOf(wcWater, 'WorldCover water (ha)');
haOf(imageWater.and(jrcWater.not()), 'MNDWI water outside JRC (ha)');
// Final severity, built from the final masked dNBR
// Final severity, built from the final masked dNBR
var severityFinal = dNBR.expression(
  "(b('dNBR') < -0.25) ? 1" +
  ": (b('dNBR') < -0.10) ? 2" +
  ": (b('dNBR') < 0.10) ? 3" +
  ": (b('dNBR') < 0.27) ? 4" +
  ": (b('dNBR') < 0.44) ? 5" +
  ": (b('dNBR') < 0.66) ? 6" +
  ": 7"
).rename('Burn_Severity');

// Keep the mask so gaps and water are not counted as class 7
severityFinal = severityFinal.updateMask(dNBR.mask());

var areaFinal = ee.Image.pixelArea().divide(1e4).addBands(severityFinal)
  .reduceRegion({
    reducer: ee.Reducer.sum().group({groupField: 1, groupName: 'class'}),
    geometry: parkGeometry, scale: 30, maxPixels: 1e13, tileScale: 8
  });
print('FINAL area (ha) by class', areaFinal);

print('Total of all classes (ha)', ee.Image.pixelArea().divide(1e4)
  .updateMask(severityFinal.mask()).reduceRegion({
    reducer: ee.Reducer.sum(), geometry: parkGeometry,
    scale: 30, maxPixels: 1e13, tileScale: 8}));
print('FINAL area (ha) by class', areaFinal);
// ===== EXPORT MAPS =====
var outline = ee.Image().byte().paint(finalBoundary, 1, 2)
  .visualize({palette: ['black']});
var background = ee.Image.constant(1).clip(parkGeometry)
  .visualize({palette: ['e6e6e6']});

// Map 1: Burned area (cleaned)
var burnedMap = ee.ImageCollection([
  background,
  burnedClean.visualize({palette: ['red']}),
  outline
]).mosaic();

// Map 2: Burn severity (7 classes)
var severityMap = ee.ImageCollection([
  background,
  severity.clip(parkGeometry).visualize({
    min: 1, max: 7,
    palette: ['006400','7FFF00','FFFFFF','FFFF00','FFA500','FF4500','8B0000']
  }),
  outline
]).mosaic();

// Map 3: dNBR
var dnbrMap = ee.ImageCollection([
  background,
  dNBR.clip(parkGeometry).visualize({min: -0.5, max: 1, palette: ['blue','white','red']}),
  outline
]).mosaic();

// Image exports (PNG-style colour GeoTIFFs)
Export.image.toDrive({image: burnedMap, description: 'Burned_Area_Map',
  folder: 'GEE_TanjungPuting', region: parkGeometry, scale: 30, maxPixels: 1e10});

Export.image.toDrive({image: severityMap, description: 'Burn_Severity_Map',
  folder: 'GEE_TanjungPuting', region: parkGeometry, scale: 30, maxPixels: 1e10});

Export.image.toDrive({image: dnbrMap, description: 'dNBR_Map',
  folder: 'GEE_TanjungPuting', region: parkGeometry, scale: 30, maxPixels: 1e10});

// Raw burned-area raster for QGIS/ArcGIS (1 = burned)
Export.image.toDrive({image: burnedClean.unmask(0).clip(parkGeometry).toByte(),
  description: 'Burned_Area_Raster', folder: 'GEE_TanjungPuting',
  region: parkGeometry, scale: 30, maxPixels: 1e10});

// Tables as CSV
Export.table.toDrive({collection: monthlyFireStats, description: 'Monthly_VIIRS_Detections',
  folder: 'GEE_TanjungPuting', fileFormat: 'CSV'});
Export.table.toDrive({collection: sens, description: 'Threshold_Sensitivity',
  folder: 'GEE_TanjungPuting', fileFormat: 'CSV'});
  // Keep only the polygon parts of the park geometry
var polyParts = parkGeometry.geometries().map(function(g) {
  g = ee.Geometry(g);
  return ee.Algorithms.If(g.type().equals('Polygon'), g.coordinates(), null);
}).removeAll([null]);

var parkPoly = ee.Feature(ee.Geometry.MultiPolygon(polyParts), {NAME: 'Tanjung Puting National Park'});

Export.table.toDrive({
  collection: ee.FeatureCollection([parkPoly]),
  description: 'Park_Boundary_Polygon',
  folder: 'GEE_TanjungPuting',
  fileFormat: 'SHP'
});
