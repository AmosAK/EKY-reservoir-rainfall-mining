// Export the latest Annual NLCD land cover (Collection 1.1 includes 2024) for the EKY reservoir watersheds area.
// Uses the Annual NLCD collection in the Earth Engine community catalog (awesome-gee-community-catalog).
// Click Run, check the Console for the year it found, then Run the task in the Tasks tab.
// Output (Google Drive): EKY_NLCD_latest.tif
var box = ee.Geometry.Rectangle([-83.9269, 36.6254, -81.7203, 38.4019]);
var col = ee.ImageCollection('projects/sat-io/open-datasets/USGS/ANNUAL_NLCD/LANDCOVER');
print('Annual NLCD images available:', col.aggregate_array('system:index'));
var img = col.filterDate('2024-01-01', '2025-01-01');
img = ee.Image(ee.Algorithms.If(img.size().gt(0), img.first(), col.sort('system:time_start', false).first()));
print('Year exported:', ee.Date(img.get('system:time_start')).get('year'), img.get('system:index'));
Map.centerObject(box, 8); Map.addLayer(box, {}, 'export area');
Export.image.toDrive({
  image: img.select(0).rename('landcover').toByte(), description: 'EKY_NLCD_latest', region: box,
  scale: 30, crs: 'EPSG:5072', maxPixels: 1e10, fileFormat: 'GeoTIFF'
});
