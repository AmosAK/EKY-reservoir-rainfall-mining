// Export NLCD 2021 land cover for the EKY reservoir watersheds area as one GeoTIFF.
// Click Run, then Run on the task in the Tasks tab. The file appears in Google Drive as EKY_NLCD2021.tif.
var box = ee.Geometry.Rectangle([-83.9269, 36.6254, -81.7203, 38.4019]);
var nlcd = ee.Image('USGS/NLCD_RELEASES/2021_REL/NLCD/2021').select('landcover');
Map.centerObject(box, 8); Map.addLayer(box, {}, 'export area');
Export.image.toDrive({
  image: nlcd.toByte(), description: 'EKY_NLCD2021', region: box,
  scale: 30, crs: 'EPSG:5072', maxPixels: 1e10, fileFormat: 'GeoTIFF'
});
