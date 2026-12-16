// =====================================================================
// EKY reservoirs: daily PRISM climate drivers at every station, 2016-2026
// Amos Akwemoh, CGIES/KSU
// PRISM ANd (4 km daily; replaces the deprecated AN81d, which stops in 2020): ppt (mm), tmean, tmax, tmin (deg C)
// Starts 2016 so 30-day antecedent rainfall exists for the first 2017 scenes.
// Nothing to edit: Run, then start the task in the Tasks tab.
// =====================================================================

var ST = [
  ['21KY_WQX-DOW04046004','Buckhorn',-83.461,37.33023],
  ['21KY_WQX-DOW04046005','Buckhorn',-83.43671,37.2744],
  ['21KY_WQX-DOW04046006','Buckhorn',-83.37058,37.27204],
  ['21KY_WQX-CLN056','Cannon Creek',-83.70222,36.68083],
  ['21KY_WQX-CLN322','Cannon Creek',-83.69266,36.68478],
  ['21KY_WQX-CLN323','Cannon Creek',-83.7107,36.67953],
  ['NARS_WQX-NLA_KY-10003','Cannon Creek',-83.70503,36.68168],
  ['21KY_WQX-DOW05036025','Cave Run',-83.43877,38.04373],
  ['21KY_WQX-DOW05036026','Cave Run',-83.51316,38.09825],
  ['21KY_WQX-DOW05036029','Cave Run',-83.49677,37.99698],
  ['21KY_WQX-DOW05036030','Cave Run',-83.4648,38.05928],
  ['21KY_WQX-CLN055','Chenoa',-83.84944,36.67583],
  ['21KY_WQX-CLN317','Chenoa',-83.84971,36.67685],
  ['21KY_WQX-CLN057','Cranks Creek',-83.23758,36.73907],
  ['21KY_WQX-CLN324','Cranks Creek',-83.22828,36.74369],
  ['21KY_WQX-CLN325','Cranks Creek',-83.21686,36.7476],
  ['21KY_WQX-CLN135','Dewey',-82.7277,37.73563],
  ['21KY_WQX-CLN136','Dewey',-82.7216,37.69842],
  ['21KY_WQX-CLN137','Dewey',-82.68197,37.69831],
  ['21KY_WQX-CLN138','Fishtrap',-82.41504,37.43408],
  ['21KY_WQX-CLN139','Fishtrap',-82.3687,37.42486],
  ['21KY_WQX-CLN140','Fishtrap',-82.31185,37.40982],
  ['21KY_WQX-CLN212','Grayson',-82.98513,38.2522],
  ['21KY_WQX-CLN213','Grayson',-83.00806,38.2339],
  ['21KY_WQX-CLN214','Grayson',-83.02999,38.19633],
  ['21KY_WQX-DOW02043009','Martins Fork',-83.26104,36.73735],
  ['21KY_WQX-CLN189','Paintsville',-82.872,37.84101],
  ['21KY_WQX-CLN190','Paintsville',-82.926,37.88299],
  ['21KY_WQX-CLN191','Paintsville',-82.988,37.896],
  ['21KY_WQX-CLN192','Paintsville',-82.98839,37.89822],
  ['NALMS-F509958','Paintsville',-82.889,37.85],
  ['21KY_WQX-CLN062','Smoky Valley',-83.1183,38.36629],
  ['21KY_WQX-CLN331','Smoky Valley',-83.12946,38.3663],
  ['21KY_WQX-CLN193','Yatesville',-82.701,38.124],
  ['21KY_WQX-CLN194','Yatesville',-82.743,38.08901],
  ['21KY_WQX-CLN195','Yatesville',-82.78431,38.05319],
  ['NALMS-F2742357','Yatesville',-82.772,38.06]
];
var stations = ee.FeatureCollection(ST.map(function (s) {
  return ee.Feature(ee.Geometry.Point([s[2], s[3]]), {station: s[0], lake: s[1]});
}));

var prism = ee.ImageCollection('OREGONSTATE/PRISM/ANd')
              .filterDate('2016-01-01', '2026-10-01')
              .select(['ppt', 'tmean', 'tmax', 'tmin']);
print('PRISM days:', prism.size());

var daily = prism.map(function (img) {
  var d = img.date().format('YYYY-MM-dd');
  return img.reduceRegions({collection: stations, reducer: ee.Reducer.first(), scale: 4000})
            .map(function (f) { return f.setGeometry(null).set('date', d); });
}).flatten();

print('Example rows:', daily.limit(5));
Map.centerObject(stations, 8);
Map.addLayer(stations, {color: 'red'}, 'Stations');

Export.table.toDrive({collection: daily, description: 'EKY_PRISM_daily',
                      folder: 'EKY_reservoirs', fileFormat: 'CSV',
                      selectors: ['station', 'lake', 'date', 'ppt', 'tmean', 'tmax', 'tmin']});
