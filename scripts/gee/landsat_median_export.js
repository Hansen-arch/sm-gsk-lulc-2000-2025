// ============================================================
// SM GIAM SIAK KECIL - EKSPOR EPOCH 2000 (LANDSAT 5 + 7)
// versi 1.0 | VARIAN LANDSAT MEDIAN | Code Editor
//
// Epoch 2000 memakai Landsat 5 TM dan Landsat 7 ETM+ karena HLS
// baru tersedia sejak 2013. Skrip ini hanya mengurus epoch 2000;
// epoch 2016 dan 2025 memakai hls_median_export.js.
//
// Pipeline sama dengan jalur 2000 di hls_median_export.js:
//   - jendela 1999-2001 (tiga tahun) karena jendela dua tahun
//     masih berlubang;
//   - bulan Mei-Oktober untuk komposit kering, musim basah hanya
//     sebagai penambal lubang (wet_fill = 1);
//   - median per piksel, bukan medoid;
//   - delapan band: Blue, Green, Red, NIR, SWIR1, SWIR2,
//     obs_count, wet_fill;
//   - indeks BSI, EVI, MNDWI, AWEIsh, NDMI;
//   - GLCM contrast dan homogeneity dari NIR;
//   - k-means 10 klaster dari empat indeks.
//
// Produk api tidak ada untuk 2000. MCD64A1 mulai 2000-11-01
// sehingga kebakaran 1997-1998 tidak tercakup, dan VNP14A1 baru
// mulai 2012-01-19. Epoch ini ditandai n/a, bukan nol.
//
// CARA PAKAI
//   1. Impor AOI FeatureCollection dengan nama "boundary".
//   2. Tekan pratinjau bila perlu.
//   3. Tekan tombol ekspor, lalu jalankan task di tab Tasks.
//
// REFERENSI
//   Rikimaru et al. (2002) BSI; Huete et al. (2002) EVI;
//   Xu (2006) MNDWI; Feyisa et al. (2014) AWEI; Gao (1996) NDMI;
//   Haralick et al. (1973) GLCM; Flood (2013) komposit median.
// ============================================================

if (typeof boundary === 'undefined') {
  throw new Error('[FATAL] Import AOI FeatureCollection dengan nama "boundary".');
}

// ============================================================
// 1. KONFIGURASI
// ============================================================
var CFG = {
  VERSION: '1.0',
  SENSOR: 'L5+L7',
  EXPORT_TAG: 'medianv5_landsat',
  FOLDER: 'Skripsi_LULC_GSK',
  CRS: 'EPSG:32647',
  SCALE: 30,
  MAX_PIX: 1e13,
  CLOUD_MAX: 20,
  YEARS: [1999, 2001],
  DRY_MONTHS: [5, 6, 7, 8, 9, 10],
  WET_MONTHS: [1, 2, 3, 4, 11, 12],
  CLUSTERS: 10,
  CLUSTER_SAMPLE: 4000,
  CLUSTER_SEED: 42,
  CLUSTER_NODATA: 255,
  GLCM_SIZE: 3
};

var REFLECTANCE = ['Blue', 'Green', 'Red', 'NIR', 'SWIR1', 'SWIR2'];
var INDEX_BANDS = ['BSI', 'EVI', 'MNDWI', 'AWEIsh', 'NDMI'];
var GLCM_BANDS = ['GLCM_contrast', 'GLCM_homo'];
var CLUSTER_BANDS = ['EVI', 'BSI', 'MNDWI', 'NDMI'];
var COMPOSITE_BANDS = REFLECTANCE.concat(['obs_count', 'wet_fill']);
var EPOCH = '2000';

// ============================================================
// 2. AOI
// ============================================================
var aoi = boundary.union(ee.ErrorMargin(1)).geometry();
Map.centerObject(aoi, 12);
Map.setOptions('HYBRID');

function removeLayersByPrefix(prefix) {
  var layers = Map.layers();
  var drop = [];
  for (var i = 0; i < layers.length(); i++) {
    if (layers.get(i).getName().indexOf(prefix) === 0) drop.push(layers.get(i));
  }
  for (var j = drop.length - 1; j >= 0; j--) Map.remove(drop[j]);
}

// ============================================================
// 3. PRA-PROSES LANDSAT 5/7
// ============================================================
// Landsat 5/7 Collection 2 Level 2. Bit QA_PIXEL yang dibuang:
// 1 (dilated cloud), 2 (cirrus), 3 (cloud), 4 (cloud shadow).
// Bit 5 (snow) dan 6 (clear) tidak dibuang; air tetap dipakai
// karena Badan Air adalah kelas yang dicari. QA_RADSAT harus 0.
function maskLandsat457(img) {
  var qa = img.select('QA_PIXEL');
  var sat = img.select('QA_RADSAT');
  return img
    .updateMask(
      qa.bitwiseAnd(1 << 1).eq(0)
        .and(qa.bitwiseAnd(1 << 2).eq(0))
        .and(qa.bitwiseAnd(1 << 3).eq(0))
        .and(qa.bitwiseAnd(1 << 4).eq(0))
        .and(sat.eq(0))
    )
    .select(['SR_B1', 'SR_B2', 'SR_B3', 'SR_B4', 'SR_B5', 'SR_B7'], REFLECTANCE)
    .multiply(0.0000275).add(-0.2).clamp(0, 1)
    .copyProperties(img, ['system:time_start', 'CLOUD_COVER']);
}

// Koefisien harmonisasi OLI dari skrip HLS. Nilai reflektansi
// Landsat 5/7 digeser ke skala Landsat 8/9 supaya komposit tiga
// epoch sebanding.
function harmonizeL5(img) {
  return img.select(REFLECTANCE)
    .multiply(ee.Image.constant([0.9785, 0.9542, 0.9307, 0.9822, 0.9725, 0.9971]))
    .add(ee.Image.constant([-0.0095, 0.0016, 0.0035, 0.0065, 0.0001, -0.0019]))
    .clamp(0, 1).rename(REFLECTANCE)
    .copyProperties(img, ['system:time_start', 'CLOUD_COVER']);
}

function harmonizeL7(img) {
  return img.select(REFLECTANCE)
    .multiply(ee.Image.constant([0.9957, 0.9820, 0.9580, 0.9633, 0.9602, 0.9874]))
    .add(ee.Image.constant([-0.0002, -0.0009, 0.0011, 0.0045, 0.0033, -0.0001]))
    .clamp(0, 1).rename(REFLECTANCE)
    .copyProperties(img, ['system:time_start', 'CLOUD_COVER']);
}

function filterMonths(col, months) {
  var filter = ee.Filter.calendarRange(months[0], months[0], 'month');
  for (var i = 1; i < months.length; i++) {
    filter = ee.Filter.or(filter, ee.Filter.calendarRange(months[i], months[i], 'month'));
  }
  return col.filter(filter);
}

function landsatCollection(assetId, maskFn, harmonizeFn) {
  var col = ee.ImageCollection(assetId)
    .filterBounds(aoi)
    .filter(ee.Filter.calendarRange(CFG.YEARS[0], CFG.YEARS[1], 'year'));
  if (CFG.CLOUD_MAX > 0) {
    col = col.filter(ee.Filter.lt('CLOUD_COVER', CFG.CLOUD_MAX));
  }
  return col.map(maskFn).map(harmonizeFn);
}

function epochCollection() {
  return landsatCollection('LANDSAT/LT05/C02/T1_L2', maskLandsat457, harmonizeL5)
    .merge(landsatCollection('LANDSAT/LE07/C02/T1_L2', maskLandsat457, harmonizeL7));
}

// ============================================================
// 4. INDEKS DAN TEKSTUR
// ============================================================
function addIndices(img) {
  var blue = img.select('Blue');
  var green = img.select('Green');
  var red = img.select('Red');
  var nir = img.select('NIR');
  var swir1 = img.select('SWIR1');
  var swir2 = img.select('SWIR2');

  var evi = img.expression(
    '2.5 * ((NIR - RED) / (NIR + 6.0 * RED - 7.5 * BLUE + 1.0))',
    { NIR: nir, RED: red, BLUE: blue }
  ).clamp(-1, 1).rename('EVI');

  var bsiNum = swir1.add(red).subtract(nir).add(blue);
  var bsiDen = swir1.add(red).add(nir).add(blue).max(1e-6);
  var bsi = bsiNum.divide(bsiDen).rename('BSI').clamp(-1, 1);

  var mndwi = img.normalizedDifference(['Green', 'SWIR1']).rename('MNDWI');

  var aweish = img.expression(
    '4 * (GREEN - SWIR1) - (0.25 * NIR + 2.75 * SWIR2)',
    { GREEN: green, SWIR1: swir1, NIR: nir, SWIR2: swir2 }
  ).rename('AWEIsh');

  var ndmi = img.normalizedDifference(['NIR', 'SWIR1']).rename('NDMI');

  return img.addBands([evi, bsi, mndwi, aweish, ndmi]);
}

// GLCM hanya menerima integer <= 32-bit. NIR dikuantisasi ke
// 8-bit sebelum glcmTexture; tanpa itu server menolak dengan
// "Only 32-bit or smaller integer types". Jangan unmask(0).
function glcmBands(img) {
  var nirQ = img.select('NIR').multiply(255).clamp(0, 255).toByte();
  var tex = nirQ
    .glcmTexture({ size: CFG.GLCM_SIZE })
    .reproject({ crs: CFG.CRS, scale: CFG.SCALE });
  var contrast = tex.select('NIR_contrast').rename('GLCM_contrast');
  var homo = tex.select('NIR_idm').rename('GLCM_homo');
  return ee.Image.cat([contrast, homo]).clip(aoi);
}

// ============================================================
// 5. KOMPOSIT
// ============================================================
function buildComposite() {
  var full = epochCollection();
  var dryCol = filterMonths(full, CFG.DRY_MONTHS);
  var wetCol = filterMonths(full, CFG.WET_MONTHS);

  var dryMedian = dryCol.select(REFLECTANCE).median().clip(aoi);
  var wetMedian = ee.Image(ee.Algorithms.If(
    wetCol.size().gt(0),
    wetCol.select(REFLECTANCE).median().clip(aoi),
    dryMedian
  ));

  // Penambal lubang: piksel tanpa observasi kering diisi median
  // musim basah. Nilainya tetap observasi, bukan interpolasi.
  var base = dryMedian.unmask(wetMedian).clip(aoi);
  var withIdx = addIndices(base);

  // obs_count menghitung semua bulan yang lolos masker, bukan
  // hanya bulan kering, supaya mask berdata mencerminkan
  // ketersediaan data.
  var obsCount = dryCol.merge(wetCol).select('NIR')
    .count().rename('obs_count');

  var wetFill = dryMedian.select('NIR').mask().not().toByte()
    .rename('wet_fill')
    .updateMask(obsCount.gt(0));

  var composite = withIdx
    .addBands(obsCount)
    .addBands(wetFill)
    .clip(aoi);

  return {
    composite: composite,
    final: composite.updateMask(obsCount.gt(0)),
    obsCount: obsCount
  };
}

var DATA = null;
var GLCM = null;
var CLUSTER = null;

function data() {
  if (!DATA) DATA = buildComposite();
  return DATA;
}

function glcm() {
  if (!GLCM) GLCM = glcmBands(data().composite);
  return GLCM;
}

function cluster() {
  if (!CLUSTER) {
    var image = data().final;
    var samples = image.select(CLUSTER_BANDS).sample({
      region: aoi,
      scale: CFG.SCALE,
      numPixels: CFG.CLUSTER_SAMPLE,
      seed: CFG.CLUSTER_SEED,
      geometries: false
    });
    var clusterer = ee.Clusterer.wekaKMeans({
      nClusters: CFG.CLUSTERS,
      seed: CFG.CLUSTER_SEED
    }).train(samples);
    CLUSTER = image.select(CLUSTER_BANDS)
      .cluster(clusterer)
      .rename('cluster_id')
      .toByte()
      .clip(aoi);
  }
  return CLUSTER;
}

// ============================================================
// 6. PRATINJAU
// ============================================================
var VIS = {
  FCC: { bands: ['NIR', 'Red', 'Green'], min: 0.0, max: 0.25 },
  BSI: { min: -0.1, max: 0.3, palette: ['#1a9850', '#fee08b', '#d73027'] },
  EVI: { min: 0.0, max: 0.7, palette: ['#d73027', '#fee08b', '#1a9850'] },
  MNDWI: { min: -0.6, max: 0.1, palette: ['#d73027', '#fee08b', '#2b83ba'] },
  AWEIsh: { min: -0.2, max: 0.3, palette: ['#ffffbf', '#2b83ba'] },
  NDMI: { min: -0.2, max: 0.6, palette: ['#d73027', '#fee08b', '#1a9850'] },
  OBS: { min: 0, max: 15, palette: ['#ffffff', '#91cf60', '#1a9850'] },
  WET_FILL: { min: 0, max: 1, palette: ['#ffffff', '#3182bd'] },
  GLCM_CONTRAST: { min: 0, max: 200, palette: ['#ffffe5', '#fec44f', '#7f0000'] },
  GLCM_HOMO: { min: 0, max: 1, palette: ['#7f0000', '#fec44f', '#ffffe5'] }
};

var VIS_BY_BAND = {
  BSI: VIS.BSI, EVI: VIS.EVI, MNDWI: VIS.MNDWI,
  AWEIsh: VIS.AWEIsh, NDMI: VIS.NDMI
};

var CLUSTER_PALETTE = [
  '#e41a1c', '#377eb8', '#4daf4a', '#984ea3', '#ff7f00',
  '#b8860b', '#a65628', '#f781bf', '#808080', '#17a2b8'
];

var status = ui.Label('Siap.', {
  fontSize: '10px', color: '#000000', whiteSpace: 'pre-wrap',
  margin: '4px 0 0 0'
});

function setStatus(text) {
  status.setValue(text);
}

function preview() {
  var d = data();
  removeLayersByPrefix('Pratinjau');
  Map.addLayer(d.final, VIS.FCC, 'Pratinjau 2000 komposit', true);
  Map.addLayer(d.obsCount, VIS.OBS, 'Pratinjau 2000 obs_count', false);
  Map.addLayer(d.final.select('wet_fill'), VIS.WET_FILL,
    'Pratinjau 2000 wet_fill', false);
  for (var i = 0; i < INDEX_BANDS.length; i++) {
    var name = INDEX_BANDS[i];
    Map.addLayer(d.final.select(name), VIS_BY_BAND[name],
      'Pratinjau 2000 ' + name, false);
  }
  setStatus('Komposit 2000 dimuat: 8 band, obs_count, 5 indeks.');
}

function previewGlcm() {
  var g = glcm();
  removeLayersByPrefix('Pratinjau');
  Map.addLayer(g.select('GLCM_contrast'), VIS.GLCM_CONTRAST,
    'Pratinjau 2000 GLCM contrast', true);
  Map.addLayer(g.select('GLCM_homo'), VIS.GLCM_HOMO,
    'Pratinjau 2000 GLCM homo', false);
  setStatus('GLCM 2000 dimuat (kernel ' + CFG.GLCM_SIZE + ').');
}

function previewCluster() {
  var c = cluster();
  removeLayersByPrefix('Pratinjau');
  Map.addLayer(c, {
    min: 0,
    max: CFG.CLUSTERS - 1,
    palette: CLUSTER_PALETTE.slice(0, CFG.CLUSTERS)
  }, 'Pratinjau 2000 klaster', true);
  setStatus('Klaster 2000 dimuat (' + CFG.CLUSTERS + ' kelas).');
}

// ============================================================
// 7. EKSPOR
// ============================================================
// Satu raster ekspor harus bertipe seragam. Median Landsat
// Float64, count() UInt32, glcmTexture Float32; GeoTIFF menolak
// campuran itu. Semua band dicast ke float32 satu per satu.
function asFloat32(image, bands) {
  var out = image.select(bands[0]).toFloat().rename(bands[0]);
  for (var i = 1; i < bands.length; i++) {
    out = out.addBands(image.select(bands[i]).toFloat().rename(bands[i]));
  }
  return out;
}

function queueImage(image, bands, description, caption) {
  var stack = bands.length > 1 ? asFloat32(image, bands) : image.select(bands);
  try {
    Export.image.toDrive({
      image: stack,
      description: description,
      folder: CFG.FOLDER,
      region: aoi,
      scale: CFG.SCALE,
      crs: CFG.CRS,
      maxPixels: CFG.MAX_PIX,
      fileFormat: 'GeoTIFF',
      formatOptions: { cloudOptimized: true }
    });
    setStatus('Antrean: ' + caption + ' (' + description + '). Jalankan di tab Tasks.');
    print('[EKSPOR] ' + caption + ': ' + description + ' -> ' + CFG.FOLDER);
    return true;
  } catch (err) {
    setStatus('Gagal memasukkan ' + caption + ': ' + err.message);
    print('[GAGAL] ' + caption + ': ' + err.message);
    return false;
  }
}

function exportComposite() {
  return queueImage(data().final, COMPOSITE_BANDS,
    'SMGSK_LOCAL_KOMPOSIT_2000_' + CFG.EXPORT_TAG, 'komposit 2000');
}

function exportIndices() {
  return queueImage(data().final, INDEX_BANDS,
    'SMGSK_LOCAL_INDEKS_2000_' + CFG.EXPORT_TAG, 'indeks 2000');
}

function exportGlcm() {
  return queueImage(glcm(), GLCM_BANDS,
    'SMGSK_LOCAL_GLCM_2000_' + CFG.EXPORT_TAG, 'GLCM 2000');
}

function exportCluster() {
  // 255 = luar AOI atau piksel tanpa observasi. Tanpa sentinel
  // ini, piksel termasker ditulis 0 dan 0 adalah klaster sah.
  var masked = cluster().unmask(CFG.CLUSTER_NODATA).toByte();
  return queueImage(masked, ['cluster_id'],
    'SMGSK_LOCAL_KMEANS_2000_' + CFG.EXPORT_TAG, 'klaster 2000');
}

function exportAll() {
  var ok = 0;
  if (exportComposite()) ok++;
  if (exportIndices()) ok++;
  if (exportGlcm()) ok++;
  if (exportCluster()) ok++;
  setStatus(ok + ' dari 4 ekspor 2000 dimasukkan ke antrean.' +
    (ok < 4 ? ' Periksa pesan [GAGAL] di konsol.' : ' Jalankan di tab Tasks.'));
  return ok;
}

// ============================================================
// 8. PANEL
// ============================================================
var panel = ui.Panel({
  style: { width: '320px', padding: '12px', backgroundColor: '#f8f9fa' }
});
ui.root.insert(0, panel);

panel.add(ui.Label('Ekspor 2000: Landsat 5 + 7', {
  fontSize: '15px', fontWeight: 'bold', color: '#000000'
}));
panel.add(ui.Label('Jendela 1999-2001 | bulan 5-10 | median + wet_fill', {
  fontSize: '10px', color: '#000000'
}));
panel.add(ui.Label('versi ' + CFG.VERSION + ' | 4 produk | ' +
  INDEX_BANDS.length + ' indeks', { fontSize: '10px', color: '#000000' }));

panel.add(ui.Button({
  label: 'Pratinjau komposit + obs + indeks',
  onClick: preview,
  style: { stretch: 'horizontal', margin: '8px 0 2px 0' }
}));
panel.add(ui.Button({
  label: 'Pratinjau GLCM',
  onClick: previewGlcm,
  style: { stretch: 'horizontal', margin: '2px 0' }
}));
panel.add(ui.Button({
  label: 'Pratinjau klaster',
  onClick: previewCluster,
  style: { stretch: 'horizontal', margin: '2px 0' }
}));

panel.add(ui.Label('Ekspor', {
  fontSize: '10px', fontWeight: 'bold', color: '#000000', margin: '8px 0 2px 0'
}));
panel.add(ui.Button({
  label: 'Ekspor komposit (8 band)',
  onClick: exportComposite,
  style: { stretch: 'horizontal', margin: '2px 0' }
}));
panel.add(ui.Button({
  label: 'Ekspor indeks (5 band)',
  onClick: exportIndices,
  style: { stretch: 'horizontal', margin: '2px 0' }
}));
panel.add(ui.Button({
  label: 'Ekspor GLCM (2 band)',
  onClick: exportGlcm,
  style: { stretch: 'horizontal', margin: '2px 0' }
}));
panel.add(ui.Button({
  label: 'Ekspor klaster (1 band)',
  onClick: exportCluster,
  style: { stretch: 'horizontal', margin: '2px 0' }
}));
panel.add(ui.Button({
  label: 'Ekspor semua (4 berkas)',
  onClick: exportAll,
  style: {
    stretch: 'horizontal', margin: '8px 0 2px 0',
    backgroundColor: '#cfe6d6', border: '1px solid #1a6b3c'
  }
}));

panel.add(ui.Label('KOMPOSIT: ' + COMPOSITE_BANDS.join(', ') + '.', {
  fontSize: '9px', color: '#000000', margin: '6px 0 0 0'
}));
panel.add(ui.Label('INDEKS: ' + INDEX_BANDS.join(', ') + '.', {
  fontSize: '9px', color: '#000000'
}));
panel.add(ui.Label('GLCM: ' + GLCM_BANDS.join(', ') +
  '. KMEANS: cluster_id (255 = luar AOI).', {
  fontSize: '9px', color: '#000000'
}));
panel.add(ui.Label('Semua berkas EPSG:32647, 30 m, region AOI.', {
  fontSize: '9px', color: '#000000'
}));
panel.add(status);

// ============================================================
// 9. MULAI
// ============================================================
Map.addLayer(boundary, { color: '#00bcd4' }, 'Batas SM GSK', false);
print('Ekspor epoch 2000 versi ' + CFG.VERSION + ' | tag ' + CFG.EXPORT_TAG);
print('Jendela: ' + CFG.YEARS[0] + '-' + CFG.YEARS[1] +
  ' | bulan ' + CFG.DRY_MONTHS.join(',') + ' | ' + CFG.SENSOR);
print('Grid: ' + CFG.CRS + ' | ' + CFG.SCALE + ' m | region AOI');
print('Komposit: ' + COMPOSITE_BANDS.join(', '));
print('Indeks: ' + INDEX_BANDS.join(', '));
