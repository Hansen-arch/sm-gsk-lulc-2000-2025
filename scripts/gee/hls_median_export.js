// ============================================================
// SM GIAM SIAK KECIL - EKSPOR DATA UNTUK PEMROSESAN LOKAL
// versi 3.4 | VARIAN HLS MEDIAN (8 band + wet_fill, jendela 3/2/2 seperti medianv5) | Code Editor
//
// EMPAT VARIAN SKRIP EKSPOR LOKAL
//   1. ... - landsat        : jendela 5 tahun, L5/L7/L8/L9 (localv1_landsat)
//   2. ... - hls            : jendela 5 tahun, L30+S30     (localv1_hls)
//   3. ... - landsat median : 3/2/2, median + wet_fill     (medianv5_landsat)
//   4. ... - hls median     : 3/2/2, median + wet_fill     (medianv5_hls)
//   Berkas ini nomor 4: 1999-2001 (Landsat 5+7), 2016-2017 dan
//   2024-2025 (HLS), bulan Mei-Oktober (kering) untuk ketiga epoch.
//   Produk/indeks/tombol identik dengan varian lain.
//
// TUJUAN
//   Menyiapkan bahan klasifikasi lokal (Python/QGIS) tanpa Random
//   Forest di GEE. Skrip ini TIDAK melatih model, TIDAK menghitung
//   akurasi, dan TIDAK mengubah peta. Isinya hanya komposit dan
//   turunannya, dengan tombol ekspor terpisah per produk dan per
//   epoch. Dasar penyusunan: HLS L30+S30 dan Fmask mengikuti katalog
//   GEE (NASA/HLS/HLSL30/v002, NASA/HLS/HLSS30/v002); epoch 2000
//   memakai Landsat 5+7 seperti "version 6 code". Komposit median dan
//   penambal lubang mengikuti log komposit lokal 2026-10-21.
//
// PRODUK PER EPOCH (2000, 2016, 2025) - 5 produk, 14 berkas
//   1. KOMPOSIT  Blue, Green, Red, NIR, SWIR1, SWIR2,
//                obs_count, wet_fill                        (8 band)
//   2. INDEKS    BSI, EVI, MNDWI, AWEIsh, NDMI            (5 band)
//   3. GLCM      GLCM_contrast, GLCM_homo                 (2 band)
//   4. KMEANS    cluster_id 0-9, 255 = luar AOI            (1 band)
//                K-means dilatih dari sampel di dalam AOI. Piksel di
//                luar batas AOI dan piksel tanpa observasi diekspor
//                sebagai 255, bukan dibiarkan termasker: GEE menulis
//                piksel termasker sebagai 0, dan 0 adalah klaster sah,
//                sehingga kotak AOI di luar batas akan terbaca sebagai
//                klaster 0 oleh QGIS/Python.
//   5. API       burned, burn_months, fire_days, max_frp  (4 band)
//                burned + burn_months : luas terbakar MODIS MCD64A1
//                fire_days + max_frp  : titik panas VIIRS VNP14A1
//
//   Produk API hanya dihasilkan untuk 2016 dan 2025, jadi jumlah
//   berkasnya 12 spektral + 2 api = 14. Epoch 2000 ditandai n/a:
//   MCD64A1 baru mulai 2000-11-01 sehingga kebakaran 1997-1998
//   (El Nino kuat) TIDAK tercakup, dan VNP14A1 baru mulai
//   2012-01-19. Jangan mengisi luas terbakar 2000 dengan nol: nol
//   berarti "terukur tidak terbakar", padahal tidak ada data.
//
//   Komposit memakai grid dan nama band yang sama dengan komposit
//   lokal skrip Python 14 (6 reflektansi + obs_count), ditambah
//   wet_fill seperti ekspor medianv5_hls yang sudah dipakai (8 band).
//   Lubang yang tidak bisa ditambal tetap dikenali dari obs_count = 0.
//
// INDEKS YANG DIPAKAI (hanya ini)
//   BSI     (SWIR1 + Red - NIR - Blue) / (SWIR1 + Red + NIR + Blue)
//   EVI     2.5 * (NIR - Red) / (NIR + 6 Red - 7.5 Blue + 1)
//   MNDWI   (Green - SWIR1) / (Green + SWIR1)          Xu (2006)
//   AWEIsh  4 * (Green - SWIR1) - (0.25 NIR + 2.75 SWIR2)
//   NDMI    (NIR - SWIR1) / (NIR + SWIR1)              Gao (1996)
//   GLCM    contrast dan homogeneity (idm) dari NIR, kernel 3
//   SAVI, NBR, NDVI, NDWI, NDBI sengaja tidak dihitung agar stack
//   lokal ringkas dan biaya server kecil.
//
// CATATAN PENTING HASIL PERBAIKAN
//   - 1999-2001: Landsat 5+7, harmonisasi OLI. 2016-2017 dan
//     2024-2025: HLS L30 + S30.
//   - HLSL30 tersedia sejak 2013-04-11 dan HLSS30 sejak 2015-11-28
//     (katalog GEE), jadi seluruh jendela 2016-2017 memakai L30 + S30.
//   - Band HLS S30 (Sentinel-2) BUKAN B5/B6/B7. B5/B6/B7 adalah
//     red-edge; NIR = B8, SWIR1 = B11, SWIR2 = B12. Kesalahan ini
//     pernah membuat 2025 gelap dan bergaris (log 2026-10-21).
//   - HLS v002 di GEE sudah reflektansi 0-1. JANGAN dikalikan
//     0.0001 lagi: semua band jadi ~0 dan komposit tampil hitam.
//   - Fmask HLS dibuang bit 0-3. Menurut katalog GEE
//     (NASA/HLS/HLSL30/v002): bit 0 cirrus (reserved), bit 1 cloud,
//     bit 2 adjacent cloud/shadow, bit 3 cloud shadow, bit 4 snow/ice,
//     bit 5 water. Bit 5 sengaja TIDAK dibuang karena air adalah
//     kelas yang dicari (kelas 5).
//   - Komposit memakai median, bukan medoid/qualityMosaic: hasil
//     lubang sama pada uji 2026-10-20 tetapi jauh lebih murah.
//   - Ada penambal musim basah (kembali ke perilaku v2.4): piksel
//     tanpa observasi kering diisi median musim basah dan ditandai
//     wet_fill = 1. obs_count menghitung SEMUA bulan (kering + basah).
//   - Tutupan awan level scene (CLOUD_COVERAGE) disaring 20% dan bisa
//     diganti dari panel pratinjau: 20% / 50% / tanpa filter. Cache
//     dibuang otomatis saat ambang berubah, jadi tidak perlu memuat
//     ulang skrip. Awan sisa tetap dibuang per piksel lewat Fmask.
//   - CRS AOI adalah UTM zona 47 (EPSG:32647), bukan 32648.
//   - GLCM hanya menerima integer <= 32-bit: NIR dikuantisasi ke
//     8-bit (multiply 255, toByte) sebelum glcmTexture. Tanpa
//     kuantisasi, server menolak dengan "Only 32-bit or smaller
//     integer types". Jangan unmask(0) sebelum GLCM.
//
// JENDELA 3/2/2 + WET_FILL (kembali ke perilaku v2.4 / medianv5)
//   - Atas permintaan pengguna, skrip dikembalikan ke bentuk yang
//     menghasilkan ekspor medianv5_hls yang sudah dipakai:
//       2000: 1999-2001 (3 tahun, L5+L7; L7 baru ada sejak
//             15 April 1999
//             https://www.usgs.gov/landsat-missions/landsat-7)
//       2016: 2016-2017 (2 tahun, HLS L30+S30)
//       2025: 2024-2025 (2 tahun, HLS L30+S30)
//     Jendela 2000 sengaja 3 tahun karena jendela 2 tahun masih
//     berlubang. Ini PENGECUALIAN panjang jendela dan wajib ditulis
//     di skripsi (log 2026-10-21_median_jendela_pendek_landsat_hls.md
//     bagian 4e).
//   - Bulan: Mei-Oktober untuk semua epoch (CFG.DRY_MONTHS). Musim
//     basah (WET_MONTHS) hanya dipakai sebagai penambal lubang, tidak
//     untuk komposit utama.
//   - Penambal: base = dryMedian.unmask(wetMedian). Nilainya tetap
//     observasi, bukan interpolasi sintetis. Pada ekspor medianv5
//     sebelumnya penambal ini terpakai 0 dari 875.141 piksel valid,
//     jadi wet_fill seluruhnya 0; band tetap dipertahankan supaya
//     jumlah band berkas cocok dengan yang sudah diunduh (8 band).
//   - obs_count = jumlah observasi SEMUA bulan yang lolos masker,
//     sehingga mask "berdata" mencerminkan ketersediaan data.
//   - Lubang yang tetap kosong dikenali dari obs_count = 0.
//   - Epoch tengah = 2016 (bukan 2015) karena 2015 adalah SUPER EL
//     NINO 2015-2016: hujan Sumatera turun, musim kering memanjang,
//     dan asap kebakaran gambut September-Oktober 2015 menutup
//     langit. Rujukan: NASA Earth Observatory 6 Jan 2016
//     https://science.nasa.gov/earth/earth-observatory/el-nino-brought-drought-and-fire-to-indonesia-87204/
//     NOAA PMEL (2015-2016 "challenges the 1997-1998 El Nino for the
//     largest on record") https://www.pmel.noaa.gov/elnino/what-is-el-nino/
//     Field et al. (2016) PNAS: musim kebakaran 2015 terparah sejak
//     era satelit.
//   - Konsekuensi metodologis: epoch tengah skripsi menjadi 2016.
//     Skrip Python yang masih menulis 2015 harus disamakan sebelum
//     pipeline dijalankan.
//   - Semua komposit memakai reducer median per piksel, bukan
//     medoid/qualityMosaic. Median tahan sisa awan tipis dan tidak
//     butuh satu pass skor per citra seperti medoid.
//   - Median TIDAK menghapus awan: Fmask tetap satu-satunya yang
//     membuang awan. Median hanya memilih nilai tengah dari piksel
//     yang lolos masker.
//
// PRODUK API - RUJUKAN KATALOG GEE (diperiksa 2026-10-22)
//   MCD64A1.061, MODIS/061/MCD64A1, 500 m, bulanan, 2000-11-01 ->
//     band BurnDate: 0 = tidak terbakar, 1-366 = hari perkiraan
//     terbakar. QA bit 0 = land/water (1 = tanah), bit 1 = data
//     valid (cukup observasi; piksel air selalu 0).
//     Hanya piksel bit 1 yang dipakai; tanpa syarat ini, piksel air
//     dan piksel tanpa observasi akan terbaca sebagai "tidak
//     terbakar" dan menurunkan luas terbakar secara palsu.
//   VNP14A1.002, NASA/VIIRS/002/VNP14A1, 1 km, harian, 2012-01-19 ->
//     band FireMask kelas 7 (api keyakinan rendah), 8 (nominal), 9
//     (tinggi); 0-1 = tidak diproses, 2 = unused, 3 air, 4 awan,
//     5 darat tanpa api, 6 tidak terklasifikasi. Kelas 7 sengaja
//     ikut dihitung karena api gambut kecil sering hanya terdeteksi
//     rendah. Band MaxFRP = kekuatan radiasi api maksimum (MW).
//   Catatan resolusi: titik panas VIIRS 375 m (VNP14IMG) di GEE
//   hanya ada sebagai produk NRT mulai 2023, jadi arsip 2013-2016
//   memakai VNP14A1 1 km. Resolusi asli ditulis di skripsi; ekspor
//   tetap pada grid 30 m supaya bisa di-stack dengan produk lain
//   (tidak ada detail baru, hanya resample).
//   Jendela api = TAHUN PENUH epoch (Jan-Des), BUKAN bulan kering:
//   bekas bakar Januari tetap terlihat pada komposit Mei-Oktober,
//   jadi tidak boleh dibuang. Ini satu-satunya produk yang tidak
//   memakai CFG.DRY_MONTHS.
//
// MASKER - RUJUKAN KATALOG GEE (diperiksa 2026-10-21)
//   HLS Fmask, NASA/HLS/HLSL30/v002 dan NASA/HLS/HLSS30/v002:
//     bit 0 cirrus (reserved), 1 cloud, 2 adjacent cloud/shadow,
//     3 cloud shadow, 4 snow/ice, 5 water, 6-7 aerosol level.
//   https://developers.google.com/earth-engine/datasets/catalog/NASA_HLS_HLSL30_v002
//   Dibuang: bit 0-3 (bit 0 reserved sehingga praktis bit 1-3).
//   Bit 5 (water) TIDAK dibuang karena air adalah kelas yang dicari.
//   HLS v002 sudah reflektansi 0-1 (skala sudah diterapkan GEE),
//   jadi JANGAN multiply(0.0001).
//
// HEMAT EECU
//   - Tidak ada komposit yang dibangun saat skrip dimuat. Semua
//     produk dihitung malas (lazy) saat tombol pratinjau atau ekspor
//     ditekan, lalu disimpan di cache per epoch.
//   - Tidak ada evaluate(), chart, reduceRegion, atau klasifikasi
//     kedua. Seluruh beban hanya terjadi saat export dijalankan.
//   - GLCM dan k-means dihitung terpisah dari komposit, jadi
//     mengekspor komposit saja tidak memicu keduanya.
//   - Sample k-means 4000 piksel pada 4 indeks (bukan 10 band).
//
// CARA PAKAI
//   1. Impor AOI FeatureCollection dengan nama "boundary".
//   2. Pilih epoch di panel, tekan pratinjau bila perlu.
//   3. Tekan tombol ekspor. Berkas masuk ke folder Drive
//      CFG.FOLDER dan harus dijalankan manual di tab Tasks.
//   4. Nama berkas memakai tag CFG.EXPORT_TAG. Ganti tag bila isi
//      berubah agar berkas lama tidak tertukar. GEE menambah sufiks
//      otomatis bila nama sudah ada, tidak menimpa.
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
  VERSION: '3.4',
  // Varian skrip ini: HLS, jendela 4 tahun seragam, median, hanya
  // bulan kering.
  // Tag medianv5: jendela 3/2/2 (1999-2001 / 2016-2017 / 2024-2025),
  // komposit 8 band dengan wet_fill. Ini tag yang dipakai ekspor
  // medianv5_hls yang sudah diunduh; jangan dicampur dengan
  // medianv6_*/medianv7_* (jendela 3-4 tahun, 7 band tanpa wet_fill).
  SENSOR: 'HLS',
  EXPORT_TAG: 'medianv5_hls',
  FOLDER: 'Skripsi_LULC_GSK',
  // AOI SM GSK berada di 101,46-101,92 BT -> UTM zona 47.
  CRS: 'EPSG:32647',
  SCALE: 30,
  MAX_PIX: 1e13,

  // Ambang awan level SCENE (properti CLOUD_COVERAGE HLS). Nilai
  // awal 20; bisa diganti di panel pratinjau (20 / 50 / tanpa
  // filter) dan cache otomatis dibuang. 0 = tanpa filter scene;
  // awan tetap dibuang per piksel lewat Fmask.
  CLOUD_MAX: 20,

  // Jendela 3/2/2, sama dengan ekspor medianv5_* yang sudah dipakai:
  //   2000: Mei-Okt 1999 + 2000 + 2001 (Landsat 5+7)
  //   2016: Mei-Okt 2016 + 2017 (HLS L30+S30)
  //   2025: Mei-Okt 2024 + 2025 (HLS L30+S30)
  // Jendela 2000 lebih panjang (3 tahun) karena jendela 2 tahun masih
  // berlubang; pengecualian ini wajib ditulis di skripsi.
  EPOCHS: {
    '2000': { years: [1999, 2001], sensor: 'L5+L7' },
    '2016': { years: [2016, 2017], sensor: 'HLS' },
    '2025': { years: [2024, 2025], sensor: 'HLS' }
  },
  // Satu daftar bulan kering dipakai ketiga epoch (tidak ada override
  // per epoch): Mei-Oktober. Musim basah (WET_MONTHS) hanya dipakai
  // sebagai penambal lubang, bukan untuk komposit utama.
  DRY_MONTHS: [5, 6, 7, 8, 9, 10],
  WET_MONTHS: [1, 2, 3, 4, 11, 12],

  // K-means tanpa supervisor: 10 klaster, sampel kecil agar murah.
  CLUSTERS: 10,
  CLUSTER_SAMPLE: 4000,
  CLUSTER_SEED: 42,
  // Nilai klaster sah 0-9; 255 = di luar AOI / tanpa observasi.
  // Sentinel ini wajib ada di ekspor karena piksel termasker ditulis 0.
  CLUSTER_NODATA: 255,

  // GLCM dari NIR, kernel 3 (7x7 m pada 30 m; cukup untuk pola tajuk).
  GLCM_SIZE: 3,

  // Produk api. FIRE_CLASS_MIN = 7 -> kelas FireMask 7/8/9 (api
  // keyakinan rendah/nominal/tinggi). NO_DATA menandai epoch yang
  // produknya belum ada / tidak mencakup jendela epoch; epoch itu
  // ditandai n/a, bukan 0.
  FIRE: {
    BURNED_ASSET: 'MODIS/061/MCD64A1',
    HOTSPOT_ASSET: 'NASA/VIIRS/002/VNP14A1',
    FIRE_CLASS_MIN: 7,
    NO_DATA: {
      '2000': 'MCD64A1 mulai 2000-11-01 sehingga kebakaran 1997-1998 ' +
        'tidak tercakup; VNP14A1 mulai 2012-01-19'
    }
  }
};

// ============================================================
// 1b. AMBANG AWAN SCENE
// ============================================================
// Dipakai bersama semua koleksi. 0 = tanpa filter scene; awan tetap
// dibuang per piksel oleh Fmask/QA_PIXEL.
var cloudState = { level: CFG.CLOUD_MAX };

function cloudMax() {
  var n = Number(cloudState.level);
  return isFinite(n) ? n : CFG.CLOUD_MAX;
}

function cloudLabel() {
  var n = cloudMax();
  return n > 0 ? ('ambang awan scene < ' + n + '%')
    : 'tanpa filter awan scene';
}

var REFLECTANCE = ['Blue', 'Green', 'Red', 'NIR', 'SWIR1', 'SWIR2'];
var INDEX_BANDS = ['BSI', 'EVI', 'MNDWI', 'AWEIsh', 'NDMI'];
var GLCM_BANDS = ['GLCM_contrast', 'GLCM_homo'];
// Klaster memakai indeks, bukan reflektansi: lebih tahan beda sensor
// dan hanya 4 band sehingga sample dan training k-means ringan.
var CLUSTER_BANDS = ['EVI', 'BSI', 'MNDWI', 'NDMI'];
var COMPOSITE_BANDS = REFLECTANCE.concat(['obs_count', 'wet_fill']);
// Produk api: 4 band. Dipisah supaya tombol "luas terbakar" dan
// "titik panas" bisa ditekan sendiri (bagian titik panas paling
// berat karena menjumlahkan citra harian empat tahun).
var FIRE_BANDS = ['burned', 'burn_months', 'fire_days', 'max_frp'];
var BURNED_BANDS = ['burned', 'burn_months'];
var HOTSPOT_BANDS = ['fire_days', 'max_frp'];

var EPOCHS = ['2000', '2016', '2025'];

// ============================================================
// 2. TEMA UI
// ============================================================
// Seluruh teks hitam. Nada status hanya mengubah latar.
var THEME = {
  font: 'Roboto, Arial, sans-serif',
  text: '#000000',
  line: '#dadce0',
  card: '#ffffff',
  surface: '#f8f9fa',
  accentBg: '#cfe6d6',
  accentLine: '#1a6b3c',
  softBg: '#eef1f4',
  okBg: '#e6f4ea',
  warnBg: '#fef3e0',
  infoBg: '#e8f0fe'
};

var VIS = {
  FCC: { bands: ['NIR', 'Red', 'Green'], min: 0.0, max: 0.25 },
  OBS: { min: 0, max: 15, palette: ['#ffffff', '#91cf60', '#1a9850'] },
  BSI: { min: -0.1, max: 0.3, palette: ['#1a9850', '#fee08b', '#d73027'] },
  EVI: { min: 0.0, max: 0.7, palette: ['#d73027', '#fee08b', '#1a9850'] },
  MNDWI: { min: -0.6, max: 0.1, palette: ['#d73027', '#fee08b', '#2b83ba'] },
  AWEIsh: { min: -0.2, max: 0.3, palette: ['#ffffbf', '#2b83ba'] },
  NDMI: { min: -0.2, max: 0.6, palette: ['#d73027', '#fee08b', '#1a9850'] },
  GLCM_CONTRAST: { min: 0, max: 200, palette: ['#ffffe5', '#fec44f', '#7f0000'] },
  GLCM_HOMO: { min: 0, max: 1, palette: ['#7f0000', '#fec44f', '#ffffe5'] },
  BURNED: { min: 0, max: 1, palette: ['#ffffff', '#b30000'] },
  WET_FILL: { min: 0, max: 1, palette: ['#ffffff', '#3182bd'] },
  BURN_MONTHS: { min: 0, max: 4, palette: ['#ffffff', '#fdae61', '#b30000'] },
  FIRE_DAYS: { min: 0, max: 30, palette: ['#ffffff', '#ffeda0', '#f03b20', '#67000d'] },
  MAX_FRP: { min: 0, max: 100, palette: ['#ffffff', '#ffeda0', '#f03b20', '#67000d'] }
};

var VIS_BY_BAND = {
  BSI: VIS.BSI,
  EVI: VIS.EVI,
  MNDWI: VIS.MNDWI,
  AWEIsh: VIS.AWEIsh,
  NDMI: VIS.NDMI
};

var CLUSTER_PALETTE = [
  '#e41a1c', '#377eb8', '#4daf4a', '#984ea3', '#ff7f00',
  '#b8860b', '#a65628', '#f781bf', '#808080', '#17a2b8'
];

// ============================================================
// 3. AOI
// ============================================================
var aoi = boundary.union(ee.ErrorMargin(1)).geometry();
Map.centerObject(aoi, 12);
Map.setOptions('HYBRID');
Map.style().set('cursor', 'crosshair');

function removeLayersByPrefix(prefix) {
  var layers = Map.layers();
  var drop = [];
  for (var i = 0; i < layers.length(); i++) {
    if (layers.get(i).getName().indexOf(prefix) === 0) drop.push(layers.get(i));
  }
  for (var j = drop.length - 1; j >= 0; j--) Map.remove(drop[j]);
  return drop.length;
}

// ============================================================
// 4. PRA-PROSES CITRA
// ============================================================
// Landsat 5/7 C2 L2. Bit yang dibuang: 1 (dilated cloud), 2
// (cirrus), 3 (cloud), 4 (cloud shadow). Reflektansi dikonversi
// dengan koefisien resmi C2 dan dipotong 0-1.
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

// Band HLS per koleksi. L30 mengikuti Landsat (B5=NIR,
// B6=SWIR1, B7=SWIR2); S30 mengikuti Sentinel-2 (B8=NIR,
// B11=SWIR1, B12=SWIR2). Jangan pernah memakai B5/B6/B7 untuk S30.
var HLS_BANDS = {
  L30: ['B2', 'B3', 'B4', 'B5', 'B6', 'B7'],
  S30: ['B2', 'B3', 'B4', 'B8', 'B11', 'B12']
};

// HLS v002 sudah reflektansi 0-1 (properti *_scale sudah diterapkan),
// jadi TIDAK ada multiply(0.0001). Fmask bit 0-3 dibuang (cirrus,
// awan, sekitar awan, bayangan); bit air (5) tidak, karena air
// adalah kelas yang dicari. copyProperties wajib: tanpa
// system:time_start, filter calendarRange gagal di tengah pipeline.
function maskHLS(img, bands) {
  var fmask = img.select('Fmask');
  var clear = fmask.bitwiseAnd(1 << 0).eq(0)
    .and(fmask.bitwiseAnd(1 << 1).eq(0))
    .and(fmask.bitwiseAnd(1 << 2).eq(0))
    .and(fmask.bitwiseAnd(1 << 3).eq(0));
  return img.updateMask(clear)
    .select(bands, REFLECTANCE)
    .clamp(0, 1)
    .copyProperties(img, ['system:time_start', 'CLOUD_COVERAGE']);
}

function maskHLSL30(img) {
  return maskHLS(img, HLS_BANDS.L30);
}

function maskHLSS30(img) {
  return maskHLS(img, HLS_BANDS.S30);
}

function filterMonths(col, months) {
  var filter = ee.Filter.calendarRange(months[0], months[0], 'month');
  for (var i = 1; i < months.length; i++) {
    filter = ee.Filter.or(filter, ee.Filter.calendarRange(months[i], months[i], 'month'));
  }
  return col.filter(filter);
}

// Satu jalur untuk koleksi Landsat 5/7 (epoch 2000): filter AOI +
// jendela dari CFG.EPOCHS, masking per piksel, lalu harmonisasi OLI.
// Filter tutupan awan hanya dipasang bila ambang scene > 0.
function landsatCollection(assetId, cfg, maskFn, harmonizeFn) {
  var col = ee.ImageCollection(assetId)
    .filterBounds(aoi)
    .filter(ee.Filter.calendarRange(cfg.years[0], cfg.years[1], 'year'));
  if (cloudMax() > 0) {
    col = col.filter(ee.Filter.lt('CLOUD_COVER', cloudMax()));
  }
  col = col.map(maskFn);
  return harmonizeFn ? col.map(harmonizeFn) : col;
}

// L30 + S30 digabung. Properti awan HLS bernama CLOUD_COVERAGE
// (bukan CLOUD_COVER seperti Landsat).
function hlsCollection(cfg) {
  var l30 = ee.ImageCollection('NASA/HLS/HLSL30/v002')
    .filterBounds(aoi)
    .filter(ee.Filter.calendarRange(cfg.years[0], cfg.years[1], 'year'));
  var s30 = ee.ImageCollection('NASA/HLS/HLSS30/v002')
    .filterBounds(aoi)
    .filter(ee.Filter.calendarRange(cfg.years[0], cfg.years[1], 'year'));
  if (cloudMax() > 0) {
    l30 = l30.filter(ee.Filter.lt('CLOUD_COVERAGE', cloudMax()));
    s30 = s30.filter(ee.Filter.lt('CLOUD_COVERAGE', cloudMax()));
  }
  return l30.map(maskHLSL30).merge(s30.map(maskHLSS30));
}

function epochCollection(epoch) {
  var cfg = CFG.EPOCHS[epoch];

  // 2000: HLS belum ada (mulai 2013), tetap Landsat 5+7.
  if (epoch === '2000') {
    return landsatCollection('LANDSAT/LT05/C02/T1_L2', cfg, maskLandsat457, harmonizeL5)
      .merge(landsatCollection('LANDSAT/LE07/C02/T1_L2', cfg, maskLandsat457, harmonizeL7));
  }

  // 2016 dan 2025: HLS L30 + S30.
  return hlsCollection(cfg);
}

// ============================================================
// 5. INDEKS DAN TEKSTUR
// ============================================================
// Hanya 5 indeks yang diminta. Urutan band hasil addBands:
// EVI, BSI, MNDWI, AWEIsh, NDMI; pemilihan ekspor memakai
// INDEX_BANDS agar urutan berkas tetap.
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

  // BSI: tanah terbuka terang vs vegetasi dan air.
  var bsiNum = swir1.add(red).subtract(nir).add(blue);
  var bsiDen = swir1.add(red).add(nir).add(blue).max(1e-6);
  var bsi = bsiNum.divide(bsiDen).rename('BSI').clamp(-1, 1);

  // MNDWI: air terbuka dan kanal. Sensitif pada air gambut?
  // Tidak selalu; karena itu AWEIsh tetap disimpan terpisah.
  var mndwi = img.normalizedDifference(['Green', 'SWIR1']).rename('MNDWI');

  // AWEI tanpa bayangan (Feyisa et al., 2014). Nama AWEIsh dipakai
  // agar sama dengan skrip Python 03/05 dan label di skripsi.
  var aweish = img.expression(
    '4 * (GREEN - SWIR1) - (0.25 * NIR + 2.75 * SWIR2)',
    { GREEN: green, SWIR1: swir1, NIR: nir, SWIR2: swir2 }
  ).rename('AWEIsh');

  // NDMI: kelembapan permukaan/gambut (Gao, 1996).
  var ndmi = img.normalizedDifference(['NIR', 'SWIR1']).rename('NDMI');

  return img.addBands([evi, bsi, mndwi, aweish, ndmi]);
}

// GLCM dari NIR. glcmTexture menolak float, jadi NIR dikuantisasi
// ke 8-bit. Nilai 0-255 membuat matriks co-occurrence 256x256
// (jauh lebih ringan) dan pola makro tetap terjaga. Piksel
// termasker dibiarkan termasker: unmask(0) akan memalsukan
// homogenitas di lubang awan.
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
// 5b. PRODUK API (LUAS TERBAKAR DAN TITIK PANAS)
// ============================================================
// Jendela api: TAHUN PENUH epoch (Jan-Des), bukan bulan kering.
// null berarti produk belum ada untuk epoch itu (lihat NO_DATA).
function fireWindow(epoch) {
  var cfg = CFG.EPOCHS[epoch];
  if (CFG.FIRE.NO_DATA[epoch]) return null;
  return [cfg.years[0] + '-01-01', cfg.years[1] + '-12-31'];
}

function fireAvailable(epoch) {
  return fireWindow(epoch) !== null;
}

function fireNoDataReason(epoch) {
  return CFG.FIRE.NO_DATA[epoch] || '';
}

// MCD64A1: satu citra per bulan. burned = ada bulan terbakar,
// burn_months = jumlah bulan terbakar (0-48 pada jendela 4 tahun).
// Hanya piksel dengan bit 1 QA (data valid) yang dipakai.
function burnedImage(epoch) {
  var w = fireWindow(epoch);
  var col = ee.ImageCollection(CFG.FIRE.BURNED_ASSET)
    .filterBounds(aoi)
    .filter(ee.Filter.date(w[0], w[1]))
    .map(function (img) {
      var valid = img.select('QA').bitwiseAnd(1 << 1).eq(1 << 1);
      return img.select('BurnDate').gt(0).rename('burned').updateMask(valid);
    });
  var months = col.sum().rename('burn_months');
  return months.gt(0).rename('burned').addBands(months).clip(aoi);
}

// VNP14A1: satu citra per hari. fire_days = jumlah hari dengan
// FireMask >= 7 di piksel itu; max_frp = MaxFRP terbesar (MW).
// Kelas 0-1 (tidak diproses) dan 2 (unused) dibuang lewat masker,
// bukan dihitung sebagai "tidak ada api".
function hotspotImage(epoch) {
  var w = fireWindow(epoch);
  var raw = ee.ImageCollection(CFG.FIRE.HOTSPOT_ASSET)
    .filterBounds(aoi)
    .filter(ee.Filter.date(w[0], w[1]));
  var days = raw.map(function (img) {
    var mask = img.select('FireMask');
    var observed = mask.gte(2);
    return mask.gte(CFG.FIRE.FIRE_CLASS_MIN).rename('fire_day')
      .updateMask(observed);
  }).sum().rename('fire_days');
  var frp = raw.select('MaxFRP').max().rename('max_frp');
  return days.addBands(frp).clip(aoi);
}

function fireImage(epoch) {
  if (!fireAvailable(epoch)) return null;
  return burnedImage(epoch).addBands(hotspotImage(epoch));
}

// ============================================================
// 6. KOMPOSIT
// ============================================================
function buildComposite(epoch) {
  var full = epochCollection(epoch);
  // Median kering untuk komposit utama; median basah hanya dipakai
  // sebagai penambal piksel tanpa observasi kering (wet_fill = 1).
  var dryCol = filterMonths(full, CFG.DRY_MONTHS);
  var wetCol = filterMonths(full, CFG.WET_MONTHS);

  // Median, bukan medoid. Medoid memberi air lebih baik tetapi
  // tutupan hutan tidak konsisten (uji 2026-10-20), dan biayanya satu
  // pass skor per citra.
  var dryMedian = dryCol.select(REFLECTANCE).median().clip(aoi);
  var wetMedian = ee.Image(ee.Algorithms.If(
    wetCol.size().gt(0),
    wetCol.select(REFLECTANCE).median().clip(aoi),
    dryMedian
  ));

  // Penambal lubang: piksel tanpa observasi kering diisi median musim
  // basah. Nilainya tetap observasi, bukan interpolasi sintetis.
  var base = dryMedian.unmask(wetMedian).clip(aoi);
  var withIdx = addIndices(base);

  // Jumlah observasi = SEMUA bulan (kering + basah) yang lolos masker,
  // karena mask "berdata" harus mencerminkan ketersediaan data.
  var obsCount = dryCol.merge(wetCol).select('NIR')
    .count().rename('obs_count');

  // wet_fill = 1 bila nilai dasar diisi median musim basah. Dipakai
  // untuk menyaring analisis lokal (mis. membuang piksel tambalan).
  var wetFill = dryMedian.select('NIR').mask().not().toByte()
    .rename('wet_fill')
    .updateMask(obsCount.gt(0));

  var composite = withIdx
    .addBands(obsCount)
    .addBands(wetFill)
    .clip(aoi);

  return {
    composite: composite,
    // Ekspor memakai seluruh piksel berdata (obs_count > 0), bukan
    // ambang minObs klasifikasi: analisis lokal yang menentukan
    // ambang sendiri lewat band obs_count.
    final: composite.updateMask(obsCount.gt(0)),
    obsCount: obsCount
  };
}

var COMPOSITE = {};
var GLCM_CACHE = {};
var CLUSTER_CACHE = {};
// Cache api TIDAK bergantung ambang awan scene, jadi kuncinya hanya
// epoch dan tidak dibuang saat ambang diganti.
var FIRE_CACHE = {};

// Cache bergantung epoch DAN ambang awan: mengganti ambang harus
// membuang hasil lama, bukan memakai komposit berfilter lain.
function cacheKey(epoch) {
  return epoch + '|' + cloudMax();
}

// Ganti ambang awan dari panel pratinjau. Cache dibuang di sini,
// bukan dibiarkan mencampur dua ambang yang berbeda.
function setCloudLevel(level) {
  cloudState.level = Number(level);
  COMPOSITE = {};
  GLCM_CACHE = {};
  CLUSTER_CACHE = {};
}

function epochData(epoch) {
  var k = cacheKey(epoch);
  if (!COMPOSITE[k]) COMPOSITE[k] = buildComposite(epoch);
  return COMPOSITE[k];
}

function epochImage(epoch) {
  return epochData(epoch).final;
}

function glcmFor(epoch) {
  var k = cacheKey(epoch);
  if (!GLCM_CACHE[k]) {
    GLCM_CACHE[k] = glcmBands(epochData(epoch).composite);
  }
  return GLCM_CACHE[k];
}

// K-means tanpa supervisor pada 4 indeks. Hasil dipakai untuk
// segmentasi awal/label bantu di pemrosesan lokal. Cached per
// epoch agar menekan tombol dua kali tidak melatih ulang.
function clusterFor(epoch) {
  var k = cacheKey(epoch);
  if (!CLUSTER_CACHE[k]) {
    var image = epochImage(epoch);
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
    CLUSTER_CACHE[k] = image.select(CLUSTER_BANDS)
      .cluster(clusterer)
      .rename('cluster_id')
      .toByte()
      .clip(aoi);
  }
  return CLUSTER_CACHE[k];
}

function fireFor(epoch) {
  if (!fireAvailable(epoch)) return null;
  if (!FIRE_CACHE[epoch]) FIRE_CACHE[epoch] = fireImage(epoch);
  return FIRE_CACHE[epoch];
}

// ============================================================
// 7. ELEMEN UI
// ============================================================
function label(text, size, bold) {
  return ui.Label(text, {
    fontFamily: THEME.font,
    fontSize: size || '11px',
    color: THEME.text,
    fontWeight: bold ? 'bold' : 'normal',
    margin: '2px 0'
  });
}

function note(text) {
  return label(text, '10px', false);
}

function statusLabel(text) {
  return ui.Label(text || 'Siap.', {
    fontFamily: THEME.font,
    fontSize: '10px',
    color: THEME.text,
    margin: '4px 0 0 0',
    whiteSpace: 'pre-wrap'
  });
}

// Nada status hanya lewat latar; warna huruf tetap hitam.
function setStatus(widget, text, tone) {
  widget.setValue(text);
  widget.style().set('color', THEME.text);
  widget.style().set('backgroundColor',
    tone === 'ok' ? THEME.okBg :
    tone === 'warn' ? THEME.warnBg :
    tone === 'info' ? THEME.infoBg : '#ffffff');
}

function button(text, onClick, variant) {
  var background = variant === 'primary' ? THEME.accentBg
    : variant === 'secondary' ? THEME.softBg
    : '#f6f7f8';
  return ui.Button({
    label: text,
    onClick: onClick,
    style: {
      fontFamily: THEME.font,
      fontSize: '11px',
      padding: '6px 10px',
      margin: '3px 0',
      stretch: 'horizontal',
      backgroundColor: background,
      color: THEME.text,
      border: '1px solid ' + (variant === 'primary' ? THEME.accentLine : THEME.line)
    }
  });
}

function section(title, items, openByDefault) {
  var open = openByDefault === true;
  var body = ui.Panel({
    style: {
      padding: '8px 10px 10px 10px',
      backgroundColor: THEME.card,
      border: '1px solid ' + THEME.line,
      margin: '0 0 6px 0',
      shown: open
    }
  });
  for (var i = 0; i < items.length; i++) body.add(items[i]);

  var toggle = ui.Button({
    label: (open ? '-  ' : '+  ') + title,
    style: {
      fontFamily: THEME.font,
      fontSize: '11px',
      fontWeight: 'bold',
      color: THEME.text,
      backgroundColor: THEME.card,
      padding: '6px 10px',
      margin: '0 0 6px 0',
      stretch: 'horizontal',
      border: '1px solid ' + THEME.line
    },
    onClick: function () {
      open = !open;
      body.style().set('shown', open);
      toggle.setLabel((open ? '-  ' : '+  ') + title);
    }
  });

  var wrap = ui.Panel({ style: { margin: '0' } });
  wrap.add(toggle);
  wrap.add(body);
  return wrap;
}

// ============================================================
// 8. PANEL UTAMA
// ============================================================
var panel = ui.Panel({
  style: {
    width: '340px',
    padding: '12px',
    backgroundColor: THEME.surface,
    fontFamily: THEME.font
  }
});
ui.root.insert(0, panel);

panel.add(label('Ekspor data lokal SM GSK', '15px', true));
panel.add(label('Komposit, indeks, GLCM, klaster, dan api 2000-2025', '10px'));
panel.add(label('versi ' + CFG.VERSION + ' | 3 epoch | 5 produk | ' +
  INDEX_BANDS.length + ' indeks', '10px'));
panel.add(ui.Panel({ style: { height: '8px' } }));

var epochSelect = ui.Select({
  items: EPOCHS,
  value: '2025',
  style: {
    fontFamily: THEME.font,
    fontSize: '11px',
    stretch: 'horizontal',
    margin: '2px 0 4px 0'
  }
});

var epochInfo = statusLabel('');
function updateEpochInfo() {
  var ep = epochSelect.getValue();
  var cfg = CFG.EPOCHS[ep];
  epochInfo.setValue('Jendela ' + cfg.years[0] + '-' + cfg.years[1] +
    ' | bulan ' + CFG.DRY_MONTHS.join(',') + ' | ' + cfg.sensor +
    ' | ' + cloudLabel());
  epochInfo.style().set('color', THEME.text);
}
epochSelect.onChange(updateEpochInfo);
updateEpochInfo();

panel.add(label('Epoch', '10px', true));
panel.add(epochSelect);
panel.add(epochInfo);
panel.add(ui.Panel({ style: { height: '6px' } }));

// ============================================================
// 9. PRATINJAU (OPSIONAL, HANYA SAAT DITEKAN)
// ============================================================
var previewStatus = statusLabel('Pratinjau belum dimuat.');

// Ambang awan bisa diganti tanpa memuat ulang skrip. Cache dibuang
// otomatis supaya pratinjau selalu memakai ambang yang tampil.
var cloudSelect = ui.Select({
  items: [
    { label: '20% (ketat, bawaan)', value: 20 },
    { label: '50% (sedang)', value: 50 },
    { label: 'tanpa filter scene', value: 0 }
  ],
  value: CFG.CLOUD_MAX,
  onChange: function (v) {
    setCloudLevel(v);
    removeLayersByPrefix('Pratinjau');
    setStatus(previewStatus, 'Ambang awan: ' + cloudLabel() +
      '. Cache dibuang, tekan pratinjau lagi.', 'info');
  }
});

function previewComposite() {
  var ep = epochSelect.getValue();
  var data = epochData(ep);
  removeLayersByPrefix('Pratinjau');
  Map.addLayer(data.final, VIS.FCC, 'Pratinjau ' + ep + ' komposit', true);
  Map.addLayer(data.obsCount, VIS.OBS,
    'Pratinjau ' + ep + ' obs_count', false);
  Map.addLayer(data.final.select('wet_fill'), VIS.WET_FILL,
    'Pratinjau ' + ep + ' wet_fill', false);
  setStatus(previewStatus, 'Komposit ' + ep + ' (' + cloudLabel() +
    ') dimuat. Stretch FCC 0-0.25.', 'ok');
}

// Satu klik: komposit FCC + obs_count + 5 indeks untuk epoch terpilih.
// Semua dihitung dari cache yang sama, jadi menekan tombol ini dua kali
// tidak membangun ulang komposit.
function previewAll() {
  var ep = epochSelect.getValue();
  var data = epochData(ep);
  var image = data.final;
  removeLayersByPrefix('Pratinjau');
  Map.addLayer(image, VIS.FCC, 'Pratinjau ' + ep + ' komposit', true);
  Map.addLayer(data.obsCount, VIS.OBS,
    'Pratinjau ' + ep + ' obs_count', false);
  Map.addLayer(image.select('wet_fill'), VIS.WET_FILL,
    'Pratinjau ' + ep + ' wet_fill', false);
  for (var i = 0; i < INDEX_BANDS.length; i++) {
    var name = INDEX_BANDS[i];
    Map.addLayer(image.select(name), VIS_BY_BAND[name],
      'Pratinjau ' + ep + ' ' + name, false);
  }
  setStatus(previewStatus, 'Epoch ' + ep + ' (' + cloudLabel() +
    '): komposit, obs_count, ' + INDEX_BANDS.length +
    ' indeks dimuat. obs_count 0 = lubang; GLCM/klaster lewat tombol sendiri.', 'ok');
}

// Menghitung jumlah scene tanpa membangun komposit: murah dan cepat,
// dipakai memilih ambang awan sebelum pratinjau penuh.
function diagnoseScenes() {
  var ep = epochSelect.getValue();
  var full = epochCollection(ep);
  var dry = filterMonths(full, CFG.DRY_MONTHS);
  var msg = 'Scene ' + ep + ' (' + cloudLabel() + '): total ' +
    full.size().getInfo() + ', kering ' + dry.size().getInfo() +
    ' (bulan ' + CFG.DRY_MONTHS.join(',') + '; musim basah diabaikan)';
  print('[SCENE] ' + msg);
  setStatus(previewStatus, msg + '.', 'info');
}

function previewIndices() {
  var ep = epochSelect.getValue();
  var image = epochImage(ep);
  removeLayersByPrefix('Pratinjau');
  for (var i = 0; i < INDEX_BANDS.length; i++) {
    var name = INDEX_BANDS[i];
    Map.addLayer(image.select(name), VIS_BY_BAND[name],
      'Pratinjau ' + ep + ' ' + name, name === 'EVI');
  }
  setStatus(previewStatus, 'Indeks ' + ep + ' dimuat: ' +
    INDEX_BANDS.join(', ') + '. Hanya EVI yang tampil.', 'ok');
}

function previewGlcm() {
  var ep = epochSelect.getValue();
  var glcm = glcmFor(ep);
  removeLayersByPrefix('Pratinjau');
  Map.addLayer(glcm.select('GLCM_contrast'), VIS.GLCM_CONTRAST,
    'Pratinjau ' + ep + ' GLCM contrast', true);
  Map.addLayer(glcm.select('GLCM_homo'), VIS.GLCM_HOMO,
    'Pratinjau ' + ep + ' GLCM homo', false);
  setStatus(previewStatus, 'GLCM ' + ep + ' dimuat (kernel ' +
    CFG.GLCM_SIZE + ').', 'ok');
}

function previewCluster() {
  var ep = epochSelect.getValue();
  var cluster = clusterFor(ep);
  removeLayersByPrefix('Pratinjau');
  Map.addLayer(cluster, {
    min: 0,
    max: CFG.CLUSTERS - 1,
    palette: CLUSTER_PALETTE.slice(0, CFG.CLUSTERS)
  }, 'Pratinjau ' + ep + ' klaster', true);
  setStatus(previewStatus, 'Klaster ' + ep + ' dimuat (' + CFG.CLUSTERS +
    ' kelas, sampel ' + CFG.CLUSTER_SAMPLE + ' piksel).', 'ok');
}

// Pratinjau api. Epoch 2000 hanya memberi pesan n/a, tidak memuat
// layer kosong yang bisa disalahartikan sebagai "tidak ada api".
function previewFire() {
  var ep = epochSelect.getValue();
  if (!fireAvailable(ep)) {
    removeLayersByPrefix('Pratinjau');
    setStatus(previewStatus, 'Api ' + ep + ': n/a - ' +
      fireNoDataReason(ep) + '.', 'warn');
    return;
  }
  var img = fireFor(ep);
  removeLayersByPrefix('Pratinjau');
  Map.addLayer(img.select('burned'), VIS.BURNED,
    'Pratinjau ' + ep + ' terbakar', true);
  Map.addLayer(img.select('burn_months'), VIS.BURN_MONTHS,
    'Pratinjau ' + ep + ' bulan terbakar', false);
  Map.addLayer(img.select('fire_days'), VIS.FIRE_DAYS,
    'Pratinjau ' + ep + ' hari api', false);
  Map.addLayer(img.select('max_frp'), VIS.MAX_FRP,
    'Pratinjau ' + ep + ' max FRP', false);
  setStatus(previewStatus, 'Api ' + ep + ' dimuat: MCD64A1 (luas ' +
    'terbakar 500 m) + VNP14A1 (titik panas 1 km), jendela ' +
    'Jan-Des ' + CFG.EPOCHS[ep].years[0] + '-' + CFG.EPOCHS[ep].years[1] +
    '.', 'ok');
}

panel.add(section('Pratinjau peta', [
  note('Pratinjau memicu komputasi. Tidak perlu dibuka untuk ekspor.'),
  label('Ambang awan scene', '11px', true),
  cloudSelect,
  note('0% = hanya scene tanpa awan. Naikkan bila komposit berlubang.'),
  button('Pratinjau epoch ini (komposit + obs + indeks)', previewAll, 'primary'),
  button('Cek jumlah scene epoch ini', diagnoseScenes),
  button('Pratinjau komposit + obs_count', previewComposite),
  button('Pratinjau indeks', previewIndices),
  button('Pratinjau GLCM', previewGlcm),
  button('Pratinjau klaster', previewCluster),
  button('Pratinjau api (luas terbakar + titik panas)', previewFire),
  previewStatus
], false));

// ============================================================
// 10. EKSPOR
// ============================================================
var exportStatus = statusLabel('Belum ada ekspor.');

// Satu raster ekspor harus bertipe seragam. Median Landsat bertipe
// Float64, count() UInt32, glcmTexture dan normalizedDifference
// Float32; GeoTIFF menolak campuran itu dengan
// "Exported bands must have compatible data types; found
// inconsistent types: Float64 and Float32" (kegagalan 2026-10-21).
// Semua band dicast ke float32 satu per satu: cukup tepat untuk
// reflektansi 0-1 dan bilangan bulat kecil (obs_count).
function asFloat32(image, bands) {
  var out = image.select(bands[0]).toFloat().rename(bands[0]);
  for (var i = 1; i < bands.length; i++) {
    out = out.addBands(
      image.select(bands[i]).toFloat().rename(bands[i])
    );
  }
  return out;
}

// Satu jalur ekspor untuk semua produk. Semua parameter grid
// dipasang eksplisit supaya ketiga epoch dan keempat produk
// berada di grid yang sama (EPSG:32647, 30 m, region AOI).
// Berkas satu band (cluster_id) tidak perlu dicast: tipe campuran
// hanya mungkin muncul pada raster multi-band.
function queueImage(image, bands, description, caption) {
  var stack = bands.length > 1
    ? asFloat32(image, bands)
    : image.select(bands);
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
    setStatus(exportStatus, 'Antrean: ' + caption + ' (' + description +
      '). Jalankan di tab Tasks.', 'info');
    print('[EKSPOR] ' + caption + ': ' + description + ' -> ' + CFG.FOLDER);
    return true;
  } catch (err) {
    // Gagal di sini berarti parameter ekspor ditolak Code Editor,
    // bukan kegagalan komputasi server (itu muncul di tab Tasks).
    setStatus(exportStatus, 'Gagal memasukkan ' + caption + ': ' +
      err.message, 'warn');
    print('[GAGAL] ' + caption + ': ' + err.message);
    return false;
  }
}

function exportComposite(epoch) {
  var data = epochData(epoch);
  return queueImage(
    data.final,
    COMPOSITE_BANDS,
    'SMGSK_LOCAL_KOMPOSIT_' + epoch + '_' + CFG.EXPORT_TAG,
    'komposit ' + epoch
  );
}

function exportIndices(epoch) {
  return queueImage(
    epochImage(epoch),
    INDEX_BANDS,
    'SMGSK_LOCAL_INDEKS_' + epoch + '_' + CFG.EXPORT_TAG,
    'indeks ' + epoch
  );
}

function exportGlcm(epoch) {
  return queueImage(
    glcmFor(epoch),
    GLCM_BANDS,
    'SMGSK_LOCAL_GLCM_' + epoch + '_' + CFG.EXPORT_TAG,
    'GLCM ' + epoch
  );
}

function exportCluster(epoch) {
  // clip(aoi) hanya memasker piksel; ekspor GeoTIFF menulis piksel
  // termasker sebagai 0, dan 0 adalah klaster sah. Sentinel 255 membuat
  // luar AOI + lubang tanpa observasi bertanda jelas, jadi berkas tidak
  // lagi terbaca "kotak penuh klaster 0" dan statistik luas klaster
  // tidak menghitung piksel di luar batas. Pratinjau tetap memakai
  // clusterFor() yang termasker, bukan citra bersentinel ini.
  var masked = clusterFor(epoch)
    .unmask(CFG.CLUSTER_NODATA)
    .toByte();
  return queueImage(
    masked,
    ['cluster_id'],
    'SMGSK_LOCAL_KMEANS_' + epoch + '_' + CFG.EXPORT_TAG,
    'klaster ' + epoch
  );
}

// Produk api. Epoch tanpa data ditandai n/a di konsol dan tidak
// mengantrekan apa pun (bukan berkas berisi nol).
function exportFire(epoch) {
  if (!fireAvailable(epoch)) {
    print('[N/A] api ' + epoch + ': ' + fireNoDataReason(epoch));
    return false;
  }
  return queueImage(
    fireFor(epoch),
    FIRE_BANDS,
    'SMGSK_LOCAL_API_' + epoch + '_' + CFG.EXPORT_TAG,
    'api ' + epoch
  );
}

function exportBurned(epoch) {
  if (!fireAvailable(epoch)) {
    print('[N/A] terbakar ' + epoch + ': ' + fireNoDataReason(epoch));
    return false;
  }
  return queueImage(
    burnedImage(epoch),
    BURNED_BANDS,
    'SMGSK_LOCAL_TERBAKAR_' + epoch + '_' + CFG.EXPORT_TAG,
    'luas terbakar ' + epoch
  );
}

function exportHotspot(epoch) {
  if (!fireAvailable(epoch)) {
    print('[N/A] titik panas ' + epoch + ': ' + fireNoDataReason(epoch));
    return false;
  }
  return queueImage(
    hotspotImage(epoch),
    HOTSPOT_BANDS,
    'SMGSK_LOCAL_PANAS_' + epoch + '_' + CFG.EXPORT_TAG,
    'titik panas ' + epoch
  );
}

// Satu produk api untuk ketiga epoch. Epoch n/a tidak dihitung
// sebagai kegagalan, jadi penyebutnya 2 (2016, 2025), bukan 3.
function exportFireAllEpochs() {
  var ok = 0;
  var na = 0;
  for (var i = 0; i < EPOCHS.length; i++) {
    if (!fireAvailable(EPOCHS[i])) { na++; continue; }
    if (exportFire(EPOCHS[i])) ok++;
  }
  setStatus(exportStatus, ok + ' dari ' + (EPOCHS.length - na) +
    ' ekspor api dimasukkan ke antrean.' + na + ' epoch n/a (' +
    na + ' x belum ada produk). Jalankan di tab Tasks.',
    ok === EPOCHS.length - na ? 'ok' : 'warn');
  return ok;
}

// Empat produk untuk satu epoch. Dikembalikan jumlah yang berhasil
// masuk antrean supaya status tidak mengklaim lebih dari kenyataan.
function exportAllProducts(epoch) {
  var ok = 0;
  var want = 4;
  if (exportComposite(epoch)) ok++;
  if (exportIndices(epoch)) ok++;
  if (exportGlcm(epoch)) ok++;
  if (exportCluster(epoch)) ok++;
  if (fireAvailable(epoch)) {
    want++;
    if (exportFire(epoch)) ok++;
  } else {
    print('[N/A] api ' + epoch + ': ' + fireNoDataReason(epoch));
  }
  setStatus(exportStatus, ok + ' dari ' + want + ' ekspor ' + epoch +
    ' dimasukkan ke antrean.' +
    (ok < want ? ' Periksa pesan [GAGAL] di konsol.' : ' Jalankan di tab Tasks.'),
    ok === want ? 'ok' : 'warn');
  return ok;
}

// Satu produk untuk ketiga epoch.
function exportForAllEpochs(fn, name) {
  var ok = 0;
  for (var i = 0; i < EPOCHS.length; i++) {
    if (fn(EPOCHS[i])) ok++;
  }
  setStatus(exportStatus, ok + ' dari 3 ekspor ' + name +
    ' dimasukkan ke antrean.', ok === 3 ? 'ok' : 'warn');
  return ok;
}

// Seluruh berkas: 4 produk spektral x 3 epoch + api untuk epoch yang
// punya data = 12 + 2 = 14 berkas. Dijalankan berurutan; tiap berkas
// tetap dihitung server hanya saat task di tab Tasks dijalankan.
function exportEverything() {
  var ok = 0;
  var want = 0;
  for (var i = 0; i < EPOCHS.length; i++) {
    if (exportComposite(EPOCHS[i])) ok++;
    if (exportIndices(EPOCHS[i])) ok++;
    if (exportGlcm(EPOCHS[i])) ok++;
    if (exportCluster(EPOCHS[i])) ok++;
    want += 4;
    if (fireAvailable(EPOCHS[i])) {
      want++;
      if (exportFire(EPOCHS[i])) ok++;
    }
  }
  setStatus(exportStatus, ok + ' dari ' + want + ' ekspor dimasukkan ke ' +
    'antrean.' +
    (ok < want ? ' Periksa pesan [GAGAL] di konsol.' : ' Jalankan di tab Tasks.'),
    ok === want ? 'ok' : 'warn');
  return ok;
}

panel.add(section('Ekspor', [
  label('Epoch terpilih', '10px', true),
  button('Ekspor komposit (7 band)', function () {
    exportComposite(epochSelect.getValue());
  }, 'primary'),
  button('Ekspor indeks (5 band)', function () {
    exportIndices(epochSelect.getValue());
  }),
  button('Ekspor GLCM (2 band)', function () {
    exportGlcm(epochSelect.getValue());
  }),
  button('Ekspor klaster (1 band)', function () {
    exportCluster(epochSelect.getValue());
  }),
  button('Ekspor komposit+indeks+GLCM+klaster+api epoch ini', function () {
    exportAllProducts(epochSelect.getValue());
  }, 'secondary'),
  ui.Panel({ style: { height: '6px' } }),
  label('Ketiga epoch sekaligus', '10px', true),
  button('Komposit ' + EPOCHS.join(', '), function () {
    exportForAllEpochs(exportComposite, 'komposit');
  }),
  button('Indeks ' + EPOCHS.join(', '), function () {
    exportForAllEpochs(exportIndices, 'indeks');
  }),
  button('GLCM ' + EPOCHS.join(', '), function () {
    exportForAllEpochs(exportGlcm, 'GLCM');
  }),
  button('Klaster ' + EPOCHS.join(', '), function () {
    exportForAllEpochs(exportCluster, 'klaster');
  }),
  ui.Panel({ style: { height: '6px' } }),
  label('Api (luas terbakar + titik panas)', '10px', true),
  button('Ekspor api 4 band (2016, 2025)', function () {
    exportFire(epochSelect.getValue());
  }),
  button('Ekspor luas terbakar 2 band', function () {
    exportBurned(epochSelect.getValue());
  }),
  button('Ekspor titik panas 2 band', function () {
    exportHotspot(epochSelect.getValue());
  }),
  button('Api ' + EPOCHS.join(', '), exportFireAllEpochs),
  note('MCD64A1 500 m bulanan (mulai 2000-11) | VNP14A1 1 km harian ' +
    '(mulai 2012-01). Api 2000 = n/a.'),
  note('Jendela api = tahun penuh epoch (Jan-Des), bukan bulan kering.'),
  note('Diekspor pada grid 30 m; resolusi asli 500 m / 1 km tetap.'),
  ui.Panel({ style: { height: '6px' } }),
  button('Ekspor semua (14 berkas)', exportEverything, 'primary'),
  note('Nama berkas memakai tag ' + CFG.EXPORT_TAG + '.'),
  note('KOMPOSIT: ' + COMPOSITE_BANDS.join(', ') + '.'),
  note('INDEKS: ' + INDEX_BANDS.join(', ') + '.'),
  note('GLCM: ' + GLCM_BANDS.join(', ') + '. KMEANS: cluster_id (255 = luar AOI).'),
  note('API: ' + FIRE_BANDS.join(', ') + ' (2000 n/a).'),
  note('Semua berkas EPSG:32647, 30 m, region AOI.'),
  exportStatus
], true));

// ============================================================
// 11. MULAI
// ============================================================
Map.addLayer(boundary, { color: '#00bcd4' }, 'Batas SM GSK', false);

print('Ekspor data lokal SM GSK versi ' + CFG.VERSION +
  ' | tag ' + CFG.EXPORT_TAG);
print('Grid: ' + CFG.CRS + ' | ' + CFG.SCALE + ' m | region AOI');
print('Epoch: ' + EPOCHS.map(function (ep) {
  var cfg = CFG.EPOCHS[ep];
  return ep + ' (' + cfg.years[0] + '-' + cfg.years[1] + ', ' + cfg.sensor + ')';
}).join('; '));
print('Komposit: ' + COMPOSITE_BANDS.join(', '));
print('Indeks: ' + INDEX_BANDS.join(', '));
print('GLCM: ' + GLCM_BANDS.join(', ') + ' (NIR 8-bit, kernel ' +
  CFG.GLCM_SIZE + ')');
print('Klaster: ' + CFG.CLUSTERS + ' kelas pada ' +
  CLUSTER_BANDS.join(', '));
print('Api: ' + FIRE_BANDS.join(', ') + ' (' + CFG.FIRE.BURNED_ASSET +
  ' + ' + CFG.FIRE.HOTSPOT_ASSET + '; api 2000 n/a)');
print('Tidak ada komputasi sebelum tombol pratinjau/ekspor ditekan.');

// ============================================================
// AKHIR BERKAS
// ============================================================
