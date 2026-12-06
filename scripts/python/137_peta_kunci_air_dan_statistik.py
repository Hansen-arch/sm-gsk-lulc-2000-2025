"""Peta tutupan lahan 2000/2016 dengan air dikunci ke tahun 2025.

Peta dasar = keluaran `anchor2025_spektral` (gap fill + penyelarasan 2000/2016
terhadap acuan 2025), bukan peta sieved mentah. Peta masukan harus sudah
ditambal koridor sungai oleh `tambal_sungai_analisis.py`; tanpa tambalan itu
grid valid hanya 870.059 piksel. Yang ditambahkan hanya satu aturan: setiap
piksel yang merupakan badan air pada peta 2025 dan masih berkelas 1-4 pada
peta 2000/2016 ditimpa menjadi badan air.

Alasan: pada komposit 2016 danau SM GSK sebagian terbaca sebagai tanah
terbuka/vegetasi, sehingga luas air 2016 jatuh ke 2.092,32 ha dan danau
hilang dari panel peta 2016 (lihat log 2026-10-22). Kunci air 2025 membuat
badan air yang sama muncul pada ketiga periode, jadi tidak ada anomali
"danau mengering lalu terisi lagi".

Catatan: operasi ini memindahkan piksel, jadi luas Tanah Terbuka dan Vegetasi
Rendah 2000/2016 ikut berkurang (2000: 948,78 ha tanah terbuka; 2016:
3.058,38 ha). Angka tabel dan naskah harus memakai keluaran skrip ini.

Dua aturan (argumen --aturan, bawaan irisan):
  acuan2025  air 2025 ditimpa ke 2000 dan 2016 (versi naskah 2026-11-10)
  irisan     2000 dan 2025 dibiarkan; 2016 ditambal hanya dengan air yang
             disepakati kedua periode pembanding (2000 ∩ 2025). Dipakai
             sebagai koreksi resmi 2026-11-11 karena riset 139-141
             membuktikan air SM GSK intermiten dan peta 2016 yang cacat.

Keluaran (folder mengikuti aturan):
  11_Mundur_Spektral  untuk --aturan acuan2025, sufiks `kunci_air`
  12_Kunci_Irisan     untuk --aturan irisan,    sufiks `kunci_irisan`
    peta/lulc_<epoch>_dzetsaka_anchor2025_spektral_<sufiks>.tif
    statistik/area_by_class_<sufiks>.csv
    statistik/change_summary_<sufiks>.csv
    statistik/deforestation_rate_<sufiks>.csv
    statistik/transition{,_counts}_spk_<periode>_<sufiks>.csv
    statistik/kunci_<sufiks>_dzetsaka.csv  (piksel yang dipindah + asalnya)

Jalankan:
  PROJ_DATA=/home/hans/miniconda3/envs/geo/share/proj \
  /home/hans/miniconda3/envs/geo/bin/python \
  08_Documentation/Scripts/Python/137_peta_kunci_air_dan_statistik.py --aturan irisan
"""

import argparse
import os

import numpy as np
import pandas as pd
import rasterio

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))))
MAP_DIR = os.path.join(ROOT, '05_Processing', 'dzetsaka', 'maps')
# peta dasar selalu dibaca dari folder naskah 2026-11-10 (tidak berubah)
SRC_PETA = os.path.join(ROOT, '11_Mundur_Spektral', 'peta')
FOLDER = {'acuan2025': ('11_Mundur_Spektral', 'kunci_air'),
          'irisan': ('12_Kunci_Irisan', 'kunci_irisan')}

EPOCHS = ['2000', '2016', '2025']
PERIODS = [('2000', '2016'), ('2016', '2025'), ('2000', '2025')]
CLASSES = [1, 2, 3, 4, 5]
NODATA = 255
PIXEL_HA = 0.09
WATER = 5

# diisi di main() dari --aturan
ATURAN = 'acuan2025'
SUFIKS = 'kunci_air'
OUT = os.path.join(ROOT, FOLDER[ATURAN][0])
OUT_PETA = os.path.join(OUT, 'peta')
OUT_STAT = os.path.join(OUT, 'statistik')


def sumber(epoch):
    """Peta dasar: spektral untuk 2000/2016, peta resmi untuk 2025."""
    if epoch == '2025':
        return os.path.join(MAP_DIR, 'lulc_2025_dzetsaka_aoi_sieved.tif')
    return os.path.join(
        SRC_PETA, 'lulc_%s_dzetsaka_anchor2025_spektral.tif' % epoch)


def tujuan(epoch):
    return os.path.join(
        OUT_PETA,
        'lulc_%s_dzetsaka_anchor2025_spektral_%s.tif' % (epoch, SUFIKS))


def _tulis(epoch, baru, meta):
    meta.update({'nodata': NODATA, 'dtype': 'uint8', 'compress': 'deflate'})
    with rasterio.open(tujuan(epoch), 'w', **meta) as out:
        out.write(baru.astype('uint8'), 1)


def bangun_peta():
    """Terapkan aturan air, tulis ketiga peta, laporkan piksel yang dipindah."""
    peta = {}
    for epoch in EPOCHS:
        with rasterio.open(sumber(epoch)) as src:
            peta[epoch] = (src.read(1), src.meta.copy())
    a = {E: peta[E][0] for E in EPOCHS}

    if ATURAN == 'acuan2025':
        # air 2025 ditimpa ke 2000 dan 2016; 2025 apa adanya
        kena = {'2000': (a['2025'] == WATER) & (a['2000'] != WATER),
                '2016': (a['2025'] == WATER) & (a['2016'] != WATER),
                '2025': np.zeros(a['2025'].shape, bool)}
    elif ATURAN == 'irisan':
        # hanya 2016 yang ditambal, dengan air yang disepakati 2000 dan 2025
        inti = (a['2000'] == WATER) & (a['2025'] == WATER)
        kena = {'2000': np.zeros(a['2000'].shape, bool),
                '2016': inti & (a['2016'] != WATER),
                '2025': np.zeros(a['2025'].shape, bool)}
    else:
        raise SystemExit('aturan tidak dikenal: %s' % ATURAN)

    pindah = {}
    for epoch in EPOCHS:
        arr, meta = peta[epoch]
        baru = arr.copy()
        sah = arr != NODATA
        pasang = kena[epoch] & sah
        baru[pasang] = WATER
        assert (baru[~sah] == NODATA).all()
        assert set(np.unique(baru)) <= set(CLASSES) | {NODATA}
        _tulis(epoch, baru, meta)

        pindah[epoch] = {int(c): round(float(((arr == c) & pasang).sum()) * PIXEL_HA, 2)
                         for c in (1, 2, 3, 4)}
        print('%s: air %+.2f ha (%d piksel dipindah); air akhir %.2f ha; asal %s'
              % (epoch, pasang.sum() * PIXEL_HA, int(pasang.sum()),
                 (baru[sah] == WATER).sum() * PIXEL_HA, pindah[epoch]))

    for epoch in EPOCHS:
        print('  cek %s: air peta %.2f ha'
              % (epoch, float((baca(epoch) == WATER).sum()) * PIXEL_HA))
    return pindah


def baca(epoch):
    with rasterio.open(tujuan(epoch)) as src:
        return src.read(1)


def tabel_luas(classes):
    baris = []
    for epoch in EPOCHS:
        arr = classes[epoch]
        valid = arr != NODATA
        total = float(valid.sum()) * PIXEL_HA
        for k in CLASSES:
            luas = float((arr[valid] == k).sum()) * PIXEL_HA
            baris.append({'epoch': epoch, 'kelas': k, 'luas_ha': luas,
                          'persen': 100.0 * luas / total})
    return pd.DataFrame(baris)


def hitung_perubahan(a, b):
    """Matriks transisi 5x5 ha dan rekap deforestasi/pertambahan/neto."""
    valid = (a != NODATA) & (b != NODATA)
    matriks = np.zeros((6, 6), dtype='int64')
    np.add.at(matriks, (a[valid], b[valid]), 1)
    m = matriks[1:6, 1:6] * PIXEL_HA

    # definisi sama dengan skrip 133: deforestasi = tutupan pohon -> bukan
    # tutupan pohon (termasuk ke badan air), pertambahan arah sebaliknya
    deforestasi = m[0, 1:].sum()
    gain = m[1:, 0].sum()
    neto = float(gain - deforestasi)
    return m, deforestasi, gain, neto, float(valid.sum()) * PIXEL_HA


def cagr(awal, akhir, tahun):
    """Laju majemuk tahunan: (A2/A1)^(1/t) - 1, sesuai Methods."""
    return 100.0 * ((akhir / awal) ** (1.0 / tahun) - 1)


def main():
    global ATURAN, SUFIKS, OUT, OUT_PETA, OUT_STAT
    ap = argparse.ArgumentParser()
    ap.add_argument('--aturan', choices=sorted(FOLDER), default='irisan')
    args = ap.parse_args()
    ATURAN = args.aturan
    OUT = os.path.join(ROOT, FOLDER[ATURAN][0])
    SUFIKS = FOLDER[ATURAN][1]
    OUT_PETA = os.path.join(OUT, 'peta')
    OUT_STAT = os.path.join(OUT, 'statistik')
    os.makedirs(OUT_PETA, exist_ok=True)
    os.makedirs(OUT_STAT, exist_ok=True)
    print('aturan %s -> %s (sufiks %s)' % (ATURAN, OUT, SUFIKS))

    pindah = bangun_peta()
    baris = []
    for epoch, asal in pindah.items():
        baris.append(dict(epoch=epoch,
                          ditambahkan_ha=round(sum(asal.values()), 2),
                          **{'dari_kelas_%d_ha' % k: v for k, v in asal.items()}))
    pd.DataFrame(baris).to_csv(
        os.path.join(OUT_STAT, 'kunci_%s_dzetsaka.csv' % SUFIKS), index=False)

    classes = {ep: baca(ep) for ep in EPOCHS}
    area = tabel_luas(classes)
    area.to_csv(os.path.join(OUT_STAT, 'area_by_class_%s.csv' % SUFIKS),
                index=False)

    rows = []
    for a, b in PERIODS:
        m, deforestasi, gain, neto, valid_ha = hitung_perubahan(classes[a],
                                                                classes[b])
        nama = '%s_%s' % (a, b)
        penuh = pd.DataFrame(m, index=[str(c) for c in CLASSES],
                             columns=[str(c) for c in CLASSES])
        penuh.index.name = 'dari_kelas'
        penuh.round(0).astype('int64').to_csv(
            os.path.join(OUT_STAT, 'transition_counts_spk_%s_%s.csv' % (nama, SUFIKS)))
        penuh.round(2).to_csv(
            os.path.join(OUT_STAT, 'transition_spk_%s_%s.csv' % (nama, SUFIKS)))
        rows.append({'periode': '%s-%s' % (a, b),
                     'luas_valid_ha': round(valid_ha, 2),
                     'deforestasi_ha': round(float(deforestasi), 2),
                     'gain_berkanopi_ha': round(float(gain), 2),
                     'perubahan_neto_ha': round(float(neto), 2)})

    change = pd.DataFrame(rows)
    change.to_csv(os.path.join(OUT_STAT, 'change_summary_%s.csv' % SUFIKS),
                  index=False)

    hutan = {ep: float(area[(area['epoch'] == ep) & (area['kelas'] == 1)]
                       ['luas_ha'].iloc[0]) for ep in EPOCHS}
    laju = []
    for a, b in PERIODS:
        tahun = int(b) - int(a)
        laju.append({'periode': '%s-%s' % (a, b), 'selang_tahun': tahun,
                     'luas_awal_ha': round(hutan[a], 2),
                     'luas_akhir_ha': round(hutan[b], 2),
                     'perubahan_ha': round(hutan[b] - hutan[a], 2),
                     'laju_absolut_ha_per_tahun': round((hutan[b] - hutan[a]) / tahun, 2),
                     'laju_persen_per_tahun': round(cagr(hutan[a], hutan[b], tahun), 4),
                     'laju_relatif_persen_periode': round(100.0 * (hutan[b] - hutan[a]) / hutan[a], 2)})
    rates = pd.DataFrame(laju)
    rates.to_csv(os.path.join(OUT_STAT, 'deforestation_rate_%s.csv' % SUFIKS),
                 index=False)

    print()
    print(area.pivot(index='epoch', columns='kelas', values='luas_ha').to_string())
    print()
    print(area.pivot(index='epoch', columns='kelas', values='persen').round(2).to_string())
    print()
    print(change.to_string(index=False))
    print()
    print(rates.to_string(index=False))


if __name__ == '__main__':
    main()
