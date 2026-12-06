"""Bandingkan deforestasi peta mundur spektral dengan Hansen GFC per periode.

Sama dengan `39_validasi_hansen_epoch.py`, hanya petanya yang berbeda:
2000 dan 2016 memakai hasil klasifikasi mundur ber-anchor 2025 (varian bukti
spektral), 2025 tetap peta sieved (anchor). Dengan begitu angka pada Tabel 20
naskah duplikat sepadan dengan Tabel 6-12 yang juga memakai peta yang sama.

Hansen v1.12 menyediakan lossyear 1-24 (2001-2024), jadi:
  2000-2016 -> lossyear 1-16   (2001-2016)
  2016-2025 -> lossyear 17-24  (2017-2024)
  2000-2025 -> lossyear 1-24   (2001-2024)

Hansen dibatasi pada piksel yang peta awal periode klasifikasikan sebagai
Tutupan pohon, supaya yang dibandingkan benar-benar kehilangan hutan dan
bukan gangguan di kelas lain.

Keluaran: 06_Results/Accuracy_Reports/validasi_hansen_spektral.csv

Jalankan:
  PROJ_DATA=/home/hans/miniconda3/envs/geo/share/proj \
  /home/hans/miniconda3/envs/geo/bin/python \
  08_Documentation/Scripts/Python/134_validasi_hansen_spektral.py
"""

import csv
import math
import os

import numpy as np
import rasterio
from rasterio.warp import Resampling, reproject

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))))
MAPS = os.path.join(ROOT, '05_Processing', 'dzetsaka', 'maps')
# SUMBERS: spektral | kunci_air (folder 11, aturan acuan 2025) |
#          kunci_irisan (folder 12, aturan kunci irisan 2000 ∩ 2025)
SUMBERS = os.environ.get('SUMBERS', 'kunci_irisan')
Basis = {'spektral': '11_Mundur_Spektral', 'kunci_air': '11_Mundur_Spektral',
         'kunci_irisan': '12_Kunci_Irisan'}
OUT_PETA = os.path.join(ROOT, Basis.get(SUMBERS, '11_Mundur_Spektral'), 'peta')
OUT_DIR = os.path.join(ROOT, Basis.get(SUMBERS, '11_Mundur_Spektral'), 'akurasi')
HANSEN = os.path.join(ROOT, '05_Processing', 'Temp', 'Hansen_AOI.tif')
OUT = os.path.join(OUT_DIR, 'validasi_hansen_%s.csv' % SUMBERS)

PIXEL_HA = 0.09

PERIODE = [
    ('2000-2016', '2000', '2016', '2001\u20132016', range(1, 17)),
    ('2016-2025', '2016', '2025', '2017\u20132024', range(17, 25)),
    ('2000-2025', '2000', '2025', '2001\u20132024', range(1, 25)),
]


def peta_epoch(epoch):
    """2025 = peta final bila ada; 2000/2016 = klasifikasi mundur spektral."""
    if epoch == '2025':
        final = os.path.join(
            OUT_PETA,
            'lulc_2025_dzetsaka_anchor2025_spektral_%s.tif' % SUMBERS)
        if SUMBERS != 'spektral' and os.path.exists(final):
            return final
        return os.path.join(MAPS, 'lulc_2025_dzetsaka_aoi_sieved.tif')
    if SUMBERS in ('kunci_air', 'kunci_irisan'):
        return os.path.join(
            OUT_PETA,
            'lulc_%s_dzetsaka_anchor2025_spektral_%s.tif' % (epoch, SUMBERS))
    return os.path.join(OUT_PETA,
                        'lulc_%s_dzetsaka_anchor2025_spektral.tif' % epoch)


def normal_interval(k, n):
    """Interval normal (Wald) 95%, sesuai Methods: piksel dianggap independen."""
    if n == 0:
        return float('nan'), float('nan')
    p = k / n
    setengah = 1.96 * math.sqrt(p * (1 - p) / n)
    return (p - setengah) * 100, (p + setengah) * 100


def baca(peta):
    with rasterio.open(peta) as src:
        return src.read(1), src.transform, src.crs


def main():
    with rasterio.open(HANSEN) as src:
        loss = src.read(1)
        htransform, hcrs = src.transform, src.crs

    baris = []
    for nama, ep_a, ep_b, rentang_tahun, jendela in PERIODE:
        peta_a, transform, crs = baca(peta_epoch(ep_a))
        peta_b, _, _ = baca(peta_epoch(ep_b))
        loss_grid = np.zeros(peta_a.shape, dtype='uint8')
        reproject(loss, loss_grid, src_transform=htransform, src_crs=hcrs,
                  dst_transform=transform, dst_crs=crs,
                  resampling=Resampling.nearest)

        valid = (peta_a >= 1) & (peta_a <= 5) & (peta_b >= 1) & (peta_b <= 5)
        hutan_awal = valid & (peta_a == 1)
        peta_hilang = valid & (peta_a == 1) & (peta_b != 1)
        hansen_hilang = hutan_awal & np.isin(loss_grid, list(jendela))

        both = int((peta_hilang & hansen_hilang).sum())
        hanya_peta = int((peta_hilang & ~hansen_hilang).sum())
        hanya_hansen = int((~peta_hilang & hansen_hilang).sum())
        n = int(valid.sum())
        sesuai = n - hanya_peta - hanya_hansen
        presisi = both / (both + hanya_peta) if (both + hanya_peta) else float('nan')
        recall = both / (both + hanya_hansen) if (both + hanya_hansen) else float('nan')
        f1 = (2 * presisi * recall / (presisi + recall)
              if presisi + recall > 0 else float('nan'))
        lo, hi = normal_interval(sesuai, n)

        baris.append({
            'periode': nama,
            'tahun_hansen': rentang_tahun,
            'piksel_valid': n,
            'peta_deforestasi_ha': round((both + hanya_peta) * PIXEL_HA, 2),
            'hansen_kehilangan_ha': round((both + hanya_hansen) * PIXEL_HA, 2),
            'bersesuaian_ha': round(both * PIXEL_HA, 2),
            'hanya_peta_ha': round(hanya_peta * PIXEL_HA, 2),
            'hanya_hansen_ha': round(hanya_hansen * PIXEL_HA, 2),
            'kesesuaian_persen': round(sesuai / n * 100, 2),
            'IK95_bawah': round(lo, 2),
            'IK95_atas': round(hi, 2),
            'presisi_persen': round(presisi * 100, 2),
            'recall_persen': round(recall * 100, 2),
            'F1_persen': round(f1 * 100, 2),
        })
        print('%s | peta %.0f ha | Hansen %.0f ha | bersesuaian %.0f ha | '
              'presisi %.1f%% recall %.1f%% | sesuai %.2f%%'
              % (nama, baris[-1]['peta_deforestasi_ha'],
                 baris[-1]['hansen_kehilangan_ha'],
                 baris[-1]['bersesuaian_ha'],
                 baris[-1]['presisi_persen'], baris[-1]['recall_persen'],
                 baris[-1]['kesesuaian_persen']))

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(baris[0]))
        w.writeheader()
        w.writerows(baris)
    print('tersimpan:', OUT)


if __name__ == '__main__':
    main()
