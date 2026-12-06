#!/usr/bin/env python
"""Menambal koridor sungai pada peta LULC, lalu menghitung ulang statistik.

Koridor sungai (poligon `Tambal_sungai.shp`) saat ini berstatus nodata pada
ketiga peta LULC, sehingga kawasan terpotong dan analisis sungai tidak utuh.
Piksel nodata di dalam koridor diisi sebagai badan air (kelas 5), lalu seluruh
tabel statistik dan validasi Hansen dihitung ulang dengan skema yang sama
seperti skrip 137/134.

Jalankan:
    /home/hans/miniconda3/envs/geo/bin/python tambal_sungai_analisis.py
"""
from __future__ import annotations

import csv
import math
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from rasterio.features import rasterize
from rasterio.warp import Resampling, reproject

ROOT = Path(__file__).resolve().parent
PETA = ROOT / "peta"
STAT = ROOT / "statistik"
AKUR = ROOT / "akurasi"
CADANGAN = PETA / "_asli"
PATCH = Path("../01_Raw_Data/Boundaries/Tambal_sungai.shp")
HANSEN = Path("../05_Processing/Temp/Hansen_AOI.tif")

EPOCHS = ["2000", "2016", "2025"]
PERIODS = [("2000", "2016"), ("2016", "2025"), ("2000", "2025")]
CLASSES = [1, 2, 3, 4, 5]
NODATA = 255
WATER = 5
PIXEL_HA = 0.09


def baca_patch(dst_crs, transform, shape):
    """Rasterkan poligon tambalan; semua piksel yang tersentuh dianggap sungai."""
    import geopandas as gpd

    patch = gpd.read_file(PATCH).to_crs(dst_crs).geometry.iloc[0]
    return rasterize([(patch, 1)], out_shape=shape, transform=transform,
                     fill=0, all_touched=True, dtype="uint8").astype(bool)


def tambal():
    CADANGAN.mkdir(exist_ok=True)
    for epoch in EPOCHS:
        paths = sorted(PETA.glob(f"lulc_{epoch}_*.tif"))
        if not paths:
            raise SystemExit(f"raster {epoch} tidak ditemukan")
        path = paths[0]
        bak = CADANGAN / path.name
        if not bak.exists():
            shutil.copy2(path, bak)

        with rasterio.open(path) as ds:
            arr = ds.read(1)
            meta = ds.meta.copy()
            inside = baca_patch(ds.crs, ds.transform, arr.shape)

        kena = inside & (arr == NODATA)
        baru = arr.copy()
        baru[kena] = WATER
        with rasterio.open(path, "w", **meta) as out:
            out.write(baru, 1)
        print(f"{epoch}: {int(kena.sum())} piksel ({kena.sum() * PIXEL_HA:.2f} ha) "
              f"diisi air; valid {int((baru != NODATA).sum())} piksel")


def baca(epoch):
    path = sorted(PETA.glob(f"lulc_{epoch}_*.tif"))[0]
    with rasterio.open(path) as ds:
        return ds.read(1)


def tabel_luas(classes):
    baris = []
    for epoch in EPOCHS:
        arr = classes[epoch]
        valid = arr != NODATA
        total = float(valid.sum()) * PIXEL_HA
        for k in CLASSES:
            luas = float((arr[valid] == k).sum()) * PIXEL_HA
            baris.append({"epoch": epoch, "kelas": k, "luas_ha": luas,
                          "persen": 100.0 * luas / total})
    return pd.DataFrame(baris)


def hitung_perubahan(a, b):
    valid = (a != NODATA) & (b != NODATA)
    matriks = np.zeros((6, 6), dtype="int64")
    np.add.at(matriks, (a[valid], b[valid]), 1)
    m = matriks[1:6, 1:6] * PIXEL_HA
    deforestasi = m[0, 1:].sum()
    gain = m[1:, 0].sum()
    return m, deforestasi, gain, float(gain - deforestasi), float(valid.sum()) * PIXEL_HA


def cagr(awal, akhir, tahun):
    """Laju majemuk tahunan: (A2/A1)^(1/t) - 1."""
    return 100.0 * ((akhir / awal) ** (1.0 / tahun) - 1)


def statistik(classes):
    area = tabel_luas(classes)
    area.to_csv(STAT / "area_by_class_kunci_irisan.csv", index=False)

    rows = []
    for a, b in PERIODS:
        m, deforestasi, gain, neto, valid_ha = hitung_perubahan(classes[a], classes[b])
        nama = f"{a}_{b}"
        penuh = pd.DataFrame(m, index=[str(c) for c in CLASSES],
                             columns=[str(c) for c in CLASSES])
        penuh.index.name = "dari_kelas"
        penuh.round(0).astype("int64").to_csv(
            STAT / f"transition_counts_spk_{nama}_kunci_irisan.csv")
        penuh.round(2).to_csv(STAT / f"transition_spk_{nama}_kunci_irisan.csv")
        rows.append({"periode": f"{a}-{b}", "luas_valid_ha": round(valid_ha, 2),
                     "deforestasi_ha": round(float(deforestasi), 2),
                     "gain_berkanopi_ha": round(float(gain), 2),
                     "perubahan_neto_ha": round(float(neto), 2)})

    change = pd.DataFrame(rows)
    change.to_csv(STAT / "change_summary_kunci_irisan.csv", index=False)

    hutan = {ep: float(area[(area["epoch"] == ep) & (area["kelas"] == 1)]
                       ["luas_ha"].iloc[0]) for ep in EPOCHS}
    laju = []
    for a, b in PERIODS:
        tahun = int(b) - int(a)
        laju.append({"periode": f"{a}-{b}", "selang_tahun": tahun,
                     "luas_awal_ha": round(hutan[a], 2),
                     "luas_akhir_ha": round(hutan[b], 2),
                     "perubahan_ha": round(hutan[b] - hutan[a], 2),
                     "laju_absolut_ha_per_tahun": round((hutan[b] - hutan[a]) / tahun, 2),
                     "laju_persen_per_tahun": round(cagr(hutan[a], hutan[b], tahun), 4),
                     "laju_relatif_persen_periode": round(100.0 * (hutan[b] - hutan[a]) / hutan[a], 2)})
    rates = pd.DataFrame(laju)
    rates.to_csv(STAT / "deforestation_rate_kunci_irisan.csv", index=False)
    return area, change, rates


def normal_interval(k, n):
    """Interval normal (Wald) 95%; piksel dianggap independen."""
    if n == 0:
        return float("nan"), float("nan")
    p = k / n
    setengah = 1.96 * math.sqrt(p * (1 - p) / n)
    return (p - setengah) * 100, (p + setengah) * 100


def validasi(classes):
    with rasterio.open(HANSEN) as src:
        loss = src.read(1)
        htransform, hcrs = src.transform, src.crs

    path = sorted(PETA.glob("lulc_2000_*.tif"))[0]
    with rasterio.open(path) as ds:
        transform, crs = ds.transform, ds.crs

    jendela_periode = [("2000-2016", "2000", "2016", "2001\u20132016", range(1, 17)),
                       ("2016-2025", "2016", "2025", "2017\u20132024", range(17, 25)),
                       ("2000-2025", "2000", "2025", "2001\u20132024", range(1, 25))]
    baris = []
    for nama, ep_a, ep_b, rentang, jendela in jendela_periode:
        peta_a, peta_b = classes[ep_a], classes[ep_b]
        loss_grid = np.zeros(peta_a.shape, dtype="uint8")
        reproject(loss, loss_grid, src_transform=htransform, src_crs=hcrs,
                  dst_transform=transform, dst_crs=crs, resampling=Resampling.nearest)

        valid = (peta_a >= 1) & (peta_a <= 5) & (peta_b >= 1) & (peta_b <= 5)
        hutan_awal = valid & (peta_a == 1)
        peta_hilang = valid & (peta_a == 1) & (peta_b != 1)
        hansen_hilang = hutan_awal & np.isin(loss_grid, list(jendela))

        both = int((peta_hilang & hansen_hilang).sum())
        hanya_peta = int((peta_hilang & ~hansen_hilang).sum())
        hanya_hansen = int((~peta_hilang & hansen_hilang).sum())
        n = int(valid.sum())
        sesuai = n - hanya_peta - hanya_hansen
        presisi = both / (both + hanya_peta) if (both + hanya_peta) else float("nan")
        recall = both / (both + hanya_hansen) if (both + hanya_hansen) else float("nan")
        f1 = 2 * presisi * recall / (presisi + recall) if presisi + recall > 0 else float("nan")
        lo, hi = normal_interval(sesuai, n)

        baris.append({"periode": nama, "tahun_hansen": rentang, "piksel_valid": n,
                      "peta_deforestasi_ha": round((both + hanya_peta) * PIXEL_HA, 2),
                      "hansen_kehilangan_ha": round((both + hanya_hansen) * PIXEL_HA, 2),
                      "bersesuaian_ha": round(both * PIXEL_HA, 2),
                      "hanya_peta_ha": round(hanya_peta * PIXEL_HA, 2),
                      "hanya_hansen_ha": round(hanya_hansen * PIXEL_HA, 2),
                      "kesesuaian_persen": round(sesuai / n * 100, 2),
                      "IK95_bawah": round(lo, 2), "IK95_atas": round(hi, 2),
                      "presisi_persen": round(presisi * 100, 2),
                      "recall_persen": round(recall * 100, 2),
                      "F1_persen": round(f1 * 100, 2)})

    with open(AKUR / "validasi_hansen_kunci_irisan.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(baris[0]))
        w.writeheader()
        w.writerows(baris)
    return pd.DataFrame(baris)


def main():
    tambal()
    classes = {ep: baca(ep) for ep in EPOCHS}
    area, change, rates = statistik(classes)
    akurasi = validasi(classes)
    print()
    print(area.pivot(index="epoch", columns="kelas", values="luas_ha").round(2).to_string())
    print()
    print(change.to_string(index=False))
    print()
    print(rates.to_string(index=False))
    print()
    print(akurasi[["periode", "peta_deforestasi_ha", "kesesuaian_persen",
                   "presisi_persen", "recall_persen", "F1_persen"]].to_string(index=False))


if __name__ == "__main__":
    main()
