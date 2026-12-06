"""Statistik luas dan deteksi perubahan dari peta klasifikasi mundur spektral.

Varian spektral ini bukan angka final artikel. Angka final memakai aturan
kunci irisan dan dihasilkan oleh `137_peta_kunci_air_dan_statistik.py`.

Masukan (peta anchor 2025, varian bukti spektral langsung):
  05_Processing/dzetsaka/maps/lulc_2000_dzetsaka_anchor2025_spektral.tif
  05_Processing/dzetsaka/maps/lulc_2016_dzetsaka_anchor2025_spektral.tif
  05_Processing/dzetsaka/maps/lulc_2025_dzetsaka_aoi_sieved.tif   (anchor)

Keluaran (prefiks SPK supaya tidak tercampur produk sieved biasa):
  06_Results/Change_Maps/SMGSK_CD_SPK_{periode}.tif
      5 band: class_from, class_to, change_pair, changed, transition
  06_Results/Statistics/area_by_class_dzetsaka_spektral.csv
  06_Results/Statistics/transition_counts_spk_{periode}.csv
  06_Results/Statistics/transition_spk_{periode}.csv
  06_Results/Statistics/deforestation_rate_dzetsaka_spektral.csv
  06_Results/Statistics/change_summary_dzetsaka_spektral.csv
  07_Figures/Maps/Change_Detection_Spektral_{periode}.png
  07_Figures/Maps/Change_Detection_Spektral_Deforestasi_{periode}.png

Konvensi transisi sama dengan `22_change_dzetsaka.py`: 1 tetap, 2 perubahan
antar kelas bukan hutan, 4 deforestasi (tutupan pohon -> bukan), 5 pertambahan
tutupan pohon; nodata 255. Laju relatif memakai laju majemuk tahunan,
r = (A2/A1)^(1/dt) - 1, sesuai Methods.

Jalankan:
  PROJ_DATA=/home/hans/miniconda3/envs/geo/share/proj \
  /home/hans/miniconda3/envs/geo/bin/python \
  08_Documentation/Scripts/Python/133_change_dzetsaka_spektral.py
"""

import os

import matplotlib

matplotlib.use('Agg')
import matplotlib.colors as mcolors
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rasterio

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))))
# peta resmi (sieved) tetap di folder maps; semua keluaran mundur spektral
# dikumpulkan di 11_Mundur_Spektral supaya tidak bentrok namanya
MAP_DIR = os.path.join(ROOT, '05_Processing', 'dzetsaka', 'maps')
OUT_PETA = os.path.join(ROOT, '11_Mundur_Spektral', 'peta')
STAT_DIR = os.path.join(ROOT, '11_Mundur_Spektral', 'statistik')
MAP_FIG = os.path.join(ROOT, '11_Mundur_Spektral', 'gambar')

EPOCHS = ['2000', '2016', '2025']
PERIODS = [('2000', '2016'), ('2016', '2025'), ('2000', '2025')]
YEARS = {'2000': 2000, '2016': 2016, '2025': 2025}
PIXEL_HA = 0.09
NODATA = 255

CLASS_NAMES = {1: 'Tutupan pohon', 2: 'Vegetasi rendah', 3: 'Perkebunan',
               4: 'Tanah terbuka', 5: 'Badan air'}
TRANSITION_STYLE = {
    1: ('Stabil (tidak berubah)', '#E8E8E8'),
    2: ('Perubahan antar kelas bukan hutan', '#FDAE61'),
    4: ('Deforestasi (tutupan pohon -> bukan hutan)', '#D7191C'),
    5: ('Pertambahan tutupan pohon', '#2B83BA'),
}


def source_path(epoch):
    if epoch == '2025':
        return os.path.join(MAP_DIR, 'lulc_2025_dzetsaka_aoi_sieved.tif')
    return os.path.join(OUT_PETA,
                        'lulc_%s_dzetsaka_anchor2025_spektral.tif' % epoch)


def load_classes():
    data, profile = {}, None
    for epoch in EPOCHS:
        with rasterio.open(source_path(epoch)) as src:
            data[epoch] = src.read(1)
            if profile is None:
                profile = src.profile
    return data, profile


def area_table(classes):
    rows = []
    for epoch, arr in classes.items():
        total = int((arr != NODATA).sum())
        for code, name in CLASS_NAMES.items():
            n = int((arr == code).sum())
            rows.append({'epoch': epoch, 'kelas': code, 'nama_kelas': name,
                         'piksel': n, 'luas_ha': round(n * PIXEL_HA, 2),
                         'persen_aoi': round(n / total * 100, 2) if total else np.nan})
    return pd.DataFrame(rows)


def write_change(period, classes, profile):
    ep_from, ep_to = period
    arr_from, arr_to = classes[ep_from], classes[ep_to]
    valid = (arr_from != NODATA) & (arr_to != NODATA)

    pair = np.where(valid, arr_from * 10 + arr_to, NODATA).astype('uint8')
    changed = np.where(valid, (arr_from != arr_to).astype('uint8'), NODATA).astype('uint8')
    transition = np.full(arr_from.shape, NODATA, dtype='uint8')
    transition[valid & (arr_from == arr_to)] = 1
    transition[valid & (arr_from == 1) & (arr_to != 1)] = 4
    transition[valid & (arr_from != 1) & (arr_to == 1)] = 5
    transition[valid & (arr_from != 1) & (arr_to != 1) & (arr_from != arr_to)] = 2

    out_profile = dict(profile)
    out_profile.update(count=5, dtype='uint8', compress='deflate', nodata=NODATA)
    out = os.path.join(OUT_PETA, 'SMGSK_CD_SPK_%s_%s.tif' % (ep_from, ep_to))
    with rasterio.open(out, 'w', **out_profile) as dst:
        dst.write(arr_from, 1)
        dst.write(arr_to, 2)
        dst.write(pair, 3)
        dst.write(changed, 4)
        dst.write(transition, 5)
        for i, name in enumerate(['class_from', 'class_to', 'change_pair',
                                  'changed', 'transition'], start=1):
            dst.set_band_description(i, name)

    matrix = pd.crosstab(pd.Series(arr_from[valid], name='dari'),
                         pd.Series(arr_to[valid], name='ke'))
    full = pd.DataFrame(0, index=[str(c) for c in CLASS_NAMES],
                        columns=[str(c) for c in CLASS_NAMES])
    for i in CLASS_NAMES:
        for j in CLASS_NAMES:
            full.loc[str(i), str(j)] = int(matrix.get(j, pd.Series(dtype=int)).get(i, 0))
    full.index.name = 'dari_kelas'
    full.to_csv(os.path.join(STAT_DIR, 'transition_counts_spk_%s_%s.csv' % (ep_from, ep_to)))
    (full * PIXEL_HA).round(2).to_csv(
        os.path.join(STAT_DIR, 'transition_spk_%s_%s.csv' % (ep_from, ep_to)))

    n_def = int(((arr_from == 1) & (arr_to != 1) & valid).sum())
    n_gain = int(((arr_from != 1) & (arr_to == 1) & valid).sum())
    return {'periode': '%s-%s' % (ep_from, ep_to),
            'epoch_awal': ep_from, 'epoch_akhir': ep_to,
            'selang_tahun': YEARS[ep_to] - YEARS[ep_from],
            'luas_valid_ha': round(int(valid.sum()) * PIXEL_HA, 2),
            'deforestasi_ha': round(n_def * PIXEL_HA, 2),
            'gain_berkanopi_ha': round(n_gain * PIXEL_HA, 2),
            'perubahan_neto_ha': round((n_gain - n_def) * PIXEL_HA, 2)}


def plot_transition(period, transition):
    ep_from, ep_to = period
    rgb = np.ones(transition.shape + (3,), dtype='f4')
    for code, (_, color) in TRANSITION_STYLE.items():
        rgb[transition == code] = mcolors.to_rgb(color)

    fig, ax = plt.subplots(figsize=(7.2, 8.0), dpi=300)
    ax.imshow(rgb, interpolation='nearest')
    ax.set_xticks([])
    ax.set_yticks([])
    handles = [mpatches.Patch(color=c, label=l) for _, (l, c) in TRANSITION_STYLE.items()]
    ax.legend(handles=handles, loc='lower left', fontsize=6, frameon=True, framealpha=0.9)
    ax.set_title('Perubahan Tutupan Lahan %s\u2013%s (klasifikasi mundur spektral)\n'
                 'Suaka Margasatwa Giam Siak Kecil' % (ep_from, ep_to), fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(MAP_FIG,
                             'Change_Detection_Spektral_%s_%s.png' % (ep_from, ep_to)),
                bbox_inches='tight')
    plt.close(fig)

    n_def = int((transition == 4).sum()) * PIXEL_HA
    mask = np.ones(transition.shape + (3,), dtype='f4')
    mask[transition == 1] = mcolors.to_rgb(TRANSITION_STYLE[1][1])
    mask[transition == 4] = mcolors.to_rgb('#D7191C')
    mask[transition == 5] = mcolors.to_rgb('#2B83BA')
    fig, ax = plt.subplots(figsize=(7.2, 8.0), dpi=300)
    ax.imshow(mask, interpolation='nearest')
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title('Deforestasi dan Pertambahan Tutupan Pohon %s\u2013%s '
                 '(klasifikasi mundur spektral)\nDeforestasi %s ha'
                 % (ep_from, ep_to,
                    '{:,.1f}'.format(n_def).replace(',', 'X').replace('.', ',').replace('X', '.')),
                 fontsize=9)
    ax.legend(handles=[mpatches.Patch(color='#D7191C', label='Deforestasi'),
                       mpatches.Patch(color='#2B83BA', label='Pertambahan tutupan pohon'),
                       mpatches.Patch(facecolor='white', edgecolor='#999999',
                                      label='Perubahan antar kelas bukan hutan'),
                       mpatches.Patch(color='#E6E6E6', label='Tidak berubah')],
              loc='lower left', fontsize=6)
    fig.tight_layout()
    fig.savefig(os.path.join(
        MAP_FIG, 'Change_Detection_Spektral_Deforestasi_%s_%s.png' % (ep_from, ep_to)),
        bbox_inches='tight')
    plt.close(fig)


def cagr(area_by_epoch):
    """Laju majemuk tahunan: (A2/A1)^(1/t) - 1, sesuai Methods."""
    rows = []
    for ep_from, ep_to in PERIODS:
        a1, a2 = area_by_epoch[ep_from], area_by_epoch[ep_to]
        dt = YEARS[ep_to] - YEARS[ep_from]
        rows.append({'periode': '%s-%s' % (ep_from, ep_to), 'selang_tahun': dt,
                     'luas_awal_ha': round(a1, 2), 'luas_akhir_ha': round(a2, 2),
                     'perubahan_ha': round(a2 - a1, 2),
                     'laju_absolut_ha_per_tahun': round((a2 - a1) / dt, 2),
                     'laju_persen_per_tahun': round(((a2 / a1) ** (1.0 / dt) - 1) * 100, 4),
                     'laju_relatif_persen_periode': round((a2 / a1 - 1) * 100, 2)})
    return pd.DataFrame(rows)


def main():
    os.makedirs(OUT_PETA, exist_ok=True)
    os.makedirs(STAT_DIR, exist_ok=True)
    os.makedirs(MAP_FIG, exist_ok=True)
    classes, profile = load_classes()
    area = area_table(classes)
    area.to_csv(os.path.join(STAT_DIR, 'area_by_class_dzetsaka_spektral.csv'), index=False)

    rows = []
    for period in PERIODS:
        rec = write_change(period, classes, profile)
        rows.append(rec)
        with rasterio.open(os.path.join(
                OUT_PETA, 'SMGSK_CD_SPK_%s_%s.tif' % period)) as src:
            plot_transition(period, src.read(5))
        print('periode %(periode)s: deforestasi %(deforestasi_ha)s ha, '
              'gain %(gain_berkanopi_ha)s ha, neto %(perubahan_neto_ha)s ha' % rec)

    area_by_epoch = {e: float(area[(area['epoch'] == e) & (area['kelas'] == 1)]['luas_ha'].iloc[0])
                     for e in EPOCHS}
    rates = cagr(area_by_epoch)
    rates.to_csv(os.path.join(STAT_DIR,
                              'deforestation_rate_dzetsaka_spektral.csv'), index=False)
    pd.DataFrame(rows).to_csv(
        os.path.join(STAT_DIR, 'change_summary_dzetsaka_spektral.csv'), index=False)

    print()
    print(area.pivot(index='epoch', columns='kelas', values='luas_ha').to_string())
    print()
    print(rates.to_string(index=False))


if __name__ == '__main__':
    main()
