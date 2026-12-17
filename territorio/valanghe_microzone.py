"""Microzone del bollettino valanghe (scheda "Bollettino valanghe", parte 3 della Issue #45): i confini delle 14 microzone
EAWS del Piemonte (IT-21, regions.avalanches.org) sulla griglia 100 m delle valanghe storiche (territorio/valanghe/valanghe.json),
salvati a 400 m in territorio/valanghe/microzone.png (numero della zona, 1-14) e microzone.json (codici e punto alto di ogni zona).
Si rifa' solo se cambiano le microzone o la griglia di valanghe.json.

Uso:  python3 valanghe_microzone.py <lavoro>     (<lavoro> = cartella di appoggio fuori dal repository; per la quota del
      punto alto legge le stime della Topografia valanghifera in <lavoro>/stima o <lavoro>/../vpot/stima, vedi valanghe_potenziali.py)
(Prima stava in valanghe_giorni.py, che resta con il modello meteo nel ramo riccardo/valanghe-modello-meteo.)
"""
import os, sys, json, glob, time
import numpy as np
from PIL import Image

QUI = os.path.dirname(os.path.abspath(__file__)); VAL = os.path.join(QUI, 'valanghe')
REG = 'https://regions.avalanches.org/micro-regions/IT-21_micro-regions.geojson.json'
UA = {'User-Agent': 'piemonte3d-valanghe/1.0'}
R400 = 4                                                              # microzone a 400 m = 4 celle della griglia 100 m


def scarica(u, prova=8):
    import urllib.request
    for t in range(prova):
        try:
            return urllib.request.urlopen(urllib.request.Request(u, headers=UA), timeout=120).read()
        except Exception as e:
            if '404' in str(e): return None
            print('  attendo', str(e)[:80], flush=True); time.sleep(30 * (t + 1))
    raise RuntimeError('troppi errori: rilancia piu\' tardi')


def main_microzone(W):
    from rasterio import features, warp
    from affine import Affine
    f = os.path.join(W, 'microzone.geojson')
    if not os.path.exists(f): open(f, 'wb').write(scarica(REG))
    F = [x for x in json.load(open(f))['features'] if x['properties']['end_date'] is None]
    ids = sorted(x['properties']['id'] for x in F)
    g = json.load(open(os.path.join(VAL, 'valanghe.json')))['v100']
    T = Affine(g['res'], 0, g['x0'], 0, -g['res'], g['y0'])
    sh = [(warp.transform_geom('EPSG:4326', 'EPSG:32632', x['geometry']), ids.index(x['properties']['id']) + 1) for x in F]
    A = features.rasterize(sh, out_shape=(g['h'], g['w']), transform=T, dtype='uint8')
    # quota a 100 m dalle stime della parte 2 (z 25 m per blocco)
    G = json.load(open(os.path.join(VAL, 'valanghe.json')))['griglia']; Z = np.zeros((g['h'], g['w']), np.float32)
    for s in glob.glob(os.path.join(W, '..', 'vpot', 'stima', '*.npz')) + glob.glob(os.path.join(W, 'stima', '*.npz')):
        gx, gy = map(int, os.path.basename(s)[:-4].split('_')); z = np.load(s)['z'].reshape(100, 4, 100, 4).mean(axis=(1, 3))
        c0 = int(round((G['x0'] + gx * G['blocco'] - g['x0']) / 100)); r0 = int(round((g['y0'] - (G['y0'] - gy * G['blocco'])) / 100))
        r1, c1, r2, c2 = max(0, r0), max(0, c0), min(g['h'], r0 + 100), min(g['w'], c0 + 100)
        if r2 > r1 and c2 > c1: Z[r1:r2, c1:c2] = np.maximum(Z[r1:r2, c1:c2], z[r1 - r0:r2 - r0, c1 - c0:c2 - c0])
    punti = {}
    for i, k in enumerate(ids, 1):
        m = (A == i) & (Z > 0); zz = Z[m]; q = np.percentile(zz, 75)       # punto alto: quota del 75-esimo percentile
        r, c = np.nonzero(m & (abs(Z - q) < 50)); rc, cc = np.nonzero(m)
        j = np.argmin((r - rc.mean()) ** 2 + (c - cc.mean()) ** 2)
        x, y = g['x0'] + (c[j] + .5) * 100, g['y0'] - (r[j] + .5) * 100
        lo, la = warp.transform('EPSG:32632', 'EPSG:4326', [x], [y])
        punti[k] = {'x': round(x), 'y': round(y), 'z': round(float(Z[r[j], c[j]])), 'lat': round(la[0], 4), 'lon': round(lo[0], 4)}
        print(k, punti[k], f'{m.sum() / 100:.0f} km2 con DTM', flush=True)
    a4 = A[R400 // 2::R400, R400 // 2::R400]
    Image.fromarray(a4).save(os.path.join(VAL, 'microzone.png'), optimize=True)
    json.dump({'v': 1, 'ids': ids, 'x0': g['x0'], 'y0': g['y0'], 'res': 100 * R400, 'w': a4.shape[1], 'h': a4.shape[0], 'punti': punti,
               'fonte': 'Microzone EAWS (regions.avalanches.org), bollettino valanghe Arpa Piemonte'},
              open(os.path.join(VAL, 'microzone.json'), 'w'), ensure_ascii=False, separators=(',', ':'))


if __name__ == '__main__':
    main_microzone(sys.argv[1])
