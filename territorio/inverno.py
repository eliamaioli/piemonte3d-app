#!/usr/bin/env python3
"""Foto invernali della mappa da Sentinel-2 (Copernicus), sugli stessi riquadri delle foto estive.

Le scene L2A si leggono in formato COG dal catalogo pubblico di Microsoft Planetary Computer (copia in Europa
occidentale, 4 volte più veloce di quella AWS negli USA; serve solo un token anonimo, senza account). Le tessere Sentinel-2 del fuso 32
sono già in UTM 32N come la mappa: niente riproiezione, solo una finestra e un ricampionamento.
Si leggono le bande 4-3-2 a 16 bit (non il TCI, che satura a riflettanza 0,2 e appiattisce la neve).

Uso: python3 inverno.py <cartella dati Piemonte3D> <uscita> [--date 2025-03-31,2025-03-19] [--solo overview]
  --date: giorni in ordine di preferenza; il primo dà quasi tutto, gli altri riempiono nuvole e buchi.
  --solo: overview | o50 | go5 (per provare in fretta).
Scrive <uscita>/overview.jpg, <uscita>/o50/<f>.jpg (2048 px, ~10 m), <uscita>/go5/<g>.jpg (1024 px, ~10 m)
e <uscita>/inverno.json con il giorno principale e le date usate (la pagina lo legge per sapere che le foto ci sono). Dove nessuna scena è buona resta la foto estiva.
La pagina li appoggia sui riquadri con le stesse coordinate di quelle estive (l'UV non dipende dai pixel).
"""
import argparse, json, os, sys, urllib.request
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import rasterio
from rasterio.enums import Resampling
from rasterio.windows import from_bounds
from PIL import Image

os.environ.update(GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR', CPL_VSIL_CURL_ALLOWED_EXTENSIONS='.tif',
                  GDAL_HTTP_MERGE_CONSECUTIVE_RANGES='YES', GDAL_HTTP_MULTIPLEX='YES', VSI_CACHE='TRUE',
                  GDAL_CACHEMAX='512', GDAL_HTTP_MAX_RETRY='4', GDAL_HTTP_RETRY_DELAY='2')
STAC = 'https://planetarycomputer.microsoft.com/api/stac/v1/search'
TOKEN = 'https://planetarycomputer.microsoft.com/api/sas/v1/token/sentinel-2-l2a'
BAD = (0, 1, 3, 8, 9, 10)   # SCL: niente dato, saturo, ombra di nube, nubi medie e alte, cirri


def scene(dates, bbox):
    tok = json.load(urllib.request.urlopen(TOKEN, timeout=60))['token']   # vale circa un'ora: basta per tutto il calcolo
    out = []
    for d in dates:
        body = {'collections': ['sentinel-2-l2a'], 'bbox': bbox, 'datetime': f'{d}T00:00:00Z/{d}T23:59:59Z', 'limit': 200}
        req = urllib.request.Request(STAC, json.dumps(body).encode(), {'Content-Type': 'application/json'})
        fs = json.load(urllib.request.urlopen(req, timeout=60))['features']
        fs = [f for f in fs if f['properties'].get('proj:epsg') == 32632]
        fs.sort(key=lambda f: f['properties']['eo:cloud_cover'])
        for f in fs:
            a = f['assets']; p = f['properties']
            off = -.1 if float(p.get('s2:processing_baseline', '0')) >= 4 else 0   # dal 2022 i numeri hanno +1000
            out.append({'id': f['id'], 'd': d, 'cc': p['eo:cloud_cover'], 'off': off, 'b': tuple(a['B04']['proj:bbox']),
                        'u': [a[k]['href'] + '?' + tok for k in ('B04', 'B03', 'B02', 'SCL')]})
        print(d, len(fs), 'scene', file=sys.stderr)
    return out


def tono(r):
    """riflettanza -> 0..255, curva logaritmica: la neve (0,8-1) resta sotto il bianco pieno con il suo disegno (la pagina
    schiarisce ancora, uBright 1,08) e il bosco (0,03) non è nero. 0,03 -> 36, 0,1 -> 83, 0,3 -> 147, 0,9 -> 223.
    Niente colore in più: lo shader della pagina lo aumenta già (uSat 1,3)."""
    v = np.log1p(np.clip(r, 0, None) / .05) / np.log1p(1.4 / .05)
    return (np.clip(v, 0, 1) * 255 + .5).astype(np.uint8)


def leggi(url, x0, y0, X, Y, W, H, rs, dt=np.float32, ovl=None):
    """finestra [x0, x0+X] x [y0-Y, y0] ricampionata a W x H; fuori dalla scena 0. Senza boundless, così GDAL usa le copie ridotte del COG"""
    out = np.zeros((H, W), dt); px, py = X / W, Y / H
    with rasterio.open(url, **({} if ovl is None else {'overview_level': ovl})) as f:   # ovl 1 = copia a 40 m dentro il COG
        b = f.bounds
        c0, c1 = max(0, int(np.ceil((b.left - x0) / px))), min(W, int((b.right - x0) / px))
        r0, r1 = max(0, int(np.ceil((y0 - b.top) / py))), min(H, int((y0 - b.bottom) / py))
        if c1 <= c0 or r1 <= r0: return out
        w = from_bounds(x0 + c0 * px, y0 - r1 * py, x0 + c1 * px, y0 - r0 * py, f.transform)
        out[r0:r1, c0:c1] = f.read(1, window=w, out_shape=(r1 - r0, c1 - c0), resampling=rs)
    return out


def compone(job, sc, estate):
    path, x0, y0, X, Y, W, H = job
    rgb = np.zeros((3, H, W), np.float32); ok = np.zeros((H, W), bool); usate = set()
    ovl = 1 if X / W > 30 else None   # panoramica (~66 m): dalla copia a 40 m, non dai 10 m
    rs = Resampling.average if ovl is not None else Resampling.bilinear
    P = ThreadPoolExecutor(4)
    for s in sc:
        b = s['b']
        if b[0] >= x0 + X or b[2] <= x0 or b[1] >= y0 or b[3] <= y0 - Y: continue
        try:
            q = leggi(s['u'][3], x0, y0, X, Y, W, H, Resampling.nearest, np.uint8, None if ovl is None else 0)
            nuovo = ~ok & ~np.isin(q, BAD)
            if nuovo.sum() < 50: continue
            bb = np.stack(list(P.map(lambda u: leggi(u, x0, y0, X, Y, W, H, rs, np.float32, ovl), s['u'][:3]))); nuovo &= bb.min(axis=0) > 0
            rgb[:, nuovo] = bb[:, nuovo] * 1e-4 + s['off']; ok |= nuovo; usate.add(s['d'])
        except Exception as e:
            print('  errore', s['id'], e, file=sys.stderr)
        if ok.all(): break
    img = tono(rgb).transpose(1, 2, 0)
    if not ok.all() and os.path.exists(estate):   # dove non c'è una scena buona resta la foto estiva
        e = np.asarray(Image.open(estate).convert('RGB').resize((W, H), Image.BILINEAR)); img[~ok] = e[~ok]
    os.makedirs(os.path.dirname(path) or '.', exist_ok=True)
    Image.fromarray(img).save(path, quality=84, optimize=True, progressive=False)
    print(f'{path}: {ok.mean() * 100:.1f}% satellite, giorni {sorted(usate)}', file=sys.stderr)
    return sorted(usate)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('dati'); ap.add_argument('out')
    ap.add_argument('--date', default='2025-03-31,2025-03-19,2025-03-04,2025-03-06'); ap.add_argument('--solo', default='')
    a = ap.parse_args(); D = a.dati
    ov = json.load(open(f'{D}/overview.json')); t50 = json.load(open(f'{D}/t50/index.json')); g5 = json.load(open(f'{D}/g5/index.json'))
    OW, OH = Image.open(f'{D}/overview.jpg').size
    jobs = []
    if a.solo in ('', 'overview'): jobs.append((f'{a.out}/overview.jpg', ov['x0'], ov['y0'], ov['w'] * ov['res'], ov['h'] * ov['res'], OW, OH))
    if a.solo in ('', 'o50'): jobs += [(f'{a.out}/o50/{t["f"]}.jpg', t['x0'], t['y0'], t['w'] * 50, t['h'] * 50, 2048, 2048) for t in t50['tiles']]
    if a.solo in ('', 'go5'): jobs += [(f'{a.out}/go5/{g["g"]}.jpg', g['x0'], g['y0'], g5['gext'], g5['gext'], 1024, 1024) for g in g5['groups']]
    sc = scene(a.date.split(','), [6.4, 43.9, 9.4, 46.6])
    est = lambda p: os.path.join(D, os.path.relpath(p, a.out))
    with ThreadPoolExecutor(6) as ex: usate = list(ex.map(lambda j: compone(j, sc, est(j[0])), jobs))
    if a.solo == '':
        json.dump({'v': 1, 'fonte': 'Copernicus Sentinel-2 L2A (ESA), via Microsoft Planetary Computer', 'giorno': a.date.split(',')[0], 'date': sorted({d for u in usate for d in u})}, open(f'{a.out}/inverno.json', 'w'))


if __name__ == '__main__':
    main()
