"""Rilievo a 250 m attorno al Piemonte per la scheda Energia solare (Mappe del territorio > Energia solare).

Il DTM della Regione finisce al confine: senza questo file le montagne di Francia, Valle d'Aosta, Svizzera, Lombardia e
Liguria non farebbero ombra. Si calcola una volta sola; la pagina lo legge da main e lo usa solo dove la sua panoramica
non ha dati.

Fonte: Copernicus DEM GLO-90 (copia pubblica su AWS), (c) DLR e.V. 2010-2014 e (c) Airbus Defence and Space GmbH 2014-2018,
fornito nell'ambito di COPERNICUS da Unione Europea ed ESA.

Uscita: territorio/sole/rilievo.png (L, quota / 20 m, 0 = mare) e rilievo.json (griglia UTM 32N allineata alla panoramica).
Uso: python3 territorio/sole_rilievo.py <cartella di lavoro> territorio/sole
"""
import json, os, sys, urllib.error, urllib.request
import numpy as np, rasterio
from PIL import Image
from rasterio.warp import reproject, Resampling

RES, MARG = 250, 40000                      # la panoramica della pagina: 250 m, piu' 40 km per lato
OX, OY, OW, OH = 313250, 5146100, 815, 1068
URL = 'https://copernicus-dem-90m.s3.amazonaws.com/{0}/{0}.tif'


def main(tmp, out):
    m = MARG // RES; w, h = OW + 2 * m, OH + 2 * m; x0, y0 = OX - MARG, OY + MARG
    tr = rasterio.transform.from_origin(x0, y0, RES, RES); Z = np.zeros((h, w), np.float32)
    os.makedirs(tmp, exist_ok=True); os.makedirs(out, exist_ok=True)
    for la in range(43, 47):
        for lo in range(5, 11):
            n = f'Copernicus_DSM_COG_30_N{la:02d}_00_E{lo:03d}_00_DEM'; fn = os.path.join(tmp, n + '.tif')
            if not os.path.exists(fn):
                try:
                    urllib.request.urlretrieve(URL.format(n), fn)
                except urllib.error.HTTPError as e:
                    if e.code != 404:
                        raise
                    continue                # solo mare
            with rasterio.open(fn) as s:
                t = np.full((h, w), np.nan, np.float32)
                reproject(rasterio.band(s, 1), t, dst_transform=tr, dst_crs='EPSG:32632', dst_nodata=np.nan, resampling=Resampling.average)
            ok = np.isfinite(t); Z[ok] = np.maximum(Z[ok], t[ok])   # i bordi fra due file si sovrappongono di una cella
    v = np.clip(np.round(Z / 20), 0, 255).astype(np.uint8)
    Image.fromarray(v).save(os.path.join(out, 'rilievo.png'), optimize=True)
    json.dump({'v': 1, 'x0': x0, 'y0': y0, 'res': RES, 'w': w, 'h': h, 'k': 20, 'fonte': 'Copernicus DEM GLO-90'}, open(os.path.join(out, 'rilievo.json'), 'w'))


if __name__ == '__main__':
    main(*sys.argv[1:3])
