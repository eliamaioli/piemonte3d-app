"""Bosco per il rischio valanghe, sulla stessa griglia dei blocchi g5 (10 km, 5 m).

Uso:  python3 bosco.py <cartella g5> <cartella di uscita> [blocco ...]

Uscita:
  cat/<g>.png   2001x2001, 5 m: categoria della Carta forestale 2016 (Regione Piemonte, WMS geoservices.csi.it)
                0 non bosco, 1..18 = CATS[i-1] (FA faggete ... RI rimboschimenti). Il WMS da' solo colori: ogni pixel
                va al colore di legenda piu' vicino, le linee di bordo prendono la categoria accanto.
  dens/<g>.png  400x400, 25 m: copertura delle chiome in % dall'ortofoto ICE 2010 (0,5 m, WMS mapproxy Regione
                Piemonte); 255 = non calcolato. Si scaricano solo i riquadri di 1 km con alberi per ESA WorldCover.
Prova a Sestriere (14 dic 2026): celle "fitte" (>= 45%) dentro il bosco della carta all'86%, "rade" (>= 20%) al 62%.
Il tipo di albero dal colore Sentinel-2 non era affidabile: per il tipo si usa solo la carta forestale.
"""
import io, json, os, sys, time, urllib.request
import numpy as np
from PIL import Image
from scipy import ndimage
from concurrent.futures import ThreadPoolExecutor

CF = 'https://geoservices.csi.it/ms/wms/vtmonfor/rp-01/vtmonforwms/wms_cartafor_2016'
ORTO = 'https://geomap.reteunitaria.piemonte.it/mapproxy/service'
CATS = [('FA', (159, 254, 235)), ('CA', (197, 254, 216)), ('LC', (235, 216, 254)), ('BS', (225, 244, 63)),
        ('AF', (139, 254, 177)), ('OV', (187, 197, 139)), ('QV', (139, 225, 139)), ('AB', (206, 206, 254)),
        ('PS', (216, 244, 248)), ('PE', (168, 168, 254)), ('QR', (254, 254, 120)), ('OS', (216, 254, 129)),
        ('RB', (254, 206, 244)), ('PN', (216, 177, 254)), ('AN', (206, 225, 129)), ('SP', (101, 206, 254)),
        ('AS', (254, 197, 206)), ('RI', (254, 177, 254))]
PAL = np.array([(255, 255, 255)] + [c for _, c in CATS], np.float32)


def get(u, magic, timeout=120):
    for k in range(6):
        try:
            b = urllib.request.urlopen(urllib.request.Request(u, headers={'User-Agent': 'piemonte3d'}), timeout=timeout).read()
            if b.startswith(magic):
                return b
        except Exception:
            pass
        time.sleep(4 * (k + 1))
    return None


def carta(x0, y1):
    b = get(f'{CF}?SERVICE=WMS&VERSION=1.1.1&REQUEST=GetMap&LAYERS=CartaFor&STYLES=&SRS=EPSG:32632'
            f'&BBOX={x0},{y1 - 10005},{x0 + 10005},{y1}&WIDTH=2001&HEIGHT=2001&FORMAT=image/png', b'\x89PNG')
    if b is None:
        return None
    a = np.asarray(Image.open(io.BytesIO(b)).convert('RGB')).astype(np.float32)
    k = np.zeros(a.shape[:2], np.uint8); dm = np.full(a.shape[:2], 1e9, np.float32)
    for i, p in enumerate(PAL):
        d = ((a - p) ** 2).sum(-1); m = d < dm; k[m] = i; dm[m] = d[m]
    bad = dm > 300                                     # linee nere di bordo, antialias
    if bad.any():
        iy, ix = ndimage.distance_transform_edt(bad, return_distances=False, return_indices=True)
        k = k[iy, ix]
    return k


def worldcover(x0, y1):
    import rasterio
    from rasterio.warp import reproject, Resampling, transform_bounds
    from rasterio.transform import from_origin
    from rasterio.windows import from_bounds
    T = from_origin(x0, y1, 10, 10); o = np.zeros((1000, 1000), np.uint8)
    lb = transform_bounds('EPSG:32632', 'EPSG:4326', x0 - 50, y1 - 10050, x0 + 10050, y1 + 50)
    for t, (lo, la) in (('N42E006', (6, 42)), ('N45E006', (6, 45)), ('N42E009', (9, 42)), ('N45E009', (9, 45))):
        if lb[2] < lo or lb[0] > lo + 3 or lb[3] < la or lb[1] > la + 3:
            continue
        u = f'https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/ESA_WorldCover_10m_2021_v200_{t}_Map.tif'
        with rasterio.open(u) as s:
            w = from_bounds(*lb, s.transform).round_offsets().round_lengths()
            a = s.read(1, window=w, boundless=True, fill_value=0); d = np.zeros((1000, 1000), np.uint8)
            reproject(a, d, src_transform=s.window_transform(w), src_crs=s.crs, dst_transform=T, dst_crs='EPSG:32632',
                      resampling=Resampling.nearest)
            o = np.maximum(o, d)
    return o


def crowns(A, veg):
    """chiome = macchie piu' scure dello sfondo locale (30 m) e verdi; fuori dalla vegetazione WorldCover niente"""
    A = A.astype(np.float32); R, G, B = A[..., 0], A[..., 1], A[..., 2]
    Ls = ndimage.uniform_filter((R + G + B) / 3, 3); exg = 2 * G - R - B
    bg = ndimage.median_filter(Ls[::4, ::4], size=15); bg = np.kron(bg, np.ones((4, 4), np.float32))[:2000, :2000]
    t = ((Ls < bg - 12) | (Ls < 60)) & (exg > 4) & (Ls < 110)
    t = ndimage.binary_closing(ndimage.binary_opening(t))
    t = ndimage.binary_opening(t, iterations=2)
    t &= np.kron(veg, np.ones((20, 20), bool))
    return t.reshape(40, 50, 40, 50).mean(axis=(1, 3))


def density(x0, y1):
    wc = worldcover(x0, y1); veg = np.isin(wc, (10, 20, 30, 40))
    out = np.zeros((400, 400), np.uint8)
    jobs = [(i, j) for i in range(10) for j in range(10) if (wc[i * 100:(i + 1) * 100, j * 100:(j + 1) * 100] == 10).mean() > 0.005]

    def one(ij):
        i, j = ij; x = x0 + j * 1000; y = y1 - i * 1000
        b = get(f'{ORTO}?SERVICE=WMS&VERSION=1.1.1&REQUEST=GetMap&LAYERS=rp_ortofoto_2010&STYLES=&SRS=EPSG:32632'
                f'&BBOX={x},{y - 1000},{x + 1000},{y}&WIDTH=2000&HEIGHT=2000&FORMAT=image/jpeg', b'\xff\xd8', 90)
        if b is None:
            return ij, None
        A = np.asarray(Image.open(io.BytesIO(b)).convert('RGB'))
        return ij, (crowns(A, veg[i * 100:(i + 1) * 100, j * 100:(j + 1) * 100]) if A.max() >= 5 else None)
    with ThreadPoolExecutor(8) as ex:
        for (i, j), c in ex.map(one, jobs):
            out[i * 40:(i + 1) * 40, j * 40:(j + 1) * 40] = 255 if c is None else np.round(c * 100).astype(np.uint8)
    return out


if __name__ == '__main__':
    src, out = sys.argv[1], sys.argv[2]
    groups = {g['g']: g for g in json.load(open(os.path.join(src, 'index.json')))['groups']}
    os.makedirs(os.path.join(out, 'cat'), exist_ok=True); os.makedirs(os.path.join(out, 'dens'), exist_ok=True)
    for g in sys.argv[3:] or sorted(groups):
        x0, y1 = groups[g]['x0'] - 2.5, groups[g]['y0'] + 2.5      # bordi dei pixel
        fc, fd = os.path.join(out, 'cat', g + '.png'), os.path.join(out, 'dens', g + '.png')
        if not os.path.exists(fc):
            k = carta(x0, y1)
            if k is not None:
                Image.fromarray(k).save(fc, optimize=True)
        if not os.path.exists(fd):
            Image.fromarray(density(x0, y1)).save(fd, optimize=True)
        print(g, flush=True)
