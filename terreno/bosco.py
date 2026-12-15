"""Bosco per il rischio valanghe, sulla stessa griglia dei blocchi g5 (10 km, 5 m).

Uso:  python3 bosco.py <cartella g5> <cartella di uscita> [blocco ...]

Uscita:
  cat/<g>.png   2001x2001, 5 m: categoria della Carta forestale 2016 (Regione Piemonte, WMS geoservices.csi.it)
                0 non bosco, 1..18 = CATS[i-1] (FA faggete ... RI rimboschimenti). Il WMS da' solo colori: ogni pixel
                va al colore di legenda piu' vicino, le linee di bordo prendono la categoria accanto.
  dens/<g>.png  400x400, 25 m: copertura delle chiome in % dall'ortofoto ICE 2010 (0,5 m, WMS mapproxy Regione
                Piemonte); 255 = non calcolato. Si scaricano solo i riquadri di 1 km con alberi per ESA WorldCover.
  luce/<g>.png  400x400: luminosita' media della foto nella cella (sotto 45 = foto troppo scura); 255 = non scaricata.
  alt/<g>.png   400x400: % della cella con alberi alti almeno 5 m secondo la carta delle altezze Meta/WRI.
  cat10/<g>.png come cat ma dal layer Copertura10 della carta (boschi con copertura < 20% secondo la Regione), da usare
                dove cat = 0; prima del 15 dic 2026 non era scaricato. C10=1 nell'ambiente scarica solo questo.
Metodo delle chiome: vedi crown_mask (versione 2, controllata da Eli su ritagli a piena risoluzione).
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


GREY = (126, 118, 132)      # righe grigie del layer Copertura10 (boschi con copertura < 20% secondo la Regione)


def carta(x0, y1, layer='CartaFor'):
    # il server a volte risponde con un'immagine tutta bianca anche dove c'e' bosco (14 dic: 5 blocchi su 129):
    # si riprova; un blocco bianco anche dopo i tentativi e' fuori dalla carta (Francia, Svizzera, Valle d'Aosta)
    for k in range(4):
        b = get(f'{CF}?SERVICE=WMS&VERSION=1.1.1&REQUEST=GetMap&LAYERS={layer}&STYLES=&SRS=EPSG:32632'
                f'&BBOX={x0},{y1 - 10005},{x0 + 10005},{y1}&WIDTH=2001&HEIGHT=2001&FORMAT=image/png', b'\x89PNG')
        if b is None:
            return None
        a = np.asarray(Image.open(io.BytesIO(b)).convert('RGB')).astype(np.float32)
        if (a < 250).any():
            break
        time.sleep(5)
    k = np.zeros(a.shape[:2], np.uint8); dm = np.full(a.shape[:2], 1e9, np.float32)
    pal = PAL if layer == 'CartaFor' else np.vstack([PAL, [GREY]])
    for i, p in enumerate(pal):
        d = ((a - p) ** 2).sum(-1); m = d < dm; k[m] = i; dm[m] = d[m]
    bad = dm > 300                                     # linee nere di bordo, antialias
    if layer != 'CartaFor':                            # Copertura10: le righe grigie prendono la categoria del colore vicino
        bad |= k == len(PAL)
        if (k == 0).all() or bad.all():
            return np.zeros_like(k)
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


def disk(r):
    y, x = np.mgrid[-r:r + 1, -r:r + 1]
    return x * x + y * y <= r * r


def crown_mask(A, veg):
    """chiome sulla foto 0,5 m (2000x2000), veg = vegetazione WorldCover 10 m (100x100).
    1. parti scure e verdi rispetto allo sfondo locale (30 m): chiome in ombra e ombre tra le chiome;
    2. ombre a terra tolte: molto scure (< 45) e lisce (dev. std < 10 su 3,5 m), le chiome in ombra hanno tessitura;
    3. i vuoti fino a ~5 m tra parti scure sono chiome illuminate (chiusura con disco di 5 px): bosco chiuso pieno.
    Versione 2 (14 dic 2026), dopo il controllo di Eli: la prima prendeva solo le ombre e sottostimava le latifoglie."""
    A = A.astype(np.float32); R, G, B = A[..., 0], A[..., 1], A[..., 2]; L = (R + G + B) / 3
    Ls = ndimage.uniform_filter(L, 3); exg = 2 * G - R - B
    bg = ndimage.median_filter(Ls[::4, ::4], size=15); bg = np.kron(bg, np.ones((4, 4), np.float32))[:2000, :2000]
    D = ((Ls < bg - 12) | (Ls < 60)) & (exg > 4) & (Ls < 110)
    D = ndimage.binary_opening(D)
    m1 = ndimage.uniform_filter(L, 7); sd = np.sqrt(np.maximum(ndimage.uniform_filter(L * L, 7) - m1 * m1, 0))
    S = ndimage.binary_opening((m1 < 45) & (sd < 10), disk(2))
    D &= ~S
    C = ndimage.binary_closing(D, disk(5))
    C = ndimage.binary_opening(C, disk(2)) & ~S
    return C & np.kron(veg, np.ones((20, 20), bool))


def crowns(A, veg, k=40):
    return crown_mask(A, veg).reshape(k, 2000 // k, k, 2000 // k).mean(axis=(1, 3))


def density(x0, y1, n=400):
    wc = worldcover(x0, y1); veg = np.isin(wc, (10, 20, 30, 40))
    k = n // 10; out = np.zeros((n, n), np.uint8); lum = np.full((n, n), 255, np.uint8)
    jobs = [(i, j) for i in range(10) for j in range(10) if (wc[i * 100:(i + 1) * 100, j * 100:(j + 1) * 100] == 10).mean() > 0.005]

    def one(ij):
        i, j = ij; x = x0 + j * 1000; y = y1 - i * 1000
        b = get(f'{ORTO}?SERVICE=WMS&VERSION=1.1.1&REQUEST=GetMap&LAYERS=rp_ortofoto_2010&STYLES=&SRS=EPSG:32632'
                f'&BBOX={x},{y - 1000},{x + 1000},{y}&WIDTH=2000&HEIGHT=2000&FORMAT=image/jpeg', b'\xff\xd8', 90)
        if b is None:
            return ij, None, None
        A = np.asarray(Image.open(io.BytesIO(b)).convert('RGB'))
        if A.max() < 5:
            return ij, None, None
        L = A.astype(np.float32).mean(-1).reshape(k, 2000 // k, k, 2000 // k).mean(axis=(1, 3))
        return ij, crowns(A, veg[i * 100:(i + 1) * 100, j * 100:(j + 1) * 100], k), L
    with ThreadPoolExecutor(8) as ex:
        for (i, j), c, L in ex.map(one, jobs):
            sl = (slice(i * k, (i + 1) * k), slice(j * k, (j + 1) * k))
            out[sl] = 255 if c is None else np.round(c * 100).astype(np.uint8)
            if L is not None:
                lum[sl] = np.clip(np.round(L), 0, 254).astype(np.uint8)
    return out, lum


CHM = 'https://dataforgood-fb-data.s3.amazonaws.com/forests/v1/alsgedi_global_v6_float/chm/'


def _quadkeys(lb, z=9):
    import math
    n = 2 ** z

    def xy(lon, lat):
        la = math.radians(lat)
        return int((lon + 180) / 360 * n), int((1 - math.log(math.tan(la) + 1 / math.cos(la)) / math.pi) / 2 * n)
    x0, y0 = xy(lb[0], lb[3]); x1, y1 = xy(lb[2], lb[1]); out = []
    for x in range(x0, x1 + 1):
        for y in range(y0, y1 + 1):
            out.append(''.join(str((1 if x >> (i - 1) & 1 else 0) + (2 if y >> (i - 1) & 1 else 0)) for i in range(z, 0, -1)))
    return out


def altezza(x0, y1, n=400):
    """altezza delle chiome Meta/WRI 2024 (1 m, immagini Maxar ~2014-2019): % della cella 25 m con alberi >= 5 m.
    Da sola sbaglia a chiazze (laghi, pascoli, boschi persi): si usa solo insieme alla foto, vedi terreno.py."""
    import rasterio
    from rasterio.warp import reproject, Resampling, transform_bounds
    from rasterio.transform import from_origin
    from rasterio.windows import from_bounds
    H = np.zeros((10000, 10000), np.uint8)
    lb = transform_bounds('EPSG:32632', 'EPSG:4326', x0, y1 - 10000, x0 + 10000, y1)
    for q in _quadkeys(lb):
        try:
            with rasterio.open(CHM + q + '.tif') as s:
                b = transform_bounds('EPSG:32632', s.crs, x0 - 30, y1 - 10030, x0 + 10030, y1 + 30)
                w = from_bounds(*b, s.transform).round_offsets().round_lengths()
                a = s.read(1, window=w, boundless=True, fill_value=0); d = np.zeros_like(H)
                reproject(a, d, src_transform=s.window_transform(w), src_crs=s.crs, dst_transform=from_origin(x0, y1, 1, 1),
                          dst_crs='EPSG:32632', resampling=Resampling.nearest)
                H = np.maximum(H, d)
        except Exception as e:
            print('altezza', q, e, flush=True)
    c = 10000 // n
    return np.round((H >= 5).reshape(n, c, n, c).mean(axis=(1, 3)) * 100).astype(np.uint8)


if __name__ == '__main__':
    src, out = sys.argv[1], sys.argv[2]
    groups = {g['g']: g for g in json.load(open(os.path.join(src, 'index.json')))['groups']}
    n = int(os.environ.get('N', 400)); sf = '' if n == 400 else str(10000 // n)   # N=1000: celle 10 m in dens10/luce10/alt10
    for d in ('cat', 'dens' + sf, 'luce' + sf, 'alt' + sf):
        os.makedirs(os.path.join(out, d), exist_ok=True)
    for g in sys.argv[3:] or sorted(groups):
        x0, y1 = groups[g]['x0'] - 2.5, groups[g]['y0'] + 2.5      # bordi dei pixel
        fc, fd = os.path.join(out, 'cat', g + '.png'), os.path.join(out, 'dens' + sf, g + '.png')
        if os.environ.get('C10'):                           # 15 dic 2026: layer Copertura10 della carta, prima mancava
            f10 = os.path.join(out, 'cat10', g + '.png'); os.makedirs(os.path.dirname(f10), exist_ok=True)
            if not os.path.exists(f10):
                k = carta(x0, y1, 'Copertura10')
                if k is not None:
                    Image.fromarray(k).save(f10, optimize=True)
            print(g, flush=True); continue
        if not os.path.exists(fc):
            k = carta(x0, y1)
            if k is not None:
                Image.fromarray(k).save(fc, optimize=True)
        if not os.path.exists(fd):
            dn, lu = density(x0, y1, n)
            Image.fromarray(lu).save(os.path.join(out, 'luce' + sf, g + '.png'), optimize=True)
            Image.fromarray(dn).save(fd, optimize=True)
        fa = os.path.join(out, 'alt' + sf, g + '.png')
        if not os.path.exists(fa):
            Image.fromarray(altezza(x0, y1, n)).save(fa, optimize=True)
        print(g, flush=True)
