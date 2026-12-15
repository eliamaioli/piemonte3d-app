"""Posti per la yurta (scheda "Yurta" tra le mappe del territorio), richiesta Eli 15 dic 2026.

Uso:  python3 yurta.py <cartella g5> <cartella terreno (t5/, bosco/)> <cartella sentieri (trails/, t50/index.json)> <uscita yurta.json>

Un posto e' buono se:
  - quota fra 1.850 e 2.200 m (DTM 5 m Regione Piemonte ICE 2009-2011, g5/);
  - piano: pendenza <= 3 gradi (Horn sul DTM 5 m, canale B di g5) in un quadrato 2x2 celle (10x10 m) tutto piano,
    cosi' ci sta intera la yurta di raggio 4 m (50 m2);
  - non nel bosco fitto (chiome >= 55%, terreno/bosco.py) ne' su copertura sconosciuta dentro la carta forestale:
    sotto le chiome fitte il LiDAR puo' sbagliare la quota; il bosco rado va bene;
  - bosco (alberi: sempreverde, larice, latifoglie, alberi fuori carta; arbusteti esclusi) entro 150 m;
  - sentiero o pista OSM (esclusi via ferrata/EEA) entro 100 m, raggiungibile senza passare su pendenze > 25 gradi
    (pendenza su 10 m, t5 canale R);
  - fuori da acqua, edifici/costruito e ghiaccio (ESA WorldCover 2021, 10 m, CC BY 4.0), con 10 m di margine dall'acqua;
  - fuori dalla traiettoria delle valanghe (t5 canale G bit 2, linea dell'energia 25 gradi, terreno/terreno.py).

Le celle buone vicine (8 direzioni) formano un posto. Per ogni posto: punto migliore (cella piu' piana e piu' interna),
quota, pendenza media e massima, superficie piana utile, distanza dal bosco e dal sentiero, esposizione del versante
attorno (100 m), punteggio 0-100 e il contorno delle celle (per disegnarlo da vicino).
"""
import json, os, sys, math
import numpy as np
from PIL import Image
from scipy import ndimage

G5, TER, TRL, OUT = sys.argv[1:5]
ZMIN, ZMAX, SMAX, DBOS, DSEN, SACC = 1850, 2200, 3.0, 150, 100, 25
RES, H = 5, 60                       # 5 m, bordo di 300 m preso dai blocchi vicini
idx = json.load(open(os.path.join(G5, 'index.json')))
GR = {g['g']: g for g in idx['groups']}
N = idx['gsize']


def rd(path, ch=None):
    if not os.path.exists(path): return None
    a = np.asarray(Image.open(path))
    return a if ch is None else a[..., ch]


def lay(name):
    def f(g):
        if name == 'z':
            a = rd(f'{G5}/{g}.png');  return None if a is None else (a[..., 0].astype(np.float32) * 256 + a[..., 1]) / 2
        if name == 'flat': return rd(f'{G5}/{g}.png', 2)
        if name == 'ts': return rd(f'{TER}/t5/{g}.png', 0)
        if name == 'tg': return rd(f'{TER}/t5/{g}.png', 1)
        if name == 'bo': return rd(f'{TER}/bosco/{g}.png')
    return f


cache = {}
def get(name, g):
    k = (name, g)
    if k not in cache: cache[k] = lay(name)(g)
    return cache[k]


def mosaic(name, gx, gy, fill):
    n = N - 1
    M = np.full((n + 2 * H + 1, n + 2 * H + 1), fill, dtype=np.float32)
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            a = get(name, f'{gx + dx}_{gy + dy}')
            if a is None: continue
            ox, oy = H + dx * n, H + dy * n
            x0, y0 = max(0, -ox), max(0, -oy)
            x1, y1 = min(N, M.shape[1] - ox), min(N, M.shape[0] - oy)
            if x1 <= x0 or y1 <= y0: continue
            M[oy + y0:oy + y1, ox + x0:ox + x1] = a[y0:y1, x0:x1]
    return M


# ---- sentieri: tutti i riquadri, punti ricampionati ogni 2,5 m
T50 = json.load(open(os.path.join(TRL, 't50', 'index.json')))
trl = []
for f in json.load(open(os.path.join(TRL, 'trails', 'index.json'))):
    d = json.load(open(os.path.join(TRL, 'trails', f + '.json')))
    for cls, segs in d['s'].items():
        if cls == 'EEA': continue
        for a in segs:
            px, py = d['o']; P = []
            for i in range(0, len(a), 3): px += a[i]; py += a[i + 1]; P.append((px, py))
            for (x0, y0), (x1, y1) in zip(P, P[1:]):
                L = math.hypot(x1 - x0, y1 - y0); n = max(1, int(L / 2.5))
                t = np.arange(n + 1) / n
                trl.append(np.stack([x0 + (x1 - x0) * t, y0 + (y1 - y0) * t], 1))
trl = np.concatenate(trl)
print('punti sentiero', len(trl))


def worldcover(gx, gy, X0, Y1, n):
    """classi ESA WorldCover 2021 sulla griglia 5 m (centro cella 0 = X0, Y1)"""
    import rasterio
    from rasterio.warp import reproject, Resampling, transform_bounds
    from rasterio.transform import from_origin
    from rasterio.windows import from_bounds
    T = from_origin(X0 - RES / 2, Y1 + RES / 2, RES, RES)
    o = np.zeros((n, n), np.uint8); ext = n * RES
    lb = transform_bounds('EPSG:32632', 'EPSG:4326', X0 - 50, Y1 - ext - 50, X0 + ext + 50, Y1 + 50)
    for t, (lo0, la0) in (('N42E006', (6, 42)), ('N45E006', (6, 45)), ('N42E009', (9, 42)), ('N45E009', (9, 45))):
        if lb[2] < lo0 or lb[0] > lo0 + 3 or lb[3] < la0 or lb[1] > la0 + 3: continue
        u = f'https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/ESA_WorldCover_10m_2021_v200_{t}_Map.tif'
        for k in range(4):
            try:
                with rasterio.open(u) as s:
                    w = from_bounds(*lb, s.transform).round_offsets().round_lengths()
                    a = s.read(1, window=w, boundless=True, fill_value=0)
                    dst = np.zeros((n, n), np.uint8)
                    reproject(a, dst, src_transform=s.window_transform(w), src_crs=s.crs, dst_transform=T, dst_crs='EPSG:32632',
                              resampling=Resampling.nearest)
                    o = np.maximum(o, dst); break
            except Exception as e:
                print('worldcover riprovo', t, e)
    return o


def fit2(m):
    """celle che stanno in almeno un quadrato 2x2 tutto buono (10x10 m: ci sta la yurta di raggio 4 m)"""
    q = m[:-1, :-1] & m[1:, :-1] & m[:-1, 1:] & m[1:, 1:]
    o = np.zeros_like(m); o[:-1, :-1] |= q; o[1:, :-1] |= q; o[:-1, 1:] |= q; o[1:, 1:] |= q
    return o


WCS = 'https://geomap.reteunitaria.piemonte.it/ws/taims/rp-01/taimsdtmwcs/wcs_ice_2009_2011_dtm'
def lake(X0, Y1, sl, m=4):
    """DTM originale (float) sul riquadro del posto + m celle: celle in una zona di >= 20 celle con quota identica
    (superficie d'acqua spianata), allargate di 2 celle (10 m). None se niente acqua."""
    import urllib.request, io, rasterio, time
    r0, r1, c0, c1 = sl[0].start - m, sl[0].stop + m, sl[1].start - m, sl[1].stop + m
    bb = (X0 + c0 * RES - RES / 2, Y1 - r1 * RES + RES / 2, X0 + c1 * RES - RES / 2, Y1 - r0 * RES + RES / 2)
    u = (f'{WCS}?SERVICE=WCS&VERSION=1.0.0&REQUEST=GetCoverage&COVERAGE=DTM&CRS=EPSG:32632&BBOX={bb[0]},{bb[1]},{bb[2]},{bb[3]}'
         f'&RESX={RES}&RESY={RES}&FORMAT=GEOTIFF_16')
    for k in range(5):
        try:
            b = urllib.request.urlopen(u, timeout=60).read()
            with rasterio.MemoryFile(b) as f, f.open() as d: a = d.read(1)
            break
        except Exception as e:
            print('wcs riprovo', e); time.sleep(2 + 3 * k)
    else:
        raise RuntimeError('WCS non raggiungibile')
    if a.shape != (r1 - r0, c1 - c0): print('wcs forma', a.shape, (r1 - r0, c1 - c0)); return None
    eq = np.zeros(a.shape, bool)
    for dy, dx in ((0, 1), (1, 0)):
        e = a[dy:, dx:] == a[:a.shape[0] - dy, :a.shape[1] - dx]
        eq[dy:, dx:] |= e; eq[:a.shape[0] - dy, :a.shape[1] - dx] |= e
    eq &= a > 0
    lab, n = ndimage.label(eq)
    if n == 0: return None
    big = np.bincount(lab.ravel()) >= 20; big[0] = False
    w = big[lab]
    if not w.any(): return None
    w = ndimage.binary_dilation(w, iterations=2)
    return w[m:m + sl[0].stop - sl[0].start, m:m + sl[1].stop - sl[1].start]


sites = []
stat = dict(quota=0, piano=0, yurta=0, bosco_fitto=0, acqua=0, valanghe=0, vicino_bosco=0, sentiero_laghi=0)
for g, G in sorted(GR.items()):
    gx, gy = map(int, g.split('_'))
    Z = mosaic('z', gx, gy, 0); Z[Z <= 0] = np.nan
    FL = mosaic('flat', gx, gy, 255); TS = mosaic('ts', gx, gy, 255); TG = mosaic('tg', gx, gy, 0); BO = mosaic('bo', gx, gy, 0)
    X0, Y1 = G['x0'] - H * RES, G['y0'] + H * RES
    core = np.zeros(Z.shape, bool); core[H:H + N - 1, H:H + N - 1] = True
    inz = (Z >= ZMIN) & (Z <= ZMAX)
    if not (inz & core).any(): continue
    stat['quota'] += int((inz & core).sum())
    typ = (BO // 50).astype(int); cov = (BO % 50) * 2          # 98 = sconosciuta
    dense = (typ >= 1) & (typ <= 3) & (cov >= 55)
    dense |= (typ >= 1) & (typ <= 3) & (BO % 50 == 49)          # copertura sconosciuta dentro il bosco: meglio di no
    trees = ((typ >= 1) & (typ <= 3)) | (typ == 5)
    flat = inz & (FL <= SMAX * 10)
    stat['piano'] += int((flat & core).sum())
    stat['yurta'] += int((fit2(flat) & core).sum())
    ok = flat & ~dense; stat['bosco_fitto'] += int((fit2(ok) & core).sum())
    if (fit2(ok) & core).any():
        wc = worldcover(gx, gy, X0, Y1, Z.shape[0])
        water = ndimage.binary_dilation(wc == 80, iterations=2)
        ok &= ~water & (wc != 50) & (wc != 70)
    stat['acqua'] += int((fit2(ok) & core).sum())
    ok &= (TG.astype(np.uint8) & 2) == 0; stat['valanghe'] += int((fit2(ok) & core).sum())
    dbo = ndimage.distance_transform_edt(~trees) * RES
    ok &= dbo <= DBOS; stat['vicino_bosco'] += int((fit2(ok) & core).sum())
    # sentieri sulla griglia
    tm = np.zeros(Z.shape, bool)
    c = np.round((trl[:, 0] - X0) / RES).astype(int); r = np.round((Y1 - trl[:, 1]) / RES).astype(int)
    m = (c >= 0) & (r >= 0) & (c < Z.shape[1]) & (r < Z.shape[0]); tm[r[m], c[m]] = True
    dse = ndimage.distance_transform_edt(~tm) * RES
    walk = (dse <= DSEN) & (TS <= SACC) | tm
    lab, nl = ndimage.label(walk, structure=np.ones((3, 3)))
    good = np.zeros(nl + 1, bool); good[np.unique(lab[tm])] = True; good[0] = False
    ok &= (dse <= DSEN) & good[lab]
    ok = fit2(ok)
    # laghi "spianati" nel DTM (quota identica al millimetro): WorldCover non li vede tutti (bacini, laghetti)
    # (prima si guarda il DTM a mezzo metro: senza un piano di >= 20 celle alla stessa quota non c'e' lago)
    plat = np.zeros(Z.shape, bool)
    for dy, dx in ((0, 1), (1, 0)):
        e = Z[dy:, dx:] == Z[:Z.shape[0] - dy, :Z.shape[1] - dx]
        plat[dy:, dx:] |= e; plat[:Z.shape[0] - dy, :Z.shape[1] - dx] |= e
    pl, _ = ndimage.label(plat); big = np.bincount(pl.ravel()) >= 20; big[0] = False; plat = big[pl]
    lab, nl = ndimage.label(ok, structure=np.ones((3, 3)))
    todo = [sl for sl in ndimage.find_objects(lab) if core[sl].any() and plat[sl].any()]
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(6) as ex:
        for sl, w in zip(todo, ex.map(lambda sl: lake(X0, Y1, sl), todo)):
            if w is not None: ok[sl] &= ~w
    stat['wcs'] = stat.get('wcs', 0) + len(todo)
    ok = fit2(ok)
    stat['sentiero_laghi'] += int((ok & core).sum())
    print(g, 'wcs', len(todo), flush=True)
    if not (ok & core).any(): continue
    # esposizione del versante attorno (~100 m)
    zf = np.where(np.isfinite(Z), Z, np.nanmean(Z)); zs = ndimage.uniform_filter(zf, 21)
    gyy, gxx = np.gradient(zs, RES)                         # righe verso sud, colonne verso est
    slope100 = np.degrees(np.arctan(np.hypot(gxx, gyy)))
    asp = (np.degrees(np.arctan2(-gxx, gyy)) + 360) % 360   # direzione verso cui scende il versante (0 = nord)
    inner = ndimage.distance_transform_edt(ok)
    lab, nl = ndimage.label(ok, structure=np.ones((3, 3)))
    for k, sl in enumerate(ndimage.find_objects(lab), 1):
        mk = lab[sl] == k; rr, cc = np.nonzero(mk); rr = rr + sl[0].start; cc = cc + sl[1].start
        s = FL[rr, cc] / 10.0; z = Z[rr, cc]
        best = np.argmax(inner[rr, cc] * 10 - s)
        br, bc = rr[best], cc[best]
        if not core[br, bc]: continue                       # il posto appartiene al blocco del suo punto migliore
        area = len(rr) * RES * RES
        db, ds = float(dbo[rr, cc].min()), float(dse[rr, cc].min())
        # celle: tratti di riga (riga, colonna iniziale, lunghezza, dz inizio, dz fine in dm) relativi al punto migliore, per il disegno da vicino
        runs = []
        for row in range(sl[0].start, sl[0].stop):
            line = lab[row, sl[1]] == k
            if not line.any(): continue
            d = np.diff(np.concatenate([[0], line.astype(np.int8), [0]]))
            for a, b in zip(np.nonzero(d == 1)[0], np.nonzero(d == -1)[0]):
                c0, c1 = a + sl[1].start, b - 1 + sl[1].start
                runs += [int(row - br), int(c0 - bc), int(b - a), int(round((Z[row, c0] - Z[br, bc]) * 10)), int(round((Z[row, c1] - Z[br, bc]) * 10))]
        s_fl = 1 - float(s.mean()) / SMAX
        s_ar = min(1, math.log10(area / 100) / math.log10(30)) if area > 100 else 0
        s_bo = 1 - max(0, db - 20) / (DBOS - 20)
        s_se = 1 - ds / DSEN
        score = round(100 * (0.3 * s_fl + 0.25 * s_ar + 0.2 * s_bo + 0.25 * s_se))
        sl100 = float(slope100[br, bc])
        sites.append([round(X0 + bc * RES), round(Y1 - br * RES), round(float(Z[br, bc]), 1), area, round(float(s.mean()), 1),
                      round(float(s.max()), 1), round(db), round(ds), round(float(asp[br, bc])) if sl100 >= 3 else -1, score, runs])
    print(g, 'posti', len(sites), flush=True)

sites.sort(key=lambda s: -s[9])
json.dump({'v': 1, 'res': RES, 'campi': ['x', 'y', 'quota', 'm2', 'pend_media', 'pend_max', 'dist_bosco', 'dist_sentiero',
                                          'esposizione', 'punteggio', 'celle'],
           'soglie': {'quota': [ZMIN, ZMAX], 'pendenza': SMAX, 'bosco': DBOS, 'sentiero': DSEN, 'accesso': SACC},
           'conteggi_celle': stat, 'posti': sites}, open(OUT, 'w'), separators=(',', ':'))
print('posti', len(sites), 'celle', stat, 'kB', os.path.getsize(OUT) // 1024)
