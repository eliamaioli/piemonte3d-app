"""Dai GPX scelti (cartella di fai_gpx.py) ai file leggeri per la scheda "Tracce GPX" della pagina.
Uso: python3 -I prepara_pagina.py <cartella_gpx> <uscita_repo> <uscita_locale>
 - <uscita_repo>/tracce.json   un solo file con tutte le tracce pubbliche (camptocamp + OpenStreetMap), senza doppioni (territorio/tracce/)
 - <uscita_locale>/gulliver.json  tracce Gulliver (solo uso personale, nella cartella dati Piemonte3D)
Formato: {"v":2,"t":[[sport, nome, fonte, difficoltà, dislivello_m, lunghezza_m, link, [[x,y,h, dx,dy,dh, ...], ...]], ...]}
x,y UTM 32N in metri, h quota dal DTM 50 m in metri; i pezzi successivi al primo punto sono differenze.
Il file Gulliver ha lo stesso formato e in più "copre": i link OSM che una sua gita contiene già.
"""
import sys, os, re, json, glob, math
from xml.etree import ElementTree as ET
import numpy as np, rasterio
from pyproj import Transformer

src, out_repo, out_loc = sys.argv[1:4]
os.makedirs(out_repo, exist_ok=True); os.makedirs(out_loc, exist_ok=True)
dtm = rasterio.open('/mnt/project-files/mappa-piemonte-montano/piemonte_dtm_50m.tif')
Z = dtm.read(1).astype(float); Z[Z < -1000] = np.nan; T = dtm.transform
to32 = Transformer.from_crs(4326, 32632, always_xy=True)

def quota(x, y):
    c, r = ~T * (x, y); c -= .5; r -= .5
    c0, r0 = int(math.floor(c)), int(math.floor(r))
    if not (0 <= r0 < Z.shape[0] - 1 and 0 <= c0 < Z.shape[1] - 1): return None
    fc, fr = c - c0, r - r0
    q = Z[r0, c0] * (1 - fc) * (1 - fr) + Z[r0, c0 + 1] * fc * (1 - fr) + Z[r0 + 1, c0] * (1 - fc) * fr + Z[r0 + 1, c0 + 1] * fc * fr
    return None if np.isnan(q) else float(q)

def dp(P, tol):
    """Douglas-Peucker sui punti (x,y)."""
    if len(P) < 3: return P
    keep = np.zeros(len(P), bool); keep[0] = keep[-1] = True; st = [(0, len(P) - 1)]
    while st:
        i, j = st.pop(); a, b = P[i], P[j]; d = b - a; L = math.hypot(*d)
        seg = P[i + 1:j]
        if not len(seg): continue
        dist = np.abs(d[0] * (seg[:, 1] - a[1]) - d[1] * (seg[:, 0] - a[0])) / L if L else np.hypot(*(seg - a).T)
        k = int(np.argmax(dist))
        if dist[k] > tol: keep[i + 1 + k] = True; st += [(i, i + 1 + k), (i + 1 + k, j)]
    return P[keep]

SPORT = {'01_Scialpinismo': 'sa', '10_Sci_ripido': 'sr', '02_Ciaspole': 'ci', '04_Alpinismo': 'al',
         '07_Vie_ferrate': 'fe', '08_MTB': 'mb', '03_Escursionismo': 'es', '09_Sci_di_fondo': 'fo'}
NS = '{http://www.topografix.com/GPX/1/1}'
repo = {s: [] for s in SPORT.values()}; loc = []; npt = 0
for f in sorted(glob.glob(os.path.join(src, '*', '**', '*.gpx'), recursive=True)):
    rel = os.path.relpath(f, src).split(os.sep)
    sp = SPORT.get(rel[0])
    if not sp or rel[1] == 'OSM_sentieri': continue   # i sentieri OSM ci sono già nella scheda Sentieri
    fonte = 'osm' if rel[1].startswith('OSM') else rel[1]
    r = ET.parse(f).getroot()
    nome = r.findtext(f'{NS}metadata/{NS}name') or ''
    desc = r.findtext(f'{NS}metadata/{NS}desc') or ''
    ln = r.find(f'{NS}metadata/{NS}link'); link = ln.get('href') if ln is not None else ''
    m = re.search(r'difficolt[àa]:? ([^|]+)', desc); diff = (m.group(1).strip() if m else '').strip(' -')
    if diff == '-': diff = ''
    parti = []; L = 0.0; su = 0.0
    for seg in r.iter(f'{NS}trkseg'):
        ll = [(float(p.get('lon')), float(p.get('lat'))) for p in seg.iter(f'{NS}trkpt')]
        if len(ll) < 2: continue
        x, y = to32.transform([a for a, b in ll], [b for a, b in ll])
        P = dp(np.c_[x, y], 25.0 if sp in ("mb", "es") else 15.0)
        h = [quota(a, b) for a, b in P]
        if any(q is None for q in h): continue   # fuori dal DTM della regione: la mappa non c'è
        P = np.round(P).astype(int); h = [int(round(q)) for q in h]
        L += float(np.hypot(*np.diff(P, axis=0).T).sum())
        ref = h[0]
        for q in h[1:]:   # salita con isteresi di 10 m: il DTM a 50 m ha piccole oscillazioni
            if q - ref >= 10: su += q - ref; ref = q
            elif ref - q >= 10: ref = q
        flat = [int(P[0, 0]), int(P[0, 1]), h[0]]
        for i in range(1, len(P)): flat += [int(P[i, 0] - P[i - 1, 0]), int(P[i, 1] - P[i - 1, 1]), h[i] - h[i - 1]]
        parti.append(flat); npt += len(P)
    if not parti: continue
    m = re.search(r'(?:D\+|dislivello) (\d+) m', desc)   # il dislivello della scheda, se c'è, vale più della stima
    if m and int(m.group(1)) > 0: su = int(m.group(1))
    t = [nome, fonte, diff[:40], int(round(su / 10) * 10), int(round(L / 10) * 10), link, parti]
    if fonte == 'gulliver': loc.append([sp] + t)
    else: repo[sp].append(t)

tot = 0
for sp, lst in repo.items():
    p = os.path.join(out_repo, sp + '.json')
    json.dump({'v': 1, 't': lst}, open(p, 'w', encoding='utf-8'), ensure_ascii=False, separators=(',', ':'))
    tot += os.path.getsize(p); print(sp, len(lst), os.path.getsize(p) // 1024, 'kB')
p = os.path.join(out_loc, 'gulliver.json')
json.dump({'v': 1, 't': loc}, open(p, 'w', encoding='utf-8'), ensure_ascii=False, separators=(',', ':'))
print('gulliver', len(loc), os.path.getsize(p) // 1024, 'kB; repo', tot // 1024, 'kB; punti', npt)

# ---- doppioni con OpenStreetMap: una traccia OSM che sta per l'80% entro 150 m da una traccia camptocamp/Gulliver
# dello stesso sport è la stessa gita (o un suo pezzo, es. il tratto attrezzato di una ferrata): resta la gita completa.
# Contro camptocamp la tolgo dal file pubblico; contro Gulliver la segno in "copre" del file locale e la pagina la nasconde.
from scipy.spatial import cKDTree
def punti(parti, passo=40):
    out = []
    for a in parti:
        q = []; x = y = 0
        for i in range(0, len(a), 3): x += a[i]; y += a[i + 1]; q.append((x, y))
        P = np.array(q, float); d = np.r_[0, np.cumsum(np.hypot(*np.diff(P, axis=0).T))]
        out.append(P if d[-1] < passo else np.c_[np.interp(np.arange(0, d[-1], passo), d, P[:, 0]), np.interp(np.arange(0, d[-1], passo), d, P[:, 1])])
    return np.vstack(out)
def coperta(o, alberi):
    P = punti(o[6])
    for T in alberi:
        d, _ = T.query(P, distance_upper_bound=150)
        if np.isfinite(d).mean() >= 0.8: return True
    return False
copre = []; tolte = 0
for sp, lst in repo.items():
    c2c = [cKDTree(punti(t[6])) for t in lst if t[1] == 'camptocamp']
    gul = [cKDTree(punti(t[7])) for t in loc if t[0] == sp]
    tieni = []
    for t in lst:
        if t[1] == 'osm' and coperta(t, c2c): tolte += 1; continue
        if t[1] == 'osm' and coperta(t, gul): copre.append(t[5])
        tieni.append(t)
    repo[sp] = tieni
for f in glob.glob(os.path.join(out_repo, '??.json')): os.remove(f)
tutte = [[sp] + t for sp, lst in repo.items() for t in lst]
if os.environ.get('GULLIVER_PUBBLICO'):   # scelta di Eli: anche Gulliver nel file pubblico, e allora gli OSM coperti si tolgono
    tutte = [r for r in tutte if not (r[2] == 'osm' and r[6] in set(copre))] + loc; loc = []; copre = []
p = os.path.join(out_repo, 'tracce.json')
json.dump({'v': 2, 't': tutte}, open(p, 'w', encoding='utf-8'), ensure_ascii=False, separators=(',', ':'))
print('tracce.json', len(tutte), os.path.getsize(p) // 1024, 'kB')
json.dump({'v': 1, 'copre': copre, 't': loc}, open(os.path.join(out_loc, 'gulliver.json'), 'w', encoding='utf-8'), ensure_ascii=False, separators=(',', ':'))
print('OSM tolte perché uguali a camptocamp:', tolte, '; nascoste se c\'è Gulliver:', len(copre))
for sp, lst in repo.items(): print(sp, len(lst))
