"""Valanghe potenziali (parte 2 della Issue #45): dove possono partire e fin dove possono arrivare valanghe dove il SIVA
non ne segnala, stimato dal terreno delle valanghe che ci sono.

Uso, in quest'ordine:
      python3 valanghe_potenziali.py celle    <dati mappa (g5/)> <terreno (t5/, sx/)> <cartella SIVA> <lavoro>
      python3 valanghe_potenziali.py verifica <lavoro>
      python3 valanghe_potenziali.py arrivo   <dati mappa> <lavoro>
      python3 valanghe_potenziali.py mappa    <lavoro>
  celle:    per ogni blocco 10 km della griglia di g5/, una tabella di celle 25 m (dati del terreno + etichette) in <lavoro>/celle/
  verifica: allena i metodi sulle valli di costruzione, li prova sulle valli tenute fuori, stampa i numeri
  arrivo:   livelli di distacco e arrivo (linea dell'energia con gli angoli alfa delle valanghe vere) in <lavoro>/stima/
  mappa:    i file per la pagina in territorio/valanghe/potenziali/ (i numeri della verifica da <lavoro>/stima/numeri.json)
Parte 3, giorno per giorno (prova, non ancora nella pagina):
      python3 valanghe_potenziali.py giorni      <dati mappa> <cartella SIVA> <lavoro>   (meteo CERRA per zona da Open-Meteo)
      python3 valanghe_potenziali.py giornaliero <dati mappa> <cartella SIVA> <lavoro>

Etichette (dalle uscite di territorio/valanghe_storico.py, file territorio/valanghe/):
  distacco = cella 25 m per almeno meta' nella parte alta (ultimo 30% del dislivello, almeno 50 m) di una valanga documentata
             (classi 1-2). La pendenza NON entra nell'etichetta: il modello la deve imparare da solo.
  no       = cella dentro l'area mappata da Arpa e dalla Provincia di Cuneo (SIVA, layer 1) e lontana da ogni perimetro
             (anche quelli solo da foto aerea). Fuori dall'area mappata "nessuna valanga" vuol dire "nessuno ha guardato".
  Le altre celle (resto delle valanghe, bordi) non entrano ne' come si' ne' come no.
Valli tenute fuori per la verifica (scelta con Riccardo, 17 dic 2026; Val Maira resta tra quelle di costruzione):
  Ossola, Valsesia, Valle di Susa, Valle Gesso, Valle di Viu'. Ogni blocco 10 km va alla valle con piu' valanghe documentate
  (campo "tavola" del SIVA); i blocchi senza valanghe vanno alla valle del blocco piu' vicino.
"""
import json, os, sys, math, re, glob
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage
import numba

VAL = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'valanghe')
TEST = {'Ossola': r'Formazza|Antigorio|Divedro|Bognanco|Vigezzo|Antrona|Anzasca|Isorno|Ossola',
        'Valsesia': r'Valle Sesia|Sermenza', 'Valle di Susa': r'Valle Susa|Cenischia', 'Valle Gesso': r'Valle Gesso',
        'Valle di Viu': r"Valle Viu"}
R25 = 25
HALO = 200                      # pixel 5 m di bordo dai blocchi vicini (1 km)
FEAT = ['z', 'pend', 'pend_max', 'pend_std', 'pend25', 'pend50', 'fr_28_60', 'esp_sin', 'esp_cos',
        'curv_plan', 'curv_prof', 'tpi100', 'tpi500', 'sopra_1km', 'sotto_500m',
        't5_distacco', 't5_canale', 't5_piede', 't5_salto', 't5_bosco', 't5_pendio_grande', 'quota_bosco',
        'sx_N', 'sx_NE', 'sx_E', 'sx_SE', 'sx_S', 'sx_SW', 'sx_W', 'sx_NW']


# ---------------------------------------------------------------- celle
def griglia(MAP):
    idx = json.load(open(os.path.join(MAP, 'g5', 'index.json')))
    g = idx['groups'][0]; gx, gy = map(int, g['g'].split('_'))
    return idx, g['x0'] - gx * 10000, g['y0'] + gy * 10000


def z5(MAP, key):
    f = os.path.join(MAP, 'g5', key + '.png')
    if not os.path.exists(f):
        return None
    a = np.asarray(Image.open(f).convert('RGB')).astype(np.float32)
    z = (a[..., 0] * 256 + a[..., 1]) / 2; z[z <= 0] = np.nan
    return z


def mosaico(MAP, gx, gy):
    n = 2000; M = np.full((n + 2 * HALO, n + 2 * HALO), np.nan, np.float32)
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            z = z5(MAP, f'{gx + dx}_{gy + dy}')
            if z is None:
                continue
            ox, oy = HALO + dx * n, HALO + dy * n
            x0, y0 = max(0, -ox), max(0, -oy); x1, y1 = min(n, M.shape[1] - ox), min(n, M.shape[0] - oy)
            if x1 > x0 and y1 > y0:
                blk = M[oy + y0:oy + y1, ox + x0:ox + x1]
                M[oy + y0:oy + y1, ox + x0:ox + x1] = np.where(np.isnan(blk), z[y0:y1, x0:x1], blk)
    return M


def agg(a, f=5, fun='mean'):
    h, w = a.shape[0] // f * f, a.shape[1] // f * f
    b = a[:h, :w].reshape(h // f, f, w // f, f)
    return getattr(np, 'nan' + fun)(b, axis=(1, 3)) if fun in ('mean', 'max', 'min', 'std') else b


def pend_esp(z, res):
    gy, gx = np.gradient(z, res)
    return np.degrees(np.arctan(np.hypot(gx, gy))), np.arctan2(-gx, gy)   # esposizione: verso dove scende, 0 = N


def curvature(z, res):
    """curvatura planare e di profilo (Zevenbergen-Thorne), 1/100 m"""
    p = np.pad(z, 1, mode='edge'); c = lambda dy, dx: p[1 + dy:p.shape[0] - 1 + dy, 1 + dx:p.shape[1] - 1 + dx]
    D = ((c(0, -1) + c(0, 1)) / 2 - z) / res ** 2; E = ((c(-1, 0) + c(1, 0)) / 2 - z) / res ** 2
    F = (-c(-1, -1) + c(-1, 1) + c(1, -1) - c(1, 1)) / (4 * res ** 2)
    G = (-c(0, -1) + c(0, 1)) / (2 * res); H = (c(-1, 0) - c(1, 0)) / (2 * res)
    q = G * G + H * H + 1e-9
    prof = -2 * (D * G * G + E * H * H + F * G * H) / q
    plan = 2 * (D * H * H + E * G * G - F * G * H) / q
    return plan * 100, prof * 100


def cella(args):
    MAP, TER, SIVA, OUT, key, mapped_rings, valle = args
    gx, gy = map(int, key.split('_'))
    M = mosaico(MAP, gx, gy)
    if not np.isfinite(M[HALO:-HALO, HALO:-HALO]).any():
        return key, 0
    zf = np.where(np.isfinite(M), M, np.nanmean(M))
    zs = ndimage.gaussian_filter(zf, 1.0)
    s5, a5 = pend_esp(zs, 5.0)
    h = HALO // 5; n = 400; cut = (slice(h, h + n), slice(h, h + n))
    Z = agg(np.where(np.isfinite(M), M, np.nan))                    # 25 m con bordo
    Zf = np.where(np.isfinite(Z), Z, np.nanmean(Z))
    valid5 = agg(np.isfinite(M).astype(np.float32))
    S = agg(s5); Smax = agg(s5, fun='max'); Sstd = agg(s5, fun='std'); F2860 = agg(((s5 >= 28) & (s5 <= 60)).astype(np.float32))
    s25, a25 = pend_esp(Zf, 25.0); s50, _ = pend_esp(ndimage.gaussian_filter(Zf, 1.0), 25.0)
    cp, cr = curvature(ndimage.gaussian_filter(Zf, 1.0), 25.0)
    tpi100 = Zf - ndimage.uniform_filter(Zf, 9); tpi500 = Zf - ndimage.uniform_filter(Zf, 41)
    sopra = Zf - ndimage.minimum_filter(Zf, 81); sotto = ndimage.maximum_filter(Zf, 41) - Zf
    f = {'z': Z, 'pend': S, 'pend_max': Smax, 'pend_std': Sstd, 'pend25': s25, 'pend50': s50, 'fr_28_60': F2860,
         'esp_sin': np.sin(a25), 'esp_cos': np.cos(a25), 'curv_plan': cp, 'curv_prof': cr, 'tpi100': tpi100, 'tpi500': tpi500,
         'sopra_1km': sopra, 'sotto_500m': sotto}
    f = {k: v[cut] for k, v in f.items()}
    valid = valid5[cut] >= 0.9
    # t5 e sx (calcolati da terreno/terreno.py sullo stesso blocco)
    t = np.asarray(Image.open(os.path.join(TER, 't5', key + '.png')))[:2000, :2000]
    bits = t[..., 1]
    for b, nm in ((1, 't5_distacco'), (8, 't5_canale'), (16, 't5_piede'), (32, 't5_salto'), (64, 't5_bosco'), (128, 't5_pendio_grande')):
        f[nm] = agg(((bits & b) > 0).astype(np.float32))
    zb = f['z'][(f['t5_bosco'] > 0.5) & valid]
    f['quota_bosco'] = f['z'] - (np.percentile(zb, 95) if zb.size > 200 else np.nanmax(f['z']))   # sopra (+) o sotto il limite del bosco
    sx = np.asarray(Image.open(os.path.join(TER, 'sx', key + '.png'))).astype(np.float32) - 100
    for i, d in enumerate(['N', 'NE', 'E', 'SE', 'S', 'SW', 'W', 'NW']):
        f['sx_' + d] = sx[(i // 4) * 400:(i // 4) * 400 + 400, :, i % 4]
    # etichette dai perimetri (territorio/valanghe/v10, 10 m) e dai dati per valanga
    meta = json.load(open(os.path.join(VAL, 'valanghe.json'))); C = meta['campi']; V = meta['valanghe']
    qmax = np.array([0] + [r[C.index('q_max')] or 0 for r in V], np.float32)
    dz = np.array([0] + [r[C.index('dislivello')] or 0 for r in V], np.float32)
    cls = np.array([0] + [r[0] for r in V], np.uint8)
    pv = os.path.join(VAL, 'v10', key + '.png')
    if os.path.exists(pv):
        p = np.asarray(Image.open(pv)).astype(np.int32); ids = p[..., 1] * 256 + p[..., 2]
    else:
        ids = np.zeros((1000, 1000), np.int32)
    ids5 = np.repeat(np.repeat(ids, 2, 0), 2, 1)                        # 10 m -> 5 m
    z5c = M[HALO:HALO + 2000, HALO:HALO + 2000]
    band = (ids5 > 0) & (z5c >= qmax[ids5] - np.maximum(0.3 * dz[ids5], 50))
    rel12 = agg((band & (cls[ids5] <= 2)).astype(np.float32)); rel3 = agg((band & (cls[ids5] == 3)).astype(np.float32))
    anyv = agg((ids5 > 0).astype(np.float32), fun='max') > 0
    anyv = ndimage.binary_dilation(anyv, iterations=2)                 # 50 m di margine attorno ai perimetri
    # numero della valanga che fa da distacco nella cella (la piu' presente)
    idb = np.where(band, ids5, 0).reshape(400, 5, 400, 5).transpose(0, 2, 1, 3).reshape(400, 400, 25)
    rid = np.array([[np.bincount(c[c > 0]).argmax() if (c > 0).any() else 0 for c in row] for row in idb], np.int32)
    # area mappata
    x0, y0 = OX + gx * 10000, OY - gy * 10000
    im = Image.new('L', (400, 400), 0); d = ImageDraw.Draw(im)
    for ring, ext in mapped_rings:
        d.polygon([((x - x0) / 25 - .5, (y0 - y) / 25 - .5) for x, y in ring], fill=1 if ext else 0)
    mapped = np.asarray(im, bool)
    lab = np.full((400, 400), -1, np.int8)
    lab[mapped & ~anyv] = 0
    lab[rel12 >= 0.5] = 1
    lab[(rel3 >= 0.5) & (lab != 1)] = 2                                 # distacco solo da foto aerea (verifica a parte)
    keep = valid & np.all(np.isfinite(np.stack([f[k] for k in FEAT])), axis=0)
    rr, cc = np.nonzero(keep)
    X = np.stack([f[k][keep] for k in FEAT], 1).astype(np.float32)
    np.savez_compressed(os.path.join(OUT, 'celle', key + '.npz'), X=X, r=rr.astype(np.int16), c=cc.astype(np.int16),
                        lab=lab[keep], rid=rid[keep], mapped=mapped[keep], valle=valle)
    return key, int(keep.sum())


def valli(SIVA, idx, OX, OY):
    """valle di ogni blocco: 'costruzione' o il nome della valle tenuta fuori"""
    F = json.load(open(os.path.join(SIVA, 'documentate.json')))['features']
    vote = {}
    for f_ in F:
        t = f_['attributes'].get('d_tavola') or ''
        name = next((k for k, rx in TEST.items() if re.search(rx, t)), 'costruzione')
        P = np.vstack([np.asarray(r) for r in f_['geometry']['rings']]); x, y = P.mean(0)
        k = f'{int((x - OX) // 10000)}_{int((OY - y) // 10000)}'
        vote.setdefault(k, {}); vote[k][name] = vote[k].get(name, 0) + 1
    out = {}
    keys = [g['g'] for g in idx['groups']]
    for k in keys:
        if k in vote:
            out[k] = max(vote[k].items(), key=lambda t: t[1])[0]
    for k in keys:
        if k not in out:
            gx, gy = map(int, k.split('_'))
            near = min(out, key=lambda q: (int(q.split('_')[0]) - gx) ** 2 + (int(q.split('_')[1]) - gy) ** 2)
            out[k] = out[near]
    return out


def main_celle(MAP, TER, SIVA, OUT):
    global OX, OY
    idx, OX, OY = griglia(MAP)
    os.makedirs(os.path.join(OUT, 'celle'), exist_ok=True)
    rings = []
    for f_ in json.load(open(os.path.join(SIVA, 'aree_mappate.json')))['features']:
        for r in f_['geometry']['rings']:
            p = np.asarray(r, float); sa = 0.5 * np.sum(p[:-1, 0] * p[1:, 1] - p[1:, 0] * p[:-1, 1])
            rings.append((p, sa < 0))
    rings.sort(key=lambda t: not t[1])                                 # prima gli esterni, poi i buchi
    V = valli(SIVA, idx, OX, OY)
    json.dump(V, open(os.path.join(OUT, 'valli.json'), 'w'), indent=0)
    todo = [(MAP, TER, SIVA, OUT, g['g'], rings, V[g['g']]) for g in idx['groups']]
    with ProcessPoolExecutor(int(os.environ.get('JOBS', '4')), initializer=_init, initargs=(OX, OY)) as ex:
        for k, n in ex.map(cella, todo):
            print(k, n, V[k], flush=True)


# ---------------------------------------------------------------- parte 3: meteo giorno per giorno per zona
# CERRA: rianalisi europea Copernicus a 5,5 km, 1985 - meta' 2021, servita dall'archivio storico di Open-Meteo (CC BY 4.0).
OM = 'https://archive-api.open-meteo.com/v1/archive'
# 11 zone simili a quelle del bollettino valanghe; ogni blocco va alla zona con piu' valanghe documentate (campo "tavola").
# Un punto per zona (il punto alto del blocco piu' vicino al centro della zona), CERRA 1985-2021, dicembre-aprile.
ZONE = {'Ossola': r'Formazza|Antigorio|Divedro|Bognanco|Vigezzo|Antrona|Anzasca|Isorno|Ossola',
        'Valsesia e Biellese': r'Sesia|Sermenza|Biellese', 'Canavese': r'Orco|Soana|Canavese|Valchiusella|Dora Baltea',
        'Valli di Lanzo': r'Lanzo|Viu|Ala', 'Valle di Susa': r'Susa|Cenischia|Sangone', 'Pinerolese': r'Chisone|Germanasca|Pellice',
        'Po e Varaita': r'Valle Po|Varaita', 'Maira e Grana': r'Maira|Grana', 'Stura': r'Stura',
        'Gesso e Vermenagna': r'Gesso|Vermenagna|Boves', 'Tanaro e Monregalese': r'Tanaro|Negrone|Monregalese|Pennavaira'}
GVARS = 'snowfall_sum,rain_sum,temperature_2m_mean,temperature_2m_max,wind_speed_10m_max,wind_direction_10m_dominant,snow_depth_max'


def zone_blocchi(SIVA, idx, ox, oy):
    F = json.load(open(os.path.join(SIVA, 'documentate.json')))['features']; vote = {}
    for f_ in F:
        t = f_['attributes'].get('d_tavola') or ''
        z = next((k for k, rx in ZONE.items() if re.search(rx, t)), None)
        if not z: continue
        P = np.vstack([np.asarray(r) for r in f_['geometry']['rings']]); x, y = P.mean(0)
        k = f'{int((x - ox) // 10000)}_{int((oy - y) // 10000)}'; vote.setdefault(k, {}); vote[k][z] = vote[k].get(z, 0) + 1
    out = {k: max(v.items(), key=lambda t: t[1])[0] for k, v in vote.items()}
    for g in idx['groups']:
        k = g['g']
        if k not in out:
            gx, gy = map(int, k.split('_'))
            out[k] = out[min(vote, key=lambda q: (int(q.split('_')[0]) - gx) ** 2 + (int(q.split('_')[1]) - gy) ** 2)]
    return out


def main_giorni(MAP, SIVA, W):
    import time, urllib.request, urllib.parse
    from rasterio.warp import transform
    idx, ox, oy = griglia(MAP); Zb = zone_blocchi(SIVA, idx, ox, oy)
    os.makedirs(os.path.join(W, 'giorni'), exist_ok=True); json.dump(Zb, open(os.path.join(W, 'giorni', 'zone_blocchi.json'), 'w'), indent=0)
    for zona in ZONE:
        bl = [k for k, v in Zb.items() if v == zona]
        cx_ = np.mean([int(k.split('_')[0]) for k in bl]); cy_ = np.mean([int(k.split('_')[1]) for k in bl])
        k = min(bl, key=lambda q: (int(q.split('_')[0]) - cx_) ** 2 + (int(q.split('_')[1]) - cy_) ** 2)
        z = agg(z5(MAP, k)[:2000, :2000]); ok = np.isfinite(z); q = np.nanpercentile(z, 75)
        r, c = np.unravel_index(np.nanargmin(np.where(ok, abs(z - q), np.inf)), z.shape)
        gx, gy = map(int, k.split('_')); X = ox + gx * 10000 + c * 25 + 12.5; Y = oy - gy * 10000 - r * 25 - 12.5
        lo, la = transform('EPSG:32632', 'EPSG:4326', [X], [Y]); lo, la = lo[0], la[0]
        f = os.path.join(W, 'giorni', re.sub(r'\W+', '_', zona) + '.json')
        d = json.load(open(f)) if os.path.exists(f) else {'zona': zona, 'blocchi': bl, 'x': X, 'y': Y, 'z': float(z[r, c]), 'lat': la, 'lon': lo, 'inverni': {}}
        for y in range(1985, 2021):
            if str(y) in d['inverni']: continue
            u = OM + '?' + urllib.parse.urlencode({'latitude': round(la, 4), 'longitude': round(lo, 4), 'start_date': f'{y}-12-01',
                                                   'end_date': f'{y + 1}-04-30', 'daily': GVARS, 'models': 'cerra', 'timezone': 'Europe/Rome'})
            for t in range(8):
                try:
                    rr = json.load(urllib.request.urlopen(urllib.request.Request(u, headers={'User-Agent': 'piemonte3d-valanghe/1.0'}), timeout=120)); break
                except Exception as e:
                    print('  attendo', zona, y, e, flush=True); time.sleep(60 * (t + 1))
            else:
                json.dump(d, open(f, 'w')); print('limite raggiunto: rilancia piu\' tardi'); return
            d['z_om'] = rr.get('elevation'); d['inverni'][str(y)] = rr['daily']; time.sleep(3)
        json.dump(d, open(f, 'w')); print(zona, k, round(d['z']), 'm ok', flush=True)


GFEAT = ['hn1', 'hn3', 'hn7', 'vento_neve3', 'vento3', 'pioggia3', 't_media', 't_max', 'rialzo3', 'hs', 'freddo14', 'disgelo',
         'stagione_sin', 'stagione_cos']


def tabella_giorni(W, SIVA):
    """una riga per zona e giorno (dicembre-aprile 1985-2021): dati meteo e 'valanga documentata quel giorno'"""
    import datetime as dt
    Zb = json.load(open(os.path.join(W, 'giorni', 'zone_blocchi.json')))
    meta = json.load(open(os.path.join(VAL, 'valanghe.json'))); C = meta['campi']
    sito = {}
    for r in meta['valanghe']:
        if r[1] and r[C.index('x')] is not None: sito[r[1]] = (r[C.index('x')], r[C.index('y')])
    MESI = ['gennaio', 'febbraio', 'marzo', 'aprile', 'maggio', 'giugno', 'luglio', 'agosto', 'settembre', 'ottobre', 'novembre', 'dicembre']
    ev = {}
    for f_ in json.load(open(os.path.join(SIVA, 'eventi.json')))['features']:
        a = f_['attributes']; y, m, d = (a['anno'] or '').strip(), (a['mese'] or '').strip().lower(), (a['giorno'] or '').strip()
        if not (y.isdigit() and m in MESI and d.isdigit()) or a['code_cate'] not in sito: continue
        try: day = dt.date(int(y), MESI.index(m) + 1, int(d))
        except ValueError: continue
        x, yy = sito[a['code_cate']]; k = f'{int((x - OX) // 10000)}_{int((OY - yy) // 10000)}'
        if k in Zb: ev.setdefault((Zb[k], day), set()).add(a['code_cate'])
    rows = []
    for f in sorted(glob.glob(os.path.join(W, 'giorni', '*.json'))):
        if f.endswith('zone_blocchi.json'): continue
        d = json.load(open(f)); zona = d['zona']
        for y, v in sorted(d['inverni'].items()):
            T = [dt.date.fromisoformat(t) for t in v['time']]
            a = {k: np.array([np.nan if x is None else x for x in v[k]], float) for k in v if k != 'time'}
            sn, rn, tm, tx, ws, hs = a['snowfall_sum'], a['rain_sum'], a['temperature_2m_mean'], a['temperature_2m_max'], a['wind_speed_10m_max'], a['snow_depth_max']
            for i in range(7, len(T)):
                s3 = slice(i - 2, i + 1)
                rows.append([zona, T[i], int(y), sn[i], np.nansum(sn[s3]), np.nansum(sn[i - 6:i + 1]),
                             np.nansum(sn[s3] * (ws[s3] > 25)), np.nanmax(ws[s3]), np.nansum(rn[s3]) * (hs[i] > .3), tm[i], tx[i],
                             tm[i] - np.nanmean(tm[i - 6:i - 2]), hs[i], np.sum(tx[max(0, i - 13):i + 1] < -2),
                             float(tx[i] > 0 and np.nanmin(tx[i - 5:i]) < -2),
                             math.sin(2 * math.pi * (T[i] - dt.date(T[i].year if T[i].month >= 12 else T[i].year - 1, 12, 1)).days / 151),
                             math.cos(2 * math.pi * (T[i] - dt.date(T[i].year if T[i].month >= 12 else T[i].year - 1, 12, 1)).days / 151),
                             len(ev.get((zona, T[i]), ()))])
    return rows


def main_giornaliero(MAP, SIVA, W):
    global OX, OY
    from sklearn.linear_model import LogisticRegression
    from sklearn.experimental import enable_hist_gradient_boosting  # noqa
    from sklearn.ensemble import HistGradientBoostingClassifier
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    from sklearn.metrics import roc_auc_score
    idx, OX, OY = griglia(MAP)
    rows = tabella_giorni(W, SIVA)
    X = np.array([r[3:-1] for r in rows], float); n = np.array([r[-1] for r in rows]); y = n > 0
    inv = np.array([r[2] for r in rows]); zona = np.array([r[0] for r in rows], object)
    X = np.nan_to_num(X)
    te = (inv - 1985) % 4 == 2                                          # un inverno ogni quattro tenuto fuori
    tr = ~te
    print(f"giorni-zona: {len(y):,} | con valanghe documentate: {y.sum()} ({y[tr].sum()} costruzione, {y[te].sum()} verifica) | inverni di verifica: {sorted(set(inv[te]))}")
    M = {'regola: neve fresca 3 giorni': None,
         'regressione logistica': make_pipeline(StandardScaler(), LogisticRegression(max_iter=3000, class_weight='balanced', C=0.3)),
         'modello ad alberi': HistGradientBoostingClassifier(max_iter=300, learning_rate=0.05, max_leaf_nodes=15, min_samples_leaf=100, l2_regularization=1., random_state=0)}
    out = {}
    for nome, m in M.items():
        if m is None: sc = X[:, GFEAT.index('hn3')]
        else:
            m.fit(X[tr], y[tr]); sc = m.predict_proba(X)[:, 1]
        auc = roc_auc_score(y[te], sc[te])
        res = []
        for q in (0.05, 0.10, 0.20):                                   # soglia: segnare il q dei giorni (fissata sulle stagioni di costruzione)
            t = np.quantile(sc[tr], 1 - q)
            ev_te = n[te]; hit = sc[te] >= t
            res.append((q, hit.mean(), (hit & y[te]).sum() / y[te].sum(), (ev_te * hit).sum() / ev_te.sum()))
        out[nome] = (m, sc)
        print(f"\n{nome}: AUC {auc:.3f} (inverni tenuti fuori)")
        for q, fr, rec, recv in res:
            print(f"  segnando il {fr * 100:4.1f}% dei giorni: ritrova il {rec * 100:3.0f}% dei giorni con valanghe e il {recv * 100:3.0f}% delle valanghe")
    lr = M['regressione logistica'][-1]
    print('\npesi della regressione logistica (per una deviazione standard):')
    for k, c in sorted(zip(GFEAT, lr.coef_[0]), key=lambda t: -abs(t[1])): print(f'  {k:14s} {c:+.2f}')
    import pickle; pickle.dump({'modello': M['regressione logistica'], 'feat': GFEAT}, open(os.path.join(W, 'giorni', 'modello_giorni.pkl'), 'wb'))


# ---------------------------------------------------------------- file per la pagina
# territorio/valanghe/potenziali/: p25/<g>.png (400x400, 25 m) e p100.png (stessa griglia di v100.png delle storiche).
# Pixel: distacco (0-3) + 4 * arrivo (0-3). Distacco 3/2/1 = soglie che sulle valli di costruzione ritrovano il 60/80/90%
# delle valanghe; arrivo 3/2/1 = frequente/raro/eccezionale (alfa 30,6/26,6/21,9). Nella texture della pagina finiscono nei
# bit 8-16 (distacco) e 32-64 (arrivo) del byte delle valanghe storiche.
def main_mappa(W):
    out = os.path.join(VAL, 'potenziali'); os.makedirs(os.path.join(out, 'p25'), exist_ok=True)
    meta = json.load(open(os.path.join(VAL, 'valanghe.json'))); G = meta['griglia']; g100 = meta['v100']
    P = np.zeros((g100['h'], g100['w']), np.uint8); blocchi = []
    for f in sorted(glob.glob(os.path.join(W, 'stima', '*.npz'))):
        k = os.path.basename(f)[:-4]; d = np.load(f); v = (d['dist'] + 4 * d['arr']).astype(np.uint8)
        if not v.any(): continue
        Image.fromarray(v).save(os.path.join(out, 'p25', k + '.png'), optimize=True); blocchi.append(k)
        gx, gy = map(int, k.split('_'))
        c0 = int(round((G['x0'] + gx * G['blocco'] - g100['x0']) / 100)); r0 = int(round((g100['y0'] - (G['y0'] - gy * G['blocco'])) / 100))
        dd = d['dist'].reshape(100, 4, 100, 4).max(axis=(1, 3)); aa = d['arr'].reshape(100, 4, 100, 4).max(axis=(1, 3))
        r1, c1 = max(0, r0), max(0, c0); r2, c2 = min(g100['h'], r0 + 100), min(g100['w'], c0 + 100)
        if r2 > r1 and c2 > c1:
            P[r1:r2, c1:c2] = np.maximum(P[r1:r2, c1:c2], (dd + 4 * aa)[r1 - r0:r2 - r0, c1 - c0:c2 - c0].astype(np.uint8))
    Image.fromarray(P).save(os.path.join(out, 'p100.png'), optimize=True)
    par = json.load(open(os.path.join(W, 'stima', 'parametri.json')))
    num = json.load(open(os.path.join(W, 'stima', 'numeri.json'))) if os.path.exists(os.path.join(W, 'stima', 'numeri.json')) else {}
    json.dump({'v': 1, 'p25': {'res': 25, 'w': 400, 'h': 400, 'blocchi': blocchi}, 'alfa': par['alfa'], 'livelli_distacco': par['livelli_distacco'],
               'verifica': num, 'avviso': 'Stima statistica, non sostituisce il bollettino valanghe.'},
              open(os.path.join(out, 'potenziali.json'), 'w'), ensure_ascii=False, separators=(',', ':'))
    print('blocchi', len(blocchi))


# ---------------------------------------------------------------- verifica
TROVATA = 0.5     # una valanga vera e' "ritrovata" se almeno meta' delle sue celle di distacco e' segnata
OBIETTIVO = 0.8   # soglia scelta sulle valli di costruzione: ritrovare l'80% delle valanghe


def carica(W):
    D = {k: [] for k in ('X', 'lab', 'rid', 'test', 'valle', 'blk')}
    for f in sorted(glob.glob(os.path.join(W, 'celle', '*.npz'))):
        d = np.load(f); m = d['lab'] >= 0                               # solo celle con etichetta (si', no, foto)
        D['X'].append(d['X'][m]); D['lab'].append(d['lab'][m]); D['rid'].append(d['rid'][m])
        v = str(d['valle']); D['valle'].append(np.full(m.sum(), v, object)); D['test'].append(np.full(m.sum(), v != 'costruzione'))
        D['blk'].append(np.full(m.sum(), os.path.basename(f)[:-4], object))
    return {k: np.concatenate(v) for k, v in D.items()}


QUAD = ('pend', 'pend25', 'quota_bosco', 'z')     # per questi anche il quadrato: la probabilita' sale e poi scende


def scegli(X, cols, quad):
    return np.column_stack([X[:, cols]] + [X[:, [q]] ** 2 for q in quad])


def metodi():
    from sklearn.experimental import enable_hist_gradient_boosting  # noqa: F401 (scikit-learn 0.24)
    from sklearn.ensemble import HistGradientBoostingClassifier
    from sklearn.linear_model import LogisticRegression
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler, FunctionTransformer
    sq = lambda cols: FunctionTransformer(scegli, kw_args={'cols': [FEAT.index(c) for c in cols],
                                                            'quad': [FEAT.index(c) for c in cols if c in QUAD]})
    return {
        '0 regola 30-60 gradi (terreno.py)': None,
        '1 solo pendenza': make_pipeline(sq(['pend', 'pend_max', 'pend25', 'fr_28_60']), StandardScaler(), LogisticRegression(max_iter=2000, class_weight='balanced')),
        '2 regressione logistica': make_pipeline(sq(FEAT), StandardScaler(), LogisticRegression(max_iter=3000, class_weight='balanced', C=0.5)),
        '3 modello ad alberi': HistGradientBoostingClassifier(max_iter=400, learning_rate=0.06, max_leaf_nodes=63, min_samples_leaf=200,
                                                              l2_regularization=1.0, random_state=0),
    }


def ritrovate(score, thr, lab, rid):
    """quota di valanghe vere (per numero) con almeno TROVATA delle loro celle di distacco segnate"""
    m = (lab == 1) & (rid > 0)
    if not m.any():
        return float('nan'), 0
    u, inv = np.unique(rid[m], return_inverse=True)
    fr = np.bincount(inv, weights=(score[m] >= thr).astype(float)) / np.bincount(inv)
    return float((fr >= TROVATA).mean()), len(u)


def soglia(score, lab, rid, target=OBIETTIVO):
    lo, hi = float(score.min()), float(score.max())
    for _ in range(40):
        mid = (lo + hi) / 2
        if ritrovate(score, mid, lab, rid)[0] >= target: lo = mid
        else: hi = mid
    return lo


def main_verifica(W):
    from sklearn.metrics import roc_auc_score
    D = carica(W); X, lab, rid, test = D['X'], D['lab'], D['rid'], D['test']
    tr, te = ~test, test
    steep = X[:, FEAT.index('pend')] >= 28
    print(f"celle: costruzione {tr.sum():,} (distacco {((lab == 1) & tr).sum():,}), verifica {te.sum():,} (distacco {((lab == 1) & te).sum():,})")
    rng = np.random.default_rng(0)
    pos = np.nonzero(tr & (lab == 1))[0]; neg = np.nonzero(tr & (lab == 0))[0]
    neg = rng.choice(neg, min(len(neg), 8 * len(pos)), replace=False)
    fit = np.concatenate([pos, neg]); yf = (lab[fit] == 1).astype(int)
    righe, modelli = [], {}
    for nome, m in metodi().items():
        if m is None:
            sc = X[:, FEAT.index('t5_distacco')]; thr = 0.5                # regola: zona di distacco possibile su meta' cella
        else:
            m.fit(X[fit], yf); sc = np.empty(len(X), np.float32)
            for a in range(0, len(X), 2_000_000): sc[a:a + 2_000_000] = m.predict_proba(X[a:a + 2_000_000])[:, 1]
            thr = soglia(sc[tr], lab[tr], rid[tr])
        modelli[nome] = (m, sc, thr)
        r = {'metodo': nome, 'soglia': thr}
        for nm, M in (('costr', tr), ('verif', te)):
            r[nm + '_ritrovate'], r[nm + '_n'] = ritrovate(sc[M], thr, lab[M], rid[M])
            n0 = M & (lab == 0)
            r[nm + '_terreno'] = float((sc[n0] >= thr).mean())
            r[nm + '_ripido'] = float((sc[n0 & steep] >= thr).mean())
            y = M & (lab <= 1)
            r[nm + '_auc'] = float(roc_auc_score(lab[y] == 1, sc[y]))
            r[nm + '_foto'] = float((sc[M & (lab == 2)] >= thr).mean())
        righe.append(r); print(json.dumps(r, ensure_ascii=False), flush=True)
    json.dump(righe, open(os.path.join(W, 'verifica.json'), 'w'), ensure_ascii=False, indent=1)
    print()
    print('VALLI TENUTE FUORI (Ossola, Valsesia, Valle di Susa, Valle Gesso, Valle di Viu), soglia fissata sulle valli di costruzione')
    print(f"{'metodo':36s} {'valanghe ritrovate':>19s} {'terreno segnato':>16s} {'terreno ripido':>15s} {'AUC':>6s} {'foto':>6s}")
    for r in righe:
        print(f"{r['metodo']:36s} {r['verif_ritrovate'] * 100:12.0f}% di {r['verif_n']:4d} {r['verif_terreno'] * 100:15.1f}% {r['verif_ripido'] * 100:14.1f}% {r['verif_auc']:6.3f} {r['verif_foto'] * 100:5.0f}%")
    # a parita' di terreno segnato con la regola 30-60: quante valanghe ritrova ciascun metodo
    r0 = righe[0]; print(f"\nA parita' di terreno segnato con la regola 30-60 ({r0['verif_terreno'] * 100:.1f}% nelle valli di verifica):")
    n0 = te & (lab == 0)
    for nome, (m, sc, thr) in modelli.items():
        t = np.quantile(sc[n0], 1 - r0['verif_terreno'])
        print(f"  {nome:36s} ritrova {ritrovate(sc[te], t, lab[te], rid[te])[0] * 100:.0f}%")
    # per valle, metodo migliore e regola
    print('\nPer valle (valanghe ritrovate / terreno segnato):')
    for v in sorted(set(D['valle'][te])):
        M = te & (D['valle'] == v); n0 = M & (lab == 0); out = []
        for nome, (m, sc, thr) in modelli.items():
            out.append(f"{nome.split()[0]}: {ritrovate(sc[M], thr, lab[M], rid[M])[0] * 100:3.0f}% / {(sc[n0] >= thr).mean() * 100:4.1f}%")
        print(f"  {v:14s} " + '   '.join(out))
    np.savez(os.path.join(W, 'punteggi.npz'), **{k.split()[0]: v[1] for k, v in modelli.items()})
    import pickle; pickle.dump({k: v[0] for k, v in modelli.items()}, open(os.path.join(W, 'modelli.pkl'), 'wb'))


# ---------------------------------------------------------------- distacco e arrivo stimati
# Distacco: regressione logistica (metodo 2) sulle celle con zona di distacco possibile di terreno.py (30-60 gradi, 400 m2):
# la fisica fa da filtro, la statistica sceglie fra le celle ripide quelle che somigliano alle valanghe vere.
# Tre livelli dalle soglie che sulle valli di costruzione ritrovano il 60, l'80 e il 90% delle valanghe.
# Arrivo: linea dell'energia (come terreno.py, runout) dalle celle di distacco di livello >= 2, su griglia 25 m, con gli
# angoli alfa misurati sulle valanghe vere delle valli di costruzione (territorio/valanghe_storico.py):
ALFA = {3: 30.6, 2: 26.6, 1: 21.9}          # frequente (mediana), raro (25-esimo percentile), eccezionale (5-esimo)
LIV_DIST = {3: 0.6, 2: 0.8, 1: 0.9}         # quota di valanghe ritrovate sulle valli di costruzione


def punteggio(W):
    import pickle, __main__
    __main__.scegli = scegli
    m = pickle.load(open(os.path.join(W, 'modelli.pkl'), 'rb'))['2 regressione logistica']
    D = carica(W); X, lab, rid, te = D['X'], D['lab'], D['rid'], D['test']; tr = ~te
    sc = np.where(X[:, FEAT.index('t5_distacco')] > 0, m.predict_proba(X)[:, 1], 0).astype(np.float32)
    thr = {k: soglia(sc[tr], lab[tr], rid[tr], q) for k, q in LIV_DIST.items()}
    return m, thr


@numba.njit(cache=True)
def linea_energia(z, order, rel, tana, res):
    """come terreno.py runout, con passo res: E >= z = raggiunto"""
    H, Wd = z.shape
    E = np.full((H, Wd), -1e9, np.float32)
    di = np.array([-1, -1, -1, 0, 0, 1, 1, 1]); dj = np.array([-1, 0, 1, -1, 1, -1, 0, 1])
    dd = np.array([1.4142, 1., 1.4142, 1., 1., 1.4142, 1., 1.4142]) * res
    g = np.zeros(8)
    for k in range(order.size):
        p = order[k]; i = p // Wd; j = p % Wd; zc = z[i, j]
        if rel[i, j]:
            E[i, j] = max(E[i, j], zc)
        e = E[i, j]
        if e < zc:
            continue
        gm = 0.0
        for n in range(8):
            ii = i + di[n]; jj = j + dj[n]; g[n] = 0.0
            if ii < 0 or jj < 0 or ii >= H or jj >= Wd:
                continue
            zn = z[ii, jj]
            if zn != zn or zn >= zc:
                continue
            g[n] = (zc - zn) / dd[n]
            if g[n] > gm:
                gm = g[n]
        if gm <= 0:
            continue
        for n in range(8):
            if g[n] >= 0.7 * gm:
                ii = i + di[n]; jj = j + dj[n]; v = e - dd[n] * tana
                if v > E[ii, jj]:
                    E[ii, jj] = v
    return E


def blocco_stima(args):
    MAP, W, key, thr = args
    import pickle, __main__
    __main__.scegli = scegli
    m = pickle.load(open(os.path.join(W, 'modelli.pkl'), 'rb'))['2 regressione logistica']
    gx, gy = map(int, key.split('_')); h = HALO // 5
    dist = np.zeros((400 + 2 * h, 400 + 2 * h), np.uint8)
    for dx in (-1, 0, 1):                                              # distacco del blocco e dei vicini (per il bordo)
        for dy in (-1, 0, 1):
            f = os.path.join(W, 'celle', f'{gx + dx}_{gy + dy}.npz')
            if not os.path.exists(f):
                continue
            d = np.load(f); X = d['X']
            sc = np.where(X[:, FEAT.index('t5_distacco')] > 0, m.predict_proba(X)[:, 1], 0)
            lv = np.select([sc >= thr[3], sc >= thr[2], sc >= thr[1]], [3, 2, 1], 0).astype(np.uint8)
            r = d['r'].astype(int) + h + dy * 400; c = d['c'].astype(int) + h + dx * 400
            ok = (r >= 0) & (c >= 0) & (r < dist.shape[0]) & (c < dist.shape[1])
            dist[r[ok], c[ok]] = lv[ok]
    Z = agg(mosaico(MAP, gx, gy))
    order = np.argsort(-np.nan_to_num(Z, nan=-1e9), axis=None).astype(np.int64)
    order = order[np.isfinite(Z).ravel()[order]]
    arr = np.zeros(Z.shape, np.uint8)
    for lv in (1, 2, 3):                                               # 3 = frequente sopra 2 = raro sopra 1 = eccezionale
        E = linea_energia(Z.astype(np.float32), order, dist >= 2, math.tan(math.radians(ALFA[lv])), 25.0)
        arr[(E >= Z) & np.isfinite(Z)] = lv
    c = slice(h, h + 400)
    np.savez_compressed(os.path.join(W, 'stima', key + '.npz'), dist=dist[c, c], arr=arr[c, c], z=np.nan_to_num(Z[c, c]).astype(np.float32))
    return key


def main_arrivo(MAP, W):
    global OX, OY
    idx, OX, OY = griglia(MAP)
    m, thr = punteggio(W)
    print('soglie del distacco (livello: punteggio):', {k: round(v, 3) for k, v in thr.items()}, flush=True)
    os.makedirs(os.path.join(W, 'stima'), exist_ok=True)
    json.dump({'soglie': thr, 'alfa': ALFA, 'livelli_distacco': LIV_DIST}, open(os.path.join(W, 'stima', 'parametri.json'), 'w'))
    import multiprocessing                                             # spawn: con fork i figli si bloccano sui thread di numpy
    with ProcessPoolExecutor(int(os.environ.get('JOBS', '4')), mp_context=multiprocessing.get_context('spawn'), initializer=_init, initargs=(OX, OY)) as ex:
        for k in ex.map(blocco_stima, [(MAP, W, g['g'], thr) for g in idx['groups']]):
            pass
    verifica_arrivo(MAP, W)


def verifica_arrivo(MAP, W):
    """valli tenute fuori: arresti veri raggiunti, errore sulla quota di arresto, terreno segnato"""
    idx, ox, oy = griglia(MAP); V = json.load(open(os.path.join(W, 'valli.json')))
    meta = json.load(open(os.path.join(VAL, 'valanghe.json'))); C = meta['campi']
    S = {}
    for f in glob.glob(os.path.join(W, 'stima', '*.npz')):
        S[os.path.basename(f)[:-4]] = np.load(f)
    def at(x, y, campo):
        k = f'{int((x - ox) // 10000)}_{int((oy - y) // 10000)}'
        if k not in S: return None, k
        r = int((oy - (int((oy - y) // 10000)) * 10000 - y) // 25); c = int((x - ox - int((x - ox) // 10000) * 10000) // 25)
        return S[k][campo][max(0, min(399, r)), max(0, min(399, c))], k
    # punto di arresto vero: la cella piu' bassa del perimetro (dai PNG a 10 m)
    res = {'n': 0, 'raggiunto': {1: 0, 2: 0, 3: 0}, 'trovata': 0, 'err': []}
    low = {}
    for k in S:
        pv = os.path.join(VAL, 'v10', k + '.png')
        if not os.path.exists(pv) or V.get(k) == 'costruzione': continue
        p = np.asarray(Image.open(pv)).astype(np.int32); ids = p[..., 1] * 256 + p[..., 2]
        Z10 = np.repeat(np.repeat(S[k]['z'], 5, 0), 5, 1)[::2, ::2][:1000, :1000]
        arr10 = np.repeat(np.repeat(S[k]['arr'], 5, 0), 5, 1)[::2, ::2][:1000, :1000]
        arrb = ndimage.maximum_filter(arr10, 5)                         # 50 m di tolleranza
        dist10 = np.repeat(np.repeat(S[k]['dist'], 5, 0), 5, 1)[::2, ::2][:1000, :1000]
        for i in np.unique(ids[ids > 0]):
            r = meta['valanghe'][i - 1]
            if r[0] > 2: continue
            m_ = ids == i; zz = np.where(m_ & (Z10 > 0), Z10, np.inf); j = np.argmin(zz)
            if not np.isfinite(zz.flat[j]): continue
            lv = int(arrb.flat[j]); prev = low.get(i)
            if prev is None or zz.flat[j] < prev[0]:
                low[i] = (zz.flat[j], lv, bool((dist10[m_] >= 2).any()), r[C.index('q_min')])
    for i, (zmin, lv, found, qmin) in low.items():
        res['n'] += 1; res['trovata'] += found
        for L in (1, 2, 3): res['raggiunto'][L] += lv >= L and lv > 0
    tot = {L: 0 for L in (0, 1, 2, 3)}; fuori = {L: 0 for L in (1, 2, 3)}; ntot = 0
    for k, s_ in S.items():
        if V.get(k) == 'costruzione': continue
        pv = os.path.join(VAL, 'v10', k + '.png')
        anyv = np.zeros((400, 400), bool)
        if os.path.exists(pv):
            p = np.asarray(Image.open(pv)); ids5 = np.repeat(np.repeat((p[..., 1].astype(int) * 256 + p[..., 2]) > 0, 2, 0), 2, 1)
            anyv = ndimage.binary_dilation(agg(ids5.astype(np.float32), fun='max') > 0, iterations=2)
        v = s_['z'] > 0; ntot += (v & ~anyv).sum()
        for L in (1, 2, 3): fuori[L] += ((s_['arr'] >= L) & v & ~anyv).sum()
    print(f"\nARRIVO, valli tenute fuori: {res['n']} valanghe documentate (distacco stimato dentro il perimetro: {res['trovata'] / res['n'] * 100:.0f}%)")
    for L, nm in ((3, 'frequente (alfa 30,6)'), (2, 'raro (alfa 26,6)'), (1, 'eccezionale (alfa 21,9)')):
        print(f"  arresto vero raggiunto (entro 50 m) dall'arrivo {nm:24s} {res['raggiunto'][L] / res['n'] * 100:4.0f}%   terreno fuori dai perimetri segnato: {fuori[L] / ntot * 100:4.1f}%")


def _init(ox, oy):
    global OX, OY
    OX, OY = ox, oy


if __name__ == '__main__':
    if sys.argv[1] == 'celle':
        main_celle(*sys.argv[2:6])
    elif sys.argv[1] == 'arrivo':
        main_arrivo(sys.argv[2], sys.argv[3])
    elif sys.argv[1] == 'giorni':
        main_giorni(sys.argv[2], sys.argv[3], sys.argv[4])
    elif sys.argv[1] == 'giornaliero':
        main_giornaliero(sys.argv[2], sys.argv[3], sys.argv[4])
    elif sys.argv[1] == 'mappa':
        main_mappa(sys.argv[2])
    elif sys.argv[1] == 'verifica':
        main_verifica(sys.argv[2])
