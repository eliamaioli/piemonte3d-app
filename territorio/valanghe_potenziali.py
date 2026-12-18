"""Valanghe potenziali (parte 2 della Issue #45): dove possono partire e fin dove possono arrivare valanghe dove il SIVA
non ne segnala, stimato dal terreno delle valanghe che ci sono.

Uso, in quest'ordine:
      python3 valanghe_potenziali.py celle    <dati mappa (g5/)> <terreno (t5/, sx/)> <cartella SIVA> <lavoro>
      python3 valanghe_potenziali.py bosco    <lavoro>
      python3 valanghe_potenziali.py suolo    <dati mappa> <lavoro>
      python3 valanghe_potenziali.py verde    <dati mappa> <lavoro> scarica   (poi: ... verde <dati mappa> <lavoro> celle)
      python3 valanghe_potenziali.py verifica <lavoro>
      python3 valanghe_potenziali.py taratura <dati mappa> <lavoro>
      python3 valanghe_potenziali.py arrivo   <dati mappa> <lavoro>
      python3 valanghe_potenziali.py mappa    <lavoro>
      python3 valanghe_potenziali.py confini  <lavoro>     (prova: righe blu diverse ai confini dei blocchi)
  celle:    per ogni blocco 10 km della griglia di g5/, una tabella di celle 25 m (dati del terreno + etichette) in <lavoro>/celle/
  bosco:    aggiunge alle celle tipo e densita' del bosco dalla Carta forestale (territorio/bosco10)
  verifica: allena i metodi sulle valli di costruzione, li prova sulle valli tenute fuori, stampa i numeri
            (il modello scelto usa terreno + bosco; suolo e verde, se nelle celle, entrano solo nelle varianti di prova)
  taratura: per ogni valanga vera l'angolo alfa che le serve per arrivare al suo arresto e il terreno del suo percorso;
            sulle valli di costruzione lega l'angolo al terreno (modello alfa-beta) -> <lavoro>/alfa_terreno.json
  arrivo:   livelli di distacco e arrivo (linea dell'energia con l'angolo alfa che il terreno suggerisce) in <lavoro>/stima/
  mappa:    i file per la pagina in territorio/valanghe/potenziali/ (i numeri della verifica da <lavoro>/stima/numeri.json)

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
HALO = 200                      # pixel 5 m di bordo dai blocchi vicini (1 km) per i dati delle celle
HALO_ARR = 500                  # e per l'arrivo (2,5 km: il 45% delle valanghe del SIVA e' piu' lunga di 1 km; richiesta di Eli 17 dic 2026)
TFEAT = ['z', 'pend', 'pend_max', 'pend_std', 'pend25', 'pend50', 'fr_28_60', 'esp_sin', 'esp_cos',
        'curv_plan', 'curv_prof', 'tpi100', 'tpi500', 'sopra_1km', 'sotto_500m',
        't5_distacco', 't5_canale', 't5_piede', 't5_salto', 't5_bosco', 't5_pendio_grande', 'quota_bosco',
        'sx_N', 'sx_NE', 'sx_E', 'sx_SE', 'sx_S', 'sx_SW', 'sx_W', 'sx_NW']
# bosco dalla Carta forestale 2016 della Regione (territorio/bosco10, 10 m: categoria * 4 + densita', vedi bosco_app.py),
# richiesta di Riccardo del 17 dic 2026: tipo di albero e densita'. Quota di cella (25 m) per tipo e per densita', bosco nei
# 125 m attorno e quota rispetto al limite del bosco della carta. Si aggiungono alle celle con il sottocomando "bosco".
BFEAT = ['bo', 'bo_fitto', 'bo_rado', 'bo_molto_rado', 'bo_sempreverde', 'bo_larice', 'bo_latifoglie', 'bo_arbusti',
         'bo_fuori_carta', 'bo_sempreverde_fitto', 'bo_intorno', 'bo_arbusti_intorno', 'bo_sempreverde_fitto_intorno',
         'quota_bosco_carta']
# suolo (richiesta di Eli 17 dic 2026, per le valanghe di slittamento: erba liscia e placche di roccia fanno scivolare il
# manto, massi e cespugli lo ancorano). Si aggiungono alle celle con il sottocomando "suolo":
#   rugosita' dal DTM 5 m: deviazione standard della quota residua dopo un filtro di 15 e 25 m, variabilita' delle normali
#   (VRM) su 3x3 e 5x5 pixel, medie sulla cella 25 m (a 5 m i massi piccoli non si vedono);
#   copertura da ESA WorldCover 2021 (10 m, CC BY 4.0): % di prato (30), suolo nudo e roccia (60), neve e ghiaccio (70),
#   arbusti (20). La Carta forestale della Regione non ha le classi non forestali (servizio WMS: solo strati forestali).
RUG = ['rug_std15', 'rug_std25', 'vrm3', 'vrm5']
WC = ['wc_prato', 'wc_roccia', 'wc_ghiaccio', 'wc_arbusti']
SFEAT = RUG + WC
#   verde d'estate da Sentinel-2 L2A (Copernicus, archivio pubblico Earth Search su AWS): mediana dell'NDVI di luglio-agosto
#   2023 e 2024 senza nuvole, ombre e neve (maschera SCL), 10 m -> cella 25 m: media, quota verde (NDVI >= 0,4: prato),
#   quota nuda (NDVI < 0,15: roccia, detrito). Sottocomando "verde".
VFEAT = ['ndvi_estate', 'fr_verde', 'fr_nudo']
FEAT = TFEAT + BFEAT + SFEAT + VFEAT     # colonne delle celle (colonne())
MODELLO = TFEAT + BFEAT                  # dati del modello scelto: il suolo non aiuta sulle valli tenute fuori (17 dic 2026)
ES = 'https://earth-search.aws.element84.com/v1/search'
WCURL = 'https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/ESA_WorldCover_10m_2021_v200_{t}_Map.tif'
BOSCO = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'bosco10')
SEMPREV = (8, 9, 10, 14, 18)        # abetine, pino silvestre, peccete, pino montano, rimboschimenti (quasi tutti di conifere)
LARICE = (3,)                       # lariceti e cembrete: d'inverno il larice e' spoglio, trattiene meno neve
LATIF = (1, 2, 4, 5, 7, 11, 12, 13, 15, 16)
ARBUSTI = (6, 17)                   # alneti di ontano verde e arbusteti subalpini, arbusteti montani: tipici dei canaloni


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


def mosaico(MAP, gx, gy, halo=HALO):
    n = 2000; M = np.full((n + 2 * halo, n + 2 * halo), np.nan, np.float32)
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            z = z5(MAP, f'{gx + dx}_{gy + dy}')
            if z is None:
                continue
            ox, oy = halo + dx * n, halo + dy * n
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
    cls = np.array([0] + [0 if 'fonte' in C and r[C.index('fonte')] == 2 else r[0] for r in V], np.uint8)   # cerchi senza perimetro: fuori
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
    keep = valid & np.all(np.isfinite(np.stack([f[k] for k in TFEAT])), axis=0)
    rr, cc = np.nonzero(keep)
    X = np.stack([f[k][keep] for k in TFEAT], 1).astype(np.float32)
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


# ---------------------------------------------------------------- bosco della Carta forestale
def bosco10(gx, gy, h10=0):
    """carta del bosco a 10 m del blocco, con h10 celle di bordo dai blocchi vicini (0 = fuori carta)"""
    n = 1000; A = np.zeros((n + 2 * h10, n + 2 * h10), np.uint8)
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            if h10 == 0 and (dx or dy):
                continue
            f = os.path.join(BOSCO, f'{gx + dx}_{gy + dy}.png')
            if not os.path.exists(f):
                continue
            b = np.asarray(Image.open(f))[:n, :n]; r0 = h10 + dy * n; c0 = h10 + dx * n
            rs, re_, cs, ce = max(0, r0), min(A.shape[0], r0 + n), max(0, c0), min(A.shape[1], c0 + n)
            if re_ > rs and ce > cs:
                A[rs:re_, cs:ce] = b[rs - r0:re_ - r0, cs - c0:ce - c0]
    return A


def a25(m):
    """maschera 10 m -> quota della cella 25 m"""
    return agg(np.repeat(np.repeat(m.astype(np.float32), 2, 0), 2, 1))


def bosco_feat(A):
    cat = A >> 2; den = A & 3; bo = cat > 0; fitto = bo & (den == 3); sv = np.isin(cat, SEMPREV)
    f = {'bo': a25(bo), 'bo_fitto': a25(fitto), 'bo_rado': a25(bo & (den == 2)), 'bo_molto_rado': a25(bo & (den == 1)),
         'bo_sempreverde': a25(sv), 'bo_larice': a25(np.isin(cat, LARICE)), 'bo_latifoglie': a25(np.isin(cat, LATIF)),
         'bo_arbusti': a25(np.isin(cat, ARBUSTI)), 'bo_fuori_carta': a25(cat == 19), 'bo_sempreverde_fitto': a25(sv & fitto)}
    for k in ('bo', 'bo_arbusti', 'bo_sempreverde_fitto'):
        f[k + '_intorno'] = ndimage.uniform_filter(f[k], 5, mode='nearest')
    return f


def freno_bosco(A):
    """quanto il bosco frena una valanga (0-1 per cella 25 m): pieno nel bosco fitto sempreverde, meno nelle latifoglie
    e nel larice (spogli d'inverno), poco nel bosco rado, niente negli arbusteti (si piegano sotto la neve)"""
    cat = A >> 2; den = A & 3; bo = (cat > 0) & ~np.isin(cat, ARBUSTI); sv = np.isin(cat, SEMPREV); lar = np.isin(cat, LARICE)
    fitto = bo & (den == 3)
    return (a25(fitto & sv) + .6 * a25(fitto & ~sv & ~lar) + .4 * a25(fitto & lar) + .3 * a25(bo & (den == 2))).astype(np.float32)


def main_bosco(W):
    """aggiunge alle celle (<lavoro>/celle) i dati del bosco della carta, colonna B"""
    for f in sorted(glob.glob(os.path.join(W, 'celle', '*.npz'))):
        key = os.path.basename(f)[:-4]; gx, gy = map(int, key.split('_')); d = dict(np.load(f))
        F = bosco_feat(bosco10(gx, gy, 100)); c = slice(40, 440)
        r, cc = d['r'].astype(int), d['c'].astype(int)
        z = d['X'][:, TFEAT.index('z')]; bo = F['bo'][c, c][r, cc]; fi = (F['bo_fitto'] + F['bo_rado'])[c, c][r, cc]
        zb = z[(bo >= .5) & (fi >= .5)]
        qb = z - (np.percentile(zb, 95) if zb.size > 200 else np.nanmax(z))
        d['B'] = np.column_stack([F[k][c, c][r, cc] for k in BFEAT[:-1]] + [qb]).astype(np.float32)
        np.savez_compressed(f, **d)
        print(key, f"bosco {(bo > .5).mean() * 100:.0f}% delle celle", flush=True)


def colonne(d):
    """dati di una tabella di celle nell'ordine di FEAT (terreno + bosco della carta + suolo)"""
    return np.hstack([d[k] for k in ('X', 'B', 'S', 'V') if k in d])


def worldcover(gx, gy):
    """% di prato, roccia, ghiaccio, arbusti per cella 25 m del blocco, da ESA WorldCover (letto a finestre dai file COG)"""
    import rasterio
    from rasterio.warp import reproject, Resampling, transform_bounds
    from affine import Affine
    x0, y1 = OX + gx * 10000, OY - gy * 10000
    dst = np.zeros((2000, 2000), np.uint8); T = Affine(5, 0, x0, 0, -5, y1)
    lo0, la0, lo1, la1 = transform_bounds('EPSG:32632', 'EPSG:4326', x0, y1 - 10000, x0 + 10000, y1)
    for la in range(int(math.floor(la0 / 3) * 3), int(math.floor(la1 / 3) * 3) + 1, 3):
        for lo in range(int(math.floor(lo0 / 3) * 3), int(math.floor(lo1 / 3) * 3) + 1, 3):
            t = f"N{la:02d}E{lo:03d}"
            with rasterio.open(WCURL.format(t=t)) as src:
                w = src.window(lo0 - .01, la0 - .01, lo1 + .01, la1 + .01).round_offsets().round_lengths()
                a = src.read(1, window=w, boundless=True, fill_value=0)
                tmp = np.zeros_like(dst)
                reproject(a, tmp, src_transform=src.window_transform(w), src_crs=src.crs, dst_transform=T, dst_crs='EPSG:32632',
                          resampling=Resampling.nearest)
                dst = np.where(tmp > 0, tmp, dst)
    q = lambda k: np.round(agg((dst == k).astype(np.float32)) * 100).astype(np.uint8)
    return {'wc_prato': q(30), 'wc_roccia': q(60), 'wc_ghiaccio': q(70), 'wc_arbusti': q(20), 'wc_bosco': q(10)}


def suolo_blocco(args):
    MAP, W, f = args
    key = os.path.basename(f)[:-4]; gx, gy = map(int, key.split('_')); d = dict(np.load(f))
    M = mosaico(MAP, gx, gy); z = np.where(np.isfinite(M), M, np.nanmean(M)).astype(np.float32)
    F = {}
    for k, n in (('rug_std15', 3), ('rug_std25', 5)):
        F[k] = agg(z - ndimage.uniform_filter(z, n), fun='std')
    gy_, gx_ = np.gradient(z, 5.0); nz = 1 / np.sqrt(1 + gx_ ** 2 + gy_ ** 2); N = (-gx_ * nz, -gy_ * nz, nz)
    for k, n in (('vrm3', 3), ('vrm5', 5)):
        F[k] = agg(1 - np.sqrt(sum(ndimage.uniform_filter(c, n) ** 2 for c in N)))
    h = HALO // 5; c = slice(h, h + 400); F = {k: v[c, c] for k, v in F.items()}
    cw = os.path.join(W, 'copertura', key + '.npz')
    if not os.path.exists(cw):
        os.makedirs(os.path.dirname(cw), exist_ok=True); np.savez_compressed(cw, **worldcover(gx, gy))
    F.update({k: v.astype(np.float32) for k, v in np.load(cw).items()})
    r, cc = d['r'].astype(int), d['c'].astype(int)
    d['S'] = np.column_stack([F[k][r, cc] for k in SFEAT]).astype(np.float32)
    np.savez_compressed(f, **d)
    return key, float(np.nanmean(F['rug_std25'])), float(F['wc_roccia'].mean())


def verde_blocco(args):
    """NDVI d'estate a 10 m del blocco (mediana delle scene senza nuvole), salvato in <lavoro>/verde/<blocco>.npz"""
    import urllib.request, rasterio
    from rasterio.windows import from_bounds
    from rasterio.warp import transform_bounds
    from rasterio.enums import Resampling
    W, key, ox, oy = args; f = os.path.join(W, 'verde', key + '.npz')
    if os.path.exists(f): return key, -1
    gx, gy = map(int, key.split('_')); x0, y1 = ox + gx * 10000, oy - gy * 10000
    bb = transform_bounds('EPSG:32632', 'EPSG:4326', x0, y1 - 10000, x0 + 10000, y1)
    items = []
    for y in (2023, 2024):
        q = {'collections': ['sentinel-2-l2a'], 'bbox': list(bb), 'datetime': f'{y}-07-01T00:00:00Z/{y}-08-31T23:59:59Z',
             'query': {'eo:cloud_cover': {'lt': 20}}, 'limit': 100}
        r = urllib.request.Request(ES, json.dumps(q).encode(), {'Content-Type': 'application/json', 'User-Agent': 'piemonte3d-valanghe/1.0'})
        items += json.load(urllib.request.urlopen(r, timeout=120))['features']
    items = sorted(items, key=lambda i: i['properties']['eo:cloud_cover'])[:12]
    S = []
    with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR', GDAL_HTTP_MAX_RETRY='4', GDAL_HTTP_RETRY_DELAY='3'):
        for it in items:
            p_ = it['properties']; off = 0 if p_.get('earthsearch:boa_offset_applied') else (1000 if float(p_.get('s2:processing_baseline', '0')) >= 4 else 0)
            b = {}
            for a in ('red', 'nir', 'scl'):
                with rasterio.open(it['assets'][a]['href']) as src:
                    b[a] = src.read(1, window=from_bounds(x0, y1 - 10000, x0 + 10000, y1, src.transform), out_shape=(1000, 1000),
                                    boundless=True, fill_value=0, resampling=Resampling.nearest).astype(np.float32)
            ok = np.isin(b['scl'], (4, 5)) & (b['red'] > 0) & (b['nir'] > 0)          # 4 vegetazione, 5 suolo nudo
            red, nir = b['red'] - off, b['nir'] - off
            S.append(np.where(ok, (nir - red) / np.maximum(nir + red, 1), np.nan))
    nd = np.nanmedian(np.stack(S), 0) if S else np.full((1000, 1000), np.nan)
    os.makedirs(os.path.dirname(f), exist_ok=True)
    np.savez_compressed(f, ndvi=np.where(np.isfinite(nd), np.round(nd * 100), -128).astype(np.int8), scene=len(items))
    return key, len(items)


def main_verde(MAP, W, fase):
    """fase scarica: NDVI per blocco; fase celle: aggiunge alle celle la colonna V"""
    global OX, OY
    idx, OX, OY = griglia(MAP)
    fs = sorted(glob.glob(os.path.join(W, 'celle', '*.npz')))
    if fase == 'scarica':
        with ProcessPoolExecutor(int(os.environ.get('JOBS', '4'))) as ex:
            for k, n in ex.map(verde_blocco, [(W, os.path.basename(f)[:-4], OX, OY) for f in fs]):
                print(k, n, 'scene', flush=True)
        return
    for f in fs:
        key = os.path.basename(f)[:-4]; d = dict(np.load(f)); v = np.load(os.path.join(W, 'verde', key + '.npz'))['ndvi'].astype(np.float32)
        nd = np.where(v > -128, v / 100, np.nan); nd5 = np.repeat(np.repeat(nd, 2, 0), 2, 1)
        F = {'ndvi_estate': agg(nd5), 'fr_verde': agg((nd5 >= .4).astype(np.float32)), 'fr_nudo': agg((nd5 < .15).astype(np.float32))}
        r, c = d['r'].astype(int), d['c'].astype(int)
        d['V'] = np.nan_to_num(np.column_stack([F[k][r, c] for k in VFEAT]), nan=0).astype(np.float32)
        np.savez_compressed(f, **d); print(key, f"NDVI medio {np.nanmean(nd):.2f}", flush=True)


def main_suolo(MAP, W):
    """aggiunge alle celle (<lavoro>/celle) rugosita' dal DTM e copertura WorldCover, colonna S"""
    global OX, OY
    idx, OX, OY = griglia(MAP)
    fs = sorted(glob.glob(os.path.join(W, 'celle', '*.npz')))
    with ProcessPoolExecutor(int(os.environ.get('JOBS', '4')), initializer=_init, initargs=(OX, OY)) as ex:
        for k, rg, ro in ex.map(suolo_blocco, [(MAP, W, f) for f in fs]):
            print(k, f'rugosita {rg:.2f} m, roccia {ro:.0f}%', flush=True)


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
    json.dump({'v': 3, 'p25': {'res': 25, 'w': 400, 'h': 400, 'blocchi': blocchi}, 'alfa_terreno': par['alfa_terreno'], 'livelli_distacco': par['livelli_distacco'],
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
        D['X'].append(colonne(d)[m]); D['lab'].append(d['lab'][m]); D['rid'].append(d['rid'][m])
        v = str(d['valle']); D['valle'].append(np.full(m.sum(), v, object)); D['test'].append(np.full(m.sum(), v != 'costruzione'))
        D['blk'].append(np.full(m.sum(), os.path.basename(f)[:-4], object))
    return {k: np.concatenate(v) for k, v in D.items()}


QUAD = ('pend', 'pend25', 'quota_bosco', 'z')
GRUPPI = {'quota': ['z'], 'pendenza': ['pend', 'pend_max', 'pend_std', 'pend25', 'pend50', 'fr_28_60', 't5_distacco'],
          'esposizione': ['esp_sin', 'esp_cos'], 'forma': ['curv_plan', 'curv_prof', 't5_canale', 't5_salto', 't5_piede', 't5_pendio_grande'],
          'posizione sul versante': ['tpi100', 'tpi500', 'sopra_1km', 'sotto_500m'], 'vento': [c for c in TFEAT if c.startswith('sx_')],
          'bosco WorldCover (terreno.py)': ['t5_bosco', 'quota_bosco'],
          'tipo di bosco (carta)': ['bo_sempreverde', 'bo_larice', 'bo_latifoglie', 'bo_arbusti', 'bo_fuori_carta', 'bo_sempreverde_fitto'],
          'densita del bosco (carta)': ['bo', 'bo_fitto', 'bo_rado', 'bo_molto_rado'],
          'bosco intorno e limite (carta)': ['bo_intorno', 'bo_arbusti_intorno', 'bo_sempreverde_fitto_intorno', 'quota_bosco_carta'],
          'tutta la carta del bosco': BFEAT, 'rugosita (DTM)': RUG, 'copertura (WorldCover)': WC, 'verde Sentinel-2': VFEAT, 'suolo (tutto)': SFEAT + VFEAT}     # per questi anche il quadrato: la probabilita' sale e poi scende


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
        '2 regressione logistica': make_pipeline(sq(MODELLO), StandardScaler(), LogisticRegression(max_iter=3000, class_weight='balanced', C=0.5)),
        '2+r con rugosita': make_pipeline(sq(MODELLO + RUG), StandardScaler(), LogisticRegression(max_iter=3000, class_weight='balanced', C=0.5)),
        '2+c con copertura WorldCover': make_pipeline(sq(MODELLO + WC), StandardScaler(), LogisticRegression(max_iter=3000, class_weight='balanced', C=0.5)),
        '2+v con verde Sentinel-2': make_pipeline(sq(MODELLO + VFEAT), StandardScaler(), LogisticRegression(max_iter=3000, class_weight='balanced', C=0.5)),
        '2+s con tutto il suolo': make_pipeline(sq(FEAT), StandardScaler(), LogisticRegression(max_iter=3000, class_weight='balanced', C=0.5)),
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
        if os.environ.get('RAPIDO') and not nome.startswith('2'): continue      # solo le varianti della logistica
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
    # cosa conta: perdita di AUC sulle valli tenute fuori mescolando un gruppo di dati per volta (logistica)
    y = np.nonzero(te & (lab <= 1))[0]
    y = rng.choice(y, min(len(y), 1_500_000), replace=False); Xt = X[y]; yt = lab[y] == 1
    print('\nCosa conta (perdita di AUC mescolando il gruppo; per il suolo nel modello con tutto il suolo):')
    for g, cols in GRUPPI.items():
        m = modelli['2 regressione logistica' if set(cols) <= set(MODELLO) else '2+s con tutto il suolo'][0]
        base = roc_auc_score(yt, m.predict_proba(Xt)[:, 1])
        Xp = Xt.copy(); perm = rng.permutation(len(Xp)); ix = [FEAT.index(c) for c in cols]; Xp[:, ix] = Xp[perm][:, ix]
        print(f'  {g:30s} {base - roc_auc_score(yt, m.predict_proba(Xp)[:, 1]):.3f}')
    m = modelli['2 regressione logistica'][0]
    lr = m.steps[-1][1]; nomi = MODELLO + [q + '^2' for q in MODELLO if q in QUAD]
    print('\nPesi del bosco nella logistica (dati standardizzati):')
    for k, c in zip(nomi, lr.coef_[0]):
        if k.startswith('bo') or 'bosco' in k: print(f'  {k:30s} {c:+.2f}')
    import pickle; pickle.dump({k: v[0] for k, v in modelli.items()}, open(os.path.join(W, 'modelli.pkl'), 'wb'))


# ---------------------------------------------------------------- distacco e arrivo stimati
# Distacco: regressione logistica (metodo 2) sulle celle con zona di distacco possibile di terreno.py (30-60 gradi, 400 m2):
# la fisica fa da filtro, la statistica sceglie fra le celle ripide quelle che somigliano alle valanghe vere.
# Tre livelli dalle soglie che sulle valli di costruzione ritrovano il 60, l'80 e il 90% delle valanghe.
# Arrivo: linea dell'energia (come terreno.py, runout) dalle celle di distacco di livello >= 2, su griglia 25 m, con gli
# angoli alfa misurati sulle valanghe vere delle valli di costruzione (territorio/valanghe_storico.py):
ALFA = {3: 30.6, 2: 26.6, 1: 21.9}          # frequente (mediana), raro (25-esimo percentile), eccezionale (5-esimo)
LIV_DIST = {3: 0.6, 2: 0.8, 1: 0.9}         # quota di valanghe ritrovate sulle valli di costruzione
# freno del bosco (pendenza in piu' della linea dell'energia nel bosco fitto sempreverde): tarato sulle valli di costruzione
FRENO = {k: float(v) for k, v in zip((3, 2, 1), os.environ.get('FRENO', '0,0,0').split(','))}


# Arrivo che dipende dal terreno (richiesta di Eli, 18 dic 2026: "quelle reali da scorrimento si estendono molto di piu' di
# quelle stimate, deve intuire il comportamento in base alla topografia"). Con un angolo solo per tutte (ALFA) l'errore
# sull'angolo era di 5,8 gradi; con il terreno del percorso (modello alfa-beta, come in Norvegia e in Svizzera) e' di 3,5:
#   alfa = a + b * beta + c * TPI + d * ln(L + 25 m)
#   beta: angolo dal distacco al punto dove, scendendo per la linea di massima pendenza, la pendenza va sotto 10 gradi
#   L: lunghezza in pianta fino a quel punto; TPI: quota meno la media entro 150 m, in media sul percorso (< 0 = canale)
# I tre livelli spostano l'angolo dei quantili degli scarti (50, 25, 5%), come prima frequente, raro, eccezionale.
ALFA_MIN, ALFA_MAX = 12.0, 42.0


def tpi150(Z):
    zf = np.where(np.isfinite(Z), Z, np.nanmean(Z)).astype(np.float32)
    k = 6; yy, xx = np.mgrid[-k:k + 1, -k:k + 1]; disk = (xx ** 2 + yy ** 2 <= k * k).astype(np.float32); disk /= disk.sum()
    return (zf - ndimage.convolve(zf, disk, mode='nearest')).astype(np.float32)


@numba.njit(cache=True)
def percorso(z, tpi, i, j, res):
    """linea di massima pendenza da (i, j) fino al punto beta (primo punto dove la pendenza dei 100 m successivi va sotto
    10 gradi): restituisce beta (gradi), L (m) e TPI medio del percorso"""
    Hh, Wd = z.shape
    di = np.array([-1, -1, -1, 0, 0, 1, 1, 1]); dj = np.array([-1, 0, 1, -1, 1, -1, 0, 1])
    dd = np.array([1.4142, 1., 1.4142, 1., 1., 1.4142, 1., 1.4142]) * res
    N = 1500
    pi = np.zeros(N, np.int64); pj = np.zeros(N, np.int64); L = np.zeros(N); n = 0
    pi[0] = i; pj[0] = j
    while n < N - 1:
        ci = pi[n]; cj = pj[n]; zc = z[ci, cj]; best = -1; gm = 0.
        for k in range(8):
            ii = ci + di[k]; jj = cj + dj[k]
            if ii < 0 or jj < 0 or ii >= Hh or jj >= Wd: continue
            zn = z[ii, jj]
            if zn != zn: continue
            g = (zc - zn) / dd[k]
            if g > gm: gm = g; best = k
        if best < 0: break
        n += 1; pi[n] = ci + di[best]; pj[n] = cj + dj[best]; L[n] = L[n - 1] + dd[best]
    t10 = math.tan(math.radians(10.))
    b = n
    for a in range(n + 1):
        e = a
        while e < n and L[e] - L[a] < 100.: e += 1
        if L[e] - L[a] < 50.: b = a; break
        if (z[pi[a], pj[a]] - z[pi[e], pj[e]]) / (L[e] - L[a]) < t10:
            b = a; break
    s = 0.
    for a in range(b + 1): s += tpi[pi[a], pj[a]]
    hb = z[pi[0], pj[0]] - z[pi[b], pj[b]]
    beta = math.degrees(math.atan2(hb, L[b])) if L[b] > 0 else np.nan
    return beta, L[b], s / (b + 1)


@numba.njit(cache=True)
def alfa_celle(z, tpi, rel, res, a0, a1, a2, a3, amin, amax):
    """angolo alfa (gradi, senza lo spostamento del livello) per ogni cella di distacco; 0 fuori dal distacco"""
    A = np.zeros(z.shape, np.float32)
    for i in range(z.shape[0]):
        for j in range(z.shape[1]):
            if rel[i, j] and z[i, j] == z[i, j]:
                beta, L, t = percorso(z, tpi, i, j, res)
                if beta != beta: continue
                A[i, j] = min(amax, max(amin, a0 + a1 * beta + a2 * t + a3 * math.log(L + 25.)))
    return A


@numba.njit(cache=True)
def linea_energia_var(z, order, T, res, freno, kf):
    """come linea_energia, ma ogni cella di distacco (T > 0) ha la sua tan(alfa), che segue la linea fin dove arriva"""
    H, Wd = z.shape
    E = np.full((H, Wd), -1e9, np.float32); Tc = np.zeros((H, Wd), np.float32)
    di = np.array([-1, -1, -1, 0, 0, 1, 1, 1]); dj = np.array([-1, 0, 1, -1, 1, -1, 0, 1])
    dd = np.array([1.4142, 1., 1.4142, 1., 1., 1.4142, 1., 1.4142]) * res
    g = np.zeros(8)
    for k in range(order.size):
        p = order[k]; i = p // Wd; j = p % Wd; zc = z[i, j]
        if T[i, j] > 0 and zc >= E[i, j]:
            E[i, j] = zc; Tc[i, j] = T[i, j]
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
                ii = i + di[n]; jj = j + dj[n]; v = e - dd[n] * (Tc[i, j] + kf * freno[ii, jj])
                if v > E[ii, jj]:
                    E[ii, jj] = v; Tc[ii, jj] = Tc[i, j]
    return E


def blocco_taratura(args):
    """le valanghe documentate che finiscono nel blocco: angolo alfa che serve dal loro distacco vero al loro punto piu' basso"""
    MAP, W, key = args
    gx, gy = map(int, key.split('_')); h = HALO_ARR // 5
    rr = ((np.arange(400) * 25 + 12.5) / 10).astype(int)
    big = np.zeros((1200, 1200), np.int32)                             # numeri delle valanghe nei 9 blocchi attorno, a 25 m
    for a in (-1, 0, 1):
        for b in (-1, 0, 1):
            q = os.path.join(VAL, 'v10', f'{gx + b}_{gy + a}.png')
            if os.path.exists(q):
                p = np.asarray(Image.open(q)).astype(np.int32)
                big[(a + 1) * 400:(a + 2) * 400, (b + 1) * 400:(b + 2) * 400] = (p[..., 1] * 256 + p[..., 2])[rr][:, rr]
    if not (big[400:800, 400:800] > 0).any():
        return []
    meta = json.load(open(os.path.join(VAL, 'valanghe.json'))); VV = meta['valanghe']
    Z = agg(mosaico(MAP, gx, gy, HALO_ARR)).astype(np.float32); tpi = tpi150(Z)
    ids = big[400 - h:800 + h, 400 - h:800 + h]; fr = np.zeros(Z.shape, np.float32)
    out = []
    for i in np.unique(ids[h:h + 400, h:h + 400]):
        if i == 0: continue
        r = VV[i - 1]
        if r[0] > 2 or r[-1] == 2: continue                           # documentate, con perimetro
        m = ids == i
        if m.sum() < 4: continue
        zz = np.where(m, Z, np.nan)
        if not np.isfinite(zz).any(): continue
        zmax, zmin = np.nanmax(zz), np.nanmin(zz); dz = zmax - zmin
        if dz < 50: continue
        ti, tj = np.unravel_index(np.nanargmin(zz), Z.shape)
        if not (h <= ti < h + 400 and h <= tj < h + 400): continue    # contata nel blocco del suo punto piu' basso
        si, sj = np.unravel_index(np.nanargmax(zz), Z.shape)
        rel = m & (Z >= zmax - max(0.3 * dz, 50))                      # come l'etichetta "distacco"
        R, Cc = np.nonzero(m)
        a0, a1 = max(0, R.min() - 40), min(Z.shape[0], R.max() + 41); b0, b1 = max(0, Cc.min() - 40), min(Z.shape[1], Cc.max() + 41)
        Zw = Z[a0:a1, b0:b1].copy(); ok = np.isfinite(Zw)
        order = np.argsort(-np.nan_to_num(Zw, nan=-1e9), axis=None).astype(np.int64); order = order[ok.ravel()[order]]
        rw = rel[a0:a1, b0:b1]; t_, u_ = ti - a0, tj - b0
        lo, hi = 0.05, 1.2                                             # tan alfa: ricerca binaria
        if linea_energia(Zw, order, rw, lo, 25.0, fr[a0:a1, b0:b1], 0.0)[t_, u_] < Zw[t_, u_]: continue
        for _ in range(14):
            mid = (lo + hi) / 2
            if linea_energia(Zw, order, rw, mid, 25.0, fr[a0:a1, b0:b1], 0.0)[t_, u_] >= Zw[t_, u_]: lo = mid
            else: hi = mid
        beta, L, t = percorso(Z, tpi, si, sj, 25.0)
        if beta != beta: continue
        out.append((int(i), key, math.degrees(math.atan(lo)), beta, L, t, int(r[C_MORF(meta)] or 0)))
    return out


def C_MORF(meta):
    return meta['campi'].index('morfologia')


def main_taratura(MAP, W):
    global OX, OY
    idx, OX, OY = griglia(MAP); V = json.load(open(os.path.join(W, 'valli.json')))
    import multiprocessing
    R = []
    with ProcessPoolExecutor(int(os.environ.get('JOBS', '4')), mp_context=multiprocessing.get_context('spawn'), initializer=_init, initargs=(OX, OY)) as ex:
        for o in ex.map(blocco_taratura, [(MAP, W, g['g']) for g in idx['groups']]):
            R += o
    al = np.array([x[2] for x in R]); X = np.array([[1, x[3], x[5], math.log(x[4] + 25)] for x in R])
    te = np.array([V.get(x[1]) != 'costruzione' for x in R]); tr = ~te
    w = np.linalg.lstsq(X[tr], al[tr], rcond=None)[0]
    res = al[tr] - X[tr] @ w; off = {lv: float(np.percentile(res, q)) for lv, q in ((3, 50), (2, 25), (1, 5))}
    rt = al[te] - X[te] @ w
    cost = {lv: float(np.percentile(al[tr], q)) for lv, q in ((3, 50), (2, 25), (1, 5))}
    ver = {'valanghe_costruzione': int(tr.sum()), 'valanghe_verifica': int(te.sum()),
           'errore_gradi_angolo_unico': round(float(al[te].std()), 2), 'errore_gradi_terreno': round(float(rt.std()), 2),
           'raggiunte_angolo_unico': {lv: round(float((al[te] >= cost[lv]).mean()), 3) for lv in cost},
           'raggiunte_terreno': {lv: round(float((rt >= off[lv]).mean()), 3) for lv in off}}
    forme = {}
    for f in sorted(set(x[6] for x in R)):
        mf = np.array([x[6] == f for x in R])[te]
        forme[f] = {'n': int(mf.sum()), 'angolo_unico': round(float((al[te][mf] >= cost[3]).mean()), 2), 'terreno': round(float((rt[mf] >= off[3]).mean()), 2)}
    ver['frequente_per_forma'] = forme
    J = {'coef': [float(v) for v in w], 'termini': ['1', 'beta', 'tpi', 'ln(L+25)'], 'spostamento': off, 'verifica': ver}
    json.dump(J, open(os.path.join(W, 'alfa_terreno.json'), 'w'), indent=1)
    np.save(os.path.join(W, 'taratura.npy'), np.array([(x[0], x[2], x[3], x[4], x[5], x[6], te[k]) for k, x in enumerate(R)]))
    print(json.dumps(J, indent=1))


def punteggio(W):
    import pickle, __main__
    __main__.scegli = scegli
    m = pickle.load(open(os.path.join(W, 'modelli.pkl'), 'rb'))['2 regressione logistica']
    D = carica(W); X, lab, rid, te = D['X'], D['lab'], D['rid'], D['test']; tr = ~te
    sc = np.where(X[:, FEAT.index('t5_distacco')] > 0, m.predict_proba(X)[:, 1], 0).astype(np.float32)
    thr = {k: soglia(sc[tr], lab[tr], rid[tr], q) for k, q in LIV_DIST.items()}
    return m, thr


@numba.njit(cache=True)
def linea_energia(z, order, rel, tana, res, freno, kf):
    """come terreno.py runout, con passo res: E >= z = raggiunto; nel bosco la linea scende di piu' (kf * freno per metro)"""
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
                ii = i + di[n]; jj = j + dj[n]; v = e - dd[n] * (tana + kf * freno[ii, jj])
                if v > E[ii, jj]:
                    E[ii, jj] = v
    return E


def blocco_stima(args):
    MAP, W, key, thr = args
    import pickle, __main__
    __main__.scegli = scegli
    m = pickle.load(open(os.path.join(W, 'modelli.pkl'), 'rb'))['2 regressione logistica']
    gx, gy = map(int, key.split('_')); h = HALO_ARR // 5
    dist = np.zeros((400 + 2 * h, 400 + 2 * h), np.uint8)
    for dx in (-1, 0, 1):                                              # distacco del blocco e dei vicini (per il bordo)
        for dy in (-1, 0, 1):
            f = os.path.join(W, 'celle', f'{gx + dx}_{gy + dy}.npz')
            if not os.path.exists(f):
                continue
            d = np.load(f); X = colonne(d)
            sc = np.where(X[:, FEAT.index('t5_distacco')] > 0, m.predict_proba(X)[:, 1], 0)
            lv = np.select([sc >= thr[3], sc >= thr[2], sc >= thr[1]], [3, 2, 1], 0).astype(np.uint8)
            r = d['r'].astype(int) + h + dy * 400; c = d['c'].astype(int) + h + dx * 400
            ok = (r >= 0) & (c >= 0) & (r < dist.shape[0]) & (c < dist.shape[1])
            dist[r[ok], c[ok]] = lv[ok]
    Z = agg(mosaico(MAP, gx, gy, HALO_ARR))
    fr = freno_bosco(bosco10(gx, gy, HALO_ARR // 2))
    order = np.argsort(-np.nan_to_num(Z, nan=-1e9), axis=None).astype(np.int64)
    order = order[np.isfinite(Z).ravel()[order]]
    arr = np.zeros(Z.shape, np.uint8)
    J = json.load(open(os.path.join(W, 'alfa_terreno.json'))); Z32 = Z.astype(np.float32)
    A0 = alfa_celle(Z32, tpi150(Z32), dist >= 2, 25.0, *J['coef'], ALFA_MIN, ALFA_MAX)   # angolo dal terreno di ogni distacco
    for lv in (1, 2, 3):                                               # 3 = frequente sopra 2 = raro sopra 1 = eccezionale
        T = np.where(A0 > 0, np.tan(np.radians(np.clip(A0 + J['spostamento'][str(lv)], ALFA_MIN, ALFA_MAX))), 0).astype(np.float32)
        E = linea_energia_var(Z32, order, T, 25.0, fr, FRENO[lv])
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
    json.dump({'soglie': thr, 'alfa_terreno': json.load(open(os.path.join(W, 'alfa_terreno.json'))), 'livelli_distacco': LIV_DIST, 'freno_bosco': FRENO}, open(os.path.join(W, 'stima', 'parametri.json'), 'w'))
    import multiprocessing                                             # spawn: con fork i figli si bloccano sui thread di numpy
    with ProcessPoolExecutor(int(os.environ.get('JOBS', '4')), mp_context=multiprocessing.get_context('spawn'), initializer=_init, initargs=(OX, OY)) as ex:
        for k in ex.map(blocco_stima, [(MAP, W, g['g'], thr) for g in idx['groups']]):
            pass
    verifica_arrivo(MAP, W, True)
    verifica_arrivo(MAP, W)


def verifica_arrivo(MAP, W, costruzione=False):
    """valli tenute fuori (o di costruzione, per tarare il freno del bosco): arresti veri raggiunti, terreno segnato"""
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
        if not os.path.exists(pv) or (V.get(k) == 'costruzione') != costruzione: continue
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
        if (V.get(k) == 'costruzione') != costruzione: continue
        pv = os.path.join(VAL, 'v10', k + '.png')
        anyv = np.zeros((400, 400), bool)
        if os.path.exists(pv):
            p = np.asarray(Image.open(pv)); ids5 = np.repeat(np.repeat((p[..., 1].astype(int) * 256 + p[..., 2]) > 0, 2, 0), 2, 1)
            anyv = ndimage.binary_dilation(agg(ids5.astype(np.float32), fun='max') > 0, iterations=2)
        v = s_['z'] > 0; ntot += (v & ~anyv).sum()
        for L in (1, 2, 3): fuori[L] += ((s_['arr'] >= L) & v & ~anyv).sum()
    print(f"\nARRIVO (freno del bosco {FRENO}), valli {'di costruzione' if costruzione else 'tenute fuori'}: {res['n']} valanghe documentate (distacco stimato dentro il perimetro: {res['trovata'] / res['n'] * 100:.0f}%)")
    for L, nm in ((3, 'frequente (alfa 30,6)'), (2, 'raro (alfa 26,6)'), (1, 'eccezionale (alfa 21,9)')):
        print(f"  arresto vero raggiunto (entro 50 m) dall'arrivo {nm:24s} {res['raggiunto'][L] / res['n'] * 100:4.0f}%   terreno fuori dai perimetri segnato: {fuori[L] / ntot * 100:4.1f}%")


def main_confini(W):
    """celle d'arrivo discordanti fra blocchi vicini (ultima colonna/riga di uno e prima dell'altro) e, per confronto, fra due
    colonne/righe vicine dentro i blocchi: se il bordo e' troppo stretto l'arrivo si interrompe al confine"""
    S = {os.path.basename(f)[:-4]: np.load(f)['arr'] for f in glob.glob(os.path.join(W, 'stima', '*.npz'))}
    co = [0, 0]; ci = [0, 0]
    def conta(a, b, acc):
        m = (a > 0) | (b > 0); acc[0] += int((a[m] != b[m]).sum()); acc[1] += int(m.sum())
    for k, A in S.items():
        gx, gy = map(int, k.split('_'))
        if f'{gx + 1}_{gy}' in S: conta(A[:, -1], S[f'{gx + 1}_{gy}'][:, 0], co)    # vicino a est
        if f'{gx}_{gy + 1}' in S: conta(A[-1, :], S[f'{gx}_{gy + 1}'][0, :], co)    # vicino a sud
        conta(A[:, 199], A[:, 200], ci); conta(A[199, :], A[200, :], ci)
    print(f"celle d'arrivo discordanti: al confine fra blocchi {co[0] / co[1] * 100:.1f}% (di {co[1]:,}), fra due colonne interne {ci[0] / ci[1] * 100:.1f}% (di {ci[1]:,})")


def _init(ox, oy):
    global OX, OY
    OX, OY = ox, oy


if __name__ == '__main__':
    if sys.argv[1] == 'celle':
        main_celle(*sys.argv[2:6])
    elif sys.argv[1] == 'taratura':
        main_taratura(sys.argv[2], sys.argv[3])
    elif sys.argv[1] == 'arrivo':
        main_arrivo(sys.argv[2], sys.argv[3])
    elif sys.argv[1] == 'confini':
        main_confini(sys.argv[2])
    elif sys.argv[1] == 'verde':
        main_verde(sys.argv[2], sys.argv[3], sys.argv[4])
    elif sys.argv[1] == 'suolo':
        main_suolo(sys.argv[2], sys.argv[3])
    elif sys.argv[1] == 'bosco':
        main_bosco(sys.argv[2])
    elif sys.argv[1] == 'mappa':
        main_mappa(sys.argv[2])
    elif sys.argv[1] == 'verifica':
        main_verifica(sys.argv[2])
