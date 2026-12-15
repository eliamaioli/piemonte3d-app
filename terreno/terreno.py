"""Fase 2 del rischio valanghe: strati fissi del terreno, per ogni blocco 10 km del DTM 5 m (stessa griglia di g5/).

Uso:  python3 terreno.py <cartella g5> <cartella di uscita> [blocco ...]
      variabile BOSCO: cartella di uscita di bosco.py (cat/, dens/, luce/, alt/); se manca si usa ESA WorldCover.

Ingresso: g5/<gx>_<gy>.png (altezza = (R*256+G)/2 m, 0 = vuoto) e g5/index.json, come nella mappa 3D.
Uscita, per ogni blocco:
  t5/<g>.png    2001x2001, 5 m
    R = pendenza in gradi (0-90), calcolata sul DTM lisciato a ~10 m (Tremper: media su tratti di 10 m); 255 = vuoto
    G = bit:  1 zona di distacco possibile (30-60 gradi, almeno 400 m2 contigui)
              2 raggiunto da una valanga che parte da sopra (linea dell'energia, angolo ALPHA; sorgenti fuori dal bosco)
              4 vicino a una zona di distacco (entro 30 m) senza esserlo: terreno "connesso"
              8 trappola: canale o avvallamento nella traiettoria (deposito profondo)
             16 trappola: piede del pendio, cambio brusco di pendenza nella traiettoria
             32 salto di roccia (>50 gradi) a valle entro 150 m lungo la massima pendenza
             64 bosco che protegge: chiome >= 55% (foto 2010 + altezze Meta/WRI) e bosco della carta forestale 2016,
                arbusteti esclusi. Senza i dati del bosco: alberi di ESA WorldCover 2021
            128 pendio grande: dal punto al fondo del pendio (dove scende sotto 20 gradi) piu' di 100 m di dislivello
    B = classe del terreno (Tremper, fig. 2-18): 0 normalmente sicuro, 1 medio, 2 pericoloso, 3 molto pericoloso
        (pericoloso + conseguenze pessime); 255 = vuoto
  bosco/<g>.png 2001x2001, 5 m, grigio = tipo*50 + copertura chiome/2 (0-49, cioe' 0-98%; 50*tipo+49 = sconosciuta)
                tipo: 0 niente, 1 sempreverde (abete, peccio, pini), 2 larice/cembro e rimboschimenti,
                      3 latifoglie, 4 arbusteti (ontano verde, arbusteti montani), 5 alberi fuori dalla carta forestale
  sx/<g>.png    400x400, 25 m, RGBA x2 righe: indice di Winstral Sx (gradi + 100) per vento da N, NE, E, SE (prima meta')
                e S, SW, W, NW (seconda meta'): immagine 400x800. Sx > 0 = riparato (accumulo), < 0 = esposto (erosione).
Soglie da: Cresta (30 gradi), Tremper (34-45, 39, 10 m, 15 m di dislivello "conseguenze sicure"). ALPHA e i 400 m2 sono
scelte nostre, da verificare.
"""
import json, os, sys, math
import numpy as np
from PIL import Image
from scipy import ndimage
import numba

RES = 5.0
N = 2001
HALO = 300                      # 1,5 km di bordo dai blocchi vicini
ALPHA = 25.0                    # angolo della linea dell'energia per la traiettoria (scelta nostra)
REL_MIN, REL_MAX = 30.0, 60.0   # pendenza delle zone di distacco
REL_AREA = 400.0                # m2 minimi di zona di distacco contigua
NEAR = 30.0                     # m: terreno connesso
CLIFF = 50.0                    # gradi: salto di roccia
CLIFF_DIST = 150.0              # m lungo la massima pendenza
BIG_DROP = 100.0                # m di dislivello della zona di distacco = pendio grande
SAFE_DROP = 15.0                # m (Tremper): pendio piccolo con conseguenze sicure

src, out = sys.argv[1], sys.argv[2]
idx = json.load(open(os.path.join(src, 'index.json')))
X0 = min(g['x0'] for g in idx['groups']); Y0 = max(g['y0'] for g in idx['groups'])
have = {g['g']: g for g in idx['groups']}


def load(g):
    f = os.path.join(src, g + '.png')
    if g not in have or not os.path.exists(f):
        return None
    a = np.asarray(Image.open(f).convert('RGB')).astype(np.float32)
    z = (a[..., 0] * 256 + a[..., 1]) / 2
    z[z <= 0] = np.nan
    return z


BOSCO = os.environ.get('BOSCO')
# categorie della carta forestale (codici di bosco.py) -> tipo
GROUP = {'AB': 1, 'PE': 1, 'PS': 1, 'PN': 1, 'LC': 2, 'RI': 2, 'OV': 4, 'AS': 4}
CATS = ['FA', 'CA', 'LC', 'BS', 'AF', 'OV', 'QV', 'AB', 'PS', 'PE', 'QR', 'OS', 'RB', 'PN', 'AN', 'SP', 'AS', 'RI']
LUT = np.array([0] + [GROUP.get(c, 3) for c in CATS] + [0] * (255 - len(CATS)), np.uint8)
DENSE = 55                      # % di chiome: bosco fitto (Tremper/Cresta: ancora la neve). 55 scelto da Eli sui ritagli
RADO_FOTO = 45                  # se la foto (leggibile) vede meno di cosi', l'altezza non porta la cella oltre il rado
DARK = 45                       # luminosita' media sotto cui la foto non e' leggibile
TREES = 20                      # % di chiome: alberi radi fuori dalla carta


def raw_cat(g):
    """categoria della carta forestale + layer Copertura10 (boschi < 20% per la Regione, aggiunto il 15 dic 2026)"""
    f = os.path.join(BOSCO, 'cat', g + '.png')
    if not os.path.exists(f):
        return None
    k = np.asarray(Image.open(f)); f10 = os.path.join(BOSCO, 'cat10', g + '.png')
    return np.where(k > 0, k, np.asarray(Image.open(f10))) if os.path.exists(f10) else k


def load_cat(g):
    k = raw_cat(g)
    return LUT[k].astype(np.float32) if k is not None else None


def load_dens(g):
    """copertura combinata (14 dic 2026, provata da Eli su 30 ritagli a caso): il massimo tra chiome dalla foto 2010 e
    % di alberi >= 5 m della carta Meta/WRI; dove la foto e' leggibile e vede bosco rado (< 45%) l'altezza non porta oltre
    il rado. Fuori dalla carta forestale il valore resta ma non protegge (vedi block)."""
    f = os.path.join(BOSCO, 'dens', g + '.png')
    if not os.path.exists(f):
        return None
    o = np.asarray(Image.open(f)).astype(np.float32)
    fa, fl = os.path.join(BOSCO, 'alt', g + '.png'), os.path.join(BOSCO, 'luce', g + '.png')
    if os.path.exists(fa) and os.path.exists(fl):
        c = np.asarray(Image.open(fa)).astype(np.float32); lu = np.asarray(Image.open(fl)).astype(np.float32)
        oo = np.where(o == 255, 0, o)
        d = np.maximum(oo, c)
        readable = (o != 255) & (lu >= DARK) & (lu != 255)
        d = np.where(readable & (oo < RADO_FOTO) & (c > oo), np.minimum(d, DENSE - 1), d)
        k = raw_cat(g)                                       # l'altezza vale solo nel bosco della carta forestale
        if k is not None:
            k = k[:2000, :2000] > 0
            inc = k.reshape(400, 5, 400, 5).mean(axis=(1, 3)) >= 0.5
            d = np.where(inc, d, np.where(o == 255, -1, o))
    else:
        d = np.where(o == 255, -1, o)
    d = np.repeat(np.repeat(d, 5, 0), 5, 1)
    return np.pad(d, ((0, 1), (0, 1)), mode='edge')


def mosaic(gx, gy, load=load):
    """blocco con HALO pixel dei vicini (i blocchi si sovrappongono di 1 pixel: passo 2000)"""
    M = np.full((N + 2 * HALO, N + 2 * HALO), np.nan, np.float32)
    for dy in (-1, 0, 1):
        for dx in (-1, 0, 1):
            z = load(f'{gx + dx}_{gy + dy}')
            if z is None:
                continue
            ox, oy = HALO + dx * 2000, HALO + dy * 2000      # posizione del blocco vicino nel mosaico
            x0, y0 = max(0, ox), max(0, oy)
            x1, y1 = min(M.shape[1], ox + N), min(M.shape[0], oy + N)
            if x1 <= x0 or y1 <= y0:
                continue
            sub = z[y0 - oy:y1 - oy, x0 - ox:x1 - ox]
            blk = M[y0:y1, x0:x1]
            M[y0:y1, x0:x1] = np.where(np.isnan(blk), sub, blk)
    return M


def slope_aspect(z):
    p = np.pad(z, 1, mode='edge')
    c = lambda dy, dx: p[1 + dy:p.shape[0] - 1 + dy, 1 + dx:p.shape[1] - 1 + dx]
    dzdx = ((c(-1, 1) + 2 * c(0, 1) + c(1, 1)) - (c(-1, -1) + 2 * c(0, -1) + c(1, -1))) / (8 * RES)
    dzdy = ((c(1, -1) + 2 * c(1, 0) + c(1, 1)) - (c(-1, -1) + 2 * c(-1, 0) + c(-1, 1))) / (8 * RES)  # verso sud
    return np.degrees(np.arctan(np.hypot(dzdx, dzdy)))


@numba.njit(cache=True)
def runout(z, order, rel, tana):
    """linea dell'energia: parte da z nelle zone di distacco, scende sui vicini piu' bassi (quelli con pendenza
    >= 0,7 della massima, per non allargarsi a ventaglio) perdendo dist*tan(alpha). Raggiunto se E >= z."""
    H, W = z.shape
    E = np.full((H, W), -1e9, np.float32)
    di = np.array([-1, -1, -1, 0, 0, 1, 1, 1]); dj = np.array([-1, 0, 1, -1, 1, -1, 0, 1])
    dd = np.array([1.4142, 1., 1.4142, 1., 1., 1.4142, 1., 1.4142]) * 5.0
    g = np.zeros(8)
    for k in range(order.size):
        p = order[k]; i = p // W; j = p % W
        zc = z[i, j]
        if rel[i, j]:
            E[i, j] = max(E[i, j], zc)
        e = E[i, j]
        if e < zc:
            continue
        gm = 0.0
        for n in range(8):
            ii = i + di[n]; jj = j + dj[n]; g[n] = 0.0
            if ii < 0 or jj < 0 or ii >= H or jj >= W:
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
                ii = i + di[n]; jj = j + dj[n]
                v = e - dd[n] * tana
                if v > E[ii, jj]:
                    E[ii, jj] = v
    return E


@numba.njit(cache=True)
def cliff_below(z, s, thr, maxd):
    """True se seguendo la massima pendenza entro maxd metri si incontra pendenza > thr"""
    H, W = z.shape
    out = np.zeros((H, W), np.bool_)
    di = np.array([-1, -1, -1, 0, 0, 1, 1, 1]); dj = np.array([-1, 0, 1, -1, 1, -1, 0, 1])
    dd = np.array([1.4142, 1., 1.4142, 1., 1., 1.4142, 1., 1.4142]) * 5.0
    for i0 in range(H):
        for j0 in range(W):
            if z[i0, j0] != z[i0, j0]:
                continue
            i = i0; j = j0; d = 0.0
            while d <= maxd:
                if s[i, j] > thr:
                    out[i0, j0] = True; break
                best = 0.0; bn = -1
                for n in range(8):
                    ii = i + di[n]; jj = j + dj[n]
                    if ii < 0 or jj < 0 or ii >= H or jj >= W:
                        continue
                    zn = z[ii, jj]
                    if zn != zn:
                        continue
                    gr = (z[i, j] - zn) / dd[n]
                    if gr > best:
                        best = gr; bn = n
                if bn < 0:
                    break
                d += dd[bn]; i += di[bn]; j += dj[bn]
    return out


@numba.njit(cache=True)
def fall_height(z, s, stop, maxd):
    """dislivello dal punto fino a dove la massima pendenza scende sotto 'stop' gradi (fondo del pendio)"""
    H, W = z.shape
    out = np.zeros((H, W), np.float32)
    di = np.array([-1, -1, -1, 0, 0, 1, 1, 1]); dj = np.array([-1, 0, 1, -1, 1, -1, 0, 1])
    dd = np.array([1.4142, 1., 1.4142, 1., 1., 1.4142, 1., 1.4142]) * 5.0
    for i0 in range(H):
        for j0 in range(W):
            if z[i0, j0] != z[i0, j0] or s[i0, j0] < stop:
                continue
            i = i0; j = j0; d = 0.0
            while d <= maxd and s[i, j] >= stop:
                best = 0.0; bn = -1
                for n in range(8):
                    ii = i + di[n]; jj = j + dj[n]
                    if ii < 0 or jj < 0 or ii >= H or jj >= W:
                        continue
                    zn = z[ii, jj]
                    if zn != zn:
                        continue
                    gr = (z[i, j] - zn) / dd[n]
                    if gr > best:
                        best = gr; bn = n
                if bn < 0:
                    break
                d += dd[bn]; i += di[bn]; j += dj[bn]
            out[i0, j0] = z[i0, j0] - z[i, j]
    return out


def sx25(z5):
    """Sx di Winstral su DTM 25 m, 8 direzioni di provenienza, dmax 300 m, settore 30 gradi (5 raggi)"""
    h = (z5.shape[0] // 5) * 5
    Z = np.nanmean(z5[:h, :h].reshape(h // 5, 5, h // 5, 5), axis=(1, 3))
    res = 25.0; Hh, Ww = Z.shape; outs = []
    for az in range(0, 360, 45):
        acc = np.zeros(Z.shape, np.float32)
        for a in np.linspace(az - 15, az + 15, 5):
            dx, dy = math.sin(math.radians(a)), math.cos(math.radians(a))
            best = np.full(Z.shape, -90.0, np.float32)
            for d in np.arange(res, 301, res):
                i0, j0 = int(round(-dy * d / res)), int(round(dx * d / res))
                sh = np.full(Z.shape, np.nan, np.float32)
                ys = slice(max(0, -i0), min(Hh, Hh - i0)); xs = slice(max(0, -j0), min(Ww, Ww - j0))
                yd = slice(max(0, i0), min(Hh, Hh + i0)); xd = slice(max(0, j0), min(Ww, Ww + j0))
                sh[ys, xs] = Z[yd, xd]
                best = np.fmax(best, np.nan_to_num(np.degrees(np.arctan((sh - Z) / d)), nan=-90))
            acc += best
        outs.append(acc / 5)
    return np.stack(outs)


def forest(gx, gy, n=N, h=0):
    """alberi da ESA WorldCover 2021 (10 m, CC BY 4.0) sulla griglia 5 m del blocco (+ h pixel di bordo)"""
    import rasterio
    from rasterio.warp import reproject, Resampling, transform_bounds
    from rasterio.transform import from_origin
    from rasterio.windows import from_bounds
    bx0, by1 = X0 + gx * 10000 - h * RES, Y0 - gy * 10000 + h * RES
    T = from_origin(bx0 - RES / 2, by1 + RES / 2, RES, RES)
    o = np.zeros((n, n), np.uint8)
    ext = n * RES
    lb = transform_bounds('EPSG:32632', 'EPSG:4326', bx0 - 50, by1 - ext - 50, bx0 + ext + 50, by1 + 50)
    for t, (lo0, la0) in (('N42E006', (6, 42)), ('N45E006', (6, 45)), ('N42E009', (9, 42)), ('N45E009', (9, 45))):
        if lb[2] < lo0 or lb[0] > lo0 + 3 or lb[3] < la0 or lb[1] > la0 + 3:
            continue
        u = f'https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/ESA_WorldCover_10m_2021_v200_{t}_Map.tif'
        with rasterio.open(u) as s:
            w = from_bounds(*lb, s.transform).round_offsets().round_lengths()
            a = s.read(1, window=w, boundless=True, fill_value=0)
            dst = np.zeros((n, n), np.uint8)
            reproject((a == 10).astype(np.uint8) + (a > 0).astype(np.uint8), dst, src_transform=s.window_transform(w), src_crs=s.crs,
                      dst_transform=T, dst_crs='EPSG:32632', resampling=Resampling.nearest)
            o = np.maximum(o, dst)
    return o == 2


def block(g):
    gx, gy = map(int, g.split('_'))
    M = mosaic(gx, gy)
    valid = np.isfinite(M)
    zf = np.where(valid, M, np.nanmean(M) if valid.any() else 0)
    zs = ndimage.uniform_filter(zf, 3)                       # ~ media su 15 m
    s = slope_aspect(zs).astype(np.float32); s[~valid] = np.nan
    rel0 = (s >= REL_MIN) & (s <= REL_MAX)
    lab, nl = ndimage.label(rel0, structure=np.ones((3, 3)))
    area = np.bincount(lab.ravel()) * RES * RES
    rel = rel0 & (area[lab] >= REL_AREA)
    zz = np.where(valid, M, np.nan).astype(np.float32)
    order = np.argsort(-np.nan_to_num(zz, nan=-1e9), axis=None).astype(np.int64)
    order = order[valid.ravel()[order]]
    if BOSCO:
        typ = np.nan_to_num(mosaic(gx, gy, load_cat), nan=0).astype(np.uint8)
        den = np.nan_to_num(mosaic(gx, gy, load_dens), nan=-1)
        typ[(typ == 0) & (den >= TREES)] = 5
        fom = (typ >= 1) & (typ <= 3) & (den >= DENSE)      # arbusteti e alberi fuori carta non bloccano i distacchi
        protect = fom                                        # bosco fitto (sempreverde, larice, latifoglie): una tacca in meno (Eli, 14 dic)
    else:
        typ = den = None
        fom = forest(gx, gy, M.shape[0], HALO); protect = fom
    drop = fall_height(zz, np.nan_to_num(s), 20.0, 3000.0)
    E = runout(zz, order, rel & ~fom, math.tan(math.radians(ALPHA)))   # nel bosco niente distacchi che scendono
    reach = (E >= zz) & valid & ~rel
    near = (ndimage.distance_transform_edt(~rel) * RES <= NEAR) & ~rel & valid
    tpi = zf - ndimage.uniform_filter(zf, 11)                # 55 m
    gully = reach & (tpi < -2.0)
    foot = reach & (s < 20) & (ndimage.maximum_filter(np.where(rel, 1, 0), 21) > 0)   # entro 50 m da un pendio ripido
    cl = cliff_below(zz, np.nan_to_num(s), CLIFF, CLIFF_DIST) & (rel | reach)
    c = slice(HALO, HALO + N)
    fo = fom[c, c]; pr = protect[c, c]
    bits = (rel * 1 | reach * 2 | near * 4 | gully * 8 | foot * 16 | cl * 32 | ((rel | reach) & (drop > BIG_DROP)) * 128)[c, c]
    bits = bits.astype(np.uint8) | (fo * 64).astype(np.uint8)
    S = s[c, c]; V = valid[c, c]; dr = drop[c, c]
    R = np.where(V, np.clip(np.round(np.nan_to_num(S)), 0, 90), 255).astype(np.uint8)
    # classe Tremper: probabilita' (pendenza, terreno connesso) x conseguenze
    steep = (S >= 34) & (S <= 45); mid = ((S >= 30) & (S < 34)) | (S > 45)
    conn = (bits & 6) > 0
    bad = (bits & (8 | 16 | 32 | 128)) > 0
    small = ((bits & 1) > 0) & (dr < SAFE_DROP) & ~bad
    cls = np.zeros(S.shape, np.uint8)
    cls[mid | conn] = 1
    cls[steep] = 2
    cls[(steep | (conn & bad)) & bad] = 3
    cls[(small > 0) & (cls >= 2)] = 1                         # pendio piccolo senza trappole
    cls = np.where(pr & (cls > 0), cls - 1, cls).astype(np.uint8)   # bosco fitto: una tacca in meno
    B = np.where(V, cls, 255).astype(np.uint8)
    os.makedirs(os.path.join(out, 't5'), exist_ok=True); os.makedirs(os.path.join(out, 'sx'), exist_ok=True)
    if typ is not None:
        os.makedirs(os.path.join(out, 'bosco'), exist_ok=True)
        dd = den[c, c]; q = np.where(dd < 0, 49, np.clip(np.round(dd / 2), 0, 49))
        Image.fromarray((typ[c, c].astype(np.int32) * 50 + q).astype(np.uint8)).save(os.path.join(out, 'bosco', g + '.png'), optimize=True)
    Image.fromarray(np.dstack([R, bits, B])).save(os.path.join(out, 't5', g + '.png'), optimize=True)
    SX = sx25(np.where(valid, M, np.nan)[c, c])[:, :400, :400]
    q = np.clip(np.round(np.nan_to_num(SX, nan=-100) + 100), 0, 255).astype(np.uint8)
    img = np.concatenate([np.dstack(q[:4]), np.dstack(q[4:])], axis=0)
    Image.fromarray(img, 'RGBA').save(os.path.join(out, 'sx', g + '.png'), optimize=True)
    return g, int(V.sum()), int(((bits & 1) > 0).sum()), int(((bits & 2) > 0).sum())


if __name__ == '__main__':
    todo = sys.argv[3:] or sorted(have)
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(int(os.environ.get('JOBS', '3'))) as ex:
        for r in ex.map(block, todo):
            print(*r, flush=True)
