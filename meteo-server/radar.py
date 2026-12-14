"""Neve bagnata dal radar Sentinel-1 (Copernicus, immagini GRD grezze dal bucket AWS sentinel-s1-l1c, accesso anonimo).

Per ogni passaggio recente sul Piemonte (4 orbite: discendenti all'alba ~06:35, ascendenti la sera ~18:25 ora italiana):
1. calibrazione sigma0 VV e VH (tabelle ESA del prodotto) letta dalla panoramica 8x (~80 m, 64 "look": poco rumore);
2. geocodifica inversa con il DEM Copernicus GLO-30 (AWS): per ogni cella da 100 m il tempo a Doppler zero sull'orbita,
   la distanza obliqua e la conversione in ground range danno riga e colonna nell'immagine (verificata sui punti di controllo
   del prodotto: < 0,2 righe e ~2 colonne; Lago Maggiore e isole al posto giusto);
3. angolo d'incidenza locale: si scartano ombra e layover (fuori 15-75 gradi) e i boschi (ESA WorldCover);
4. metodo di Nagler et al. (2016): rapporto con la mediana dei passaggi d'autunno della stessa orbita (senza neve bagnata),
   VH pesato di piu' dove l'incidenza e' bassa; sotto -2 dB = neve bagnata;
5. anche il terreno gelato sotto la neve asciutta scurisce il radar: vale solo dove l'aria all'ora del passaggio e' sopra
   -2 gradi o lo e' stata sopra 0 nelle 6 ore prima, dai 277 termometri ARPA Piemonte (profilo con la quota con inversione
   + scarti delle stazioni vicine; errore medio 1,3-2 gradi lasciando fuori una stazione alla volta).
La neve asciutta e' quasi trasparente per il radar: si vede solo quella bagnata (con acqua liquida).

Scrive out/neve/w.png (griglia UTM 100 m come s.png): 0 = non visto, 1 = visto senza neve bagnata, 2 = neve bagnata
(per ogni cella vale il passaggio piu' recente degli ultimi 4 giorni) e out/neve/radar.json (passaggi usati).
Cache (riferimenti d'autunno e DEM) in meteo-server/cache/, conservata fra le corse da actions/cache."""
import concurrent.futures, datetime, json, os, re, sys, time, urllib.request, xml.etree.ElementTree as ET
import numpy as np
from PIL import Image

OUT = sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith('--') else 'out'
FORCE = '--force' in sys.argv
D = os.path.join(OUT, 'neve')
HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, 'cache')
B = 'https://sentinel-s1-l1c.s3.eu-central-1.amazonaws.com/'
X0, Y0, RES, W, H = 313250, 5146100, 100, 2038, 2670
LON0, LON1, LAT0, LAT1 = 6.6, 9.3, 44.0, 46.5
DAYS = 4                   # passes older than this are not used
OV, FAC = 2, 8             # overview level 2 = 8x8 pixels (~80 m)
GEOID = 48.0
THR = -2.0
C = 299792458.0
A_WGS, F_WGS = 6378137.0, 1 / 298.257223563
E2 = F_WGS * (2 - F_WGS)


def get(u, tries=4):
    for a in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(u, headers={'User-Agent': 'piemonte3d-meteo'}), timeout=60) as r:   # ARPA stalls requests without a User-Agent
                return r.read()
        except Exception:
            if a == tries - 1:
                raise
            time.sleep(4 * (a + 1))


def t2s(s):
    return datetime.datetime.fromisoformat(s).replace(tzinfo=datetime.timezone.utc).timestamp()


def llh2ecef(lat, lon, h):
    la, lo = np.radians(lat), np.radians(lon)
    N = A_WGS / np.sqrt(1 - E2 * np.sin(la) ** 2)
    return np.stack([(N + h) * np.cos(la) * np.cos(lo), (N + h) * np.cos(la) * np.sin(lo), (N * (1 - E2) + h) * np.sin(la)], -1)


class Swath:
    def __init__(s, prefix, pol):
        fl = lambda e, t: float(e.find(t).text)
        r = ET.fromstring(get(B + prefix + f'annotation/iw-{pol}.xml'))
        s.t0 = t2s(r.find('.//productFirstLineUtcTime').text)
        s.dt = float(r.find('.//azimuthTimeInterval').text)
        s.drg = float(r.find('.//rangePixelSpacing').text)
        s.ns = int(r.find('.//numberOfSamples').text); s.nl = int(r.find('.//numberOfLines').text)
        ob = r.findall('.//orbitList/orbit')
        ot = np.array([t2s(o.find('time').text) for o in ob]); op = np.array([[fl(o, f'position/{k}') for k in 'xyz'] for o in ob])
        s.tm = ot.mean(); tt = (ot - s.tm) / 100.0
        s.pp = [np.polyfit(tt, op[:, k], 7) for k in range(3)]
        s.pv = [np.polyder(p) for p in s.pp]; s.pa = [np.polyder(p, 2) for p in s.pp]
        cc = r.findall('.//coordinateConversionList/coordinateConversion')
        s.cct = np.array([t2s(c.find('azimuthTime').text) for c in cc]); s.sr0 = np.array([fl(c, 'sr0') for c in cc])
        s.srgr = np.array([[float(v) for v in c.find('srgrCoefficients').text.split()] for c in cc])
        cal = ET.fromstring(get(B + prefix + f'annotation/calibration/calibration-iw-{pol}.xml'))
        vs = cal.findall('.//calibrationVector')
        s.cl = np.array([int(v.find('line').text) for v in vs]); s.cp = np.array([int(x) for x in vs[0].find('pixel').text.split()])
        s.cs = np.array([[float(x) for x in v.find('sigmaNought').text.split()] for v in vs])

    def orb(s, t, k):
        tt = (t - s.tm) / 100.0; P = (s.pp, s.pv, s.pa)[k]; sc = (1.0, 0.01, 1e-4)[k]
        return np.stack([np.polyval(P[i], tt) * sc for i in range(3)], -1)

    def geocode(s, X):
        t = np.full(X.shape[:-1], s.t0 + s.nl * s.dt / 2)
        for _ in range(8):
            S = s.orb(t, 0); V = s.orb(t, 1); A = s.orb(t, 2); d = X - S
            t = t - (d * V).sum(-1) / (-(V * V).sum(-1) + (d * A).sum(-1))
        S = s.orb(t, 0); R = np.linalg.norm(X - S, axis=-1)
        k = np.clip(np.searchsorted(s.cct, t) - 1, 0, len(s.cct) - 2)
        w = np.clip((t - s.cct[k]) / (s.cct[k + 1] - s.cct[k]), 0, 1)
        def gr(i):
            x = R - s.sr0[i]; o = np.zeros_like(R)
            for c in range(s.srgr.shape[1] - 1, -1, -1):
                o = o * x + s.srgr[i, c]
            return o
        return (t - s.t0) / s.dt, (gr(k) * (1 - w) + gr(k + 1) * w) / s.drg, R, S

    def lut(s, line, pix):
        li = np.interp(line, s.cl, np.arange(len(s.cl))); pi = np.interp(pix, s.cp, np.arange(len(s.cp)))
        i0 = np.clip(np.floor(li).astype(int), 0, len(s.cl) - 2); j0 = np.clip(np.floor(pi).astype(int), 0, len(s.cp) - 2)
        a = li - i0; b = pi - j0
        return s.cs[i0, j0] * (1 - a) * (1 - b) + s.cs[i0 + 1, j0] * a * (1 - b) + s.cs[i0, j0 + 1] * (1 - a) * b + s.cs[i0 + 1, j0 + 1] * a * b


# ---------- terrain (Copernicus DEM GLO-30 -> 100 m grid), cached
def dem():
    fn = os.path.join(CACHE, 'dem100.npy')
    if os.path.exists(fn):
        return np.load(fn)
    import rasterio
    from rasterio.warp import reproject, Resampling
    from rasterio.transform import from_origin
    Z = np.full((H, W), np.nan, np.float32)
    for la in (43, 44, 45, 46):
        for lo in (6, 7, 8, 9):
            n = f'Copernicus_DSM_COG_10_N{la:02d}_00_E{lo:03d}_00_DEM'
            try:
                with rasterio.open(f'https://copernicus-dem-30m.s3.amazonaws.com/{n}/{n}.tif') as s:
                    o = np.full((H, W), np.nan, np.float32)
                    reproject(s.read(1).astype(np.float32), o, src_transform=s.transform, src_crs=s.crs,
                              dst_transform=from_origin(X0, Y0, RES, RES), dst_crs='EPSG:32632', resampling=Resampling.average, dst_nodata=np.nan)
                    m = np.isfinite(o); Z[m] = o[m]
            except Exception as e:
                print('  dem', n, e)
    os.makedirs(CACHE, exist_ok=True); np.save(fn, Z)
    return Z


class Terrain:
    def __init__(s):
        from pyproj import Transformer
        s.Z = dem().astype(np.float64)
        x = X0 + RES * (np.arange(W) + .5); y = Y0 - RES * (np.arange(H) + .5)
        XX, YY = np.meshgrid(x, y)
        s.lon, s.lat = Transformer.from_crs(32632, 4326, always_xy=True).transform(XX, YY)
        gy, gx = np.gradient(np.nan_to_num(s.Z, nan=0), RES)
        s.dzE, s.dzN = gx, -gy
        s.ok = np.isfinite(s.Z)
        s.P = llh2ecef(s.lat, s.lon, np.nan_to_num(s.Z) + GEOID)
        la, lo = np.radians(s.lat), np.radians(s.lon)
        e = np.stack([-np.sin(lo), np.cos(lo), np.zeros_like(lo)], -1)
        n = np.stack([-np.sin(la) * np.cos(lo), -np.sin(la) * np.sin(lo), np.cos(la)], -1)
        u = np.stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)], -1)
        nr = -s.dzE[..., None] * e - s.dzN[..., None] * n + u
        s.nrm = nr / np.linalg.norm(nr, axis=-1, keepdims=True)


def process(T, prefixes):
    """one pass (all slices of a datatake) -> sigma0 VV, VH (dB) and local incidence angle on the 100 m grid"""
    import rasterio
    out = {k: np.full((H, W), np.nan, np.float32) for k in ('vv', 'vh', 'lia')}
    for pre in prefixes:
        sw = {p: Swath(pre, p) for p in ('vv', 'vh')}
        img = {}
        for p in ('vv', 'vh'):
            with rasterio.open(B + pre + f'measurement/iw-{p}.tiff', overview_level=OV) as r:
                img[p] = r.read(1).astype(np.float32)
        s = sw['vv']; nh, nw = img['vv'].shape
        for r0 in range(0, H, 500):
            sl = slice(r0, min(H, r0 + 500)); ok = T.ok[sl]
            if not ok.any():
                continue
            P = T.P[sl][ok]
            q = P[::97]                                   # quick test on a sample: skip the blocks this slice does not reach
            ql, qp, _, _ = s.geocode(q)
            if not ((ql > -400) & (ql < s.nl + 400) & (qp > -400) & (qp < s.ns + 400)).any():
                continue
            line, pix, R, S = s.geocode(P)
            inb = (line >= 2) & (line < s.nl - 3) & (pix >= 2) & (pix < s.ns - 3)
            if not inb.any():
                continue
            lia = np.degrees(np.arccos(np.clip((T.nrm[sl][ok] * ((S - P) / R[:, None])).sum(-1), -1, 1)))
            fi = (line - (FAC - 1) / 2) / FAC; fj = (pix - (FAC - 1) / 2) / FAC
            i0 = np.clip(np.floor(fi).astype(int), 0, nh - 2); j0 = np.clip(np.floor(fj).astype(int), 0, nw - 2)
            a = np.clip(fi - i0, 0, 1); b = np.clip(fj - j0, 0, 1)
            rr, cc = np.nonzero(ok); rr = rr + r0
            for p in ('vv', 'vh'):
                I = img[p]
                dn = I[i0, j0] * (1 - a) * (1 - b) + I[i0 + 1, j0] * a * (1 - b) + I[i0, j0 + 1] * (1 - a) * b + I[i0 + 1, j0 + 1] * a * b
                v = 10 * np.log10(np.maximum(dn.astype(np.float64) ** 2 / sw[p].lut(line, pix) ** 2, 1e-6))
                m = inb & (dn > 0)
                out[p][rr[m], cc[m]] = v[m]
            out['lia'][rr[inb], cc[inb]] = lia[inb]
    return out


# ---------- finding the passes
def footprint_hits(p):
    try:
        j = json.loads(get(B + p + 'productInfo.json'))
    except Exception:
        return None
    pts = []
    def walk(a):
        if len(a) == 2 and all(isinstance(v, (int, float)) for v in a):
            pts.append(a); return
        for b in a:
            walk(b)
    walk(j['footprint']['coordinates'])
    lo = [q[0] for q in pts]; la = [q[1] for q in pts]
    return p if (min(lo) < LON1 and max(lo) > LON0 and min(la) < LAT1 and max(la) > LAT0) else None


def day_passes(d):
    """datatakes over Piemonte on date d: {(track, start): [prefixes]}; track = UTC time of day of the pass, to 5 minutes"""
    pre = f'GRD/{d.year}/{d.month}/{d.day}/IW/DV/'
    try:
        x = get(B + '?list-type=2&delimiter=/&prefix=' + pre).decode()
    except Exception:
        return {}
    cands = [p for p in re.findall(r'<Prefix>(GRD/[^<]*_L?[0-9A-F]{4}/)</Prefix>', x) if p.rstrip('/').split('/')[-1][26:28] in ('05', '17')]
    with concurrent.futures.ThreadPoolExecutor(12) as ex:
        hits = [p for p in ex.map(footprint_hits, cands) if p]
    out = {}
    for p in hits:
        n = p.rstrip('/').split('/')[-1]; dt = n.split('_')[6]
        hh, mm = int(n[26:28]), int(n[28:30])
        out.setdefault(dt, []).append((n[17:32], p))
    res = {}
    for dt, v in out.items():
        v.sort(); hh, mm = int(v[0][0][9:11]), int(v[0][0][11:13]); m5 = (hh * 60 + mm + 2) // 5 * 5
        res[(f'{m5 // 60:02d}{m5 % 60:02d}', v[0][0])] = [p for _, p in v]
    return res


def reference(T, track, last_day):
    """median sigma0 of the autumn passes of this track (20 Sep - 31 Oct), from the cache or computed once"""
    season = last_day.year if last_day.month >= 9 else last_day.year - 1
    fn = os.path.join(CACHE, f'ref_{track}_{season}.npz')
    if os.path.exists(fn):
        z = np.load(fn); return z['vv'].astype(np.float32), z['vh'].astype(np.float32)
    a, b = datetime.date(season, 9, 20), datetime.date(season, 10, 31)
    d = last_day; stack = []
    while d >= a and len(stack) < 4:          # the same track comes back every 6 days (S1C and S1D alternate)
        d -= datetime.timedelta(days=6)
        if d > b:
            continue
        for (tr, st), prefixes in day_passes(d).items():
            if tr == track:
                print('  riferimento', track, d, len(prefixes), 'fette'); stack.append(process(T, prefixes)); break
    if not stack:
        return None
    vv = np.nanmedian(np.stack([s['vv'] for s in stack]), 0); vh = np.nanmedian(np.stack([s['vh'] for s in stack]), 0)
    os.makedirs(CACHE, exist_ok=True); np.savez_compressed(fn, vv=vv.astype(np.float16), vh=vh.astype(np.float16))
    return vv, vh


_TEMP = None


def stations_temp():
    """ARPA Piemonte thermometers (hourly, last 7 days): [(x, y, z, {hour: degC})], downloaded once per run"""
    global _TEMP
    if _TEMP is not None:
        return _TEMP
    from pyproj import Transformer
    tr = Transformer.from_crs(4326, 32632, always_xy=True)
    A = 'https://www.arpa.piemonte.it/rischi_naturali/data/tr/terma/'
    lst = json.loads(get(A + 'terma.geojson'))['features']
    def one(f):
        try:
            return json.loads(get(A + f['properties']['sensor'] + '.geojson', tries=3))
        except Exception:
            return None
    with concurrent.futures.ThreadPoolExecutor(8) as ex:
        res = [r for r in ex.map(one, lst) if r]
    _TEMP = []
    for d in res:
        p = d['properties']; k = [k for k in p if isinstance(p[k], dict)]
        if not k or p.get('quote') is None:
            continue
        ser = {t: v['value'] for t, v in p[k[0]].items() if v.get('value') is not None}
        x, y = tr.transform(*d['geometry']['coordinates'][:2])
        _TEMP.append((x, y, float(p['quote']), ser))
    print('  termometri ARPA', len(_TEMP))
    return _TEMP


def air_temp(T, st, prev=0):
    """air temperature (degC) on the 100 m grid at the pass time (max over the previous `prev` hours if prev > 0):
    profile with height with an inversion (two straight lines, break height fitted), plus the departures of the
    stations within ~20 km. Checked leaving out one station at a time: mean error 1,3-2,0 degC (12-14 dic 2026)."""
    from scipy.ndimage import map_coordinates
    S = stations_temp()
    tp = datetime.datetime.strptime(st, '%Y%m%dT%H%M%S') + datetime.timedelta(minutes=30)
    hours = [(tp - datetime.timedelta(hours=h)).strftime('%Y-%m-%dT%H:00') for h in range(prev + 1)]
    X, Y, Zs, V = [], [], [], []
    for x, y, z, ser in S:
        v = [ser[h] for h in hours if h in ser]
        if v:
            X.append(x); Y.append(y); Zs.append(z); V.append(max(v))
    if len(V) < 40:
        return None
    X, Y, Zs, V = map(np.array, (X, Y, Zs, V))
    best = None
    for zb in range(200, 2901, 100):
        A_ = np.stack([np.ones_like(Zs), np.minimum(Zs, zb), np.maximum(Zs - zb, 0)], 1)
        c, *_ = np.linalg.lstsq(A_, V, rcond=None); e = ((A_ @ c - V) ** 2).sum()
        if best is None or e < best[0]:
            best = (e, zb, c)
    _, zb, c = best
    prof = lambda z: c[0] + c[1] * np.minimum(z, zb) + c[2] * np.maximum(z - zb, 0)
    r = V - prof(Zs)
    gx = X0 + 2500 * (np.arange(84) + .5); gy = Y0 - 2500 * (np.arange(108) + .5)   # departures on a 2,5 km grid, then smooth
    GX, GY = np.meshgrid(gx, gy)
    w = np.exp(-((GX[..., None] - X) ** 2 + (GY[..., None] - Y) ** 2) / (2 * 20000.0 ** 2))
    R = (w * r).sum(-1) / (w.sum(-1) + 0.3)
    ii, jj = np.mgrid[0:H, 0:W]
    Rg = map_coordinates(R, [(ii + .5) * RES / 2500 - .5, (jj + .5) * RES / 2500 - .5], order=1, mode='nearest')
    return prof(np.nan_to_num(T.Z)) + Rg


def wet_ratio(cur, ref):
    lia = cur['lia']
    W_ = np.where(lia < 20, 1.0, np.where(lia > 45, 0.5, 0.5 * (1 + (45 - lia) / 25)))
    Rc = W_ * (cur['vh'] - ref[1]) + (1 - W_) * (cur['vv'] - ref[0])
    Rc[(lia < 15) | (lia > 75) | ~np.isfinite(lia)] = np.nan
    return Rc


def main():
    os.makedirs(D, exist_ok=True)
    old = {}
    try:
        old = json.load(open(os.path.join(D, 'radar.json')))
    except Exception:
        pass
    today = datetime.datetime.now(datetime.timezone.utc).date()
    passes = {}
    for k in range(DAYS + 1):
        d = today - datetime.timedelta(days=k)
        for (tr, st), pr in day_passes(d).items():
            passes[(st, tr)] = (d, pr)
    keys = sorted(passes)                       # oldest first
    ids = [f'{tr}_{st}' for st, tr in keys]
    print('passaggi radar', ids)
    if not FORCE and old.get('ids') == ids and os.path.exists(os.path.join(D, 'w.png')):
        print('niente di nuovo'); return 1
    if not keys:
        return 1
    T = Terrain()
    try:
        import neve
        forest = neve.forest() > .5
    except Exception as e:
        print('  bosco non disponibile', e); forest = np.zeros((H, W), bool)
    from scipy.ndimage import median_filter
    state = np.zeros((H, W), np.uint8); when = {}
    used = []
    for st, tr in keys:
        d, pr = passes[(st, tr)]
        ref = reference(T, tr, d)
        if ref is None:
            print('  nessun riferimento per', tr); continue
        cur = process(T, pr)
        Rc = wet_ratio(cur, ref)
        seen = np.isfinite(Rc) & ~forest
        Rm = median_filter(np.nan_to_num(Rc, nan=0), 3)         # 3x3 median against residual speckle
        wet = Rm < THR
        try:
            ta, tmax = air_temp(T, st), air_temp(T, st, prev=6)
        except Exception as e:
            print('  termometri non disponibili', e); ta = tmax = None
        if ta is not None:
            warm = (ta > -2) | (tmax > 0)                       # snow can be wet only if the air is near 0 degC now or was above 0 in the last 6 h
            wet &= warm
        state[seen] = np.where(wet[seen], 2, 1)
        t = f'{st[:4]}-{st[4:6]}-{st[6:8]}T{st[9:11]}:{st[11:13]}Z'
        used.append({'t': t, 'orb': tr, 'wet': round(float(np.mean(wet[seen & (T.Z > 1500)])), 3),
                     'temp': ta is not None})
        print('  ', t, tr, 'celle viste', int(seen.sum()), 'bagnate sopra 1500 m', used[-1]['wet'])
    Image.fromarray(state, 'L').save(os.path.join(D, 'w.png'), optimize=True)
    json.dump({'made': datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%MZ'), 'ids': ids, 'passes': used, 'thr': THR,
               'grid': {'x0': X0, 'y0': Y0, 'res': RES, 'w': W, 'h': H}}, open(os.path.join(D, 'radar.json'), 'w'), separators=(',', ':'))
    return 0


if __name__ == '__main__':
    sys.exit(main())
