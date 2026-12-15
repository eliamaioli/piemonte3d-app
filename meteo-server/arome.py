"""AROME 0,025 gradi (Meteo-France, Licence Ouverte 2.0) -> zero termico, inversione e nuvole sul Piemonte montano, ora per ora.
Scrive out/arome/: meta.json, a.png (zero termico/20, cima dell'aria fredda/20, copertura totale %) e b.png (base/20, cima/20, nubi alte %)
su griglia UTM 32N a 2,5 km; t.png = temperatura vicino al suolo a 12 quote (TALT, (T+50)x2,5); p.png = precipitazione oraria e quote neve/mista/pioggia (vedi precip.py); c.png = copertura % a 500..6000 m ogni 500 m su griglia 1,25 km, con le nubi basse corrette da AROME HD 0,01.
Ogni ora e' una fascia di righe delle immagini."""
import json, os, sys, time, urllib.request, datetime
import numpy as np, eccodes
import precip
from pyproj import Transformer
from PIL import Image

OUT = sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith('--') else 'out'
LEV = [1000, 950, 925, 900, 850, 800, 750, 700, 650, 600, 550, 500, 450, 400]
GW, GH, X0, Y0, RES = 84, 108, 313250, 5146100, 2500          # same area as the app's 10 km grid (210 x 270 km)
LAT0, LAT1, LON0, LON1 = 43.9, 46.7, 6.3, 9.6                   # crop box (degrees) around it
UA = {'User-Agent': 'piemonte3d-app meteo (github actions)'}


def get(u, tries=6):
    for a in range(tries):
        try:
            return urllib.request.urlopen(urllib.request.Request(u, headers=UA), timeout=600)
        except Exception as e:
            if a == tries - 1 or getattr(e, 'code', None) == 404:   # a missing file stays missing: no 5 minutes of retries
                raise
            time.sleep(20 * (a + 1))


BASE = 'https://meteofrance-pnt.s3.rbx.io.cloud.ovh.net/pnt/{run}/arome/0025/{p}/arome__0025__{p}__{b}__{run}.grib2'
BLOCKS = ['00H06H', '07H12H', '13H18H', '19H24H', '25H30H', '31H36H', '37H42H', '43H48H', '49H51H']


def exists(u):
    try:
        urllib.request.urlopen(urllib.request.Request(u, method='HEAD', headers=UA), timeout=60)
        return True
    except Exception:
        return False


def latest():
    """newest run whose files are on Météo-France's storage (needs at least 36 h of forecast)"""
    now = datetime.datetime.now(datetime.timezone.utc).replace(minute=0, second=0, microsecond=0)
    for back in range(0, 40):
        t = now - datetime.timedelta(hours=back)
        if t.hour % 3:
            continue
        run = t.strftime('%Y-%m-%dT%H:00:00Z')
        if not exists(BASE.format(run=run, p='IP1', b='31H36H')):
            continue
        F = {}
        for p in ('IP1', 'IP2', 'SP1', 'SP2'):
            F[p] = [(int(b[:2]), BASE.format(run=run, p=p, b=b)) for b in BLOCKS if exists(BASE.format(run=run, p=p, b=b))]
        n = min(len(v) for v in F.values())
        print('run', run, 'blocks', {p: len(v) for p, v in F.items()})
        if n >= 6:
            return run, {p: v[:n] for p, v in F.items()}
    raise SystemExit('no complete run found')


def download(u, fn):
    with get(u) as r, open(fn, 'wb') as f:
        while True:
            b = r.read(1 << 22)
            if not b:
                break
            f.write(b)


class Crop:
    def __init__(s, h, gw=GW, gh=GH, res=RES):
        g = lambda k: eccodes.codes_get(h, k)
        s.ni, s.nj = g('Ni'), g('Nj')
        la0, lo0 = g('latitudeOfFirstGridPointInDegrees'), g('longitudeOfFirstGridPointInDegrees')
        s.di, s.dj = g('iDirectionIncrementInDegrees'), g('jDirectionIncrementInDegrees')
        up = g('jScansPositively') == 1
        lats = la0 + (1 if up else -1) * s.dj * np.arange(s.nj)
        lons = (lo0 + s.di * np.arange(s.ni) + 180) % 360 - 180
        print('first point', la0, lo0, 'scan up', up)
        s.j = np.where((lats >= LAT0) & (lats <= LAT1))[0]
        s.i = np.where((lons >= LON0) & (lons <= LON1))[0]
        s.lat, s.lon = lats[s.j], lons[s.i]
        # target cell centres -> fractional indices in the crop
        xs = X0 + (np.arange(gw) + .5) * res
        ys = Y0 - (np.arange(gh) + .5) * res
        X, Y = np.meshgrid(xs, ys)
        lon, lat = Transformer.from_crs(32632, 4326, always_xy=True).transform(X, Y)
        s.fi = (lon - s.lon[0]) / s.di
        s.fj = (lat - s.lat[0]) / (s.lat[1] - s.lat[0])
        print('grid', s.ni, s.nj, 'crop', len(s.i), len(s.j), 'lat', s.lat[0], s.lat[-1], 'lon', s.lon[0], s.lon[-1])

    def take(s, vals):
        a = vals.reshape(s.nj, s.ni)[s.j[0]:s.j[-1] + 1, s.i[0]:s.i[-1] + 1]
        i0 = np.clip(np.floor(s.fi).astype(int), 0, a.shape[1] - 2)
        j0 = np.clip(np.floor(s.fj).astype(int), 0, a.shape[0] - 2)
        fx = np.clip(s.fi - i0, 0, 1)
        fy = np.clip(s.fj - j0, 0, 1)
        return (a[j0, i0] * (1 - fx) * (1 - fy) + a[j0, i0 + 1] * fx * (1 - fy)
                + a[j0 + 1, i0] * (1 - fx) * fy + a[j0 + 1, i0 + 1] * fx * fy).astype(np.float32)


CROP = None


def read(fn, want):
    """want(shortName, typeOfLevel, level) -> key or None. Returns {(key, step): grid}"""
    global CROP
    out = {}
    with open(fn, 'rb') as f:
        while True:
            h = eccodes.codes_grib_new_from_file(f)
            if h is None:
                break
            try:
                k = want(eccodes.codes_get(h, 'shortName'), eccodes.codes_get(h, 'typeOfLevel'), eccodes.codes_get(h, 'level'))
                if k is None:
                    continue
                if CROP is None:
                    CROP = Crop(h)
                out[(k, int(eccodes.codes_get(h, 'endStep')))] = CROP.take(eccodes.codes_get_values(h))
            finally:
                eccodes.codes_release(h)
    return out


def wind_band(u7, v7, u10, v10, g10, gw=GW, gh=GH):
    """one step of w.png: [700 hPa | 10 m] side by side (see ecmwf.py too)"""
    c = lambda a, k: np.clip(np.round(np.nan_to_num(a, nan=0) * k + 128), 0, 255).astype(np.uint8).reshape(gh, gw)
    L = np.dstack([c(u7, 2), c(v7, 2), np.full((gh, gw), 255, np.uint8)])
    R = np.dstack([c(u10, 4), c(v10, 4), np.clip(np.round(np.nan_to_num(g10, nan=0) * 2), 0, 255).astype(np.uint8).reshape(gh, gw)])
    return np.concatenate([L, R], axis=1)


def columns(T, Z, C):
    """T (C), Z (m), C (%) shaped (nlev, n), lowest level first -> zero termico, top of the cold pool, cloud base/top"""
    n, N = T.shape
    ar = np.arange(N)
    zt = np.where(T[-1] > 0, Z[-1] + T[-1] / .0065, np.nan)
    for i in range(n - 2, -1, -1):
        m = np.isnan(zt) & (T[i] > 0)
        zt = np.where(m, Z[i] + (Z[i + 1] - Z[i]) * T[i] / (T[i] - T[i + 1] + 1e-6), zt)
    zt = np.where(np.isnan(zt), np.maximum(0, Z[0] + T[0] / .0065), zt)
    iv = np.zeros(N, np.float32)
    done = ~(T[0] <= 0)
    for i in range(n - 1):
        m = ~done & (T[i] <= 0) & (T[i + 1] > 0)
        iv = np.where(m, Z[i] + (Z[i + 1] - Z[i]) * -T[i] / (T[i + 1] - T[i] + 1e-6), iv)
        done |= m
    TH = 20
    ok = C >= TH
    has = ok.any(0)
    i0 = np.argmax(ok, 0)
    j = i0.copy()
    run = has.copy()
    for _ in range(1, n):
        nx = np.minimum(j + 1, n - 1)
        cont = run & (j + 1 < n) & ok[nx, ar]
        j = np.where(cont, j + 1, j)
        run = cont
    zi, ci = Z[i0, ar], C[i0, ar]
    pm = np.maximum(i0 - 1, 0)
    zp, cp = Z[pm, ar], C[pm, ar]
    base = np.where(i0 == 0, 0, zp + (zi - zp) * (TH - cp) / np.maximum(1, ci - cp))
    nn = np.minimum(j + 1, n - 1)
    zj, cj, zn, cn = Z[j, ar], C[j, ar], Z[nn, ar], C[nn, ar]
    top = np.where(j == n - 1, zj + 300, zj + (zn - zj) * (cj - TH) / np.maximum(1, cj - cn))
    return zt, iv, np.where(has, base, 0), np.where(has, top, 0)


ALT = list(range(500, 6001, 500))   # cloud cover at fixed heights (m) for the 3D clouds


def cloud_levels(Z, C):
    """cover (%) at the heights ALT, interpolated between the model levels; Z, C shaped (nlev, n), lowest level first"""
    out = np.zeros((len(ALT), Z.shape[1]), np.float32)
    for a, h in enumerate(ALT):
        v = np.where(h <= Z[0], C[0], np.nan)
        for k in range(Z.shape[0] - 1):
            m = np.isnan(v) & (Z[k] <= h) & (h < Z[k + 1])
            v = np.where(m, C[k] + (C[k + 1] - C[k]) * (h - Z[k]) / np.maximum(1, Z[k + 1] - Z[k]), v)
        out[a] = np.where(np.isnan(v), C[-1], v)
    # lowest height also carries fog / low stratus below it (plains at 100-400 m): max cover of the model levels up to 600 m
    under = np.where(Z <= 600, C, 0).max(axis=0)
    out[0] = np.maximum(out[0], under)
    return out


TALT = [250, 500, 750, 1000, 1250, 1500, 1750, 2000, 2500, 3000, 3500, 4500]   # heights (m) of the forecast temperature, t.png


def temp_levels(T, Z, P, t2=None, sp=None):
    """air temperature near the ground (C) at the heights TALT. T (C), Z (m) shaped (nlev, n), P the pressures (hPa), lowest level first.
    Free air from the pressure levels (below the lowest one -6,5 C/km); the model's own 2 m temperature t2 at its ground height
    (from the surface pressure sp, Pa) adds the surface-layer departure (cold valleys at night, warm slopes by day), fading
    away from that height (700 m): the page shows terrain, so every pixel is near the ground"""
    n, N = T.shape

    def free(h):
        h = np.broadcast_to(np.asarray(h, np.float32), (N,))
        v = np.where(h <= Z[0], T[0] + (Z[0] - h) * .0065, np.nan)
        for k in range(n - 1):
            m = np.isnan(v) & (Z[k] <= h) & (h < Z[k + 1])
            v = np.where(m, T[k] + (T[k + 1] - T[k]) * (h - Z[k]) / np.maximum(1, Z[k + 1] - Z[k]), v)
        return np.where(np.isnan(v), T[-1], v)
    ds, hs = np.zeros(N, np.float32), np.zeros(N, np.float32)
    if t2 is not None and sp is not None:
        lp, ls = np.log(np.asarray(P, np.float32)), np.log(np.maximum(sp.reshape(-1), 1e4) / 100)
        hs = Z[0] + 29.27 * (T[0] + 273.15) * (lp[0] - ls)          # below the lowest level: hypsometric
        for k in range(n - 1):
            m = (ls <= lp[k]) & (ls > lp[k + 1])
            hs = np.where(m, Z[k] + (Z[k + 1] - Z[k]) * (lp[k] - ls) / (lp[k] - lp[k + 1]), hs)
        ds = np.clip(t2.reshape(-1) - free(hs), -15, 15)
    return np.stack([free(h) + ds * np.exp(-np.abs(h - hs) / 700) for h in TALT]).astype(np.float32)


def temp_band(tl, gw=GW, gh=GH):
    """12 heights -> one band gh x (4*gw) RGB like c.png, (T + 50) x 2,5 (-50..+52 C)"""
    b = np.zeros((gh, 4 * gw, 3), np.uint8)
    for a in range(len(TALT)):
        t, ch = divmod(a, 3)
        b[:, t * gw:(t + 1) * gw, ch] = np.clip(np.round((tl[a] + 50) * 2.5), 0, 255).astype(np.uint8).reshape(gh, gw)
    return b


def cloud_band(cl, gw=GW, gh=GH):
    """12 heights -> one band gh x (4*gw) RGB: tile t, channel ch = height t*3+ch"""
    b = np.zeros((gh, 4 * gw, 3), np.uint8)
    for a in range(len(ALT)):
        t, ch = divmod(a, 3)
        b[:, t * gw:(t + 1) * gw, ch] = np.clip(np.round(cl[a]), 0, 100).astype(np.uint8).reshape(gh, gw)
    return b


# AROME HD 0,01 (1,3 km): only surface fields; its low cloud cover refines the clouds below 2.500 m on a 1,25 km grid
HD = 'https://meteofrance-pnt.s3.rbx.io.cloud.ovh.net/pnt/{run}/arome/001/SP2/arome__001__SP2__{h:02d}H__{run}.grib2'
GW2, GH2, RES2 = GW * 2, GH * 2, RES // 2
LOW = [a for a, h in enumerate(ALT) if h <= 2500]


def hd_low(run, steps):
    """{step: low cloud cover (%) on the 1,25 km grid}"""
    import concurrent.futures

    def dl(h):
        fn = '/tmp/hd_%02d.grib2' % h
        try:
            download(HD.format(run=run, h=h), fn)
            return h, fn
        except Exception as e:
            print('HD', h, 'not downloaded:', e, flush=True)
            return h, None
    t = time.time()
    with concurrent.futures.ThreadPoolExecutor(8) as ex:
        files = list(ex.map(dl, steps))
    out, crop = {}, None
    for h, fn in files:
        if not fn:
            continue
        with open(fn, 'rb') as f:
            while True:
                g = eccodes.codes_grib_new_from_file(f)
                if g is None:
                    break
                try:
                    if eccodes.codes_get(g, 'shortName') == 'lcc':
                        if crop is None:
                            crop = Crop(g, GW2, GH2, RES2)
                        v = crop.take(eccodes.codes_get_values(g))
                        out[h] = (v * 100 if np.nanmax(v) <= 1.01 else v).reshape(-1)
                finally:
                    eccodes.codes_release(g)
        os.remove(fn)
    print('AROME HD: %d hours in %.0f s' % (len(out), time.time() - t), flush=True)
    return out


def up2(a):
    """2,5 km grid (gh*gw flat) -> 1,25 km grid, bilinear-like (repeat + 3x3 mean)"""
    r = np.repeat(np.repeat(a.reshape(GH, GW), 2, 0), 2, 1).astype(np.float32)
    p = np.pad(r, 1, mode='edge')
    return sum(p[j:j + GH2, i:i + GW2] for j in range(3) for i in range(3)).reshape(-1) / 9


def archive(run, arch):
    """branch storico, first 6 hours of every run (a newer run overwrites them): the closest thing to an analysis.
    graupel/AAAA-MM-GG/HH.png = AROME graupel of the hour, 0,1 mm (L, 2,5 km UTM grid, rows from the north);
    precip_tipo/AAAA-MM-GG/HH.png = the 3-tile band of precip.py (rate, zW, zR | zF, Tw min, zD | graupel %, snow %)"""
    ST = os.environ.get('STORICO')
    if not ST:
        return
    r0 = datetime.datetime.strptime(run, '%Y-%m-%dT%H:%M:%SZ')
    grid = {'x0': X0, 'y0': Y0, 'res': RES, 'w': GW, 'h': GH, 'rows_from': 'north', 'crs': 'EPSG:32632'}
    for h, (g, band) in sorted(arch.items()):
        t = r0 + datetime.timedelta(hours=h)
        for sub, im, extra in (('graupel', np.clip(np.round(g * 10), 0, 255).astype(np.uint8).reshape(GH, GW), {'unit': '0,1 mm/h'}),
                               ('precip_tipo', band, {'format': 'meteo-server/precip.py'})):
            d = os.path.join(ST, sub, f'{t:%Y-%m-%d}')
            os.makedirs(d, exist_ok=True)
            Image.fromarray(im).save(os.path.join(d, f'{t:%H}.png'), optimize=True)
            json.dump(dict({'t': f'{t:%Y-%m-%dT%H:00}', 'run': run, 'lead_h': h, 'grid': grid, 'src': 'AROME 0.025'}, **extra),
                      open(os.path.join(d, f'{t:%H}.json'), 'w'), separators=(',', ':'))
    print('archivio graupel/precip_tipo: ore', sorted(arch), flush=True)


def main():
    run, F = latest()
    os.makedirs(OUT + '/arome', exist_ok=True)
    try:
        old = json.load(open(OUT + '/arome/meta.json'))
    except Exception:
        old = {}
    if old.get('run') == run and '--force' not in sys.argv:
        print('run', run, 'already published')
        return 1
    need = ['IP1', 'IP2', 'SP1', 'SP2']
    print('run', run, flush=True)
    data = {}
    for p in need:
        if p == 'IP1':
            w = lambda s, tl, l: (s, l) if (s in ('t', 'z', 'r') and l in LEV or s in ('u', 'v') and l == 700) and tl == 'isobaricInhPa' else None
        elif p == 'IP2':
            w = lambda s, tl, l: (s, l) if s == 'cc' and tl == 'isobaricInhPa' and l in LEV else None
        elif p == 'SP1':   # accumulated since the start of the run (kg/m2 = mm)
            w = lambda s, tl, l: (s, 0) if s in ('tp', 'tsnowp', 'tgrp') and tl == 'surface' or s in ('10u', '10v', 'max_i10fg', '2t') else None
        else:
            w = lambda s, tl, l: (s, 0) if s in ('lcc', 'mcc', 'hcc', 'sp') else None
        for h0, u in sorted(F[p]):
            fn = '/tmp/%s_%02d.grib2' % (p, h0)
            t = time.time()
            download(u, fn)
            data.update(read(fn, w))
            os.remove(fn)
            print(p, h0, '%.0f s' % (time.time() - t), flush=True)
    steps = sorted({s for (k, s) in data if k == ('t', 850)})

    def pct(a):
        return a * 100 if np.nanmax(a) <= 1.01 else a
    A = np.zeros((len(steps) * GH, GW, 3), np.uint8)
    B = np.zeros_like(A)
    Cl = np.zeros((len(steps) * GH2, 4 * GW2, 3), np.uint8)
    Pp = np.zeros((len(steps) * GH, 3 * GW, 3), np.uint8)
    Wd = np.zeros((len(steps) * GH, 2 * GW, 3), np.uint8)
    Tl = np.zeros((len(steps) * GH, 4 * GW, 3), np.uint8)
    acc = lambda k, s: data.get(((k, 0), s), None)
    arch = {}   # hour -> (graupel mm, precipitation band) for the archive
    HDL = hd_low(run, steps)
    hours = []
    q = lambda z: np.clip(np.round(z / 20), 0, 255).astype(np.uint8).reshape(GH, GW)
    for s in steps:
        try:
            T = np.stack([data[(('t', l), s)] for l in LEV]).reshape(len(LEV), -1) - 273.15
            Z = np.stack([data[(('z', l), s)] for l in LEV]).reshape(len(LEV), -1) / 9.80665
            C = np.stack([pct(data[(('cc', l), s)]) for l in LEV]).reshape(len(LEV), -1)
        except KeyError:
            print('step', s, 'incomplete')
            continue
        if not C.any():   # the analysis (step 0) has no cloud fields: it would show a clear sky
            print('step', s, 'without clouds, skipped')
            continue
        zt, iv, cb, ct = columns(T, Z, C)
        L = [pct(data[((k, 0), s)]).reshape(-1) / 100 if ((k, 0), s) in data else np.zeros(GW * GH) for k in ('lcc', 'mcc', 'hcc')]
        mx = np.maximum(np.maximum(L[0], L[1]), L[2])
        rnd = 1 - (1 - L[0]) * (1 - L[1]) * (1 - L[2])
        tc = np.clip((mx + rnd) / 2 * 100, 0, 100)
        n = len(hours)
        A[n * GH:(n + 1) * GH] = np.dstack([q(zt), q(iv), np.round(tc).astype(np.uint8).reshape(GH, GW)])
        B[n * GH:(n + 1) * GH] = np.dstack([q(cb), q(ct), np.round(np.clip(L[2] * 100, 0, 100)).astype(np.uint8).reshape(GH, GW)])   # B = high clouds % (above 6 km)
        cl = np.stack([up2(x) for x in cloud_levels(Z, C)])
        if s in HDL:   # more (or less) low cloud where AROME HD sees it, at 1,25 km
            r = (HDL[s] + 5) / (up2(L[0] * 100) + 5)
            for a in LOW:
                cl[a] = np.clip(cl[a] * r, 0, 100)
        Cl[n * GH2:(n + 1) * GH2] = cloud_band(cl, GW2, GH2)
        # precipitation of the hour ending at s (mm/h) and the 3D type layers
        prev = max([x for x in steps if x < s and acc('tp', x) is not None], default=0)
        tp1 = acc('tp', s)
        rate = np.zeros(GW * GH, np.float32)
        sfr = np.zeros(GW * GH, np.float32)
        gr = np.zeros(GW * GH, np.float32)
        if tp1 is not None:
            d = lambda k: (acc(k, s) if acc(k, s) is not None else 0) - ((acc(k, prev) if acc(k, prev) is not None else 0) if prev else 0)
            tot = np.maximum(d('tp'), 0).reshape(-1)
            rate = tot / max(1, s - prev)
            sfr = np.where(tot > .01, np.clip((np.maximum(d('tsnowp'), 0) + np.maximum(d('tgrp'), 0)).reshape(-1) / np.maximum(tot, 1e-3), 0, 1) * 100, 0)
            gr = np.where(tot > .01, np.clip(np.maximum(d('tgrp'), 0).reshape(-1) / np.maximum(tot, 1e-3), 0, 1) * 100, 0)
            grmm = np.maximum(d('tgrp'), 0).reshape(-1) / max(1, s - prev)
        else:
            grmm = np.zeros(GW * GH, np.float32)
        Rh = np.stack([data.get((('r', l), s), np.full(GW * GH, 90, np.float32)) for l in LEV]).reshape(len(LEV), -1)
        zW, zR, zF, tmin, zD = precip.layers(Z, T, Rh, LEV)
        Pp[n * GH:(n + 1) * GH] = precip.band(rate, zW, zR, zF, tmin, zD, gr, sfr, GW, GH)
        nz = np.zeros(GW * GH, np.float32); g = lambda k, l=0: data.get(((k, l), s), nz)
        Wd[n * GH:(n + 1) * GH] = wind_band(g('u', 700), g('v', 700), g('10u'), g('10v'), g('max_i10fg'))
        t2 = data.get((('2t', 0), s))
        Tl[n * GH:(n + 1) * GH] = temp_band(temp_levels(T, Z, LEV, None if t2 is None else t2 - 273.15, data.get((('sp', 0), s))))
        if s <= 6:
            arch[s] = (grmm, Pp[n * GH:(n + 1) * GH])
        if s in (6, 24):
            print('h', s, precip.summary(rate, zW, zR), flush=True)
        hours.append(s)
        if s in (3, 24):
            print('h', s, 'zero termico mediano %.0f m (%.0f-%.0f), copertura media %.0f%%, strati %.0f%%, inversione %.0f%%' % (
                np.median(zt), np.percentile(zt, 5), np.percentile(zt, 95), tc.mean(), (ct > cb + 1).mean() * 100, (iv > 0).mean() * 100))
    A, B, Cl = A[:len(hours) * GH], B[:len(hours) * GH], Cl[:len(hours) * GH2]
    Image.fromarray(Pp[:len(hours) * GH]).save(OUT + '/arome/p.png', optimize=True)
    Image.fromarray(Wd[:len(hours) * GH]).save(OUT + '/arome/w.png', optimize=True)
    Image.fromarray(Tl[:len(hours) * GH]).save(OUT + '/arome/t.png', optimize=True)
    Image.fromarray(Cl).save(OUT + '/arome/c.png', optimize=True)
    Image.fromarray(A).save(OUT + '/arome/a.png', optimize=True)
    Image.fromarray(B).save(OUT + '/arome/b.png', optimize=True)
    meta = {'run': run, 'hours': hours, 'gw': GW, 'gh': GH, 'x0': X0, 'y0': Y0, 'res': RES,
            'made': datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%MZ'),
            'alt': ALT, 'cgw': GW2, 'cgh': GH2, 'cres': RES2, 'hd': len(HDL), 'p': 1, 'w': 1, 't': TALT, 'src': 'Meteo-France AROME 0.025 + AROME HD 0.01, Licence Ouverte 2.0'}
    json.dump(meta, open(OUT + '/arome/meta.json', 'w'))
    archive(run, arch)
    print('ok', len(hours), 'hours', os.path.getsize(OUT + '/arome/a.png') // 1000, 'kB +', os.path.getsize(OUT + '/arome/b.png') // 1000, 'kB')
    return 0


if __name__ == '__main__':
    sys.exit(main())
