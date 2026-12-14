"""Sezione Neve: melt-freeze cycles and the state of the snow surface (dry, wet now, refrozen crust).

Why not only the 0 degC line: the snow surface is not the air. In December a slope in the sun melts with the air at
-5 degC, and under a clear night sky the surface freezes with the air at +2 degC. So every hour of the last 7 days,
on the 100 m DEM, the energy the snow surface gets when it is at 0 degC:
  E = (1 - albedo) x sun on the slope + longwave from sky and terrain - longwave of snow at 0 degC
      + sensible heat (air temperature, wind) + latent heat (humidity: dry air cools by sublimation)
- air temperature: rebuilt from the ARPA thermometers (temp.py archive);
- sun: position of the sun, slope and aspect, shadows of the mountains (horizon in 16 directions, cached),
  clear-sky radiation (Haurwitz) x the cloud factor measured by the ARPA radiometers (spread ~15 km) blended with the
  clouds of AROME HD where there are no radiometers;
- longwave: Brutsaert clear sky with the humidity measured at the stations above 1000 m, more with clouds
  (AROME HD low/mid clouds at night, radiometers by day), terrain part by the sky view factor;
- wind: AROME HD 10 m (storico/vento, 3-hourly).
E > 0: the surface melts (water in the surface layer, wet snow); E < 0: the water refreezes (crust). A cycle =
melt of at least 0,1 mm followed by complete refreeze. Crust ~1 cm per mm of refrozen water (rough).
Check against the Sentinel-1 radar (12-14 Dec 2026, snow above 1500 m): on 13 Dec at 13 UTC the model has the
surface melting on 51 % of the pixels the radar sees wet and on 19 % of those it sees dry, at 17 UTC 19 % vs 4 %;
melting at 13 UTC: south slopes 83 % at 1500-2000 m, 46 % at 2000-2500 m, 11 % at 2500-3000 m, north slopes ~0 above 2000 m.
Output neve/rg.png (100 m, like s.png): R = cycles in 7 days, G = state (0 no snow, 1 dry: no melt in 7 days,
2 refrozen crust, 3 wet now), B = wet: melt of the last 24 h x10 mm; crust: crust x10 cm (both max 255).
neve/rg.json: time, hours used, share of snow wet / crust / dry above 1500 m.

Weak layers (Strati deboli), from the same hours (window from 00 UTC 7 days ago, state at the start read from the
archive storico/strati/AAAA-MM-GG.png and saved there every day):
- surface hoar: clear (clouds < 40 %), calm (AROME HD < 3 m/s) nights with the surface colder than the air and vapour
  depositing on it (air humidity above saturation over ice at the surface temperature): ~0,3 mm per hour; blown away
  over 6 m/s, gone when the surface melts. Surface temperature = energy at 0 degC / (longwave + turbulent + conduction);
- faceting: hours with the gradient across the snowpack (0 degC at the ground - surface temperature) / snow depth of
  the Neve al suolo layer > 0,1 degC/cm; a surface with >= 48 such hours is "faceted";
- refrozen crusts (melt-freeze above);
- buried: snowfall of the hour (AROME HD x share of snow x density, scaled each day by measured / computed at the
  ARPA rain gauges, because AROME carries the border crest precipitation into Piemonte) >= 2 cm on hoar, >= 10 cm on
  facets, >= 5 cm on a crust.
neve/sd.png: R = surface hoar mm x10, G = buried hoar mm x10, B = flags 1 surface hoar, 2 buried hoar, 4 faceted
surface, 8 buried facets, 16 buried crust, 32 snowpack < 100 cm, 64 gradient > 0,2 degC/cm in the window;
neve/sd.json: shares above 1800 m within 15 km of ARPA stations. exit 0 = new, 1 = nothing new."""
import os, sys, json, gzip, math, datetime, time
import numpy as np
from PIL import Image
from scipy.ndimage import map_coordinates

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import nevefresca as nf

OUT, FORCE, ST = nf.OUT, nf.FORCE, nf.ST
X0, Y0, RES, W, H = nf.X0, nf.Y0, nf.RES, nf.W, nf.H
DAYS = 7
NAZ = 16
SIG = 5.67e-8
ALB = .75
CH = .002                        # bulk transfer coefficient
LF = 334000.


def shift(a, di, dj, fill=np.nan):
    b = np.full_like(a, fill); H_, W_ = a.shape
    if abs(di) >= H_ or abs(dj) >= W_:
        return b
    b[max(0, -di):H_ - max(0, di), max(0, -dj):W_ - max(0, dj)] = a[max(0, di):H_ - max(0, -di), max(0, dj):W_ - max(0, -dj)]
    return b


def horizon(Z):
    """horizon angle (degrees) in NAZ directions (0 = north, clockwise) up to 12 km, cached"""
    fn = os.path.join(nf.CACHE, 'horizon100.npy')
    if os.path.exists(fn):
        return np.load(fn)
    Zf = np.where(np.isfinite(Z), Z, -1e4).astype(np.float32)
    ds = list(range(1, 20)) + list(range(20, 50, 2)) + list(range(50, 121, 5))
    out = np.zeros((NAZ, H, W), np.uint8)
    for k in range(NAZ):
        a = 2 * math.pi * k / NAZ; dx, dy = math.sin(a), math.cos(a)
        best = np.zeros((H, W), np.float32)
        for d in ds:
            di, dj = int(round(-dy * d)), int(round(dx * d))
            s = shift(Zf, di, dj, -1e4)
            np.maximum(best, np.degrees(np.arctan((s - Zf) / (d * RES))), out=best)
        out[k] = np.clip(np.round(best), 0, 90)
    os.makedirs(nf.CACHE, exist_ok=True); np.save(fn, out)
    return out


def clouds(t):
    """AROME HD low, mid, high cloud cover (0..1) of hour t on the archive cut; fetched and archived if missing"""
    d = os.path.join(ST, 'nubi_hd', f'{t:%Y-%m-%d}'); fn = os.path.join(d, f'{t:%H}.png')
    if os.path.exists(fn):
        return np.asarray(Image.open(fn)).astype(np.float32).transpose(2, 0, 1) / 100
    import omfiles
    for back in range(1, 25):
        r = t - datetime.timedelta(hours=back)
        if r.hour % 3:
            continue
        try:
            b = nf.get(f'{nf.S3}{r:%Y/%m/%d/%H}00Z/{t:%Y-%m-%dT%H}00.om', tries=1)
        except Exception:
            continue
        tmp = os.path.join(nf.CACHE, 'c.om'); os.makedirs(nf.CACHE, exist_ok=True); open(tmp, 'wb').write(b)
        f = omfiles.OmFileReader(tmp)
        c = np.dstack([np.asarray(f.get_child_by_name(n)[:], np.float32)[nf.I0:nf.I1, nf.J0:nf.J1]
                       for n in ('cloud_cover_low', 'cloud_cover_mid', 'cloud_cover_high')])
        os.remove(tmp)
        save_clouds(t, c)
        return np.clip(np.round(c), 0, 100).transpose(2, 0, 1) / 100
    return None


def save_clouds(t, c):
    """c: (rows from the south, cols, 3) in % on the archive cut"""
    d = os.path.join(ST, 'nubi_hd', f'{t:%Y-%m-%d}'); os.makedirs(d, exist_ok=True)
    Image.fromarray(np.clip(np.round(c), 0, 100).astype(np.uint8), 'RGB').save(os.path.join(d, f'{t:%H}.png'), optimize=True)


def sunpos(t, lat=45.3, lon=7.9):
    """elevation, azimuth (radians, azimuth from north clockwise) at time t (UTC)"""
    doy = t.timetuple().tm_yday; g = 2 * math.pi / 365 * (doy - 1 + (t.hour + t.minute / 60 - 12) / 24)
    eot = 229.18 * (.000075 + .001868 * math.cos(g) - .032077 * math.sin(g) - .014615 * math.cos(2 * g) - .040849 * math.sin(2 * g))
    dec = .006918 - .399912 * math.cos(g) + .070257 * math.sin(g) - .006758 * math.cos(2 * g) + .000907 * math.sin(2 * g)
    ha = math.radians(((t.hour * 60 + t.minute + eot + 4 * lon) / 4) - 180)
    la = math.radians(lat)
    se = math.sin(la) * math.sin(dec) + math.cos(la) * math.cos(dec) * math.cos(ha)
    el = math.asin(max(-1, min(1, se)))
    az = math.atan2(math.sin(ha), math.cos(ha) * math.sin(la) - math.tan(dec) * math.cos(la)) + math.pi
    return el, az


def snow_depth(Z, sl, xi):
    """snow depth (cm) like the Neve al suolo layer (neve.py meta.json + web shader)"""
    try:
        m = json.load(open(os.path.join(OUT, 'neve', 'meta.json')))
    except Exception:
        return np.where(Z > 1500, 50., 0.).astype(np.float32)
    sd = np.degrees(sl)
    ze = Z - m['A'] * np.clip(sd / m['S'], 0, 1) * (1 - np.cos(xi)) / 2
    g = m['fgrid']; F = np.array(m['f'], np.float32).reshape(g['gh'], g['gw'])
    jj, ii = np.meshgrid(np.arange(W), np.arange(H))
    Fg = map_coordinates(F, [(ii + .5) * RES / g['res'] - .5, (jj + .5) * RES / g['res'] - .5], order=1, mode='nearest')
    return (np.maximum(0, m['b'] * (ze - m['z0']) / 1000) * Fg * np.clip(1 - (sd - 38) / 22, .15, 1)).astype(np.float32)


def layers_load(t):
    """weak layer state at time t (00 UTC) from the archive, or empty"""
    fn = os.path.join(ST, 'strati', f'{t:%Y-%m-%d}.png')
    L = {'hs': np.zeros((H, W), np.float32), 'hb': np.zeros((H, W), np.float32), 'fs': np.zeros((H, W), np.float32),
         'fl': np.zeros((H, W), np.uint8), 'from': None}
    if os.path.exists(fn):
        a = np.asarray(Image.open(fn))
        L.update(hs=a[..., 0] / 10., hb=a[..., 1] / 10., fs=a[..., 2].astype(np.float32), fl=a[..., 3].copy(), **{'from': f'{t:%Y-%m-%d}'})
    return L


def layers_save(t, L):
    """weak layer state at time t (00 UTC) into the archive (RGBA: surface hoar mm x10, buried hoar mm x10,
    hours of faceting gradient, flags 1 buried facets 2 buried crust)"""
    d = os.path.join(ST, 'strati'); os.makedirs(d, exist_ok=True)
    a = np.dstack([np.clip(np.round(L['hs'] * 10), 0, 255), np.clip(np.round(L['hb'] * 10), 0, 255),
                   np.clip(np.round(L['fs']), 0, 255), L['fl']]).astype(np.uint8)
    Image.fromarray(a, 'RGBA').save(os.path.join(d, f'{t:%Y-%m-%d}.png'), optimize=True)


def radiometers():
    """ARPA radiometers, 7 days: [(x, y, {hour: W/m2})]"""
    import concurrent.futures
    A = 'https://www.arpa.piemonte.it/rischi_naturali/data/tr/radd/'
    try:
        fs = json.loads(nf.get(A + 'radd.geojson'))['features']
    except Exception:
        return []

    def one(f):
        q = f['properties']
        try:
            d = json.loads(nf.get(A + q['sensor'] + '.geojson', tries=2))['properties']
        except Exception:
            return None
        k = [k for k in d if isinstance(d[k], dict)]
        return (q['utm_x_wgs84'], q['utm_y_wgs84'], {t: v['value'] for t, v in d[k[0]].items() if v.get('value') is not None} if k else {})
    with concurrent.futures.ThreadPoolExecutor(16) as ex:
        return [r for r in ex.map(one, fs) if r and r[2]]


def main():
    now = datetime.datetime.now(datetime.timezone.utc).replace(tzinfo=None, minute=0, second=0, microsecond=0)
    start = datetime.datetime.combine((now - datetime.timedelta(days=DAYS)).date(), datetime.time())   # 00 UTC, for the saved layer state
    hours = [start + datetime.timedelta(hours=k) for k in range(int((now - start).total_seconds() // 3600) + 1)]
    D = os.path.join(OUT, 'neve'); os.makedirs(D, exist_ok=True)
    try:
        old = json.load(open(os.path.join(D, 'rg.json')))
    except Exception:
        old = {}
    if old.get('t') == f'{now:%Y-%m-%dT%H:00}' and not FORCE:
        print('  rigelo: ora già calcolata'); return 1
    t0 = time.time()
    Z = nf.dem(); ok = np.isfinite(Z); Zf = np.where(ok, Z, 0).astype(np.float32)
    hz = horizon(Z)
    svf = np.mean(np.cos(np.radians(hz.astype(np.float32))) ** 2, axis=0)
    gy, gx = np.gradient(Zf, RES)
    sl = np.arctan(np.hypot(gx, gy)).astype(np.float32)
    xi = np.arctan2(-gx, gy).astype(np.float32)                     # azimuth the slope faces (0 = north, clockwise)
    del gx, gy
    from pyproj import Transformer
    tr = Transformer.from_crs(32632, 4326, always_xy=True)
    jj, ii = np.meshgrid(np.arange(W), np.arange(H))
    lon, lat = tr.transform(X0 + RES * (jj + .5), Y0 - RES * (ii + .5))
    fi, fj = ((lat - 37.5) / .01 - nf.I0).astype(np.float32), ((lon + 12) / .01 - nf.J0).astype(np.float32)
    del lon, lat
    try:
        sc = np.asarray(Image.open(os.path.join(OUT, 'neve', 's.png'))).astype(np.float32)
        snow = (sc >= 100) & (sc <= 200) & ok
    except Exception:
        snow = (Zf > 1500) & ok
    pr = np.float32(1013) * np.exp(-Zf / 8400)                      # hPa
    qs0 = .622 * 6.112 / pr
    # stations: radiometers (cloud factor by day), humidity
    rads = radiometers()
    rx = np.array([r[0] for r in rads], float); ry = np.array([r[1] for r in rads], float)
    gxx = X0 + 2500 * (np.arange(W * RES // 2500 + 1) + .5); gyy = Y0 - 2500 * (np.arange(H * RES // 2500 + 1) + .5)
    GXX, GYY = np.meshgrid(gxx, gyy)
    wr = np.exp(-((GXX[..., None] - rx) ** 2 + (GYY[..., None] - ry) ** 2) / (2 * 15000.0 ** 2)) if len(rads) else None
    ci, cj = (ii + .5) * RES / 2500 - .5, (jj + .5) * RES / 2500 - .5
    days = sorted({h.date() for h in hours})
    info, ur = {}, {}
    try:
        meta = json.load(open(os.path.join(ST, 'stazioni.json')))
        for v in meta.values():
            if isinstance(v, dict):
                info.update(v)
        for d in days:
            g = json.load(gzip.open(os.path.join(ST, 'stazioni', f'{d:%Y-%m-%d}.json.gz')))
            for sid, vals in (g.get('ur') or {}).items():
                if sid in info and info[sid][3] >= 1000:
                    for h, v in enumerate(vals):
                        if v is not None:
                            ur.setdefault(f'{d:%Y-%m-%d}T{h:02d}:00', []).append(v)
    except Exception:
        pass
    Wl = np.zeros((H, W), np.float32)          # liquid water in the surface layer, kg/m2 (= mm)
    Rf = np.zeros((H, W), np.float32)          # water refrozen since the last melt, mm
    melted = np.zeros((H, W), bool)            # some melt in the window
    crs = np.zeros((H, W), bool)               # melted since the last snowfall (>= 1 cm): crusted or wet surface
    lift = {}                                  # 3-hourly snow the wind can lift, last 72 h, for trasporto.py
    cyc = np.zeros((H, W), np.uint8)
    m24 = np.zeros((H, W), np.float32)
    used = 0; uv = None; last_c = None
    # ---- weak layers (strati deboli): state at the window start from the archive (storico/strati/AAAA-MM-GG.png)
    hs = snow_depth(Zf, sl, xi) * snow                                 # cm, from neve.py (meta.json)
    Lw = layers_load(start)                                           # dict of arrays
    fsurf_cover = np.zeros((H, W), np.float32); crust_cover = np.zeros((H, W), np.float32); hoar_cover = np.zeros((H, W), np.float32)
    ts_min = np.zeros((H, W), np.float32)
    # AROME HD spills the precipitation of the border crests into Piemonte (9-11 Dec 2026: up to 16 cm a day computed
    # where the snow sensors did not rise): each day the model precipitation is scaled by measured / computed at the
    # ARPA rain gauges (daily sums, archive), spread ~20 km; far from the gauges the model stays as it is.
    # (The snow sensors are too noisy for this: +-5-15 cm a day without any snowfall.)
    dfac_cache = {}

    def day_factor(d):
        if d in dfac_cache:
            return dfac_cache[d]
        F = np.float32(1)
        try:
            g = json.load(gzip.open(os.path.join(ST, 'stazioni', f'{d:%Y-%m-%d}.json.gz')))
            S = [(sid, info[sid]) for sid in (g.get('p') or {}) if sid in info]
            Ps = [nf.precip(datetime.datetime.combine(d, datetime.time(h))) for h in range(24)]
            Ps = [p for p in Ps if p is not None]
            if Ps and S:
                Pd = np.sum(Ps, axis=0) * 24 / len(Ps)
                xs = np.array([s[1][1] for s in S], float); ys = np.array([s[1][2] for s in S], float)
                lon_, lat_ = tr.transform(xs, ys)
                mod = map_coordinates(Pd, [(lat_ - 37.5) / .01 - nf.I0, (lon_ + 12) / .01 - nf.J0], order=1)
                obs = np.array([np.nansum([a for a in g['p'][s[0]] if a is not None]) if sum(a is not None for a in g['p'][s[0]]) >= 20 else np.nan
                                for s in S], float)
                k = np.isfinite(obs) & ((obs >= 1) | (mod >= 1))
                if k.sum() >= 3:
                    lr = np.log((obs[k] + .5) / (mod[k] + .5))
                    w = np.exp(-((GXX[..., None] - xs[k]) ** 2 + (GYY[..., None] - ys[k]) ** 2) / (2 * 20000.0 ** 2))
                    Fg = np.exp(np.clip((w * lr).sum(-1) / (w.sum(-1) + .3), np.log(.05), np.log(3)))
                    F = map_coordinates(Fg, [ci, cj], order=1, mode='nearest').astype(np.float32)
                    print(f'   precipitazione del {d}: {int(k.sum())} pluviometri, misurata max {obs[k].max():.0f} mm, '
                          f'AROME max {mod[k].max():.0f} mm, fattore mediano {np.median(np.exp(lr)):.2f}')
        except Exception as ex:
            print('   fattore precipitazione', d, ex)
        dfac_cache.clear(); dfac_cache[d] = F
        return F
    for n, t in enumerate(hours):
        Ta = nf.temp_at(t, Zf, (ii, jj))
        if Ta is None:
            continue
        key = f'{t:%Y-%m-%dT%H:00}'
        tm = t - datetime.timedelta(minutes=30)                      # values of the hour before the label
        el, az = sunpos(tm)
        # clouds: AROME HD of the hour (or the last one found)
        c = clouds(t)
        if c is None:
            c = last_c
        last_c = c
        if c is not None:
            ctot = np.clip(map_coordinates(1 - (1 - c[0]) * (1 - c[1]) * (1 - c[2]), [fi, fj], order=1), 0, 1)
            clw = np.clip(map_coordinates(1 - (1 - c[0]) * (1 - c[1]) * (1 - .3 * c[2]), [fi, fj], order=1), 0, 1)
        else:
            ctot = clw = np.float32(.5)
        # wind (3-hourly archive, nearest step before)
        if t.hour % 3 == 0 or uv is None:
            import trasporto
            w = trasporto.wind(t - datetime.timedelta(hours=t.hour % 3))
            if w is not None:
                uv = map_coordinates(np.hypot(*w), [fi, fj], order=1)
        U = np.maximum(uv if uv is not None else np.float32(2), 1)
        mu = math.sin(el)
        K = np.zeros((H, W), np.float32)
        if mu > .03:
            G0 = 1098 * mu * math.exp(-.057 / mu)
            ktc = 1 - .75 * ctot ** 3.4                               # Kasten & Czeplak from the model clouds
            if wr is not None and mu > .15:
                kv = []
                for x, y, s in rads:
                    v = s.get(key)
                    kv.append(np.nan if v is None else min(1.1, v / G0))
                kv = np.array(kv, float); g = np.isfinite(kv)
                if g.any():
                    kg = ((wr[..., g] * kv[g]).sum(-1) + .3 * .7) / (wr[..., g].sum(-1) + .3)
                    wg = wr[..., g].sum(-1) / (wr[..., g].sum(-1) + .3)
                    kt = map_coordinates(kg, [ci, cj], order=1, mode='nearest')
                    wgt = map_coordinates(wg, [ci, cj], order=1, mode='nearest')
                    ktc = wgt * kt + (1 - wgt) * ktc
            ktc = np.clip(ktc, .05, 1.05)
            fd = np.clip(1 - 1.13 * (ktc - .2), .15, 1)               # diffuse share (rough Erbs)
            Gh = G0 * ktc
            # shadow: sun above the horizon of its direction (linear between the 16 sectors)
            k = az / (2 * math.pi) * NAZ; k0 = int(k) % NAZ; k1 = (k0 + 1) % NAZ; f = k - int(k)
            hor = (1 - f) * hz[k0].astype(np.float32) + f * hz[k1].astype(np.float32)
            lit = math.degrees(el) > hor
            cosi = np.cos(sl) * mu + np.sin(sl) * math.cos(el) * np.cos(az - xi)
            beam = Gh * (1 - fd) / mu * np.maximum(cosi, 0) * lit
            K = beam + Gh * fd * svf + .75 * Gh * (1 - svf) * .5
            cday = np.clip(np.clip(1 - ktc, 0, .75) / .75, 0, 1) ** (1 / 3.4)
            clw = np.maximum(clw, cday) if np.ndim(clw) else cday
        Tk = Ta + 273.15
        rh = np.median(ur[key]) if ur.get(key) else 70.
        e = rh / 100 * 6.112 * np.exp(17.62 * Ta / (243.12 + Ta))
        eps = np.minimum(1.24 * (e / Tk) ** (1 / 7) * (1 + .22 * clw ** 2), 1)
        Lin = svf * eps * SIG * Tk ** 4 + (1 - svf) * SIG * Tk ** 4
        Hs = 1.2 * 1005 * CH * U * Ta
        LE = 1.2 * 2.83e6 * CH * U * (.622 * e / pr - qs0)
        E = (1 - ALB) * K + .98 * Lin - .98 * 315.6 + Hs + LE
        # surface temperature when the surface is not melting: E / (longwave + turbulent + conduction from below)
        Ts = np.minimum(E / (4.6 + 4.4 * U + 1.), 0)
        qsi = .622 * 6.112 * np.exp(22.46 * Ts / (272.62 + Ts)) / pr
        dq = .622 * e / pr - qsi                                       # > 0: vapour deposits on the cold surface (hoar)
        night = mu < .05
        hoar = snow & night & (Ts < -1) & (dq > 0) & (U < 3) & (clw < .4) & (Wl <= .1) & (Ts < Ta - 2)
        Lw['hs'] = np.where(hoar, Lw['hs'] + .3, Lw['hs'])            # ~0,3 mm per good hour (3 mm in a long clear calm night)
        Lw['hs'] = np.where((U > 6) | (E > 0), 0, Lw['hs'])           # blown away or melted by the sun
        grad = np.where(hs >= 5, -Ts / np.maximum(hs, 5), 0)           # degC/cm across the whole snowpack
        Lw['fs'] = np.minimum(Lw['fs'] + (grad > .1) * 1., 255)
        ts_min = np.minimum(ts_min, Ts)
        del K, Lin, Hs, LE, eps, e, Ta, Tk, qsi, dq, Ts, grad
        dm = E * 3600 / LF                                         # mm melted (+) or refrozen capacity (-)
        mlt = np.maximum(dm, 0) * snow
        was_wet = Wl > .1
        Wl += mlt
        melted |= mlt > .05
        fr = np.minimum(Wl, np.maximum(-dm, 0))
        Wl -= fr; Rf += fr
        Rf = np.where(mlt > .5, 0, Rf)                               # real melt: the old crust is soft again
        if (hours[-1] - t).total_seconds() < DAYS * 24 * 3600:
            cyc += (was_wet & (Wl <= .1)).astype(np.uint8)
        Wl = np.where(Wl <= .1, 0, np.minimum(Wl, 20))               # more than ~20 mm drains into the snowpack
        if (hours[-1] - t).total_seconds() < 24 * 3600:
            m24 += mlt
        # snowfall of the hour buries what is on the surface
        P = nf.precip(t)
        if P is not None and P.max() >= .05:
            Ta2 = nf.temp_at(t, Zf, (ii, jj))
            Pz = map_coordinates(P, [fi, fj], order=1) * day_factor(t.date())
            hn = np.where(snow, Pz * np.clip((1.5 - Ta2) / 2, 0, 1) * 100 / (67.9 + 51.3 * np.exp(np.minimum(Ta2, 2) / 2.6)), 0)
            del Ta2, Pz
            hoar_cover = np.where(Lw['hs'] >= 1, hoar_cover + hn, 0)
            b = hoar_cover >= 2                                        # >= 2 cm on the hoar: buried surface hoar
            Lw['hb'] = np.where(b, np.maximum(Lw['hb'], Lw['hs']), Lw['hb']); Lw['hs'] = np.where(b, 0, Lw['hs']); hoar_cover[b] = 0
            fsurf_cover = np.where(Lw['fs'] >= 48, fsurf_cover + hn, 0)
            b = fsurf_cover >= 10                                      # >= 10 cm on a faceted surface: buried facets
            Lw['fl'] |= np.where(b, 1, 0).astype(np.uint8); Lw['fs'] = np.where(b, 0, Lw['fs']); fsurf_cover[b] = 0
            crust_cover = np.where(melted & (Wl <= .1) & (Rf >= .5), crust_cover + hn, 0)
            b = crust_cover >= 5                                       # >= 5 cm on a refrozen crust: buried crust
            Lw['fl'] |= np.where(b, 2, 0).astype(np.uint8); crust_cover[b] = 0
            Lw['fs'] = np.where(hn >= 1, np.maximum(Lw['fs'] - hn * 5, 0), Lw['fs'])   # new snow on top: new surface
            crs &= hn < 1
        crs |= mlt > .05
        if t.hour % 3 == 0 and (hours[-1] - t).total_seconds() <= 78 * 3600:
            lift[f'{t:%Y-%m-%dT%H:00}'] = np.packbits(snow & ~crs & (Wl <= .1))
        # strong melt washes out the buried hoar near the surface
        Lw['hb'] = np.where(mlt > 2, Lw['hb'] * .9, Lw['hb'])
        if t.hour == 23 and t.date() < now.date():
            layers_save(t + datetime.timedelta(hours=1), Lw)
        used += 1
        del dm, mlt, fr, E
    # surface state for trasporto.py (same job, runs after this): not published, not archived
    np.savez(os.environ.get('RG_LIFT', '/tmp/rg_lift.npz'), shape=np.array([H, W]), **{k.replace(':', '_'): v for k, v in lift.items()})
    # ---- weak layers: R = surface hoar now (mm x10), G = buried surface hoar (mm x10),
    # B = flags: 1 surface hoar >= 1 mm, 2 buried surface hoar, 4 faceted surface (>= 48 h of gradient > 0,1 degC/cm),
    # 8 buried facets, 16 buried crust, 32 thin snowpack (< 100 cm, gradient easy), 64 strong gradient now (> 0,2 degC/cm)
    fl = ((Lw['hs'] >= 1) * 1 + (Lw['hb'] >= 1) * 2 + (Lw['fs'] >= 48) * 4 + (Lw['fl'] & 1) * 8 + ((Lw['fl'] & 2) > 0) * 16
          + ((hs > 5) & (hs < 100)) * 32 + ((hs >= 5) & (-ts_min / np.maximum(hs, 5) > .2)) * 64) * snow
    ims = np.dstack([np.clip(np.round(Lw['hs'] * 10), 0, 255), np.clip(np.round(Lw['hb'] * 10), 0, 255), fl]).astype(np.uint8)
    Image.fromarray(ims, 'RGB').save(os.path.join(D, 'sd.png'), optimize=True)
    # statistics only where ARPA has stations within 15 km (Piemonte; the grid also covers Valle d'Aosta, France, Switzerland)
    pie = np.ones((H, W), bool)
    if info:
        sx_ = np.array([v[1] for v in info.values()], float); sy_ = np.array([v[2] for v in info.values()], float)
        dmin = np.sqrt(((GXX[..., None] - sx_) ** 2 + (GYY[..., None] - sy_) ** 2).min(-1))
        pie = map_coordinates((dmin < 15000).astype(np.float32), [ci, cj], order=0, mode='nearest') > .5
    hi2 = snow & (Zf >= 1800) & pie
    sd = {k: round(float(((fl & v) > 0)[hi2].mean() * 100), 1) if hi2.any() else 0 for k, v in
          (('brina_superficie', 1), ('brina_sepolta', 2), ('superficie_sfaccettata', 4), ('sfaccettati_sepolti', 8), ('crosta_sepolta', 16), ('manto_sottile', 32))}
    json.dump({'made': datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%MZ'), 't': f'{now:%Y-%m-%dT%H:00}',
               'da': f'{start:%Y-%m-%d}', 'stato_iniziale': Lw.get('from'), 'sopra_1800': sd,
               'grid': {'x0': X0, 'y0': Y0, 'res': RES, 'w': W, 'h': H}},
              open(os.path.join(D, 'sd.json'), 'w'), ensure_ascii=False, separators=(',', ':'))
    print(f'  strati deboli sopra 1800 m (% della neve): {sd}')
    state = np.where(~snow, 0, np.where(Wl > .1, 3, np.where(melted, 2, 1))).astype(np.uint8)
    val = np.where(state == 3, m24 * 10, np.where(state == 2, Rf * 10, 0))
    im = np.dstack([np.minimum(cyc, 255), state, np.clip(np.round(val), 0, 255)]).astype(np.uint8)
    Image.fromarray(im, 'RGB').save(os.path.join(D, 'rg.png'), optimize=True)
    hi = snow & (Zf >= 1500) & pie
    sh = {k: round(float(((state == v) & hi).sum() / max(hi.sum(), 1) * 100), 1) for k, v in (('asciutta', 1), ('crosta', 2), ('bagnata', 3))}
    m = {'made': datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%MZ'), 't': f'{now:%Y-%m-%dT%H:00}',
         'ore': used, 'giorni': DAYS, 'radiometri': len(rads), 'sopra_1500': sh,
         'grid': {'x0': X0, 'y0': Y0, 'res': RES, 'w': W, 'h': H}}
    json.dump(m, open(os.path.join(D, 'rg.json'), 'w'), ensure_ascii=False, separators=(',', ':'))
    print(f'  rigelo: {used} ore, {len(rads)} radiometri; neve sopra 1500 m {sh}; cicli max {cyc.max()}, '
          f'fusione 24 h max {m24.max():.1f} mm; {time.time() - t0:.0f} s')
    return 0


if __name__ == '__main__':
    sys.exit(main())
