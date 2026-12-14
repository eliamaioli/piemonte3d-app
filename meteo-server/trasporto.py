"""Sezione Neve: snow moved by the wind in the last 72 hours (which slopes have been loaded).

A simple SnowTran-3D-like balance (Liston & Sturm 1998) on the 100 m DEM, in steps of 3 hours:
1. Wind: AROME HD 10 m (archive storico/vento, or the Open-Meteo copy on AWS S3) with the MicroMet terrain
   correction of vento.py. Stations checked, not blended: even one regional factor per step (measured / computed
   at the anemometers above 1500 m) made the leave-one-out error worse (12-14 Dec 2026: 2,31 -> 2,36 m/s); it is
   only written in tv.json (fattore_vento) as a check of the model.
2. Snow that the wind can lift (cm, per pixel):
   - fresh snow of the step (comune.Nevicata: AROME HD precipitation corrected with the rain gauges x share of
     snow x density, the same snowfall as Neve fresca, Rigelo and Strati deboli);
   - old dry snow: up to 3 cm where there is snow (comune.neve_presente) and the surface is loose;
   - loose = no melt of the surface since the last snowfall, from the energy balance of rigelo.py (which runs first
     and leaves the 3-hourly state in /tmp/rg_lift.npz): a sunny slope crusts even in cold air, a shaded one stays
     loose even in mild air. Without it, the old rule: crusted where the air went above 0 degC.
3. Threshold wind at 10 m: 5 m/s on snow younger than 24 h, then towards Li & Pomeroy (1997)
   9,43 + 0,18 T + 0,0033 T^2 m/s at 72 h (dry old snow); never on crusted snow.
4. Transport (kg per metre per second) Q = 2,2e-6 (U^4,04 - Ut^4,04) (Pomeroy & Male 1992), along the wind.
   Where Q grows downwind the snow is eroded, where it drops (lee of ridges, hollows, slope breaks) it is deposited:
   deposit = - divergence of Q x 3 hours. The flux follows the capacity with a lag of ~200 m (relax()), so the
   snow lifted on the windward side and on the crest lands on the lee slope, not on the crest line. Deposited snow = wind slab, 250 kg/m3, not lifted again.
Output neve/tv.png (100 m): R = net deposit cm 72 h, G = net erosion cm 72 h, B = hours of transport (0..72);
neve/tv.json: time, wind factor per step, loaded aspects above 1800 m, stations (anemometer hours above the
threshold, snow sensor rise / fall in windy dry hours). exit 0 = new, 1 = nothing new."""
import os, sys, json, gzip, datetime, time
import numpy as np
from PIL import Image
from scipy.ndimage import map_coordinates, uniform_filter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import nevefresca as nf
import vento as vt

OUT = nf.OUT
FORCE = nf.FORCE
ST = nf.ST
X0, Y0, RES, W, H = nf.X0, nf.Y0, nf.RES, nf.W, nf.H
I0, J0 = nf.I0, nf.J0
STEP = 3
RHO_SLAB = 250.


def wind(t):
    """AROME HD 10 m u, v (m/s) of hour t on the archive cut (rows from the south), archived if fetched"""
    d = os.path.join(ST, 'vento', f'{t:%Y-%m-%d}'); fn = os.path.join(d, f'{t:%H}.png')
    if os.path.exists(fn):
        a = np.asarray(Image.open(fn)).astype(np.float32)
        return (a[..., 0] - 128) / 4, (a[..., 1] - 128) / 4
    import omfiles
    for back in range(1, 25):
        r = t - datetime.timedelta(hours=back)
        if r.hour % 3:
            continue
        try:
            b = nf.get(f'{nf.S3}{r:%Y/%m/%d/%H}00Z/{t:%Y-%m-%dT%H}00.om', tries=1)
        except Exception:
            continue
        tmp = os.path.join(nf.CACHE, 'w.om'); os.makedirs(nf.CACHE, exist_ok=True); open(tmp, 'wb').write(b)
        f = omfiles.OmFileReader(tmp)
        rd = lambda n: np.asarray(f.get_child_by_name(n)[:], np.float32)[nf.I0:nf.I1, nf.J0:nf.J1]
        U, V, G = rd('wind_u_component_10m'), rd('wind_v_component_10m'), rd('wind_gusts_10m')
        os.remove(tmp)
        os.makedirs(d, exist_ok=True)
        cut = np.dstack([np.clip(np.round(U * 4 + 128), 0, 255), np.clip(np.round(V * 4 + 128), 0, 255),
                         np.clip(np.round(G * 2), 0, 255)]).astype(np.uint8)
        Image.fromarray(cut, 'RGB').save(fn, optimize=True)
        json.dump({'t': f'{t:%Y-%m-%dT%H:00}', 'run': f'{r:%Y-%m-%dT%H:00}',
                   'arome_hd': {'lat0': 37.5 + nf.I0 * .01, 'lon0': -12 + nf.J0 * .01, 'step': .01, 'rows_from': 'south'}},
                  open(fn[:-4] + '.json', 'w'), separators=(',', ':'))
        return (cut[..., 0].astype(np.float32) - 128) / 4, (cut[..., 1].astype(np.float32) - 128) / 4
    return None


def shift(a, di, dj):
    """b[i, j] = a[i + di, j + dj] (0 outside)"""
    b = np.zeros_like(a); H_, W_ = a.shape
    b[max(0, -di):H_ - max(0, di), max(0, -dj):W_ - max(0, dj)] = a[max(0, di):H_ - max(0, -di), max(0, dj):W_ - max(0, -dj)]
    return b


def relax(q, th):
    """the flux does not jump to the capacity of the wind at once: it follows it with a length of ~L metres
    (saltation + suspension), so the snow dropped behind a ridge spreads down the lee slope instead of piling on
    the crest. Q(x) = weighted mean of the capacity upwind, weights exp(-d / L), in the direction of each pixel."""
    L = 200.
    cls = np.round(th / (np.pi / 4)).astype(int) % 8                  # direction the wind comes from, 8 classes
    out = np.zeros_like(q)
    for c in range(8):
        sel = cls == c
        if not sel.any():
            continue
        a = c * np.pi / 4; di, dj = -np.cos(a), np.sin(a)              # one cell toward the wind source (rows go south)
        s = np.zeros_like(q); wt = 0.
        for k in range(7):
            d = k * RES
            w = np.exp(-d / L); wt += w
            s += w * (shift(q, int(round(k * di)), int(round(k * dj))) if k else q)
        out[sel] = (s / wt)[sel]
    return out


import controllo


def stations_archive(days):
    """hourly station series from the archive (temp.py): {id: [name, x, y, z]}, {key: {id: {hour: value}}}"""
    try:
        meta = json.load(open(os.path.join(ST, 'stazioni.json')))
    except Exception:
        return {}, {}
    ser = {}
    for d in days:
        try:
            g = json.load(gzip.open(os.path.join(ST, 'stazioni', f'{d:%Y-%m-%d}.json.gz')))
        except Exception:
            continue
        for k in ('vv', 'hs', 'p'):
            bad = controllo.scarti(ST, k)
            for sid, vals in (g.get(k) or {}).items():
                for h, v in enumerate(vals):
                    if v is not None and f'{d:%Y-%m-%d}T{h:02d}:00' not in bad.get(sid, ()):
                        ser.setdefault(k, {}).setdefault(sid, {})[f'{d:%Y-%m-%d}T{h:02d}:00'] = v
    info = {}
    for k in meta.values():
        if isinstance(k, dict):
            info.update(k)
    return info, ser


def main():
    now = datetime.datetime.now(datetime.timezone.utc).replace(tzinfo=None, minute=0, second=0, microsecond=0)
    last = now - datetime.timedelta(hours=now.hour % STEP)
    steps = [last - datetime.timedelta(hours=STEP * k) for k in range(72 // STEP - 1, -1, -1)]   # oldest first
    D = os.path.join(OUT, 'neve'); os.makedirs(D, exist_ok=True)
    try:
        old = json.load(open(os.path.join(D, 'tv.json')))
    except Exception:
        old = {}
    if old.get('t') == f'{last:%Y-%m-%dT%H:00}' and not FORCE:
        print('  trasporto: passo già calcolato'); return 1
    t0 = time.time()
    Z = vt.dem(); ok = np.isfinite(Z); Zf = np.where(ok, Z, 0).astype(np.float32)
    sl, xi, cu = vt.terrain(Z); del Z
    sl = sl.astype(np.float32); xi = xi.astype(np.float32); cu = cu.astype(np.float32)
    from pyproj import Transformer
    tr = Transformer.from_crs(32632, 4326, always_xy=True)
    jj, ii = np.meshgrid(np.arange(W), np.arange(H))
    lon, lat = tr.transform(X0 + RES * (jj + .5), Y0 - RES * (ii + .5))
    fi, fj = ((lat - 37.5) / .01 - I0).astype(np.float32), ((lon + 12) / .01 - J0).astype(np.float32)
    del lon, lat
    # where there is snow: the same for every layer (comune.py: Neve al suolo >= 5 cm or fresh snow >= 2 cm)
    import comune
    snow = comune.neve_presente(comune.neve_al_suolo(Zf, sl, xi)) & ok
    NV = comune.Nevicata(Zf, fi, fj, ii, jj)                      # one snowfall for every layer, corrected with the rain gauges
    # thaw since the archive starts (temperatures on the DEM, every 3 hours)
    days = sorted({(steps[0] - datetime.timedelta(days=k)).date() for k in range(0, 8)} | {s.date() for s in steps})
    thaw = np.zeros((H, W), bool); tmin = None
    t = datetime.datetime.combine(days[0], datetime.time())
    while t < steps[0]:
        Tz = nf.temp_at(t, Zf, (ii, jj))
        if Tz is not None:
            thaw |= Tz > 0
            tmin = t if tmin is None else tmin
        t += datetime.timedelta(hours=STEP)
    # surface state from rigelo.py (energy balance of the snow surface: melt by the sun even in cold air, no melt in
    # the shade even in mild air); without it, the old rule: thaw = air above 0 degC
    lift = None
    try:
        z = np.load(os.environ.get('RG_LIFT', '/tmp/rg_lift.npz'))
        lift = {k: z[k] for k in z.files if k != 'shape'}
    except Exception:
        pass

    def liftable(s):
        k = f'{s:%Y-%m-%dT%H_00}'
        return None if lift is None or k not in lift else np.unpackbits(lift[k])[:H * W].reshape(H, W).astype(bool)
    l0 = liftable(steps[0])
    if l0 is not None:
        thaw = ~l0
    used_rg = 0
    A = np.where(snow & ~thaw, 3., 0.).astype(np.float32)        # cm of snow the wind can lift
    age = np.full((H, W), 999., np.float32)                       # hours since the last snowfall of >= 1 cm
    crust = ~(snow & ~thaw)                                        # surface not liftable
    dep = np.zeros((H, W), np.float32); ero = np.zeros((H, W), np.float32); hrs = np.zeros((H, W), np.float32)
    # stations: anemometers (archive) for the regional factor
    info, ser = stations_archive(days)
    vv = ser.get('vv', {})
    an = [(sid, info[sid]) for sid in vv if sid in info and info[sid][3] >= 1500]
    if an:
        ax = np.array([a[1][1] for a in an], float); ay = np.array([a[1][2] for a in an], float)
        ai, aj = (Y0 - ay) / RES - .5, (ax - X0) / RES - .5
    facs = []; loo = [[], []]
    for s in steps:
        uv = wind(s)
        Tz = nf.temp_at(s, Zf, (ii, jj))
        if Tz is None:
            Tz = nf.temp_at(s - datetime.timedelta(hours=1), Zf, (ii, jj))
        if uv is None or Tz is None:
            facs.append(None); continue
        u = map_coordinates(uv[0], [fi, fj], order=1); v = map_coordinates(uv[1], [fi, fj], order=1)
        sp = np.hypot(u, v); th = np.arctan2(-u, -v)
        Os = np.clip(sl * np.cos(th - xi) / (2 * np.radians(45)), -.5, .5)
        th2 = th - .5 * Os * np.sin(2 * (xi - th))
        sp2 = sp * (1 + vt.GS * Os + vt.GC * cu)
        del u, v, sp, Os
        # regional factor from the anemometers above 1500 m
        f = 1.
        if an:
            key = f'{s:%Y-%m-%dT%H:00}'
            obs = np.array([vv[a[0]].get(key, np.nan) for a in an], float)
            mod = map_coordinates(sp2, [ai, aj], order=1)
            g = np.isfinite(obs) & (mod > .5)
            if g.sum() >= 8:
                f = float(np.clip(obs[g].sum() / mod[g].sum(), .6, 1.6))
                for k in np.flatnonzero(g):                       # leave-one-out check of the factor
                    m = g.copy(); m[k] = False
                    fk = np.clip(obs[m].sum() / mod[m].sum(), .6, 1.6)
                    loo[0].append(abs(mod[k] - obs[k])); loo[1].append(abs(mod[k] * fk - obs[k]))
        facs.append(round(f, 2))   # NOT applied: leave-one-out on 12-14 Dec 2,31 -> 2,36 m/s (worse)
        # fresh snow of the step
        hn = np.zeros((H, W), np.float32)
        for h in range(STEP):
            x = NV.neve(s - datetime.timedelta(hours=h), Tz)
            if x is not None:
                hn += x
        new = hn >= 1
        A += hn; age = np.where(new, 0, age + STEP); crust &= ~new
        crust |= Tz > 0                                            # thaw: the surface crusts (old rule)
        ls = liftable(s)
        if ls is not None:                                         # rigelo.py where the satellite sees snow
            crust = np.where(snow, ~ls, crust); used_rg += 1
        A = np.where(crust, 0, A)
        Ut = 9.43 + .18 * Tz + .0033 * Tz ** 2
        Ut = np.where(age < 24, 5., np.where(age < 72, 5 + (Ut - 5) * (age - 24) / 48, Ut))
        q = 2.2e-6 * np.maximum(sp2 ** 4.04 - Ut ** 4.04, 0)       # kg / m / s
        q *= np.clip(A / 1., 0, 1)                                 # less than 1 cm of loose snow: less to carry
        q[~ok] = 0
        hrs += (q > 1e-4) * STEP
        q = relax(q, th2)
        qx, qy = -q * np.sin(th2), -q * np.cos(th2)                 # toward east, north
        div = (np.gradient(qx, axis=1) - np.gradient(qy, axis=0)) / RES
        m = -div * STEP * 3600                                      # kg/m2 in the step (+ deposit, - erosion)
        m = uniform_filter(m, 3)
        rhoA = 67.9 + 51.3 * np.exp(np.minimum(Tz, 2) / 2.6)
        e = np.minimum(np.maximum(-m, 0) * 100 / rhoA, A)           # cm of loose snow taken away
        A -= e; ero += e
        dep += np.maximum(m, 0) * 100 / RHO_SLAB
        del qx, qy, div, m, q, Tz, Ut, hn, sp2, th, th2
    # balance of the 72 h: in a pixel the wind can take and bring snow in different steps; what counts is the net
    net = dep - ero
    dep = np.maximum(net, 0); ero = np.maximum(-net, 0)
    dep[~ok] = 0; ero[~ok] = 0
    im = np.dstack([np.clip(np.round(dep), 0, 255), np.clip(np.round(ero), 0, 255), np.clip(hrs, 0, 255)]).astype(np.uint8)
    Image.fromarray(im, 'RGB').save(os.path.join(D, 'tv.png'), optimize=True)
    # loaded aspects above 1800 m (share of the slopes 25-55 degrees of every aspect with >= 5 cm of deposit)
    asp = (np.degrees(xi) + 360 + 22.5) % 360 // 45
    sel = ok & (Zf >= 1800) & (sl >= np.radians(25)) & (sl <= np.radians(55))
    names = ['N', 'NE', 'E', 'SE', 'S', 'SO', 'O', 'NO']
    esp = {names[k]: round(float(((dep >= 5) & sel & (asp == k)).sum() / max((sel & (asp == k)).sum(), 1) * 100), 1) for k in range(8)}
    # stations: snow sensors in windy dry hours, anemometer hours above 5 m/s
    hsr, pr = ser.get('hs', {}), ser.get('p', {})
    keys = [f'{last - datetime.timedelta(hours=k):%Y-%m-%dT%H:00}' for k in range(72, -1, -1)]
    st = []
    for sid, s in info.items():
        a = vv.get(sid); hs = hsr.get(sid)
        if not a and not hs:
            continue
        w = np.array([a.get(k, np.nan) for k in keys], float) if a else None
        rec = [s[0], int(s[1]), int(s[2]), int(s[3])]
        rec.append(int(np.nansum(w >= 5)) if w is not None else None)            # hours >= 5 m/s (18 km/h)
        rec.append(round(float(np.nanmax(w)), 1) if w is not None and np.isfinite(w).any() else None)
        st.append(rec)
    m = {'made': datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%MZ'), 't': f'{last:%Y-%m-%dT%H:00}',
         'passi': [f'{s:%Y-%m-%dT%H:00}' for s in steps], 'fattore_vento': facs, 'esposizioni_caricate': esp,
         'disgelo_da': f'{tmin:%Y-%m-%dT%H:00}' if tmin else None,
         'grid': {'x0': X0, 'y0': Y0, 'res': RES, 'w': W, 'h': H},
         'st': st}   # st: name, x, y, z, anemometer hours >= 5 m/s in 72 h, max mean wind m/s
    json.dump(m, open(os.path.join(D, 'tv.json'), 'w'), ensure_ascii=False, separators=(',', ':'))
    l0 = np.mean(loo[0]) if loo[0] else float('nan'); l1 = np.mean(loo[1]) if loo[1] else float('nan')
    print(f'  trasporto: {len([f for f in facs if f])} passi, fattore vento {min([f for f in facs if f] or [1]):.2f}..'
          f'{max([f for f in facs if f] or [1]):.2f} (errore anemometri {l0:.2f} -> {l1:.2f} m/s), accumulo max {dep.max():.0f} cm, '
          f'erosione max {ero.max():.0f} cm, neve ancora sollevabile {(A > 0).mean() * 100:.0f}% del territorio; esposizioni {esp}; '
          f'stato della superficie dal rigelo in {used_rg} passi su {len(steps)}; {time.time() - t0:.0f} s')
    return 0


if __name__ == '__main__':
    sys.exit(main())
