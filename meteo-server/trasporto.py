"""Sezione Neve: snow moved by the wind in the last 72 hours (which slopes have been loaded).

A simple SnowTran-3D-like balance (Liston & Sturm 1998) on the 100 m DEM, in steps of 3 hours:
1. Wind: AROME HD 10 m (archive storico/vento, or the Open-Meteo copy on AWS S3) with the MicroMet terrain
   correction of vento.py. Stations checked, not blended: even one regional factor per step (measured / computed
   at the anemometers above 1500 m) made the leave-one-out error worse (12-14 Dec 2026: 2,31 -> 2,36 m/s); it is
   only written in tv.json (fattore_vento) as a check of the model.
2. Snow that the wind can lift (cm, per pixel):
   - fresh snow of the step (comune.Nevicata: AROME HD precipitation corrected with the snow sensors x share of
     snow x density, the same snowfall as Neve fresca, Rigelo and Strati deboli);
   - old dry snow: up to 3 cm where there is snow (comune.neve_presente) and the surface is loose;
   - loose = no melt of the surface since the last snowfall, from the energy balance of rigelo.py (which runs first
     and leaves the 3-hourly state in /tmp/rg_lift.npz): a sunny slope crusts even in cold air, a shaded one stays
     loose even in mild air. Without it, the old rule: crusted where the air went above 0 degC.
3. Threshold wind at 10 m: 5 m/s on snow younger than 24 h, then towards Li & Pomeroy (1997)
   9,43 + 0,18 T + 0,0033 T^2 m/s at 72 h (dry old snow); never on crusted snow.
4. Transport (kg per metre per second) Q = 2,2e-6 (U^4,04 - Ut^4,04) (Pomeroy & Male 1992), averaged over the gusts
   (sigma = (gust - mean) / 3): in the mountains the mean of the hour often stays under the threshold while the gusts
   carry snow. Nothing in the woods (carta del bosco, from 30 % of crowns).
5. Where it goes, with the shelter index of Winstral (riparo(), 300 m upwind): on exposed terrain (ridges, windward
   slopes) the wind loads itself over FETCH metres and takes Q / FETCH away; it drops the snow where the terrain is sheltered
   (lee of ridges, hollows), the nearest first (porta(), exp(-d / 200 m)), never over 45-55 degrees. Deposited snow = wind
   slab, 250 kg/m3, not lifted again; it is never more than the snow taken away.
   Until 25 Dec 2026 erosion and deposit were the divergence of Q on the 100 m grid: 10 times too little, because
   between two pixels the wind almost does not change, while in the mountains the snow lifted stops at the first hollow.
Checked on a real case for the first time on 20-21 Dec 2026 (15 cm of new snow, then north-west wind): see README.
Output neve/tv.png (100 m): R = net deposit cm 72 h, G = net erosion cm 72 h, B = hours of transport (0..72);
neve/tv.json: time, wind factor per step, loaded aspects above 1800 m, stations (anemometer hours above the
threshold, snow sensor rise / fall in windy dry hours). exit 0 = new, 1 = nothing new."""
import os, sys, json, datetime, time
import numpy as np
from PIL import Image
from scipy.ndimage import map_coordinates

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
FETCH = 100.                      # m of exposed terrain to load the wind with snow: tuned on the snow sensors of 21 Dec 2026


def wind(t, gust=False):
    """AROME HD 10 m u, v (m/s) of hour t on the archive cut (rows from the south), archived if fetched; gust: u, v, gust"""
    d = os.path.join(ST, 'vento', f'{t:%Y-%m-%d}'); fn = os.path.join(d, f'{t:%H}.png')
    if os.path.exists(fn):
        a = np.asarray(Image.open(fn)).astype(np.float32)
        return ((a[..., 0] - 128) / 4, (a[..., 1] - 128) / 4) + ((a[..., 2] / 2,) if gust else ())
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
        return ((cut[..., 0].astype(np.float32) - 128) / 4, (cut[..., 1].astype(np.float32) - 128) / 4) + ((cut[..., 2].astype(np.float32) / 2,) if gust else ())
    return None


def shift(a, di, dj):
    """b[i, j] = a[i + di, j + dj] (0 outside)"""
    b = np.zeros_like(a); H_, W_ = a.shape
    b[max(0, -di):H_ - max(0, di), max(0, -dj):W_ - max(0, dj)] = a[max(0, di):H_ - max(0, -di), max(0, dj):W_ - max(0, -dj)]
    return b


def riparo(Z, c):
    """shelter from the wind that comes from direction class c (0 = north, clockwise by 45 degrees): the highest angle
    (degrees) towards the terrain within 300 m upwind, like the Sx of Winstral et al. 2002; < 0 = exposed"""
    a = c * np.pi / 4; best = np.full(Z.shape, -90, np.float32); f = np.hypot(round(np.cos(a)), round(np.sin(a)))
    for k in range(1, 4):
        if k * f > 3.3:
            break
        s = shift(Z, -k * round(np.cos(a)), k * round(np.sin(a)))
        np.maximum(best, np.degrees(np.arctan((s - Z) / (k * f * RES))), out=best, where=s > 0)
    return best


def porta(e, cls):
    """snow (kg/m2) carried downwind: every pixel receives from the pixels upwind with weights exp(-d / 200 m), in the
    direction class of each pixel; the sum of the weights is 1, so the snow is neither made nor lost"""
    out = np.zeros_like(e)
    for c in range(8):
        sel = cls == c
        if not sel.any():
            continue
        a = c * np.pi / 4; di, dj = -round(np.cos(a)), round(np.sin(a)); f = np.hypot(di, dj)
        s = np.zeros_like(e); wt = 0.
        for k in range(1, 7):
            w = np.exp(-k * f * RES / 200.); wt += w; s += w * shift(e, k * di, k * dj)
        out[sel] = (s / wt)[sel]
    return out


import comune, controllo


def stations_archive(days):
    """hourly station series from the archive (temp.py): {id: [name, x, y, z]}, {key: {id: {hour: value}}}"""
    try:
        meta = json.load(open(os.path.join(ST, 'stazioni.json')))
    except Exception:
        return {}, {}
    ser = {}
    for d in days:
        try:
            g = comune.giorno_stazioni(d)
        except Exception:
            continue
        for k in ('vv', 'vr', 'hs'):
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


def gelati(st):
    """segna (ultimo valore 1) gli anemometri sopra i 2000 m quasi fermi per 72 ore mentre quelli vicini hanno raffiche forti:
    durante la nevicata si coprono di brina e misurano quasi zero (Rocca dell'Abisso, 18-20 dic 2026: raffica massima
    20 km/h, 77-94 km/h a Limone, Malanotte e Colle della Lombarda, tutti piu' in basso)"""
    v = [s for s in st if s[6] is not None and s[3] >= 1500]
    for s in st:
        o = [q[6] for q in v if q is not s and np.hypot(q[1] - s[1], q[2] - s[2]) < 40000]
        s.append(int(s[6] is not None and s[3] >= 2000 and len(o) >= 3 and s[6] < float(np.median(o)) / 3))


def main():
    now = nf.adesso()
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
    SX = [riparo(Zf, c) for c in range(8)]                         # shelter for each of the 8 wind directions
    aperto = np.clip(1 - comune.bosco()[0] / .3, 0, 1)             # in the wood (from 30 % of crowns) the wind does not move the snow
    tiene = np.clip((55 - np.degrees(sl)) / 10, 0, 1)             # over 45-55 degrees the snow does not stay
    facs = []; loo = [[], []]
    for s in steps:
        uv = wind(s, True)
        Tz = nf.temp_at(s, Zf, (ii, jj))
        if Tz is None:
            Tz = nf.temp_at(s - datetime.timedelta(hours=1), Zf, (ii, jj))
        if uv is None or Tz is None:
            facs.append(None); continue
        u = map_coordinates(uv[0], [fi, fj], order=1); v = map_coordinates(uv[1], [fi, fj], order=1)
        gu = map_coordinates(uv[2], [fi, fj], order=1)
        sp = np.hypot(u, v); th = np.arctan2(-u, -v)
        Os = np.clip(sl * np.cos(th - xi) / (2 * np.radians(45)), -.5, .5)
        th2 = th - .5 * Os * np.sin(2 * (xi - th))
        ww = 1 + vt.GS * Os + vt.GC * cu
        sp2 = sp * ww; sg = np.maximum(gu - sp, 0) * ww / 3          # gust = mean + 3 standard deviations
        del u, v, sp, Os, gu, ww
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
        # the transport grows with the 4th power of the wind: the gusts carry snow also when the mean wind is under the
        # threshold. Mean of Q over the oscillation of the wind in the hour (3 values: mean, mean -+ 1,73 sigma)
        q = sum(w * np.maximum(np.maximum(sp2 + k * sg, 0) ** 4.04 - Ut ** 4.04, 0) for k, w in ((-1.732, 1 / 6), (0, 2 / 3), (1.732, 1 / 6)))
        q *= 2.2e-6 * aperto * np.clip(A / 1., 0, 1)                        # kg / m / s; less than 1 cm of loose snow: less to carry
        q[~ok] = 0
        hrs += (q > 1e-4) * STEP
        cls = np.round(th2 / (np.pi / 4)).astype(int) % 8             # direction the wind comes from, 8 classes
        sx = np.choose(cls, SX)
        rhoA = 67.9 + 51.3 * np.exp(np.minimum(Tz, 2) / 2.6)
        # taken away where the terrain is exposed (all under 0 degrees of shelter, nothing over 8)
        e = np.minimum(q * STEP * 3600 / FETCH * np.clip(1 - sx / 8, 0, 1) * 100 / rhoA, A)      # cm of loose snow
        A -= e; ero += e
        # it lands where the wind drops (from 5 degrees of shelter, all over 15); what does not land goes on downwind
        m = e * rhoA / 100; cade = np.clip((sx - 5) / 10, 0, 1) * tiene
        for _ in range(4):
            m = porta(m, cls); d = m * cade; dep += d * 100 / RHO_SLAB; m -= d
        del m, d, e, q, sx, cls, cade, Tz, Ut, hn, sp2, sg, th, th2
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
    hsr = ser.get('hs', {})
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
        g = ser.get('vr', {}).get(sid); g = [g[k] for k in keys if k in g] if g else []
        rec.append(round(float(max(g)), 1) if g else None)
        st.append(rec)
    gelati(st)
    m = {'made': datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%MZ'), 't': f'{last:%Y-%m-%dT%H:00}',
         'passi': [f'{s:%Y-%m-%dT%H:00}' for s in steps], 'fattore_vento': facs, 'esposizioni_caricate': esp,
         'disgelo_da': f'{tmin:%Y-%m-%dT%H:00}' if tmin else None,
         'grid': {'x0': X0, 'y0': Y0, 'res': RES, 'w': W, 'h': H},
         'st': st}   # st: name, x, y, z, anemometer hours >= 5 m/s in 72 h, max mean wind m/s, max gust m/s, 1 = frozen (gelati)
    json.dump(m, open(os.path.join(D, 'tv.json'), 'w'), ensure_ascii=False, separators=(',', ':'))
    l0 = np.mean(loo[0]) if loo[0] else float('nan'); l1 = np.mean(loo[1]) if loo[1] else float('nan')
    print(f'  trasporto: {len([f for f in facs if f])} passi, fattore vento {min([f for f in facs if f] or [1]):.2f}..'
          f'{max([f for f in facs if f] or [1]):.2f} (errore anemometri {l0:.2f} -> {l1:.2f} m/s), accumulo max {dep.max():.0f} cm, '
          f'erosione max {ero.max():.0f} cm, neve ancora sollevabile {(A > 0).mean() * 100:.0f}% del territorio; esposizioni {esp}; '
          f'stato della superficie dal rigelo in {used_rg} passi su {len(steps)}; {time.time() - t0:.0f} s')
    return 0


if __name__ == '__main__':
    sys.exit(main())
