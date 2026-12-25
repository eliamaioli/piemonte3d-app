"""Situazione attuale: air temperature now from the ARPA Piemonte thermometers, and a daily archive of the station data.

temp/meta.json + temp/r.png: temperature of the last complete hour.
  T(x, y, z) = profile(z) + departure(x, y)
  profile = two straight lines with height that meet at zb (fitted between 200 and 2900 m: catches the inversion)
  departure = what the stations differ from the profile, spread on the 2,5 km grid (weights ~20 km)
  r.png: departure in tenths of degC + 12,7 (0..254), 84 x 108 cells. The page applies the formula on every pixel.
Archive (folder STORICO, default OUT/storico; the workflow keeps it in the branch "storico"):
storico/temp/AAAA-MM-GG.json + AAAA-MM-GG/HH.png: the reconstructed temperature of every hour (UTC), the same
  formula as above: json {hour: [zb, c0, c1, c2, stations, error]}, HH.png = departures as in r.png.
  With the DEM it gives the temperature on every slope at any past hour.
storico/stazioni/AAAA-MM-GG.json.gz: hourly values of every ARPA station for one UTC day (temperature, snow depth, wind,
  humidity, rain, gusts, radiation) and storico/stazioni.json with name, position and height. ARPA keeps only 7 days online: this
  keeps the whole season (history of the snowpack for the avalanche work).
  storico/stazioni.json: name, x, y, height of the stations.
exit 0 = something new, 1 = nothing new."""
import os, sys, json, gzip, datetime, concurrent.futures
import scarica
import numpy as np
from PIL import Image

OUT = sys.argv[1] if len(sys.argv) > 1 else '../out'
FORCE = '--force' in sys.argv
X0, Y0, GW, GH, GR = 313250, 5146100, 84, 108, 2500
A = 'https://www.arpa.piemonte.it/rischi_naturali/data/tr/'
PAR = {'terma': 't', 'nivo': 'hs', 'velv': 'vv', 'dirv': 'dv', 'igro': 'ur', 'pluv': 'p', 'velr': 'vr', 'radd': 'rad'}   # vr = gust m/s, rad = global radiation W/m2 (from 14 Dec 2026)


def get(u, tries=4, timeout=60):
    return scarica.get(u, tries, timeout)


def stations():
    """{param: {sensor: (name, x, y, z, {hour: value})}}"""
    jobs = []
    for p in PAR:
        for f in json.loads(get(A + p + '/' + p + '.geojson'))['features']:
            q = f['properties']
            if q.get('quote') is None or q.get('utm_x_wgs84') is None:
                continue
            jobs.append((p, q['sensor'], q['name'].title(), q['utm_x_wgs84'], q['utm_y_wgs84'], float(q['quote'])))

    def one(j):
        try:
            d = json.loads(get(A + j[0] + '/' + j[1] + '.geojson', tries=3))['properties']
        except Exception:
            return j, None
        k = [k for k in d if isinstance(d[k], dict)]
        return j, ({t: v['value'] for t, v in d[k[0]].items() if v.get('value') is not None} if k else None)
    S = {p: {} for p in PAR}
    with concurrent.futures.ThreadPoolExecutor(16) as ex:
        for j, ser in ex.map(one, jobs):
            if ser:
                S[j[0]][j[1]] = (j[2], j[3], j[4], j[5], ser)
    print('  stazioni ARPA', {p: len(v) for p, v in S.items()})
    return S


def fit(X, Y, Z, V):
    """profile with height (break height zb) + departures on the 2,5 km grid"""
    best = None
    for zb in range(200, 2901, 100):
        M = np.stack([np.ones_like(Z), np.minimum(Z, zb), np.maximum(Z - zb, 0)], 1)
        c, *_ = np.linalg.lstsq(M, V, rcond=None); e = ((M @ c - V) ** 2).sum()
        if best is None or e < best[0]:
            best = (e, zb, c)
    _, zb, c = best
    prof = lambda z: c[0] + c[1] * np.minimum(z, zb) + c[2] * np.maximum(z - zb, 0)
    return zb, c, prof, V - prof(Z)


def spread(X, Y, r, gx, gy):
    w = np.exp(-((gx[..., None] - X) ** 2 + (gy[..., None] - Y) ** 2) / (2 * 20000.0 ** 2))
    return (w * r).sum(-1) / (w.sum(-1) + 0.3)


def hour(T, h, names=False):
    X, Y, Z, V, nm = [], [], [], [], []
    for s, (name, x, y, z, ser) in T.items():
        if h in ser and -45 < ser[h] < 45:
            X.append(x); Y.append(y); Z.append(z); V.append(float(ser[h])); nm.append(name)
    out = tuple(map(np.array, (X, Y, Z, V)))
    return out + (nm,) if names else out


def loo(X, Y, r):
    """error leaving one station out at a time (profile kept, departures without the station)"""
    w = np.exp(-((X[:, None] - X) ** 2 + (Y[:, None] - Y) ** 2) / (2 * 20000.0 ** 2)); np.fill_diagonal(w, 0)
    return float(np.mean(np.abs((w * r).sum(1) / (w.sum(1) + 0.3) - r)))


def main():
    S = stations()
    T = S['terma']
    if len(T) < 100:
        print('  troppi pochi termometri'); return 1
    new = False
    # ---- archive, one file per UTC day; a day is rewritten only if it now has at least as many values
    ST = os.environ.get('STORICO') or os.path.join(OUT, 'storico')
    da = os.path.join(ST, 'stazioni'); os.makedirs(da, exist_ok=True)
    meta = {PAR[p]: {s: v[:4] for s, v in S[p].items()} for p in PAR}
    fs = os.path.join(ST, 'stazioni.json')
    try:
        old = json.load(open(fs))
    except Exception:
        old = {}
    for k, v in meta.items():
        old.setdefault(k, {}).update({s: list(x) for s, x in v.items()})
    json.dump(old, open(fs, 'w'), ensure_ascii=False, separators=(',', ':'))
    days = sorted({t[:10] for p in S for v in S[p].values() for t in v[4]})
    for d in days:
        rec, n = {'giorno': d, 'ore': 'UTC'}, 0
        for p in PAR:
            rec[PAR[p]] = {}
            for s, v in S[p].items():
                row = [v[4].get(f'{d}T{h:02d}:00') for h in range(24)]
                if any(x is not None for x in row):
                    rec[PAR[p]][s] = [None if x is None else round(float(x), 1) for x in row]
                    n += sum(x is not None for x in row)
        rec['n'] = n
        fn = os.path.join(da, d + '.json.gz')
        try:
            on = json.load(gzip.open(fn))['n']
        except Exception:
            on = -1
        now = datetime.datetime.now(datetime.timezone.utc)
        if d == f'{now:%Y-%m-%d}':                               # working copy with the last hours for the snow layers (comune.giorno_stazioni), not archived
            dw = os.environ.get('STAZIONI_OGGI', '/tmp/stazioni'); os.makedirs(dw, exist_ok=True)
            with gzip.open(os.path.join(dw, d + '.json.gz'), 'wt', compresslevel=1) as g:
                json.dump(rec, g, separators=(',', ':'))
        if d == f'{now:%Y-%m-%d}' and on >= 0 and now.hour % 6 and not FORCE:
            continue
        if n > on or (n == on and FORCE):
            with gzip.open(fn, 'wt', compresslevel=9) as g:
                json.dump(rec, g, separators=(',', ':'))
            new = new or n > on
    # ---- quality control (controllo.py): nonsense values out of every layer, raw archive untouched
    import controllo
    H = {PAR[p]: {s: v[:4] + ({t: x for t, x in v[4].items() if t.endswith(':00')},) for s, v in S[p].items()} for p in PAR}
    bad, note = controllo.controlla(H)
    controllo.salva(ST, bad, note, days[-1] if days else '')
    print('  controllo stazioni: scartate', {k: len(v) for k, v in bad.items()}, '; note', {k: len(v) for k, v in note.items()})
    for s, hh in bad.get('t', {}).items():
        if s in T:
            hb = set(hh); T[s] = T[s][:4] + ({t: x for t, x in T[s][4].items() if t[:13] + ':00' not in hb},)
    cnt = {}
    for v in T.values():
        for t in v[4]:
            cnt[t] = cnt.get(t, 0) + 1
    gx = X0 + GR * (np.arange(GW) + .5); gy = Y0 - GR * (np.arange(GH) + .5)
    GX, GY = np.meshgrid(gx, gy)
    top7 = sorted(cnt.values())[len(cnt) // 2]          # typical number of thermometers in an hour
    # ---- archive of the reconstructed temperature, hour by hour
    dtp = os.path.join(ST, 'temp'); os.makedirs(dtp, exist_ok=True)
    for d in days:
        fj = os.path.join(dtp, d + '.json'); os.makedirs(os.path.join(dtp, d), exist_ok=True)
        try:
            P = json.load(open(fj))
        except Exception:
            P = {}
        ch = False
        for hh in range(24):
            h = f'{d}T{hh:02d}:00'
            if cnt.get(h, 0) < 0.8 * top7 or (h in P and P[h][4] >= cnt[h] and not FORCE):
                continue
            X, Y, Z, V = hour(T, h)
            zb, c, prof, r = fit(X, Y, Z, V)
            Image.fromarray(np.clip(np.round((spread(X, Y, r, GX, GY) + 12.7) * 10), 0, 254).astype(np.uint8), 'L').save(
                os.path.join(dtp, d, f'{hh:02d}.png'), optimize=True)
            P[h] = [zb] + [round(float(x), 6) for x in c] + [len(V), round(loo(X, Y, r), 2)]
            ch = True
        if ch:
            json.dump(dict(sorted(P.items())), open(fj, 'w'), separators=(',', ':'))
            new = True
    # ---- temperature now: last hour with (almost) all the thermometers
    hrs = sorted(cnt)[-8:]
    top = max(cnt[h] for h in hrs)
    h = [h for h in hrs if cnt[h] >= 0.85 * top][-1]
    X, Y, Z, V, nm = hour(T, h, names=True)
    zb, c, prof, r = fit(X, Y, Z, V)
    mae = loo(X, Y, r)
    R = spread(X, Y, r, GX, GY)
    dt = os.path.join(OUT, 'temp'); os.makedirs(dt, exist_ok=True)
    try:
        om = json.load(open(os.path.join(dt, 'meta.json')))
    except Exception:
        om = {}
    if om.get('t') == h and not FORCE and not new:
        print('  temperatura: ora', h, 'già pubblicata'); return 1
    Image.fromarray(np.clip(np.round((R + 12.7) * 10), 0, 254).astype(np.uint8), 'L').save(os.path.join(dt, 'r.png'), optimize=True)
    m = {'made': datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%MZ'), 't': h, 'n': len(V),
         'zb': zb, 'c': [round(float(x), 6) for x in c], 'mae': round(mae, 2),
         'grid': {'x0': X0, 'y0': Y0, 'res': GR, 'w': GW, 'h': GH},
         'st': [[nm[i], int(X[i]), int(Y[i]), int(Z[i]), round(float(V[i]), 1)] for i in range(len(V))]}
    json.dump(m, open(os.path.join(dt, 'meta.json'), 'w'), ensure_ascii=False, separators=(',', ':'))
    print(f'  temperatura {h} UTC: {len(V)} termometri, rottura {zb} m, '
          f'{prof(500.):+.1f} a 500 m, {prof(1500.):+.1f} a 1500 m, {prof(2500.):+.1f} a 2500 m, errore {mae:.1f}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
