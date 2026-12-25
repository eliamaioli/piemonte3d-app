"""Quality control of the ARPA stations (from 14 Dec 2026): values that make no sense are thrown away before any
layer uses them; the raw archive (storico/stazioni) keeps everything as measured.

Run by temp.py, that downloads all the stations every hour (7 days of hourly values). Tests, hour by hour:
- out of range (e.g. temperature beyond -45..+40 degC, snow depth beyond -10..800 cm, rain over 50 mm in one hour);
- stuck sensor: the same temperature for 6+ hours (humidity 24+ h) while the stations around change;
- spike: a jump out and back in one hour (temperature > 5 degC, snow depth > 20 cm) that the stations around do not have;
- snow depth: more than 60 cm above the usual value of the sensor while the ones around have not risen;
- frozen anemometer: 0 m/s for 12+ hours while the anemometers within 30 km have > 3 m/s;
- rain gauge: a whole day at 0 while the gauges within 15 km have >= 15 mm (blocked or frozen), or >= 40 mm while they
  have < 1 mm (isolated, broken). ARPA publishes the rain of 10 minutes once an hour: the day is the sum x 6;
- radiometer: sun at night, or much more than every radiometer around.
A temperature that stays far from its neighbours day and night is only reported ('note'), not removed: in the valleys
and on the hills of Piemonte real cold pools and inversions give 5-9 degC (checked 8-14 Dec 2026 against the profile).
Output: storico/controllo/scarti.json = {key: {sensor: [hours]}}, note = {key: {sensor: reason}}; daily copy."""
import os, json
import numpy as np

RANGE = {'t': (-45, 40), 'hs': (-10, 800), 'p': (0, 50), 'vv': (0, 60), 'vr': (0, 90), 'rad': (-15, 1400), 'ur': (1, 100.5),
         'dv': (0, 360)}


def _runs(x):
    """start, length of runs of identical (non-NaN) values"""
    out, s = [], 0
    for i in range(1, len(x) + 1):
        if i == len(x) or not (x[i] == x[i - 1]) or np.isnan(x[i]):
            if i - s > 1 and not np.isnan(x[s]):
                out.append((s, i - s))
            s = i
    return out


def _neigh(X, Y, Z, r, dz=None):
    D = np.hypot(X[:, None] - X, Y[:, None] - Y)
    N = (D < r) & (D > 0)
    if dz is not None:
        N &= np.abs(Z[:, None] - Z) < dz
    return [np.where(N[i])[0] for i in range(len(X))]


def controlla(S):
    """S = {key: {sensor: (name, x, y, z, {hour 'AAAA-MM-GGTHH:00': value})}} -> (bad {key: {sensor: [hours]}}, note)"""
    bad, note = {}, {}
    for key, st in S.items():
        ids = list(st)
        if not ids:
            continue
        hrs = sorted({h for v in st.values() for h in v[4]})
        hi = {h: k for k, h in enumerate(hrs)}
        M = np.full((len(ids), len(hrs)), np.nan)
        for i, s in enumerate(ids):
            for h, v in st[s][4].items():
                try:
                    M[i, hi[h]] = float(v)
                except (TypeError, ValueError):
                    pass
        X = np.array([st[s][1] for s in ids], float); Y = np.array([st[s][2] for s in ids], float)
        Z = np.array([st[s][3] for s in ids], float)
        B = np.zeros_like(M, bool)
        lo, hi_ = RANGE.get(key, (-1e9, 1e9))
        B |= (M < lo) | (M > hi_)
        Mv = np.where(B, np.nan, M)
        why = {}
        def mark(i, cols, reason):
            B[i, cols] = True; why.setdefault(ids[i], set()).add(reason)
        for i in np.where(B.any(1))[0]:
            why.setdefault(ids[i], set()).add('fuori scala')
        if key in ('t', 'hs', 'ur', 'vv'):
            nb = _neigh(X, Y, Z, 30000 if key != 't' else 25000, 600 if key in ('t', 'ur') else None)
        if key in ('t', 'ur'):
            n_st = 6 if key == 't' else 24
            for i in range(len(ids)):
                if len(nb[i]) < 2:
                    continue
                for s0, L in _runs(Mv[i]):
                    if L < n_st or (key == 'ur' and Mv[i, s0] >= 99):
                        continue
                    seg = Mv[nb[i], s0:s0 + L]
                    if np.nanmedian(np.nanmax(seg, 1) - np.nanmin(seg, 1)) >= (1.5 if key == 't' else 10):
                        mark(i, slice(s0, s0 + L), f'ferma {L} ore')
        if key in ('t', 'hs'):
            thr = 5 if key == 't' else 20
            d1 = np.diff(Mv, axis=1)
            for i in range(len(ids)):
                for h in np.where((np.abs(d1[i, :-1]) > thr) & (np.abs(d1[i, 1:]) > thr) & (np.sign(d1[i, :-1]) != np.sign(d1[i, 1:])))[0]:
                    o = nb[i]
                    if len(o) == 0 or np.nanmedian(np.abs(d1[o, h])) < thr / 2.5:
                        mark(i, h + 1, 'picco isolato')
        if key == 'vv':
            for i in range(len(ids)):
                if len(nb[i]) < 2:
                    continue
                z = np.r_[False, Mv[i] == 0, False].astype(int); e = np.diff(z); st_, en = np.where(e == 1)[0], np.where(e == -1)[0]
                for a, b in zip(st_, en):
                    if b - a >= 12 and np.nanmedian(Mv[nb[i], a:b]) > 3:
                        mark(i, slice(a, b), f'anemometro fermo (gelato?) {b - a} ore')
        if key == 'rad':
            # clear-sky radiation (Haurwitz, more with height) one hour before or after (timing of the values): a sensor far above
            # it, or with sun at night while the others around are dark, is wrong
            from pyproj import Transformer
            lon, lat = Transformer.from_crs(32632, 4326, always_xy=True).transform(X, Y)
            import datetime
            tt = np.array([datetime.datetime.fromisoformat(h).timestamp() for h in hrs])
            def mu(ts):
                doy = np.array([datetime.datetime.utcfromtimestamp(t).timetuple().tm_yday for t in ts])
                dec = np.radians(23.44) * np.sin(2 * np.pi * (284 + doy) / 365)
                hr = (ts % 86400) / 3600 + lon[:, None] / 15 - 12
                la = np.radians(lat)[:, None]
                return np.clip(np.sin(la) * np.sin(dec) + np.cos(la) * np.cos(dec) * np.cos(np.radians(15 * hr)), 0, 1)
            m1, m2 = mu(tt - 3600), mu(tt + 3600)
            cs = 1098 * np.maximum(m1, m2) * np.exp(-.057 / np.maximum(np.maximum(m1, m2), .05)) * (1 + Z[:, None] / 10000)
            nb = _neigh(X, Y, Z, 30000)
            for i in range(len(ids)):
                with np.errstate(invalid='ignore'):
                    b2 = Mv[i] > 1.25 * cs[i] + 60
                    b1 = np.zeros(len(hrs), bool)
                    if len(nb[i]) >= 2:
                        b1 = (Mv[i] > 30) & (np.nanmedian(Mv[nb[i]], 0) < 5) & (cs[i] < 1)
                if b1.any():
                    mark(i, np.where(b1)[0], 'sole di notte')
                if b2.any():
                    mark(i, np.where(b2)[0], 'più del cielo sereno')
        if key == 'p':
            nb = _neigh(X, Y, Z, 15000)
            days = sorted({h[:10] for h in hrs})
            for d in days:
                cols = [hi[h] for h in hrs if h.startswith(d)]
                if len(cols) < 18:
                    continue
                with np.errstate(invalid='ignore'):
                    tot = np.where(np.isnan(Mv[:, cols]).mean(1) > .25, np.nan, 6 * np.nansum(Mv[:, cols], 1))   # every value is the rain of 10 minutes in one hour: x 6
                for i in range(len(ids)):
                    o = [j for j in nb[i] if np.isfinite(tot[j])]
                    if len(o) < 3 or not np.isfinite(tot[i]):
                        continue
                    m = float(np.median(tot[o]))
                    if tot[i] == 0 and m >= 15:
                        mark(i, cols, f'{d}: 0 mm con le vicine a {m:.0f} mm (bloccato o gelato?)')
                    elif tot[i] >= 40 and m < 1:
                        mark(i, cols, f'{d}: {tot[i]:.0f} mm con le vicine a {m:.1f} mm')
        if key == 'hs':
            # hours at a false depth (Niquidetto, 20 Dec 2026: 180 cm for 7 hours with 25 on the ground): over 60 cm more than its
            # usual value while the sensors around have not risen
            with np.errstate(invalid='ignore'):
                dv = Mv - np.array([np.nanmedian(v) if np.isfinite(v).any() else np.nan for v in Mv])[:, None]
            for i in range(len(ids)):
                for h in np.where(np.nan_to_num(dv[i]) > 60)[0]:
                    o = dv[nb[i], h] if len(nb[i]) else np.zeros(0); o = o[np.isfinite(o)]
                    if len(o) and dv[i, h] - np.median(o) > 60:
                        mark(i, h, 'altezza falsa')
            for i in range(len(ids)):
                if np.nanmin(Mv[i], initial=0) < -2:
                    note.setdefault(key, {})[ids[i]] = f'{st[ids[i]][0]}: zero spostato ({np.nanmin(Mv[i]):.0f} cm senza neve), valori negativi letti come 0'
        if key == 't':
            nb2 = _neigh(X, Y, Z, 25000, 300)
            for i in range(len(ids)):
                o = nb2[i]
                if len(o) < 3:
                    continue
                with np.errstate(invalid='ignore'):
                    r = Mv[i] - np.nanmedian(Mv[o] + (Z[o, None] - Z[i]) * .005, 0)
                if np.isfinite(r).sum() < 48:
                    continue
                md = np.nanmedian(r); mad = np.nanmedian(np.abs(r - md))
                if abs(md) > 4 and mad < 1.5:
                    note.setdefault(key, {})[ids[i]] = f'{st[ids[i]][0]}: sempre {md:+.0f} °C rispetto alle vicine, giorno e notte (sito particolare o starata?): tenuta'
        for i in np.where(B.any(1))[0]:
            bad.setdefault(key, {})[ids[i]] = [hrs[k] for k in np.where(B[i])[0]]
            note.setdefault(key, {}).setdefault(ids[i], f'{st[ids[i]][0]}: ' + ', '.join(sorted(why.get(ids[i], {'scartata'}))) + f' ({int(B[i].sum())} ore scartate)')
    return bad, note


def salva(ST, bad, note, day):
    d = os.path.join(ST, 'controllo'); os.makedirs(d, exist_ok=True)
    js = {'giorno': day, 'scarti': bad, 'note': note}
    for f in ('scarti.json', day + '.json'):
        json.dump(js, open(os.path.join(d, f), 'w'), ensure_ascii=False, separators=(',', ':'))


_CACHE = {}


def scarti(ST, key):
    """{sensor: set(hours)} thrown away by the last control (empty if there is none)"""
    if ST not in _CACHE:
        try:
            _CACHE[ST] = json.load(open(os.path.join(ST, 'controllo', 'scarti.json'))).get('scarti', {})
        except Exception:
            _CACHE[ST] = {}
    return {s: set(h) for s, h in _CACHE[ST].get(key, {}).items()}
