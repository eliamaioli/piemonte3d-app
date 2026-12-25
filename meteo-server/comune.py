"""Pieces shared by the snow scripts, so that every layer works on the same snow and the same snowfall.

neve_al_suolo(): snow depth (cm) exactly like the Neve al suolo layer of the page (neve.py meta.json + s.png).
neve_presente(): where there is snow for Rigelo, Neve ventata and Strati deboli: Neve al suolo >= 5 cm, or >= 2 cm
  of fresh snow in the last 72 h (nevefresca.py, which runs first). Before 14 Dec 2026 these layers used only the
  pixels the satellite had seen with snow, which left out 31 % of the snow (clouds, shadows).
Nevicata: one snowfall for all the layers. AROME HD hourly precipitation scaled, hour by hour, by measured / computed
  (stations within ~20 km), then share of snow from the temperature of every height and new snow density (Hedstrom &
  Pomeroy). Two factors: the snow with the ARPA snow sensors (rise of the snow depth over 24 hours), the rain with the
  rain gauges, only above +1 degC.
  Until 25 Dec 2026 there was one factor from the rain gauges, wrong twice: below 0 degC they freeze (measured / AROME
  2-9 % below 0 degC), and the ARPA value is the rain of 10 minutes, not of the hour. The fresh snow came out 4-5 times
  too low. 54 snow sensors, night of 19-20 Dec 2026, leaving out the station itself: measured 12 cm (median), AROME HD
  alone 25, old factor 4, this one 17; mean error 19 / 10 / 8 cm.
  The factors of every hour are archived (storico/precip_fattore/AAAA-MM-GG/HH.png, 2,5 km, 128 + 40 ln(factor), R snow,
  G rain; until 25 Dec 2026 grey, the old one)."""
import os, json, gzip, datetime
import numpy as np
from PIL import Image
from scipy.ndimage import map_coordinates
import nevefresca as nf

X0, Y0, RES, W, H = nf.X0, nf.Y0, nf.RES, nf.W, nf.H
GR = 2500
MM_ORA = 6                       # ARPA publishes, every hour, the rain of the last 10 minutes only: x 6 = mm/h
OGGI = os.environ.get('STAZIONI_OGGI', '/tmp/stazioni')


def quota_neve(T):
    """share of the precipitation that falls as snow"""
    return np.clip((1.5 - T) / 2, 0, 1)


def cm_per_mm(T):
    """cm of fresh snow per mm of water (Hedstrom & Pomeroy 1998)"""
    return 100 / (67.9 + 51.3 * np.exp(np.minimum(T, 2) / 2.6))
GW, GH = W * RES // GR + 1, H * RES // GR + 1


def neve_al_suolo(Z, sl, xi, out=None):
    """cm of snow like the page: b * (effective height - z0) x local factor, steep slopes less, satellite: < 20 % = 0"""
    out = out or nf.OUT
    try:
        m = json.load(open(os.path.join(out, 'neve', 'meta.json')))
    except Exception:
        return np.where(Z > 1500, 50., 0.).astype(np.float32)
    sd = np.degrees(sl)
    ze = Z - m['A'] * np.clip(sd / m['S'], 0, 1) * (1 - np.cos(xi)) / 2
    g = m['fgrid']; F = np.array(m['f'], np.float32).reshape(g['gh'], g['gw'])
    jj, ii = np.meshgrid(np.arange(W), np.arange(H))
    Fg = map_coordinates(F, [(ii + .5) * RES / g['res'] - .5, (jj + .5) * RES / g['res'] - .5], order=1, mode='nearest')
    hs = np.maximum(0, m['b'] * (ze - m['z0']) / 1000) * Fg * np.clip(1 - (sd - 38) / 22, .15, 1)
    try:
        sc = np.asarray(Image.open(os.path.join(out, 'neve', 's.png'))).astype(np.float32)
        seen = sc <= 200; fr = sc / 200
        hs = np.where(seen, np.where(fr < .2, 0, np.maximum(hs, 3) * np.clip(fr / .8, 0, 1)), hs)
    except Exception:
        pass
    return np.where(np.isfinite(Z), hs, 0).astype(np.float32)


def neve_presente(hs, out=None):
    out = out or nf.OUT
    snow = hs >= 5
    try:
        hn = np.asarray(Image.open(os.path.join(out, 'neve', 'hn.png')))
        snow |= hn[..., 2] >= 2
    except Exception:
        pass
    return snow


def bosco():
    """(chiome, ombra) 0..1 sulla griglia a 100 m dalla carta del bosco (territorio/bosco.png, 50 m: categoria x 4 + densita'):
    chiome = copertura degli alberi, che ferma il vento a terra; ombra = quanto coprono il cielo d'inverno (larici e latifoglie
    senza foglie poco, arbusti quasi niente). Zero dove la carta non arriva"""
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'territorio')
    c = np.zeros((H, W), np.float32); o = np.zeros((H, W), np.float32)
    try:
        m = json.load(open(os.path.join(d, 'bosco.json'))); b = np.asarray(Image.open(os.path.join(d, 'bosco.png')))
    except Exception as e:
        print('  bosco non disponibile', e); return c, o
    cat = np.arange(256) // 4; den = np.array([0, .15, .4, .75], np.float32)[np.arange(256) % 4]
    arb = np.isin(cat, (6, 17)); sempre = np.isin(cat, (8, 9, 10, 14))      # arbusteti; abeti, pini, pecci
    kc = np.where(arb, den * .2, den); ko = np.where(arb, den * .1, np.where(sempre, den, den * .35))
    for dy in (25, 75):
        r = np.floor((m['y0'] - (Y0 - RES * np.arange(H) - dy)) / m['res']).astype(int)
        for dx in (25, 75):
            q = np.floor((X0 + RES * np.arange(W) + dx - m['x0']) / m['res']).astype(int)
            v = np.where(((r >= 0) & (r < b.shape[0]))[:, None] & ((q >= 0) & (q < b.shape[1]))[None],
                         b[np.clip(r, 0, b.shape[0] - 1)][:, np.clip(q, 0, b.shape[1] - 1)], 0)
            c += kc[v] / 4; o += ko[v] / 4
    return c, o


def giorno_stazioni(d):
    """valori orari delle stazioni del giorno d: archivio (temp.py lo riscrive ogni 6 ore) o, se ne ha di piu', la copia di
    lavoro dell'ora (/tmp/stazioni), cosi' le ultime ore non restano senza misure. Con ORA le ore dopo sono tolte."""
    best = {}
    for f in (os.path.join(nf.ST, 'stazioni', f'{d:%Y-%m-%d}.json.gz'), os.path.join(OGGI, f'{d:%Y-%m-%d}.json.gz')):
        try:
            g = json.load(gzip.open(f))
            if g['n'] > best.get('n', -1):
                best = g
        except Exception:
            pass
    now = nf.adesso()
    if os.environ.get('ORA') and d == now.date():
        best = {k: {s: v[:now.hour + 1] + [None] * (23 - now.hour) for s, v in x.items()} if isinstance(x, dict) else x for k, x in best.items()}
    return best


class Nevicata:
    def __init__(self, Zf, fi, fj, ii, jj):
        self.Zf, self.fi, self.fj, self.rows = Zf, fi, fj, (ii, jj)
        self.ci, self.cj = (ii + .5) * RES / GR - .5, (jj + .5) * RES / GR - .5
        gx = X0 + GR * (np.arange(GW) + .5); gy = Y0 - GR * (np.arange(GH) + .5)
        self.GX, self.GY = np.meshgrid(gx, gy)
        try:
            info = json.load(open(os.path.join(nf.ST, 'stazioni.json')))
        except Exception:
            info = {}
        self.now = nf.adesso()
        self.S = {k: self._punti({s: v for s, v in info.get(k, {}).items() if k == 'p' or v[3] >= 900}) for k in ('p', 'hs')}
        q = self.S['p']; self.ids, self.x, self.y, self.z = q['ids'], q['x'], q['y'], q['z']      # pluviometri, per pioggia.py
        self.obs = {}; self.hs = {}; self.mod = {}; self.days = set(); self.cache = {}

    def _punti(self, info):
        """posizione delle stazioni: metri, righe di AROME HD e del DEM, pesi (20 km) sulla griglia di 2,5 km"""
        ids = list(info); x, y, z = (np.array([info[s][k] for s in ids], float) for k in (1, 2, 3))
        if not ids:
            return {'ids': ids, 'x': x, 'y': y, 'z': z}
        from pyproj import Transformer
        lon, lat = Transformer.from_crs(32632, 4326, always_xy=True).transform(x, y)
        return {'ids': ids, 'x': x, 'y': y, 'z': z, 'pi': (lat - 37.5) / .01 - nf.I0, 'pj': (lon + 12) / .01 - nf.J0,
                'r': ((Y0 - y) / RES - .5, (x - X0) / RES - .5),
                'w': np.exp(-((self.GX[..., None] - x) ** 2 + (self.GY[..., None] - y) ** 2) / (2 * 20000.0 ** 2))}

    def _day(self, d):
        if d in self.days:
            return
        self.days.add(d); G = giorno_stazioni(d)
        import controllo
        for k, dst, f in (('p', self.obs, MM_ORA), ('hs', self.hs, 1)):
            g = G.get(k)
            if not g:
                continue
            bad = controllo.scarti(nf.ST, k)                       # blocked or broken sensors (controllo.py)
            g = {s: [None if f'{d:%Y-%m-%d}T{h:02d}:00' in bad.get(s, ()) else x for h, x in enumerate(v)] for s, v in g.items()}
            for h in range(24):
                dst[datetime.datetime.combine(d, datetime.time(h))] = np.array(
                    [np.nan if g.get(s) is None or g[s][h] is None else g[s][h] * f for s in self.S[k]['ids']], float)

    def _mod(self, t):
        """AROME HD (mm) and measured air temperature at rain gauges and snow sensors in hour t"""
        if t not in self.mod:
            P = nf.precip(t) if t <= self.now else None
            self.mod[t] = None if P is None else {k: (map_coordinates(P, [q['pi'], q['pj']], order=1),
                                                      nf.temp_at(t, q['z'], q['r'])) for k, q in self.S.items() if q['ids']}
        return self.mod[t]

    def _gauges(self, t):
        """rain gauges (mm/h) and model at the gauges for hour t (label = end of the hour, like the archive)"""
        self._day(t.date()); m = self._mod(t)
        return self.obs.get(t), None if m is None or 'p' not in m else m['p'][0]

    def _hs(self, t):
        """snow depth at the sensors: median of the 5 hours around t (without the hours still to come)"""
        r = []
        for k in range(-2, 3):
            tk = t + datetime.timedelta(hours=k)
            if tk <= self.now:
                self._day(tk.date()); r.append(self.hs.get(tk))
        r = [a for a in r if a is not None]
        if not r:
            return None
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter('ignore'); return np.nanmedian(r, 0)

    def _fattori(self, t):
        """measured / AROME HD on the 2,5 km grid for hour t: (snow, rain)"""
        H = lambda k: t + datetime.timedelta(hours=k)
        n = []; r = []                                              # (log ratio, weight) of snow sensors and rain gauges
        # rain gauges only where it rains (above +1 degC: below they freeze and stay at 0), sums over 13 hours
        q = self.S['p']
        if q['ids']:
            so, sm, c = (np.zeros(len(q['ids'])) for _ in range(3))
            for k in range(-6, 7):
                if H(k) > self.now:
                    break
                o, _ = self._gauges(H(k)); m = self._mod(H(k))
                if o is None or m is None or m['p'][1] is None:
                    continue
                ok = np.isfinite(o) & (m['p'][1] > 1)
                so += np.where(ok, np.nan_to_num(o), 0); sm += np.where(ok, m['p'][0], 0); c += ok
            r.append((np.log((so + 1) / (sm + 1)), q['w'] * ((c >= 3) * np.minimum((so + sm) / 4, 1))))
        # snow sensors: rise of the snow depth in the 24 hours around, against the cm of snow of AROME HD
        q = self.S['hs']
        if q['ids']:
            a, b = H(-12), min(H(12), self.now); ha, hb = self._hs(a), self._hs(b); sm = np.zeros(len(q['ids'])); k = a
            while k < b:
                k += datetime.timedelta(hours=1); m = self._mod(k)
                if m is not None and m['hs'][1] is not None:
                    sm += m['hs'][0] * quota_neve(m['hs'][1]) * cm_per_mm(m['hs'][1])
            if ha is not None and hb is not None:
                d = (hb - ha) * 1.1                                  # +10 %: the new snow settles in the meantime
                ok = np.isfinite(d) & (sm > 1)
                n.append((np.log((np.maximum(np.nan_to_num(d), 0) + 1.5) / (sm + 1.5)), q['w'] * (ok * np.minimum(sm / 5, 1))))

        def campo(L):
            s = sum((w * l).sum(-1) for l, w in L); w = sum(w.sum(-1) for l, w in L)
            return np.exp(np.clip(s / (w + .3), np.log(.2), np.log(3))) if L else np.ones((GH, GW))
        return campo(n + [(l, w * .05) for l, w in r]), campo(r)

    def factor(self, t, cosa='neve'):
        """100 m factor for hour t, for the snow ('neve') or for the rain ('pioggia')"""
        if t not in self.cache:
            Fn, Fr = self._fattori(t)
            d = os.path.join(nf.ST, 'precip_fattore', f'{t:%Y-%m-%d}'); os.makedirs(d, exist_ok=True)
            Image.fromarray(np.clip(np.round(128 + 40 * np.log(np.dstack([Fn, Fr, np.ones_like(Fn)]))), 0, 255).astype(np.uint8), 'RGB').save(
                os.path.join(d, f'{t:%H}.png'))
            if len(self.cache) > 6:
                self.cache.pop(next(iter(self.cache)))
            self.cache[t] = {'neve': Fn, 'pioggia': Fr}
        return map_coordinates(self.cache[t][cosa], [self.ci, self.cj], order=1, mode='nearest').astype(np.float32)

    def neve(self, t, Ta=None):
        """fresh snow (cm) of hour t on the 100 m grid, or None if there is no precipitation data"""
        P = nf.precip(t)
        if P is None:
            return None
        if P.max() < .05:
            return np.zeros(self.Zf.shape, np.float32)
        if Ta is None:
            Ta = nf.temp_at(t, self.Zf, self.rows)
            if Ta is None:
                Ta = nf.temp_at(t - datetime.timedelta(hours=1), self.Zf, self.rows)
            if Ta is None:
                return None
        Pz = map_coordinates(P, [self.fi, self.fj], order=1) * self.factor(t)
        return (Pz * quota_neve(Ta) * cm_per_mm(Ta)).astype(np.float32)
