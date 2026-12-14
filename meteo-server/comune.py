"""Pieces shared by the snow scripts, so that every layer works on the same snow and the same snowfall.

neve_al_suolo(): snow depth (cm) exactly like the Neve al suolo layer of the page (neve.py meta.json + s.png).
neve_presente(): where there is snow for Rigelo, Neve ventata and Strati deboli: Neve al suolo >= 5 cm, or >= 2 cm
  of fresh snow in the last 72 h (nevefresca.py, which runs first). Before 14 Dec 2026 these layers used only the
  pixels the satellite had seen with snow, which left out 31 % of the snow (clouds, shadows).
Nevicata: one snowfall for all the layers. AROME HD hourly precipitation scaled, hour by hour, by measured /
  computed at the ARPA rain gauges (sums over 5 hours, gauges within ~20 km; snow undercatch of the gauges +25 %
  below +1 degC), then share of snow from the temperature of every height and new snow density (Hedstrom & Pomeroy).
  Why the gauges and not the snow sensors: the sensors move by 5-15 cm a day without any snowfall; on 9-11 Dec 2026
  AROME carried up to 17 mm a day of the border crests into Piemonte valleys where the gauges measured 1-2 mm.
  The factor of every hour is archived (storico/precip_fattore/AAAA-MM-GG/HH.png, 2,5 km, 128 + 40 ln(factor))."""
import os, json, gzip, datetime
import numpy as np
from PIL import Image
from scipy.ndimage import map_coordinates
import nevefresca as nf

X0, Y0, RES, W, H = nf.X0, nf.Y0, nf.RES, nf.W, nf.H
GR = 2500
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


class Nevicata:
    def __init__(self, Zf, fi, fj, ii, jj):
        self.Zf, self.fi, self.fj, self.rows = Zf, fi, fj, (ii, jj)
        self.ci, self.cj = (ii + .5) * RES / GR - .5, (jj + .5) * RES / GR - .5
        gx = X0 + GR * (np.arange(GW) + .5); gy = Y0 - GR * (np.arange(GH) + .5)
        self.GX, self.GY = np.meshgrid(gx, gy)
        try:
            info = json.load(open(os.path.join(nf.ST, 'stazioni.json'))).get('p', {})
        except Exception:
            info = {}
        self.ids = list(info)
        self.x = np.array([info[s][1] for s in self.ids], float); self.y = np.array([info[s][2] for s in self.ids], float)
        self.z = np.array([info[s][3] for s in self.ids], np.float32)
        from pyproj import Transformer
        lon, lat = Transformer.from_crs(32632, 4326, always_xy=True).transform(self.x, self.y)
        self.pi, self.pj = (lat - 37.5) / .01 - nf.I0, (lon + 12) / .01 - nf.J0
        self.ri, self.rj = (Y0 - self.y) / RES - .5, (self.x - X0) / RES - .5
        self.obs = {}; self.mod = {}; self.days = set(); self.cache = {}

    def _day(self, d):
        if d in self.days:
            return
        self.days.add(d)
        try:
            g = json.load(gzip.open(os.path.join(nf.ST, 'stazioni', f'{d:%Y-%m-%d}.json.gz'))).get('p', {})
        except Exception:
            return
        import controllo
        bad = controllo.scarti(nf.ST, 'p')                       # blocked, frozen or broken gauges (controllo.py)
        g = {s: [None if f'{d:%Y-%m-%d}T{h:02d}:00' in bad.get(s, ()) else x for h, x in enumerate(v)] for s, v in g.items()}
        for h in range(24):
            self.obs[datetime.datetime.combine(d, datetime.time(h))] = np.array(
                [np.nan if g.get(s) is None or g[s][h] is None else g[s][h] for s in self.ids], float)

    def _gauges(self, t):
        """gauge value and model at the gauges for hour t (label = end of the hour, like the archive)"""
        self._day(t.date())
        if t not in self.mod:
            P = nf.precip(t)
            self.mod[t] = None if P is None else map_coordinates(P, [self.pi, self.pj], order=1)
        return self.obs.get(t), self.mod[t]

    def factor(self, t):
        """100 m factor for hour t (1 where there are no gauges)"""
        if t in self.cache:
            return self.cache[t]
        if not len(self.ids):
            return np.float32(1)
        so = np.zeros(len(self.ids)); sm = np.zeros(len(self.ids)); n = np.zeros(len(self.ids))
        for k in range(-2, 3):
            tk = t + datetime.timedelta(hours=k)
            o, m = self._gauges(tk)
            if o is None or m is None:
                continue
            ok = np.isfinite(o)
            Tt = nf.temp_at(tk, self.z, (self.ri, self.rj))
            under = 1.25 if Tt is None else np.where(Tt < 1, 1.25, 1.)
            so += np.where(ok, np.nan_to_num(o) * under, 0); sm += np.where(ok, m, 0); n += ok
        g = n >= 3
        if g.sum() < 3:
            F = np.float32(1)
        else:
            lr = np.log((so[g] + .2) / (sm[g] + .2))
            w = np.exp(-((self.GX[..., None] - self.x[g]) ** 2 + (self.GY[..., None] - self.y[g]) ** 2) / (2 * 20000.0 ** 2))
            Fg = np.exp(np.clip((w * lr).sum(-1) / (w.sum(-1) + .3), np.log(.05), np.log(3)))
            d = os.path.join(nf.ST, 'precip_fattore', f'{t:%Y-%m-%d}'); os.makedirs(d, exist_ok=True)
            Image.fromarray(np.clip(np.round(128 + 40 * np.log(Fg)), 0, 255).astype(np.uint8), 'L').save(os.path.join(d, f'{t:%H}.png'))
            F = map_coordinates(Fg, [self.ci, self.cj], order=1, mode='nearest').astype(np.float32)
        if len(self.cache) > 6:
            self.cache.pop(next(iter(self.cache)))
        self.cache[t] = F
        return F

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
        return (Pz * np.clip((1.5 - Ta) / 2, 0, 1) * 100 / (67.9 + 51.3 * np.exp(np.minimum(Ta, 2) / 2.6))).astype(np.float32)
