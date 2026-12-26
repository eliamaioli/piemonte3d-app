"""Neve per lo sci (from 14 Dec 2026): one map with the kind of snow you find on the surface, from the other snow layers
of this hour (nothing new is measured here, it only puts them together so they never disagree):
- Neve al suolo (neve.py) + Neve fresca (nevefresca.py) via comune.py: is there snow, how deep;
- Rigelo e croste (rigelo.py, rg.png): dry / crust / wet now, melt-freeze cycles, refrozen water;
- Neve ventata (trasporto.py, tv.png): wind deposits and erosion in 72 h;
- Strati deboli (rigelo.py, sd.png): surface hoar, faceted surface.
Classes, first that applies (codes of neve/ns.png channel R):
  1 poca neve (< 15 cm and no fresh snow): stones
  2 bagnata pesante (wet now, < 2 melt-freeze cycles)       3 trasformata molle (wet now, >= 2 cycles: spring snow)
  4 accumulo da vento (>= 5 cm in 72 h): slabs, uneven     5 polvere (>= 5 cm fresh in 72 h, dry)
  6 dura erosa dal vento (>= 3 cm blown away)              7 crosta spessa (>= 3 melt-freeze cycles or >= 4 mm of refrozen water: carries)
  8 crosta sottile (breaks under the skis)                9 brina di superficie
 10 vecchia asciutta sfaccettata (loose, sugary)         11 vecchia asciutta compatta
G = snow depth cm (max 255), B = fresh snow 72 h cm. neve/ns.json: hour (= hour of rg.png), shares above 1500 m."""
import os, sys, json, datetime
import numpy as np
from PIL import Image
import nevefresca as nf

OUT, FORCE = nf.OUT, nf.FORCE
NAMES = ['', 'poca neve', 'bagnata pesante', 'trasformata molle', 'accumulo da vento', 'polvere', 'dura erosa',
         'crosta portante', 'crosta che si rompe', 'brina', 'vecchia farinosa', 'vecchia compatta']   # same names as the page


def load(n):
    return np.asarray(Image.open(os.path.join(OUT, 'neve', n + '.png')).convert('RGB')).astype(np.int16)


def main():
    D = os.path.join(OUT, 'neve')
    try:
        rj = json.load(open(os.path.join(D, 'rg.json')))
        old = json.load(open(os.path.join(D, 'ns.json')))
    except Exception:
        old = {}
    if not os.path.exists(os.path.join(D, 'rg.json')):
        print('  neve per lo sci: manca il rigelo'); return 1
    rj = json.load(open(os.path.join(D, 'rg.json')))
    if old.get('t') == rj['t'] and old.get('rg_made') == rj['made'] and not FORCE:
        print('  neve per lo sci: ora già calcolata'); return 1
    import comune
    Z = nf.dem(); ok = np.isfinite(Z); Zf = np.where(ok, Z, 0).astype(np.float32)
    gy, gx = np.gradient(Zf, nf.RES)
    sl = np.arctan(np.hypot(gx, gy)).astype(np.float32); xi = np.arctan2(-gx, gy).astype(np.float32); del gx, gy
    hs = comune.neve_al_suolo(Zf, sl, xi)
    snow = comune.neve_presente(hs) & ok
    rg = load('rg'); cyc, st, val = rg[..., 0], rg[..., 1], rg[..., 2]
    hn = load('hn')[..., 2] if os.path.exists(os.path.join(D, 'hn.png')) else np.zeros_like(cyc)
    tv = load('tv') if os.path.exists(os.path.join(D, 'tv.png')) else np.zeros_like(rg)
    sd = load('sd')[..., 2] if os.path.exists(os.path.join(D, 'sd.png')) else np.zeros_like(cyc)
    dep, er = tv[..., 0], tv[..., 1]
    hs_t = np.maximum(hs, hn * .8)                                # the fresh snow of 72 h has already settled by ~20 %
    c = np.full(Zf.shape, 11, np.uint8)
    rules = [(sd & 4) > 0, 10], [(sd & 1) > 0, 9], [st == 2, 8], [(st == 2) & ((cyc >= 3) | (val >= 40)), 7], \
        [er >= 3, 6], [(hn >= 5) & (st == 1), 5], [dep >= 5, 4], [(st == 3) & (cyc >= 2), 3], [(st == 3) & (cyc < 2), 2], \
        [(hs_t < 15) & (hn < 5), 1]
    for m, k in rules:                                            # later rules win: the list is from least to most important
        c[m] = k
    c[~snow] = 0
    im = np.dstack([c, np.clip(np.round(hs_t), 0, 255), np.clip(hn, 0, 255)]).astype(np.uint8)
    Image.fromarray(im, 'RGB').save(os.path.join(D, 'ns.png'), optimize=True)
    hi = snow & (Zf >= 1500); n = max(int(hi.sum()), 1)
    sh = {NAMES[k]: round(float(((c == k) & hi).sum() / n * 100), 1) for k in range(1, len(NAMES))}
    m = {'made': datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%MZ'), 't': rj['t'], 'rg_made': rj['made'],
         'classi': NAMES, 'sopra_1500': sh, 'grid': rj['grid']}
    json.dump(m, open(os.path.join(D, 'ns.json'), 'w'), ensure_ascii=False, separators=(',', ':'))
    print('  neve per lo sci', rj['t'], 'UTC, sopra 1500 m:', {k: v for k, v in sh.items() if v >= 1})
    return 0


if __name__ == '__main__':
    sys.exit(main())
