"""Sezione Neve: fresh snow of the last 24 / 48 / 72 hours.

Why not simply the increase of the snow sensors: on 8-14 Dec 2026, with no precipitation at all, the ARPA snow depth
sensors moved every day by up to 15-25 cm (20-38 stations over 5 cm a day): wind, settling, sensor noise. So:

1. Stations (ARPA nivometri): snow depth smoothed (running median of 5 hours); a rise of 3 cm or more (salite)
   counts as fresh snow ONLY in hours when it is really precipitating at the station: AROME HD precipitation there >= 0,1 mm in the
   hour (or the hour before/after) or an ARPA rain gauge within 10 km >= 0,2 mm, and air not warmer than +3 degC.
2. Map (100 m): sum over the hours of AROME HD precipitation x share of snow x depth per mm of water:
   share of snow from the air temperature at the height of every pixel (temperature rebuilt from the ARPA
   thermometers, see temp.py): all snow below -0,5 degC, all rain above +1,5 degC;
   depth from the new snow density of Hedstrom & Pomeroy (1998): rho = 67,9 + 51,3 exp(T / 2,6) kg/m3.
3. Precipitation corrected hour by hour with the measurements (comune.Nevicata, the same snowfall used by
   Neve ventata, Rigelo and Strati deboli): the snow with the snow sensors over 24 hours, the rain with the gauges.
   From 14 to 25 Dec 2026 the snow was corrected with the rain gauges, which freeze below 0 degC: on 20 Dec the map
   had 1-4 cm where the sensors had risen by 15-25 cm.

Needs the archive (STORICO): temp/ (hourly temperatures) and precip/ (AROME HD hourly precipitation). Hours of
precipitation missing in the archive are fetched from the Open-Meteo copy of AROME HD on AWS and archived.
neve/hn.png (100 m, like s.png): R, G, B = fresh snow 24, 48, 72 h in cm (max 255); neve/hn.json with the stations.
neve/tn.png (100 m, RGBA), type of the snow fallen in the last 72 h, for the avalanche risk (asked by Eli 15 Dec 2026):
  R, G, B = cm of snow fallen at < -8 degC (cold and light, rho < ~70 kg/m3, little cohesion, blown by weak wind),
  -8..-3 degC (normal), >= -3 degC (warm and heavy, rho > ~85, up to ~120 at 0 degC); temperature of the air at the
  height of the pixel in the hour of the snowfall.
  A = bits: 1 heavy on light (>= 10 cm fallen at >= -3 degC on top of >= 5 cm fallen at < -3 degC in the same 72 h:
  the temperature rose during the snowfall, slab on a weak base, Tremper "upside-down" snow); 2 rain on snow
  (>= 2 mm of rain, air > -0,5 degC share, where there was already snow); 4 >= 20 cm cold and light; 8 >= 30 cm warm
  and heavy; 16 buried graupel (>= 1 mm of graupel, AROME field tgrp archived by arome.py in storico/graupel/, then
  >= 20 cm of snow on top: a layer of pellets that rolls like ball bearings for 2-3 days). Thresholds from Cresta /
  Tremper, not yet checked on a real snowfall.
exit 0 = new, 1 = nothing new."""
import os, sys, json, datetime
import scarica
import numpy as np
from PIL import Image
from scipy.ndimage import map_coordinates, median_filter

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith('--') else 'out'
FORCE = '--force' in sys.argv
ST = os.environ.get('STORICO') or os.path.join(OUT, 'storico')
CACHE = os.path.join(HERE, 'cache')
X0, Y0, RES, W, H = 313250, 5146100, 100, 2038, 2670
GX0, GY0, GR, GW, GH = 313250, 5146100, 2500, 84, 108
S3 = 'https://openmeteo.s3.amazonaws.com/data_spatial/meteofrance_arome_france_hd/'
I0, I1, J0, J1 = int((43.7 - 37.5) / .01), int((46.6 - 37.5) / .01), int((6.4 + 12) / .01), int((9.4 + 12) / .01)


def adesso():
    """ora piena UTC del calcolo; ORA=AAAA-MM-GGTHH:00 rifa' un'ora passata dall'archivio (prove)"""
    if os.environ.get('ORA'):
        return datetime.datetime.fromisoformat(os.environ['ORA'])
    return datetime.datetime.now(datetime.timezone.utc).replace(tzinfo=None, minute=0, second=0, microsecond=0)


def get(u, tries=3, timeout=120):
    return scarica.get(u, tries, timeout)


def precip(t):
    """AROME HD precipitation (mm) of hour t on the archive cut, fetched and archived if missing; None if not found"""
    d = os.path.join(ST, 'precip', f'{t:%Y-%m-%d}'); fn = os.path.join(d, f'{t:%H}.png')
    if os.path.exists(fn):
        return np.array(Image.open(fn)).astype(np.float32) / 10
    import omfiles
    for back in range(1, 25):
        r = t - datetime.timedelta(hours=back)
        if r.hour % 3:
            continue
        try:
            b = get(f'{S3}{r:%Y/%m/%d/%H}00Z/{t:%Y-%m-%dT%H}00.om', tries=1)
        except Exception:
            continue
        tmp = os.path.join(CACHE, 'p.om'); os.makedirs(CACHE, exist_ok=True); open(tmp, 'wb').write(b)
        P = np.asarray(omfiles.OmFileReader(tmp).get_child_by_name('precipitation')[:], np.float32)[I0:I1, J0:J1]
        os.remove(tmp)
        os.makedirs(d, exist_ok=True)
        Image.fromarray(np.clip(np.round(P * 10), 0, 255).astype(np.uint8), 'L').save(fn, optimize=True)
        json.dump({'t': f'{t:%Y-%m-%dT%H:00}', 'run': f'{r:%Y-%m-%dT%H:00}', 'lat0': 37.5 + I0 * .01, 'lon0': -12 + J0 * .01,
                   'step': .01, 'unit': '0,1 mm/h'}, open(fn[:-4] + '.json', 'w'), separators=(',', ':'))
        return np.clip(np.round(P * 10), 0, 255) / 10
    return None


def temp_at(t, Z, rows=None):
    """air temperature of hour t from the archive (temp.py), on the DEM (or None)"""
    try:
        P = json.load(open(os.path.join(ST, 'temp', f'{t:%Y-%m-%d}.json')))[f'{t:%Y-%m-%dT%H:00}']
        R = np.array(Image.open(os.path.join(ST, 'temp', f'{t:%Y-%m-%d}', f'{t:%H}.png'))).astype(np.float32) / 10 - 12.7
    except Exception:
        return None
    zb, c0, c1, c2 = P[:4]
    ii, jj = rows if rows is not None else np.mgrid[0:H, 0:W]
    Rg = map_coordinates(R, [(ii + .5) * RES / GR - .5, (jj + .5) * RES / GR - .5], order=1, mode='nearest')
    return c0 + c1 * np.minimum(Z, zb) + c2 * np.maximum(Z - zb, 0) + Rg


def arpa(p):
    import concurrent.futures
    A = f'https://www.arpa.piemonte.it/rischi_naturali/data/tr/{p}/'
    import controllo
    bad = controllo.scarti(ST, {'nivo': 'hs', 'radd': 'rad', 'pluv': 'p', 'terma': 't', 'velv': 'vv'}.get(p, p))
    fs = json.loads(get(A + p + '.geojson'))['features']

    def one(f):
        q = f['properties']
        try:
            d = json.loads(get(A + q['sensor'] + '.geojson', tries=2))['properties']
        except Exception:
            return None
        k = [k for k in d if isinstance(d[k], dict)]
        b = bad.get(q['sensor'], ())                                 # values thrown away by controllo.py
        return (q['name'].title(), q['utm_x_wgs84'], q['utm_y_wgs84'], float(q['quote']),
                {t: v['value'] for t, v in d[k[0]].items() if v.get('value') is not None and t[:13] + ':00' not in b} if k else {})
    with concurrent.futures.ThreadPoolExecutor(16) as ex:
        return [r for r in ex.map(one, fs) if r]


def salite(h, piove, soglia=3):
    """neve fresca (cm) dal nivometro: somma delle salite vere, da un minimo al massimo che segue, contando solo le ore in cui
    precipita; un'oscillazione sotto la soglia non conta (sommando ogni piccolo aumento, 72 ore davano il doppio)"""
    g = np.r_[0, np.cumsum(np.where(piove[1:], np.diff(h), 0))]      # snow depth moved only by the precipitating hours
    tot = 0.; lo = hi = g[0]
    for v in g[1:]:
        if v > hi:
            hi = v
        elif v < hi - soglia or v < lo:                             # fine della salita
            tot += hi - lo if hi - lo >= soglia else 0; lo = hi = v
    return float(tot + (hi - lo if hi - lo >= soglia else 0))


def dem():
    fn = os.path.join(CACHE, 'dem100.npy')
    if os.path.exists(fn):
        return np.load(fn).astype(np.float32)
    sys.argv = [sys.argv[0], OUT]
    import radar
    return radar.dem().astype(np.float32)


def main():
    now = adesso()
    hours = [now - datetime.timedelta(hours=k) for k in range(72, -1, -1)]     # oldest first, last = now
    D = os.path.join(OUT, 'neve'); os.makedirs(D, exist_ok=True)
    try:
        old = json.load(open(os.path.join(D, 'hn.json')))
    except Exception:
        old = {}
    if old.get('t') == f'{now:%Y-%m-%dT%H:00}' and not FORCE:
        print('  neve fresca: ora già calcolata'); return 1
    Z = dem(); Zf = np.nan_to_num(Z, nan=0)
    from pyproj import Transformer
    tr = Transformer.from_crs(32632, 4326, always_xy=True)
    jj, ii = np.meshgrid(np.arange(W), np.arange(H))
    lon, lat = tr.transform(X0 + RES * (jj + .5), Y0 - RES * (ii + .5))
    fi, fj = ((lat - 37.5) / .01 - I0).astype(np.float32), ((lon + 12) / .01 - J0).astype(np.float32)
    del lon, lat
    acc = np.zeros((3, H, W), np.float32); used = 0; Pst = {}
    ty = np.zeros((3, H, W), np.float32)                          # cm cold / normal / warm in 72 h
    light = np.zeros((H, W), np.float32); hol = np.zeros((H, W), np.float32); ros = np.zeros((H, W), np.float32)
    gr = np.zeros((H, W), np.float32); onGr = np.zeros((H, W), np.float32)     # graupel mm, snow cm fallen after it
    gci, gcj = (ii + .5) * RES / GR - .5, (jj + .5) * RES / GR - .5
    import comune
    old_snow = comune.neve_al_suolo(Zf, np.zeros_like(Zf), np.zeros_like(Zf)) >= 5     # flat-slope estimate
    niv = arpa('nivo')
    stx = np.array([s[1] for s in niv], float); sty = np.array([s[2] for s in niv], float)
    slon, slat = tr.transform(stx, sty); sfi, sfj = (slat - 37.5) / .01 - I0, (slon + 12) / .01 - J0
    NV = comune.Nevicata(Zf, fi, fj, ii, jj)
    for k, t in enumerate(hours[1:]):
        P = precip(t)
        if P is None:
            continue
        Pst[t] = map_coordinates(P, [sfi, sfj], order=1)
        if P.max() < .05:
            continue
        Tz = temp_at(t, Zf, (ii, jj))
        if Tz is None:
            Tz = temp_at(t - datetime.timedelta(hours=1), Zf, (ii, jj))
        if Tz is None:
            continue
        hn = NV.neve(t, Tz)                                       # corrected with the rain gauges (comune.py)
        cold, warm = Tz < -8, Tz >= -3
        ty[0] += np.where(cold, hn, 0); ty[2] += np.where(warm, hn, 0); ty[1] += np.where(~cold & ~warm, hn, 0)
        hol += np.where(warm & (light >= 5), hn, 0); light += np.where(Tz < -3, hn, 0)
        rain = map_coordinates(P, [fi, fj], order=1) * NV.factor(t, 'pioggia') * np.clip((Tz + .5) / 2, 0, 1)
        ros += np.where(old_snow | (light + ty[2] >= 2), rain, 0)
        onGr += np.where(gr >= 1, hn, 0)
        fg = os.path.join(ST, 'graupel', f'{t:%Y-%m-%d}', f'{t:%H}.png')
        if os.path.exists(fg):
            G = np.asarray(Image.open(fg)).astype(np.float32) / 10
            if G.max() > 0:
                g = map_coordinates(G, [gci, gcj], order=1, mode='nearest')
                onGr = np.where(g >= .2, 0, onGr); gr += g
        age = len(hours) - 2 - k                                  # hours before now
        for w, lim in enumerate((24, 48, 72)):
            if age < lim:
                acc[w] += hn
        used += 1
    # ---- stations: increase of the smoothed snow depth only in precipitating hours
    gauges = arpa('pluv')
    gx = np.array([g[1] for g in gauges], float); gy = np.array([g[2] for g in gauges], float)
    keys = [f'{t:%Y-%m-%dT%H:00}' for t in hours]
    st = []
    for n, (name, x, y, z, ser) in enumerate(niv):
        hs = np.array([ser.get(k, np.nan) for k in keys], float)
        if np.isfinite(hs).sum() < 48:
            continue
        ok = np.isfinite(hs); hs = np.interp(np.arange(len(hs)), np.flatnonzero(ok), hs[ok])
        hs = median_filter(hs, 5, mode='nearest')
        near = np.hypot(gx - x, gy - y) < 10000
        gate = np.zeros(len(keys), bool)
        for i, k in enumerate(keys):
            g = any((gauges[j][4].get(k, 0) or 0) >= .2 for j in np.flatnonzero(near))
            a = Pst.get(hours[i]); a = a[n] if a is not None else 0
            gate[i] = g or a >= .1
        gate = gate | np.r_[gate[1:], False] | np.r_[False, gate[:-1]]
        naive = np.maximum(np.diff(hs), 0)
        r = [round(salite(hs[-w - 1:], gate[-w - 1:]), 1) for w in (24, 48, 72)]
        st.append([name, int(x), int(y), int(z)] + r + [round(float(naive[-24:].sum()), 1)])
    # the map is no longer scaled with the snow sensors (too noisy): the rain gauges correct the precipitation
    im = np.clip(np.round(acc), 0, 255).astype(np.uint8).transpose(1, 2, 0)
    im[~np.isfinite(Z)] = 0
    Image.fromarray(im, 'RGB').save(os.path.join(D, 'hn.png'), optimize=True)
    bits = ((hol >= 10) * 1 | (ros >= 2) * 2 | (ty[0] >= 20) * 4 | (ty[2] >= 30) * 8 | ((gr >= 1) & (onGr >= 20)) * 16).astype(np.uint8)
    tn = np.dstack([np.clip(np.round(ty), 0, 255).astype(np.uint8).transpose(1, 2, 0), bits])
    tn[~np.isfinite(Z)] = 0
    Image.fromarray(tn, 'RGBA').save(os.path.join(D, 'tn.png'), optimize=True)
    m = {'made': datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%MZ'), 't': f'{now:%Y-%m-%dT%H:00}',
         'ore_modello': used, 'ore_precip': len(Pst), 'grid': {'x0': X0, 'y0': Y0, 'res': RES, 'w': W, 'h': H},
         'st': st, 'tipo': {k: int(((bits & b) > 0).sum()) for k, b in (('pesante_su_leggera', 1), ('pioggia_su_neve', 2), ('leggera20', 4), ('pesante30', 8), ('graupel_sepolto', 16))}}   # st: name, x, y, z, fresh 24 h, 48 h, 72 h, naive increase 24 h (without the precipitation check)
    json.dump(m, open(os.path.join(D, 'hn.json'), 'w'), ensure_ascii=False, separators=(',', ':'))
    a = np.array([s[4] for s in st]); b = np.array([s[7] for s in st])
    print(f'  neve fresca: {len(Pst)} ore di precipitazione AROME ({used} con precipitazione), mappa 24 h max {acc[0].max():.0f} cm; '
          f'nivometri {len(st)}: 24 h con il filtro max {a.max() if a.size else 0:.0f} cm, senza filtro max {b.max() if b.size else 0:.0f} cm')
    return 0


if __name__ == '__main__':
    sys.exit(main())
