"""Situazione attuale: wind now on the slopes.

Base: AROME HD 1,3 km (Meteo-France, via the Open-Meteo copy on AWS S3), 10 m wind and gusts of the current hour from
the newest run. Checked against the ARPA anemometers (10-14 dic 2026, 5 windy hours, ~75 stations): mean error
1,7 m/s, direction within 45 degrees 66 % of the time; AROME 2,5 km, ICON-CH1 1 km and ICON-2I were worse. Spreading
the station departures to the neighbours (like the temperature) made it WORSE: the wind measured by a station is
too local, so the stations are shown, not blended.
On top, the terrain correction of MicroMet (Liston & Elder 2006) on the 100 m DEM: faster on slopes facing the wind
and on ridges/convex terrain (curvature over 300 m), slower in the lee and in hollows, direction turned along the
slope. Over the stations above 1500 m it lowers the error (2,97 -> 2,92 m/s, correlation 0,40 -> 0,47).
Not included: thermal valley/slope winds below what AROME HD resolves.

vento/meta.json + vento/v.png (200 m grid: R = u*4+128, G = v*4+128 in m/s toward east/north, B = gust*2).
Wind aloft for the map seen from far away (Eli 15 dic: the 10 m wind is a mosaic of valley breezes there): AROME 2,5 km at
700 hPa (~3000 m, crest level) of the same hour -> vento/q.png (1 km UTM grid of meta.q: R = u*2+128, G = v*2+128, B = 0
outside the model), meta.q.z = mean height of the 700 hPa surface over the grid.
exit 0 = new, 1 = nothing new."""
import os, sys, json, datetime, urllib.request, time
import numpy as np
from PIL import Image
from scipy.ndimage import map_coordinates

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith('--') else 'out'
FORCE = '--force' in sys.argv
CACHE = os.path.join(HERE, 'cache')
X0, Y0, RES, W, H = 313250, 5146100, 100, 2038, 2670
K = 2                                    # output cells = K x K DEM cells (200 m)
S3 = 'https://openmeteo.s3.amazonaws.com/'
M = 'meteofrance_arome_france_hd'
ETA, GS, GC = 300, .6, .6                 # curvature length (m), slope and curvature weights


def get(u, tries=4):
    for k in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(u, headers={'User-Agent': 'piemonte3d-meteo'}), timeout=120) as r:
                return r.read()
        except Exception:
            if k == tries - 1:
                raise
            time.sleep(5 * (k + 1))


def dem():
    fn = os.path.join(CACHE, 'dem100.npy')
    if os.path.exists(fn):
        return np.load(fn).astype(np.float64)
    sys.argv = [sys.argv[0], OUT]
    import radar
    return radar.dem().astype(np.float64)


def terrain(Z):
    Zf = np.where(np.isfinite(Z), Z, np.nanmean(Z))
    gy, gx = np.gradient(Zf, RES)
    dzdx, dzdy = gx, -gy
    slope = np.arctan(np.hypot(dzdx, dzdy))
    xi = np.arctan2(-dzdx, -dzdy)                                   # azimuth the slope faces (radians)
    k = int(round(ETA / RES)); c = 0
    for dy, dx in [(k, 0), (0, k), (k, k), (k, -k)]:
        a = np.roll(Zf, (dy, dx), (0, 1)); b = np.roll(Zf, (-dy, -dx), (0, 1))
        c = c + (Zf - (a + b) / 2) / (np.hypot(dy, dx) * RES * 2)
    c = c / 4
    c = np.clip(c / (2 * np.nanpercentile(np.abs(c), 99.5)), -.5, .5)
    return slope, xi, c


def run_file(now):
    """newest AROME HD run that has the current hour"""
    for back in range(0, 25, 3):
        r = now - datetime.timedelta(hours=back + now.hour % 3)
        u = f'{S3}data_spatial/{M}/{r:%Y/%m/%d/%H}00Z/{now:%Y-%m-%dT%H}00.om'
        try:
            req = urllib.request.Request(u, method='HEAD', headers={'User-Agent': 'piemonte3d-meteo'})
            urllib.request.urlopen(req, timeout=30).close()
            return r, u
        except Exception:
            continue
    return None, None


Q = 'meteofrance_arome_france0025'
QX0, QY0, QRES, QW, QH = 313250, 5146100, 1000, 204, 267      # same 1 km grid as the forecast layers (arome.py)


def quota(now, D):
    """wind at 700 hPa of this hour from the newest AROME 2,5 km run -> vento/q.png; returns the meta entry or None"""
    import omfiles
    for back in range(0, 25, 3):
        r = now - datetime.timedelta(hours=back + now.hour % 3)
        u = f'{S3}data_spatial/{Q}/{r:%Y/%m/%d/%H}00Z/{now:%Y-%m-%dT%H}00.om'
        try:
            b = get(u, tries=1)
            break
        except Exception:
            continue
    else:
        print('  vento in quota: nessuna corsa AROME 2,5 km per', now); return None
    os.makedirs(CACHE, exist_ok=True)
    fn = os.path.join(CACHE, 'q.om'); open(fn, 'wb').write(b); del b
    rr = omfiles.OmFileReader(fn)
    rd = lambda n: np.asarray(rr.get_child_by_name(n)[:], np.float32)
    U, V, Zg = rd('wind_u_component_700hPa'), rd('wind_v_component_700hPa'), rd('geopotential_height_700hPa')
    os.remove(fn)
    from pyproj import Transformer
    tr = Transformer.from_crs(32632, 4326, always_xy=True)
    jj, ii = np.meshgrid(np.arange(QW), np.arange(QH))
    lon, lat = tr.transform(QX0 + QRES * (jj + .5), QY0 - QRES * (ii + .5))
    fi, fj = (lat - 37.5) / .025, (lon + 12) / .025
    u, v, z = (map_coordinates(np.nan_to_num(F, nan=0), [fi, fj], order=1) for F in (U, V, Zg))
    ok = map_coordinates(np.isfinite(U).astype(np.float32), [fi, fj], order=1) > .99
    im = np.dstack([np.clip(np.round(u * 2 + 128), 0, 255), np.clip(np.round(v * 2 + 128), 0, 255), ok * 255]).astype(np.uint8)
    Image.fromarray(im, 'RGB').save(os.path.join(D, 'q.png'), optimize=True)
    s = np.hypot(u, v)[ok]
    print(f'  vento in quota 700 hPa (AROME 2,5 km corsa {r:%d %H}Z): medio {s.mean() * 3.6:.0f} km/h, max {s.max() * 3.6:.0f} km/h, quota ~{np.nanmean(z[ok]):.0f} m')
    return {'run': f'{r:%Y-%m-%dT%H:00}', 'lev': 700, 'z': int(round(float(np.nanmean(z[ok])), -1)), 'sc': 2,
            'grid': {'x0': QX0, 'y0': QY0, 'res': QRES, 'w': QW, 'h': QH}}


def stations(h):
    A = 'https://www.arpa.piemonte.it/rischi_naturali/data/tr/'
    import concurrent.futures
    out = {}
    t = datetime.datetime.strptime(h, '%Y-%m-%dT%H:%M')
    hs = [h, (t - datetime.timedelta(hours=1)).strftime('%Y-%m-%dT%H:%M')]
    for p in ('velv', 'dirv', 'velr'):
        try:
            fs = json.loads(get(A + p + '/' + p + '.geojson'))['features']
        except Exception:
            continue

        def one(f):
            q = f['properties']
            try:
                d = json.loads(get(A + p + '/' + q['sensor'] + '.geojson', tries=2))['properties']
            except Exception:
                return None
            k = [k for k in d if isinstance(d[k], dict)]
            ser = d[k[0]] if k else {}
            v = next((ser[t]['value'] for t in hs if ser.get(t, {}).get('value') is not None), None)   # this hour, or the one before
            return (q['sensor'], q['name'].title(), q['utm_x_wgs84'], q['utm_y_wgs84'], q['quote'], v)
        with concurrent.futures.ThreadPoolExecutor(16) as ex:
            for r in ex.map(one, fs):
                if r and r[5] is not None:
                    out.setdefault(r[0], {'n': r[1], 'x': r[2], 'y': r[3], 'z': r[4]})[p] = r[5]
    return [[s['n'], int(s['x']), int(s['y']), int(s['z']), s['velv'], s.get('dirv'), s.get('velr')]
            for s in out.values() if 'velv' in s]


def main():
    import omfiles
    now = datetime.datetime.now(datetime.timezone.utc).replace(minute=0, second=0, microsecond=0, tzinfo=None)
    run, url = run_file(now)
    if not url:
        print('  vento: nessuna corsa AROME HD per', now); return 1
    D = os.path.join(OUT, 'vento'); os.makedirs(D, exist_ok=True)
    try:
        old = json.load(open(os.path.join(D, 'meta.json')))
    except Exception:
        old = {}
    tag = f'{now:%Y-%m-%dT%H:00}'
    if old.get('t') == tag and old.get('run') == f'{run:%Y-%m-%dT%H:00}' and not FORCE:
        print('  vento: ora', tag, 'già pubblicata'); return 1
    fn = os.path.join(CACHE, 'hd.om'); os.makedirs(CACHE, exist_ok=True)
    open(fn, 'wb').write(get(url))
    r = omfiles.OmFileReader(fn)
    rd = lambda n: np.asarray(r.get_child_by_name(n)[:], np.float32)
    U, V, G = rd('wind_u_component_10m'), rd('wind_v_component_10m'), rd('wind_gusts_10m')
    PR = rd('precipitation')                                       # mm in the hour before (for the fresh snow, nevefresca.py)
    os.remove(fn)
    Z = dem()
    from pyproj import Transformer
    tr = Transformer.from_crs(32632, 4326, always_xy=True)
    jj, ii = np.meshgrid(np.arange(W), np.arange(H))
    lon, lat = tr.transform(X0 + RES * (jj + .5), Y0 - RES * (ii + .5))
    fi, fj = (lat - 37.5) / .01, (lon + 12) / .01
    u, v, g = (map_coordinates(F, [fi, fj], order=1) for F in (U, V, G))
    sl, xi, cu = terrain(Z)
    sp = np.hypot(u, v); th = np.arctan2(-u, -v)                    # direction the wind comes from
    Os = np.clip(sl * np.cos(th - xi) / (2 * np.radians(45)), -.5, .5)
    Ww = 1 + GS * Os + GC * cu
    th2 = th - .5 * Os * np.sin(2 * (xi - th))
    sp2, g2 = sp * Ww, g * Ww
    u2, v2 = -sp2 * np.sin(th2), -sp2 * np.cos(th2)
    pool = lambda a: np.nanmean(a[:H // K * K, :W // K * K].reshape(H // K, K, W // K, K), axis=(1, 3))
    u2, v2, g2 = pool(u2), pool(v2), pool(g2)
    sea = ~np.isfinite(pool(Z))
    im = np.dstack([np.clip(np.round(u2 * 4 + 128), 0, 255), np.clip(np.round(v2 * 4 + 128), 0, 255), np.clip(np.round(g2 * 2), 0, 255)]).astype(np.uint8)
    im[sea] = (128, 128, 0)
    Image.fromarray(im, 'RGB').save(os.path.join(D, 'v.png'), optimize=True)
    st = stations(tag)
    m = {'made': datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%MZ'), 't': tag, 'run': f'{run:%Y-%m-%dT%H:00}',
         'grid': {'x0': X0, 'y0': Y0, 'res': RES * K, 'w': W // K, 'h': H // K}, 'st': st}
    try:
        q = quota(now, D)
        if q:
            m['q'] = q
    except Exception as e:
        print('  vento in quota non calcolato:', e)
    json.dump(m, open(os.path.join(D, 'meta.json'), 'w'), ensure_ascii=False, separators=(',', ':'))
    s = np.hypot(u2, v2)[~sea]
    print(f'  vento {tag} (AROME HD corsa {run:%d %H}Z): medio {s.mean() * 3.6:.0f} km/h, 95% {np.percentile(s, 95) * 3.6:.0f} km/h, '
          f'{len(st)} anemometri')
    # archive (branch storico), every 3 hours: the AROME HD field cut on Piemonte (1,3 km, same coding; ~100 KB) and the
    # stations. The terrain correction is the same every time, so the 200 m map can be rebuilt from it with the DEM.
    ST = os.environ.get('STORICO')
    i0, i1, j0, j1 = int((43.7 - 37.5) / .01), int((46.6 - 37.5) / .01), int((6.4 + 12) / .01), int((9.4 + 12) / .01)
    if ST:   # every hour: AROME HD precipitation of the hour, 0,1 mm (storico/precip/AAAA-MM-GG/HH.png, rows from the south, lat0/lon0 below)
        dp = os.path.join(ST, 'precip', tag[:10]); os.makedirs(dp, exist_ok=True)
        Image.fromarray(np.clip(np.round(PR[i0:i1, j0:j1] * 10), 0, 255).astype(np.uint8), 'L').save(os.path.join(dp, tag[11:13] + '.png'), optimize=True)
        json.dump({'t': tag, 'run': m['run'], 'lat0': 37.5 + i0 * .01, 'lon0': -12 + j0 * .01, 'step': .01, 'unit': '0,1 mm/h'},
                  open(os.path.join(dp, tag[11:13] + '.json'), 'w'), separators=(',', ':'))
    if ST and now.hour % 3 == 0:
        cut = np.dstack([np.clip(np.round(U[i0:i1, j0:j1] * 4 + 128), 0, 255), np.clip(np.round(V[i0:i1, j0:j1] * 4 + 128), 0, 255),
                         np.clip(np.round(G[i0:i1, j0:j1] * 2), 0, 255)]).astype(np.uint8)
        da = os.path.join(ST, 'vento', tag[:10]); os.makedirs(da, exist_ok=True)
        Image.fromarray(cut, 'RGB').save(os.path.join(da, tag[11:13] + '.png'), optimize=True)
        json.dump(dict(m, arome_hd={'lat0': 37.5 + i0 * .01, 'lon0': -12 + j0 * .01, 'step': .01, 'rows_from': 'south'}),
                  open(os.path.join(da, tag[11:13] + '.json'), 'w'), ensure_ascii=False, separators=(',', ':'))
    return 0


if __name__ == '__main__':
    sys.exit(main())
