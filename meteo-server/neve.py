"""Neve al suolo sul Piemonte montano: stima in cm per quota, esposizione e luogo. Scrive out/neve/: meta.json e s.png.

Dati (tutti pubblici):
- nivometri automatici ARPA Piemonte (altezza neve ogni 30 min, ultimi 7 giorni): la misura vera, in ~70 punti;
- Sentinel-2 L2A (Copernicus, specchio AWS sentinel-cogs), classe "neve" della SCL a 20 m: dove c'e' neve e dove no;
- ESA WorldCover 2021 (boschi): nel bosco il satellite vede le chiome, quindi li' "senza neve" non vale.

Metodo (verificato il 14 dic 2026 lasciando fuori una stazione alla volta: errore medio 7 cm, contro 12-19 cm dei modelli
ICON-2I e ICON-CH1):
1. quota efficace ze = quota - A * min(pendenza/20, 1) * (1 - cos(esposizione)) / 2: i versanti sud perdono la neve come se
   fossero A metri piu' in basso (A = 870 m dal limite della neve visto da Sentinel-2 l'11 dic: 50% di copertura a ~1.400 m
   sui versanti nord e a ~2.250 m su quelli sud, in tutte e tre le zone);
2. altezza neve = b * (ze - z0) / 1000, con b e z0 adattati ogni volta alle stazioni (perdita robusta: una stazione strana
   pesa poco);
3. fattore locale = rapporto misura/stima delle stazioni entro ~20 km (griglia 2,5 km della meteo), fra 0,3 e 3;
4. la pagina moltiplica e poi applica il satellite: copertura < 20% = niente neve, altrimenti almeno 3 cm per la copertura.
   Il satellite vale solo se la foto e' piu' recente dell'ultima nevicata vista dalle stazioni (sennò non si usa).
La pagina fa i punti 1, 2 e 4 per ogni pixel del terreno (quota, pendenza ed esposizione vere del modello 3D).

s.png (griglia UTM 32N 100 m, stessa estensione del DTM): grigio = copertura neve satellite 0..200, 255 = non visto.
"""
import concurrent.futures, datetime, io, json, os, sys, time, urllib.request
import numpy as np
from PIL import Image

OUT = sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith('--') else 'out'
FORCE = '--force' in sys.argv
D = os.path.join(OUT, 'neve')
UA = {'User-Agent': 'piemonte3d-app neve (github actions)'}
ARPA = 'https://www.arpa.piemonte.it/rischi_naturali/data/tr/nivo/'
S2 = 'https://sentinel-cogs.s3.us-west-2.amazonaws.com/'
TILES = ['32TLP', '32TLQ', '32TLR', '32TLS', '32TMP', '32TMQ', '32TMR', '32TMS']
X0, Y0, RES, W, H = 313250, 5146100, 100, 2038, 2670          # satellite grid (100 m)
GX0, GY0, GRES, GW, GH = 313250, 5146100, 2500, 84, 108        # local factor grid = meteo grid
A_ASP, S_ASP = 870.0, 20.0                                     # south-slope snow line offset (m), slope where it is full (deg)
L_FAC = 20000.0                                                # station influence radius for the local factor (m)
SAT_DAYS = 10                                                  # satellite images older than this are not used
HERE = os.path.dirname(os.path.abspath(__file__))


def get(u, tries=4, timeout=120):
    for a in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(u, headers=UA), timeout=timeout) as r:
                return r.read()
        except Exception:
            if a == tries - 1:
                raise
            time.sleep(5 * (a + 1))


def utm32(lon, lat):
    from pyproj import Transformer
    return Transformer.from_crs(4326, 32632, always_xy=True).transform(lon, lat)


# ---------- stations
def stations():
    lst = json.loads(get(ARPA + 'nivo.geojson'))['features']
    ter = json.load(open(os.path.join(HERE, 'neve_stazioni.json')))

    def one(f):
        s = f['properties']['sensor']
        try:
            return json.loads(get(ARPA + s + '.geojson', timeout=60))
        except Exception:
            return None
    with concurrent.futures.ThreadPoolExecutor(8) as ex:
        feats = [f for f in ex.map(one, lst) if f]
    out = []
    for d in feats:
        p = d['properties']; ser = p.get('nivo') or {}
        ks = sorted(k for k in ser if ser[k].get('value') is not None)
        if not ks:
            continue
        last = datetime.datetime.fromisoformat(ks[-1])
        rec = [ser[k]['value'] for k in ks if datetime.datetime.fromisoformat(k) >= last - datetime.timedelta(hours=3)]
        days = {}
        for k in ks:
            days.setdefault(k[:10], []).append(ser[k]['value'])
        lon, lat = d['geometry']['coordinates'][:2]
        x, y = utm32(lon, lat)
        sl, az = ter.get(p['sensor'], [0, 0])
        out.append(dict(id=p['sensor'], name=p['name'].title(), x=x, y=y, z=float(p['quote']), hs=max(float(np.median(rec)), 0.0),
                        t=ks[-1], sl=sl, az=az, days={k: float(np.median(v)) for k, v in days.items()}))
    return out


def last_snowfall(st):
    """latest day on which at least a quarter of the stations above 1.500 m gained 5 cm or more"""
    hi = [s for s in st if s['z'] >= 1500]
    days = sorted({k for s in hi for k in s['days']})
    found = None
    for a, b in zip(days, days[1:]):
        n = sum(1 for s in hi if a in s['days'] and b in s['days'])
        up = sum(1 for s in hi if a in s['days'] and b in s['days'] and s['days'][b] - s['days'][a] >= 5)
        if n and up >= max(3, n / 4):
            found = b
    return found


# ---------- satellite
def scenes(since):
    """Sentinel-2 L2A scenes on the Piemonte tiles taken on or after `since` (YYYYMMDD)"""
    out = []
    months = {(since[:4], since[4:6])}
    today = datetime.date.today()
    months.add((f'{today.year}', f'{today.month:02d}'))
    for t in TILES:
        for yy, mm in sorted(months):
            pre = f'sentinel-s2-l2a-cogs/{t[:2]}/{t[2]}/{t[3:]}/{yy}/{int(mm)}/'
            x = get(S2 + '?list-type=2&delimiter=/&prefix=' + pre).decode()
            for p in x.split('<Prefix>')[1:]:
                p = p.split('<')[0]
                if not p.endswith('L2A/'):
                    continue
                n = p.rstrip('/').split('/')[-1]; dte = n.split('_')[2]
                if dte >= since:
                    out.append((dte, n, p))
    return sorted(out)


def composite(sc):
    """newest clear look per 100 m cell: snow fraction 0..1, NaN = never seen clear"""
    import rasterio
    from rasterio.warp import reproject, Resampling
    from rasterio.transform import from_origin
    T = from_origin(X0, Y0, RES, RES)
    frac = np.full((H, W), np.nan, np.float32); when = np.zeros((H, W), np.int32)

    def load(item):
        dte, n, p = item
        try:
            meta = json.loads(get(S2 + p + n + '.json'))
            if meta['properties'].get('eo:cloud_cover', 0) > 95:
                return None
            with rasterio.open(S2 + p + 'SCL.tif') as s:
                a = s.read(1)
                res = {}
                for k, v in (('snow', a == 11), ('clear', np.isin(a, (4, 5, 6, 11)))):
                    o = np.full((H, W), np.nan, np.float32)
                    reproject(v.astype(np.float32), o, src_transform=s.transform, src_crs=s.crs, dst_transform=T, dst_crs='EPSG:32632',
                              resampling=Resampling.average, dst_nodata=np.nan)
                    res[k] = o
            return dte, res
        except Exception as e:
            print('  skip', n, e)
            return None
    with concurrent.futures.ThreadPoolExecutor(6) as ex:
        got = [g for g in ex.map(load, sc) if g]
    for dte, r in sorted(got, key=lambda g: g[0]):        # oldest first, newer overwrite
        ok = r['clear'] > 0.6
        frac[ok] = r['snow'][ok] / r['clear'][ok]; when[ok] = int(dte)
    return frac, when


def forest():
    """share of tree cover per 100 m cell (ESA WorldCover 2021, 10 m, read at 20 m from its overviews, CC BY 4.0)"""
    import rasterio
    from rasterio.warp import reproject, Resampling
    from rasterio.transform import from_origin
    T = from_origin(X0, Y0, RES, RES)
    acc = np.zeros((H, W), np.float32); n = np.zeros((H, W), np.float32)
    for t in ('N42E006', 'N45E006', 'N42E009', 'N45E009'):
        u = f'https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/ESA_WorldCover_10m_2021_v200_{t}_Map.tif'
        with rasterio.open(u, overview_level=1) as s:
            a = s.read(1)
            for arr, dst in (((a == 10).astype(np.float32), acc), ((a > 0).astype(np.float32), n)):
                o = np.full((H, W), np.nan, np.float32)
                reproject(arr, o, src_transform=s.transform, src_crs=s.crs, dst_transform=T, dst_crs='EPSG:32632',
                          resampling=Resampling.average, dst_nodata=np.nan)
                m = np.isfinite(o); dst[m] += o[m]
    return np.where(n > 0, acc / np.maximum(n, 1e-6), 0)


# ---------- fit
def zeff(z, sl, az):
    return z - A_ASP * np.clip(np.asarray(sl) / S_ASP, 0, 1) * (1 - np.cos(np.radians(az))) / 2


def trend(p, ze):
    return np.maximum(0, p[0] * (ze - p[1]) / 1000)


def fit(ze, hs):
    from scipy.optimize import least_squares
    return least_squares(lambda p: trend(p, ze) - hs, [30, 1200], loss='soft_l1', f_scale=10).x


def factor_at(xq, yq, X, Y, hs, t):
    m = t > 5
    w = np.exp(-((xq[..., None] - X[m]) ** 2 + (yq[..., None] - Y[m]) ** 2) / (2 * L_FAC ** 2))
    return np.clip(((w * hs[m]).sum(-1) + .5) / ((w * t[m]).sum(-1) + .5), .3, 3)


def main():
    os.makedirs(D, exist_ok=True)
    old = {}
    try:
        old = json.load(open(os.path.join(D, 'meta.json')))
    except Exception:
        pass
    st = stations()
    print(len(st), 'stazioni')
    if len(st) < 20:
        raise SystemExit('troppe poche stazioni')
    t_hs = max(s['t'] for s in st)
    snow_day = last_snowfall(st)
    since = (datetime.date.today() - datetime.timedelta(days=SAT_DAYS)).strftime('%Y%m%d')
    if snow_day:
        since = max(since, (datetime.date.fromisoformat(snow_day) + datetime.timedelta(days=1)).strftime('%Y%m%d'))
    sc = scenes(since)
    ids = [n for _, n, _ in sc]
    print('ultima nevicata', snow_day, '| scene satellite', len(sc), 'da', since)
    if not FORCE and old.get('t') == t_hs and old.get('scenes') == ids:
        print('niente di nuovo'); return 1
    if sc and (FORCE or old.get('scenes') != ids or not os.path.exists(os.path.join(D, 's.png'))):
        frac, when = composite(sc)
        # under the trees the satellite sees the canopy, not the snow on the ground: "no snow" in a wood is not trusted
        try:
            frac[(forest() > .5) & (frac < .3)] = np.nan
        except Exception as e:
            print('  bosco non disponibile', e)
        img = np.where(np.isfinite(frac), np.round(np.nan_to_num(frac) * 200), 255).astype(np.uint8)
        Image.fromarray(img, 'L').save(os.path.join(D, 's.png'), optimize=True)
        sat_dates = sorted({int(v) for v in np.unique(when) if v})
    elif sc:
        img = np.asarray(Image.open(os.path.join(D, 's.png')))
        frac = np.where(img == 255, np.nan, img / 200.0); sat_dates = old.get('sat', [])
    else:
        img = np.full((H, W), 255, np.uint8); Image.fromarray(img, 'L').save(os.path.join(D, 's.png'), optimize=True)
        frac = np.full((H, W), np.nan); sat_dates = []
    X = np.array([s['x'] for s in st]); Y = np.array([s['y'] for s in st]); z = np.array([s['z'] for s in st])
    hs = np.array([s['hs'] for s in st])
    ze = zeff(z, [s['sl'] for s in st], [s['az'] for s in st])
    # a sensor reading a few cm where the satellite sees bare ground (3x3 cells around it) is noise/offset
    r = ((Y0 - Y) // RES).astype(int); c = ((X - X0) // RES).astype(int)
    fr = np.array([np.nanmean(frac[max(i - 1, 0):i + 2, max(j - 1, 0):j + 2]) if 0 <= i < H and 0 <= j < W and np.isfinite(frac[max(i - 1, 0):i + 2, max(j - 1, 0):j + 2]).any() else np.nan for i, j in zip(r, c)])
    bare = (fr < 0.2) & (hs < 12)
    hs_t = np.where(bare, 0, hs)
    p = fit(ze, hs_t)
    t = trend(p, ze)
    # leave-one-out check, written in meta for the page
    pr = np.zeros(len(st))
    for i in range(len(st)):
        k = np.r_[0:i, i + 1:len(st)]; pk = fit(ze[k], hs_t[k]); tk = trend(pk, ze[k])
        pr[i] = trend(pk, ze[i]) * factor_at(np.array(X[i]), np.array(Y[i]), X[k], Y[k], hs_t[k], tk)
    mae = float(np.mean(np.abs(pr - hs_t)))
    gx = GX0 + GRES * (np.arange(GW) + .5); gy = GY0 - GRES * (np.arange(GH) + .5)
    GXX, GYY = np.meshgrid(gx, gy)
    F = factor_at(GXX, GYY, X, Y, hs_t, t)
    meta = {'made': datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%MZ'), 't': t_hs, 'scenes': ids, 'sat': sat_dates,
            'snowfall': snow_day, 'b': round(float(p[0]), 2), 'z0': round(float(p[1])), 'A': A_ASP, 'S': S_ASP, 'mae': round(mae, 1),
            'grid': {'x0': X0, 'y0': Y0, 'res': RES, 'w': W, 'h': H},
            'fgrid': {'x0': GX0, 'y0': GY0, 'res': GRES, 'gw': GW, 'gh': GH}, 'f': [round(float(v), 2) for v in F.ravel()],
            'st': [[s['name'], round(s['x']), round(s['y']), round(s['z']), round(s['hs']), int(b)] for s, b in zip(st, bare)]}
    json.dump(meta, open(os.path.join(D, 'meta.json'), 'w'), separators=(',', ':'))
    print(f"b {p[0]:.1f} cm/km sopra {p[1]:.0f} m, errore lascia-una-fuori {mae:.1f} cm, satellite {sat_dates}")
    return 0


if __name__ == '__main__':
    sys.exit(main())
