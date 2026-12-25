"""Situazione attuale: clouds now, observed by the Meteosat satellite (EUMETSAT, MSG 0 degree, every 15 minutes).

From EUMETView (view.eumetsat.int, WMS, free, (c) EUMETSAT): Cloud Mask (CLM) and Cloud Top Height (CTH), asked
already reprojected on a 4 km UTM grid (about the Meteosat pixel here; the page smooths it). The WMS gives coloured images: CLM white = cloud; CTH is decoded
with its colour bar (320 m .. 16.000 m, linear, read from the legend picture). The satellite sees the TOP of the
clouds, not the base: the page uses the top to tell low/medium/high clouds and to show the slopes that stand above
a sea of clouds. Thin cirrus counts as cloud for the mask even when the sun still shines through.
Also the ARPA radiation sensors (radd, 64 stations): measured / clear-sky radiation of the last hour = how much sun
really gets through (0 = covered, 1 = full sun), shown on tap.

nuvole/meta.json + nuvole/n.png (51 x 67, 4 km): R = 255 cloud / 1 clear / 0 no data, G = top height / 50 m (0 = unknown),
B = thin cirrus seen by MTG, 1 no .. 255 yes (0 = unknown: no sun or no image).
exit 0 = new, 1 = nothing new."""
import os, sys, json, datetime, io, math, re
import scarica
import numpy as np
from PIL import Image

OUT = sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith('--') else 'out'
FORCE = '--force' in sys.argv
X0, Y0, GW, GH, GR = 313250, 5146100, 51, 67, 4000          # ~ the Meteosat pixel over Piemonte; the page smooths it
WMS = ('https://view.eumetsat.int/geoserver/wms?service=WMS&version=1.3.0&request=GetMap&styles=&crs=EPSG:32632'
       f'&bbox={X0},{Y0 - GH * GR},{X0 + GW * GR},{Y0}&width={GW}&height={GH}&format=image/png')
LEG = 'https://view.eumetsat.int/geoserver/ows?service=WMS&version=1.3.0&request=GetLegendGraphic&format=image/png&width=640&height=80&layer=msg_fes:cth'


def get(u, tries=3, timeout=60):
    return scarica.get(u, tries, timeout)


def png(layer, t):
    b = get(f'{WMS}&layers={layer}&time={t:%Y-%m-%dT%H:%M}:00Z')
    if not b.startswith(b'\x89PNG'):
        return None                                     # WMS error (time not there yet)
    return np.array(Image.open(io.BytesIO(b)).convert('RGB')).astype(int)


def latest(layer):
    """time of the newest image. Asked for a time it does not have yet, the WMS answers with the image before, without saying so:
    the page showed the 08:30 clouds as 08:45"""
    try:
        b = get(f'https://view.eumetsat.int/geoserver/msg_fes/{layer}/wms?service=WMS&version=1.3.0&request=GetCapabilities').decode('utf8', 'replace')
        return datetime.datetime.strptime(re.search(r'<Dimension name="time" default="(\d{4}-\d\d-\d\dT\d\d:\d\d)', b).group(1), '%Y-%m-%dT%H:%M')
    except Exception:
        return None


def legend():
    """colour bar of the CTH legend: x 148..635, ticks 320 m at x 148,5 and +3920 m every 122 px"""
    L = np.array(Image.open(io.BytesIO(get(LEG))).convert('RGBA')).astype(int)[20, 148:636, :3]
    return L, 320 + (np.arange(148, 636) - 148.5) * 3920 / 122


def sun(lat, lon, t):
    doy = t.timetuple().tm_yday; dec = math.radians(23.44) * math.sin(2 * math.pi * (284 + doy) / 365)
    ha = math.radians((t.hour + t.minute / 60 + lon / 15 - 12) * 15); la = math.radians(lat)
    return math.sin(la) * math.sin(dec) + math.cos(la) * math.cos(dec) * math.cos(ha)


def cirrus(t):
    """Thin cirrus from the MTG "cloud type" image: red = 1.38 um (light sent back only by high clouds, the ground is hidden by the water vapour),
    green = visible, blue = 1.6 um. Red bright = high cloud; green and blue both bright = thick cloud. Only with the sun up (elevation > ~6 deg)."""
    out = np.zeros((GH, GW), np.uint8)
    if sun(44.9, 7.9, t) < .11:
        return out
    a = png('mtg_fd:rgb_cloudtype', t)
    if a is None or a.max() < 60:
        return out
    v = np.clip((a[..., 0] - 140) / 60, 0, 1) * np.clip((170 - np.minimum(a[..., 1], a[..., 2])) / 50, 0, 1)
    return (1 + np.round(v * 254)).astype(np.uint8)


def radiation(h):
    """ARPA radiation of hour h, or of the hour before if not published yet: [[name, x, y, z, W/m2, sun fraction, hour]]"""
    import concurrent.futures
    from pyproj import Transformer
    tr = Transformer.from_crs(32632, 4326, always_xy=True)
    A = 'https://www.arpa.piemonte.it/rischi_naturali/data/tr/radd/'
    import controllo
    bad = controllo.scarti(os.environ.get('STORICO') or os.path.join(OUT, 'storico'), 'rad')   # controllo.py
    t0 = datetime.datetime.strptime(h, '%Y-%m-%dT%H:%M'); hs = [h, (t0 - datetime.timedelta(hours=1)).strftime('%Y-%m-%dT%H:%M')]
    try:
        fs = json.loads(get(A + 'radd.geojson'))['features']
    except Exception:
        return []

    def one(f):
        q = f['properties']
        try:
            d = json.loads(get(A + q['sensor'] + '.geojson', tries=2))['properties']
        except Exception:
            return None
        k = [k for k in d if isinstance(d[k], dict)]
        ser = d[k[0]] if k else {}
        hh = next((x for x in hs if ser.get(x, {}).get('value') is not None and x[:13] + ':00' not in bad.get(q['sensor'], ())), None)
        if hh is None:
            return None
        v = ser[hh]['value']
        lon, lat = tr.transform(q['utm_x_wgs84'], q['utm_y_wgs84'])
        mu = sun(lat, lon, datetime.datetime.strptime(hh, '%Y-%m-%dT%H:%M') - datetime.timedelta(minutes=30))   # hourly mean of the hour before the label
        kt = None if mu < .2 else round(min(1.2, v / (1098 * mu * math.exp(-.057 / mu))), 2)
        return [q['name'].title(), q['utm_x_wgs84'], q['utm_y_wgs84'], int(q['quote']), v, kt, hh]
    with concurrent.futures.ThreadPoolExecutor(16) as ex:
        return [r for r in ex.map(one, fs) if r]


def main():
    now = datetime.datetime.now(datetime.timezone.utc).replace(tzinfo=None, second=0, microsecond=0)
    t = min([now.replace(minute=now.minute // 15 * 15)] + [x for x in map(latest, ('clm', 'cth')) if x])
    for _ in range(8):                                   # newest image the WMS already has (usually ~15-30 min late)
        clm = png('msg_fes:clm', t)
        if clm is not None:
            break
        t -= datetime.timedelta(minutes=15)
    else:
        print('  nuvole: Meteosat non raggiungibile'); return 1
    D = os.path.join(OUT, 'nuvole'); os.makedirs(D, exist_ok=True)
    try:
        old = json.load(open(os.path.join(D, 'meta.json')))
    except Exception:
        old = {}
    tag = f'{t:%Y-%m-%dT%H:%M}'
    if old.get('t') == tag and not FORCE:
        print('  nuvole: immagine', tag, 'già pubblicata'); return 1
    cth = png('msg_fes:cth', t)
    cloud = (clm[..., 0] > 200) & (clm[..., 1] > 200) & (clm[..., 2] > 200)
    clear = ((clm[..., 1] > 150) | (clm[..., 2] > 200)) & ~cloud
    top = np.zeros(cloud.shape)
    if cth is not None:
        L, hgt = legend()
        px = cth.reshape(-1, 3)
        d = ((px[:, None, :] - L[None]) ** 2).sum(-1)
        k, dist = d.argmin(1), d.min(1)
        # white / black = no height. The map colours are not exactly those of the legend between 1.500 and 2.300 m and above
        # 12.700 m (distance up to ~2.400): with a limit of 300 low clouds and high cirrus were left without a height
        ok = (dist < 3000) & (px.sum(1) > 0) & ~((px == 255).all(1))
        top = np.where(ok, hgt[k], 0).reshape(cloud.shape)
    R = np.where(cloud, 255, np.where(clear, 1, 0)).astype(np.uint8)
    G = np.clip(np.round(top / 50), 0, 255).astype(np.uint8); G[~cloud] = 0
    B = cirrus(t); B[~cloud] = 0
    im = np.dstack([R, G, B])
    Image.fromarray(im, 'RGB').save(os.path.join(D, 'n.png'), optimize=True)
    h = f'{(t - datetime.timedelta(minutes=t.minute)):%Y-%m-%dT%H}:00'
    rad = radiation(h)
    m = {'made': datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%MZ'), 't': tag, 'rad_t': h,
         'grid': {'x0': X0, 'y0': Y0, 'res': GR, 'w': GW, 'h': GH}, 'rad': rad}
    json.dump(m, open(os.path.join(D, 'meta.json'), 'w'), ensure_ascii=False, separators=(',', ':'))
    tp = top[cloud & (top > 0)]
    print(f'  nuvole {tag} UTC: coperto {cloud.mean() * 100:.0f}%, cime: basse <2500 m {np.mean(tp < 2500) * 100 if tp.size else 0:.0f}%, '
          f'alte >6000 m {np.mean(tp > 6000) * 100 if tp.size else 0:.0f}%, {len(rad)} radiometri')
    ST = os.environ.get('STORICO')
    if ST:
        da = os.path.join(ST, 'nuvole', tag[:10]); os.makedirs(da, exist_ok=True)
        Image.fromarray(im, 'RGB').save(os.path.join(da, tag[11:13] + tag[14:16] + '.png'), optimize=True)
        json.dump(m, open(os.path.join(da, tag[11:13] + tag[14:16] + '.json'), 'w'), ensure_ascii=False, separators=(',', ':'))
    return 0


if __name__ == '__main__':
    sys.exit(main())
