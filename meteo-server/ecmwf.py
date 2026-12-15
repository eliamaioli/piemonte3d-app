"""ECMWF IFS 0,1 gradi (open data ECMWF, CC BY 4.0) -> zero termico, inversione e nuvole sul Piemonte montano,
stessa griglia 2,5 km e stesso formato di arome.py (c.png qui a 2,5 km), ogni 3 ore fino a 5 giorni e mezzo. Scrive out/ecmwf/.
Le nuvole per livello non sono nei dati aperti: si ricavano dall'umidita' relativa (20% di copertura con UR 80%, 100% con UR 100%)."""
import concurrent.futures, datetime, json, os, sys, time
import numpy as np, eccodes
from PIL import Image
import arome, precip

OUT = sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith('--') else 'out'
# ECMWF publishes the same files on Google Cloud and on Amazon: Google first (Amazon often answers 503)
B = 'https://storage.googleapis.com/ecmwf-open-data/{d}/{r:02d}z/ifs/0p1/oper/{d}{r:02d}0000-{h}h-oper-fc-{k}.{e}'
LEV = [1000, 925, 850, 700, 600, 500, 400]
HMAX = int(os.environ.get('HMAX', 132))
GW, GH = arome.GW, arome.GH


def url(run, h, k, e):
    return B.format(d=run.strftime('%Y%m%d'), r=run.hour, h=h, k=k, e=e)


def latest():
    now = datetime.datetime.now(datetime.timezone.utc)
    for back in range(0, 72, 12):
        t = now - datetime.timedelta(hours=back)
        run = t.replace(hour=t.hour // 12 * 12, minute=0, second=0, microsecond=0)
        if arome.exists(url(run, HMAX, 'sfc', 'index')) and arome.exists(url(run, HMAX, 'pl', 'index')):
            return run
    raise SystemExit('no ECMWF run found')


def fetch(run, h, k, want):
    """download only the wanted messages (byte ranges from the .index file)"""
    idx = [json.loads(l) for l in arome.get(url(run, h, k, 'index')).read().decode().splitlines() if l.strip()]
    sel = sorted([m for m in idx if want(m)], key=lambda m: m['_offset'])
    out = b''
    i = 0
    while i < len(sel):   # merge adjacent ranges
        a, e = sel[i]['_offset'], sel[i]['_offset'] + sel[i]['_length']
        while i + 1 < len(sel) and sel[i + 1]['_offset'] == e:
            i += 1
            e += sel[i]['_length']
        for t in range(6):
            try:
                r = arome.urllib.request.urlopen(arome.urllib.request.Request(url(run, h, k, 'grib2'), headers=dict(arome.UA, Range='bytes=%d-%d' % (a, e - 1))), timeout=300)
                out += r.read()
                break
            except Exception:
                if t == 5:
                    raise
                time.sleep(10 * (t + 1))
        i += 1
    return out


CROP = None


def decode(buf):
    global CROP
    res = {}
    fn = '/tmp/ec.grib2'
    open(fn, 'wb').write(buf)
    with open(fn, 'rb') as f:
        while True:
            h = eccodes.codes_grib_new_from_file(f)
            if h is None:
                break
            try:
                if CROP is None:
                    CROP = arome.Crop(h)
                lv = eccodes.codes_get(h, 'level') if eccodes.codes_get(h, 'typeOfLevel') == 'isobaricInhPa' else 0
                res[(eccodes.codes_get(h, 'shortName'), lv)] = CROP.take(eccodes.codes_get_values(h))
            finally:
                eccodes.codes_release(h)
    return res


def main():
    run = latest()
    rs = run.strftime('%Y-%m-%dT%H:00:00Z')
    os.makedirs(OUT + '/ecmwf', exist_ok=True)
    try:
        old = json.load(open(OUT + '/ecmwf/meta.json'))
    except Exception:
        old = {}
    if old.get('run') == rs and '--force' not in sys.argv:
        print('ECMWF', rs, 'already published')
        return 1
    print('ECMWF run', rs, flush=True)
    hours = []
    A = np.zeros((HMAX // 3 + 1) * GH * GW * 3, np.uint8).reshape(-1, GW, 3)
    Bm = np.zeros_like(A)
    Cl = np.zeros((A.shape[0], 4 * GW, 3), np.uint8)
    Pp = np.zeros((A.shape[0], 3 * GW, 3), np.uint8)
    Wd = np.zeros((A.shape[0], 2 * GW, 3), np.uint8)
    Tl = np.zeros((A.shape[0], 4 * GW, 3), np.uint8)
    last = None   # (hour, tp, sf, cp) of the previous decoded step: accumulations since the start of the run, in metres
    q = lambda z: np.clip(np.round(z / 20), 0, 255).astype(np.uint8).reshape(GH, GW)
    def dl(h):   # download in parallel (network bound), decode one at a time below
        try:
            return h, fetch(run, h, 'pl', lambda m: (m.get('param') in ('t', 'gh', 'r') and m.get('levelist') in [str(l) for l in LEV] or m.get('param') in ('u', 'v') and m.get('levelist') == '700')), fetch(run, h, 'sfc', lambda m: m.get('param') in ('tcc', 'hcc', 'tp', 'sf', 'cp', '10u', '10v', '10fg', '2t', 'sp'))
        except Exception as e:   # the ECMWF bucket sometimes answers 503: skip the step, the page blends the hours around it
            print('step', h, 'not downloaded:', e, flush=True)
            return h, None, None
    t0 = time.time()
    with concurrent.futures.ThreadPoolExecutor(8) as ex:
        got = list(ex.map(dl, range(0, HMAX + 1, 3)))
    print('downloaded in %.0f s' % (time.time() - t0), flush=True)
    for h, pl, sfc in got:
        if pl is None:
            continue
        d = decode(pl)
        d.update(decode(sfc))
        try:
            T = np.stack([d[('t', l)] for l in LEV]).reshape(len(LEV), -1) - 273.15
            Z = np.stack([d[('gh', l)] for l in LEV]).reshape(len(LEV), -1)
            R = np.stack([d[('r', l)] for l in LEV]).reshape(len(LEV), -1)
        except KeyError as e:
            print('step', h, 'missing', e)
            continue
        C = np.clip((R - 75) / 25, 0, 1) * 100
        zt, iv, cb, ct = arome.columns(T, Z, C)
        tc = d.get(('tcc', 0), np.zeros(GW * GH)).reshape(-1)
        tc = np.clip(tc * 100 if np.nanmax(tc) <= 1.01 else tc, 0, 100)
        n = len(hours)
        A[n * GH:(n + 1) * GH] = np.dstack([q(zt), q(iv), np.round(tc).astype(np.uint8).reshape(GH, GW)])
        hc = d.get(('hcc', 0), np.zeros(GW * GH)).reshape(-1)
        hc = np.clip(hc * 100 if np.nanmax(hc) <= 1.01 else hc, 0, 100)
        Bm[n * GH:(n + 1) * GH] = np.dstack([q(cb), q(ct), np.round(hc).astype(np.uint8).reshape(GH, GW)])   # B = high clouds %
        Cl[n * GH:(n + 1) * GH] = arome.cloud_band(arome.cloud_levels(Z, C))
        tp, sf, cp = d.get(('tp', 0)), d.get(('sf', 0)), d.get(('cp', 0))
        rate = np.zeros(GW * GH, np.float32)
        sfr = np.zeros(GW * GH, np.float32)
        gr = np.zeros(GW * GH, np.float32)
        if tp is not None and h > 0:
            h0, tp0, sf0, cp0 = last if last else (0, 0, 0, 0)
            tot = np.maximum(tp - tp0, 0).reshape(-1) * 1000
            rate = tot / max(1, h - h0)
            if sf is not None:
                sfr = np.where(tot > .01, np.clip(np.maximum(sf - sf0, 0).reshape(-1) * 1000 / np.maximum(tot, 1e-3), 0, 1) * 100, 0)
            if cp is not None:   # no graupel in the open data: convective share (showers) stands in for it
                gr = np.where(tot > .05, np.clip(np.maximum(cp - cp0, 0).reshape(-1) * 1000 / np.maximum(tot, 1e-3), 0, 1) * 100, 0)
        if tp is not None:
            last = (h, tp, sf if sf is not None else 0, cp if cp is not None else 0)
        zW, zR, zF, tmin, zD = precip.layers(Z, T, R, LEV)
        Pp[n * GH:(n + 1) * GH] = precip.band(rate, zW, zR, zF, tmin, zD, gr, sfr, GW, GH)
        nz = np.zeros(GW * GH, np.float32)
        Wd[n * GH:(n + 1) * GH] = arome.wind_band(d.get(('u', 700), nz), d.get(('v', 700), nz), d.get(('10u', 0), nz), d.get(('10v', 0), nz), d.get(('10fg', 0), nz))
        t2 = d.get(('2t', 0))
        Tl[n * GH:(n + 1) * GH] = arome.temp_band(arome.temp_levels(T, Z, LEV, None if t2 is None else t2 - 273.15, d.get(('sp', 0))))
        if h in (24, 72):
            print('h', h, precip.summary(rate, zW, zR), flush=True)
        hours.append(h)
        if h in (0, 72):
            print('h', h, 'zero termico mediano %.0f m, copertura media %.0f%%, strati %.0f%%' % (np.median(zt), tc.mean(), (ct > cb + 1).mean() * 100))
    if len(hours) < 20:
        print('too few ECMWF steps', len(hours))
        return 1
    A, Bm, Cl = A[:len(hours) * GH], Bm[:len(hours) * GH], Cl[:len(hours) * GH]
    Image.fromarray(Pp[:len(hours) * GH]).save(OUT + '/ecmwf/p.png', optimize=True)
    Image.fromarray(Wd[:len(hours) * GH]).save(OUT + '/ecmwf/w.png', optimize=True)
    Image.fromarray(Tl[:len(hours) * GH]).save(OUT + '/ecmwf/t.png', optimize=True)
    Image.fromarray(Cl).save(OUT + '/ecmwf/c.png', optimize=True)
    Image.fromarray(A).save(OUT + '/ecmwf/a.png', optimize=True)
    Image.fromarray(Bm).save(OUT + '/ecmwf/b.png', optimize=True)
    meta = {'run': rs, 'hours': hours, 'gw': GW, 'gh': GH, 'x0': arome.X0, 'y0': arome.Y0, 'res': arome.RES,
            'made': datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%MZ'), 'alt': arome.ALT, 'p': 1, 'w': 1, 't': arome.TALT, 'src': 'ECMWF IFS 0.1 open data, CC BY 4.0'}
    json.dump(meta, open(OUT + '/ecmwf/meta.json', 'w'))
    print('ok', len(hours), 'steps', os.path.getsize(OUT + '/ecmwf/a.png') // 1000, 'kB +', os.path.getsize(OUT + '/ecmwf/b.png') // 1000, 'kB')
    return 0


if __name__ == '__main__':
    sys.exit(main())
