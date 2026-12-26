"""Situazione attuale: precipitation now (last complete hour), for the Precipitazioni button at "Adesso" on the time bar.

Same snowfall as the snow layers (comune.Nevicata): AROME HD 1,3 km precipitation of the hour (archived by vento.py in
storico/precip/) scaled by measured / computed at the stations within ~20 km: the rain with the ARPA rain gauges, the snow
with the snow sensors. The gauges publish the rain of the last 10 minutes: x 6 = mm/h. No public weather radar for Piemonte in real time (the ARPA webgis radar service stopped in
2020), so between the gauges the shape of the field is AROME HD's.
The type (snow / mixed / rain ...) is not computed here: the page takes the 3D layers of the model at that hour
(precip.py) and moves them up or down by the difference between the measured temperature (temp.py) and the model.

pioggia/meta.json + pioggia/r.png: 84 x 108 cells of 2,5 km like arome/p.png, R = sqrt(mm/h) x 40 (grey).
meta.st = gauges with a value in that hour: name, x, y, z, mm/h (rain of 10 minutes x 6).
exit 0 = new, 1 = nothing new."""
import os, sys, json, datetime
import numpy as np
from PIL import Image
from scipy.ndimage import map_coordinates
import nevefresca as nf
import comune

OUT, ST, FORCE = nf.OUT, nf.ST, nf.FORCE
X0, Y0, GR, GW, GH = nf.GX0, nf.GY0, nf.GR, nf.GW, nf.GH


def main():
    now = datetime.datetime.now(datetime.timezone.utc).replace(minute=0, second=0, microsecond=0, tzinfo=None)
    from pyproj import Transformer
    jj, ii = np.meshgrid(np.arange(GW), np.arange(GH))
    # Nevicata maps its 2,5 km factor onto the rows/columns it is given in 100 m units: give it the centres of this grid
    nev = comune.Nevicata(None, None, None, (ii + .5) * GR / nf.RES - .5, (jj + .5) * GR / nf.RES - .5)
    # the station archive (temp.py) can lag a few hours behind: the last hours straight from ARPA
    try:
        live = {(int(x), int(y)): ser for _, x, y, _, ser in nf.arpa('pluv')}
    except Exception as e:
        print('  pioggia: pluviometri ARPA non raggiungibili', e); live = {}
    for k in range(0, 9):
        tk = now - datetime.timedelta(hours=k); nev._day(tk.date()); key = f'{tk:%Y-%m-%dT%H:00}'
        a = nev.obs.get(tk, np.full(len(nev.ids), np.nan))
        b = np.array([live.get((int(x), int(y)), {}).get(key, np.nan) for x, y in zip(nev.x, nev.y)], float)
        nev.obs[tk] = np.where(np.isfinite(a), a, b * comune.MM_ORA)
    for back in range(0, 5):                    # the newest hour with AROME HD (archived by vento.py) and the rain gauges (temp.py)
        t = now - datetime.timedelta(hours=back)
        if not os.path.exists(os.path.join(ST, 'precip', f'{t:%Y-%m-%d}', f'{t:%H}.png')):
            continue
        o, _ = nev._gauges(t)
        if o is not None and np.isfinite(o).sum() >= 20:
            break
    else:
        print('  pioggia: nessuna ora con AROME HD e pluviometri'); return 1
    tag = f'{t:%Y-%m-%dT%H:00}'
    D = os.path.join(OUT, 'pioggia'); os.makedirs(D, exist_ok=True)
    try:
        old = json.load(open(os.path.join(D, 'meta.json')))
    except Exception:
        old = {}
    if old.get('t') == tag and not FORCE:
        print('  pioggia: ora', tag, 'già pubblicata'); return 1
    P = nf.precip(t)
    lon, lat = Transformer.from_crs(32632, 4326, always_xy=True).transform(X0 + GR * (jj + .5), Y0 - GR * (ii + .5))
    Pm = map_coordinates(P, [(lat - 37.5) / .01 - nf.I0, (lon + 12) / .01 - nf.J0], order=1, mode='nearest')
    # snow corrected with the snow sensors, rain with the rain gauges (comune.py), by the temperature at the height of the cell
    Z = nf.dem(); n = GR // nf.RES; Zc = np.full((GH, GW), np.nan); h, w = Z.shape[0] // n, Z.shape[1] // n
    Zc[:h, :w] = np.nanmean(np.where(np.isfinite(Z), Z, 0)[:h * n, :w * n].reshape(h, n, w, n), axis=(1, 3))
    Tc = nf.temp_at(t, np.nan_to_num(Zc), nev.rows)
    if Tc is None:
        Tc = nf.temp_at(t - datetime.timedelta(hours=1), np.nan_to_num(Zc), nev.rows)
    s = .5 if Tc is None else comune.quota_neve(Tc)
    F = s * nev.factor(t) + (1 - s) * nev.factor(t, 'pioggia')
    R = np.maximum(Pm * F, 0)
    Image.fromarray(np.clip(np.round(np.sqrt(R) * 40), 0, 255).astype(np.uint8), 'L').save(os.path.join(D, 'r.png'), optimize=True)
    info = json.load(open(os.path.join(ST, 'stazioni.json'))).get('p', {})
    st = [[info[s][0], int(info[s][1]), int(info[s][2]), int(info[s][3]), round(float(v), 1)]
          for s, v in zip(nev.ids, o if o is not None else []) if np.isfinite(v)]
    try:
        run = json.load(open(os.path.join(ST, 'precip', f'{t:%Y-%m-%d}', f'{t:%H}.json')))['run']
    except Exception:
        run = None
    m = {'made': datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%MZ'), 't': tag, 'run': run,
         'grid': {'x0': X0, 'y0': Y0, 'res': GR, 'w': GW, 'h': GH}, 'st': st}
    json.dump(m, open(os.path.join(D, 'meta.json'), 'w'), ensure_ascii=False, separators=(',', ':'))
    wet = [s for s in st if s[4] >= .2]
    print(f'  pioggia {tag}: AROME HD max {Pm.max():.1f} mm/h, corretta max {R.max():.1f} mm/h su {(R >= .1).mean() * 100:.0f}% dell\'area; '
          f'{len(st)} pluviometri, {len(wet)} bagnati (max {max([s[4] for s in st], default=0):.1f} mm/h)')
    return 0


if __name__ == '__main__':
    sys.exit(main())
