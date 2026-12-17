"""Valanghe storiche (scheda "Valanghe storiche" tra le mappe del territorio): il SIVA di Arpa Piemonte sulla mappa 3D.

Uso:  python3 valanghe_storico.py <cartella dati della mappa (g5/, t50/, overview.*)> <cartella SIVA> <uscita territorio/valanghe>
      Se la cartella SIVA e' vuota, i layer si scaricano dal servizio di Arpa (vedi SCARICA) e restano li' per le volte dopo.

Dati: SIVA, Sistema Informativo Valanghe di Arpa Piemonte, licenza CC BY 4.0, UTM 32N (EPSG:32632).
  https://webgis.arpa.piemonte.it/server/rest/services/rischi_naturali/SIVA/MapServer           (perimetri)
  https://webgis.arpa.piemonte.it/server/rest/services/rischi_naturali/SIVA_catasto/MapServer   (schede ed eventi)
  Perimetri, tre classi tenute separate:
    1 "Valanghe documentate" (layer 6) con modacq "Terreno e archivio": rilievo sul terreno o testimonianza
    2 "Valanghe documentate" (layer 6) con modacq "Fotointerpretazione e archivio": foto aerea confermata dall'archivio
    3 "Valanghe non documentate" (layer 7): solo foto aerea, senza nome ne' scheda
  Scheda del sito (catasto, tabella 11): frequenza, morfologia del distacco e dello scorrimento (decodifica in DEC,
  ricavata confrontando i codici con le schede online di Arpa: la legenda PDF non la riporta).
  Eventi (catasto, tabella 4): una riga per ogni tipo di danno, quindi un evento = una data distinta del sito.
  Eventi 2018-2025 con descrizione (catasto, layer 3).
  Non usati qui: zone pericolose (9), valanghe dai PRGC (11), uscite del modello AFRA (15-16), segnalazioni senza
  perimetro (18), archivio storico del Cuneese (19).

Per ogni valanga, dal DTM (5 m Regione Piemonte ICE 2009-2011 dove c'e', cioe' sopra ~1500 m; altrove 50 m):
  quota massima (distacco) e minima (arresto), dislivello, lunghezza in pianta dal punto piu' alto a quello di arresto,
  area (dal poligono), zona di distacco = celle nella parte alta (ultimo 30% del dislivello, almeno 50 m) con pendenza
  28-60 gradi (se non ce ne sono: tutta la parte alta), sua pendenza media ed esposizione media, angolo alfa
  (atan(dislivello / lunghezza in pianta), come nella linea dell'energia), morfologia: dalla scheda Arpa (canalone,
  impluvio, pendio aperto, parete, nel distacco o nello scorrimento); senza scheda dal DTM: incanalata o aperta (la
  traiettoria corre piu' in basso del terreno attorno: vedi CANALE). Pendenza sul DTM 5 m lisciato a ~10 m (come terreno/terreno.py).

Uscita (in <uscita>):
  valanghe.json   intestazione + una riga per valanga (campi in "campi"); la riga i ha numero i+1 nei PNG
  v100.png        tutta l'area a 100 m (origine e misure nel JSON, "v100")
  v10/<g>.png     un PNG 1000x1000 a 10 m per ogni blocco 10 km della griglia di g5/ che contiene valanghe
  Pixel: R = classe (1-3) + 4 se e' il bordo del perimetro; G*256 + B = numero della valanga (0 = niente).
  Dove i perimetri si sovrappongono vince la classe 1, poi la 2, poi la 3; a parita' di classe il perimetro piu' piccolo.
"""
import json, os, sys, re, math, time, urllib.request, urllib.parse
from collections import defaultdict
import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage, signal

MAP, SIVA, OUT = sys.argv[1:4]
B = 'https://webgis.arpa.piemonte.it/server/rest/services/rischi_naturali/'
SCARICA = [('documentate', 'SIVA/MapServer/6', 1), ('non_documentate', 'SIVA/MapServer/7', 1),
           ('schede', 'SIVA_catasto/MapServer/11', 0), ('eventi', 'SIVA_catasto/MapServer/4', 0),
           ('eventi_recenti', 'SIVA_catasto/MapServer/3', 0), ('danni', 'SIVA_catasto/MapServer/10', 0),
           # dal 17 dic 2026 tutte le valanghe documentate: il "quadro completo" del catasto (= "Valanghe documentate"
           # piu' i 55 siti del modello AFRA verificati sul terreno, con alcuni perimetri ripetuti identici), l'Archivio
           # storico topografico valanghe della Provincia di Cuneo, le segnalazioni storiche senza perimetro e le
           # valanghe segnalate 2018-2026 (descrizioni che mancano negli eventi recenti)
           ('quadro_completo', 'SIVA_catasto/MapServer/5', 1), ('archivio_cuneo', 'SIVA/MapServer/19', 1),
           ('non_cartografabili', 'SIVA/MapServer/18', 1), ('segnalate', 'SIVA_catasto/MapServer/2', 0)]
R_PUNTO = 50.0                          # raggio del cerchio che segna una segnalazione senza perimetro (m)
FONTI = {'0': 'Arpa Piemonte - SIVA, catasto delle valanghe',
         '1': 'Archivio storico topografico valanghe della Provincia di Cuneo (nel SIVA di Arpa)',
         '2': 'segnalazione storica senza perimetro (SIVA di Arpa): il cerchio di 50 m segna solo il luogo'}
REL_BAND, REL_MIN_DROP = 0.30, 50.0     # parte alta della valanga dove cercare il distacco
REL_SLOPE = (28.0, 60.0)                # pendenza del distacco
CANALE = (-2.0, 0.6)                    # canalone dal DTM: traiettoria in media >= 2 m sotto il terreno entro 75 m,
                                        # e almeno il 60% delle sue celle sotto (scelte nostre, confrontate con Arpa)
DEC = {  # decodifica dei campi della scheda (confronto con le schede online di Arpa, 17 dic 2026)
    'frequenz': {'01': 'annuale (1 o più volte l\'anno)', '02': 'periodica (ogni 2-30 anni)', '03': 'eccezionale (oltre 30 anni)',
                 '04': 'storica (ogni 100 anni)'},
    'morf': {'01': 'pendio aperto', '02': 'impluvio', '03': 'canalone', '04': 'parete con balze'},
}


# ---------------------------------------------------------------- SIVA
def conta(path):
    """Quanti elementi ha il layer sul server di Arpa (None se non risponde)."""
    try:
        u = B + path + '/query?' + urllib.parse.urlencode({'where': '1=1', 'returnCountOnly': 'true', 'f': 'json'})
        return json.load(urllib.request.urlopen(u, timeout=60)).get('count')
    except Exception:
        return None


def scarica():
    # Il 17 dic 2026 il server ha chiuso una pagina senza dire che ce n'erano altre: si erano fermati a 4096 perimetri
    # su 4207. Ora si confronta sempre con il conto del server, anche per i file già scaricati.
    os.makedirs(SIVA, exist_ok=True)
    for name, path, geom in SCARICA:
        f = os.path.join(SIVA, name + '.json')
        n = conta(path)
        if os.path.exists(f):
            ha = len(leggi(name))
            if n is None or ha == n:
                continue
            print('  %s: %d nel file, %d sul server: riscarico' % (name, ha, n), flush=True)
        for prova in range(3):
            feats = scarica_layer(name, path, geom)
            if n is None or len(feats) == n:
                break
            print('  %s: %d scaricati invece di %d, riprovo' % (name, len(feats), n), flush=True)
        else:
            raise RuntimeError('%s: scaricati %d invece di %d' % (name, len(feats), n))
        json.dump({'features': feats}, open(f, 'w'))
        print('scaricato', name, len(feats), flush=True)


def scarica_layer(name, path, geom):
        feats, off = [], 0
        while True:
            u = B + path + '/query?' + urllib.parse.urlencode({'where': '1=1', 'outFields': '*', 'returnGeometry': 'true' if geom else 'false',
                'outSR': 32632, 'orderByFields': 'objectid', 'resultOffset': off, 'resultRecordCount': 1000, 'f': 'json'})
            for k in range(6):
                try:
                    d = json.load(urllib.request.urlopen(u, timeout=120)); break
                except Exception as e:
                    print('  riprovo', name, e, flush=True); time.sleep(5 + 10 * k)
            else:
                raise RuntimeError('SIVA non raggiungibile: ' + u)
            if 'error' in d:
                raise RuntimeError(d['error'])
            feats += d.get('features', []); off += len(d.get('features', []))
            if not d.get('features') or not d.get('exceededTransferLimit'):
                break
        return feats


def leggi(name):
    return [f for f in json.load(open(os.path.join(SIVA, name + '.json')))['features']]


# ---------------------------------------------------------------- DTM
idx5 = json.load(open(os.path.join(MAP, 'g5', 'index.json')))
G5 = {g['g']: g for g in idx5['groups']}
_g = idx5['groups'][0]; _gx, _gy = map(int, _g['g'].split('_'))
OX, OY = _g['x0'] - _gx * 10000, _g['y0'] + _gy * 10000          # origine della griglia dei blocchi 10 km
idx50 = json.load(open(os.path.join(MAP, 't50', 'index.json')))['tiles']
ov = json.load(open(os.path.join(MAP, 'overview.json')))


def dec(path):
    a = np.asarray(Image.open(path).convert('RGB')).astype(np.float32)
    z = (a[..., 0] * 256 + a[..., 1]) / 2
    z[z <= 0] = np.nan
    return z


_cache = {}
def blk(kind, key):
    k = (kind, key)
    if k not in _cache:
        if len(_cache) > 40:
            _cache.pop(next(iter(_cache)))
        _cache[k] = dec(os.path.join(MAP, kind, key + '.png')) if (kind != 'g5' or key in G5) else None
    return _cache[k]


ZOV = dec(os.path.join(MAP, 'overview.png'))


def bilin(z, x0, y0, res, X, Y):
    """valori di z (griglia con il pixel 0,0 in x0,y0, passo res) nei punti X,Y; NaN fuori"""
    c = (X - x0) / res; r = (y0 - Y) / res
    c0 = np.floor(c).astype(int); r0 = np.floor(r).astype(int); fc = c - c0; fr = r - r0
    ok = (c0 >= 0) & (r0 >= 0) & (c0 < z.shape[1] - 1) & (r0 < z.shape[0] - 1)
    out = np.full(X.shape, np.nan, np.float32)
    c0, r0, fc, fr = c0[ok], r0[ok], fc[ok], fr[ok]
    out[ok] = (z[r0, c0] * (1 - fc) * (1 - fr) + z[r0, c0 + 1] * fc * (1 - fr) + z[r0 + 1, c0] * (1 - fc) * fr + z[r0 + 1, c0 + 1] * fc * fr)
    return out


def dtm(xa, ya, nx, ny):
    """quote su una griglia 5 m: colonna i in xa + 5 i, riga j in ya - 5 j (xa, ya allineati alla griglia di g5).
    Restituisce (z, quanti punti vengono dal 5 m)."""
    Z = np.full((ny, nx), np.nan, np.float32)
    for gx in range(int((xa - OX) // 10000) - 1, int((xa + 5 * nx - OX) // 10000) + 1):
        for gy in range(int((OY - ya) // 10000) - 1, int((OY - ya + 5 * ny) // 10000) + 1):
            z = blk('g5', f'{gx}_{gy}')
            if z is None:
                continue
            bx, by = OX + gx * 10000, OY - gy * 10000
            c0, r0 = int(round((xa - bx) / 5)), int(round((by - ya) / 5))
            sc0, sr0 = max(0, c0), max(0, r0); sc1, sr1 = min(z.shape[1], c0 + nx), min(z.shape[0], r0 + ny)
            if sc1 <= sc0 or sr1 <= sr0:
                continue
            dst = Z[sr0 - r0:sr1 - r0, sc0 - c0:sc1 - c0]
            src = z[sr0:sr1, sc0:sc1]
            Z[sr0 - r0:sr1 - r0, sc0 - c0:sc1 - c0] = np.where(np.isnan(dst), src, dst)
    n5 = int(np.isfinite(Z).sum())
    if n5 < Z.size:
        X, Y = np.meshgrid(xa + 5 * np.arange(nx), ya - 5 * np.arange(ny))
        miss = ~np.isfinite(Z)
        for t in idx50:
            if X[miss].max() < t['x0'] or X[miss].min() > t['x0'] + 50 * (t['w'] - 1) or Y[miss].min() > t['y0'] or Y[miss].max() < t['y0'] - 50 * (t['h'] - 1):
                continue
            v = bilin(blk('t50', t['f']), t['x0'], t['y0'], 50, X[miss], Y[miss])
            Z[miss] = np.where(np.isnan(Z[miss]), v, Z[miss]); miss = ~np.isfinite(Z)
            if not miss.any():
                break
        if miss.any():
            Z[miss] = bilin(ZOV, ov['x0'], ov['y0'], ov['res'], X[miss], Y[miss])
    return Z, n5


def slope_aspect(z):
    zs = ndimage.gaussian_filter(np.where(np.isfinite(z), z, np.nanmean(z)), 1.0)     # ~10 m, come terreno.py
    gy, gx = np.gradient(zs, 5.0)                       # righe verso sud, colonne verso est
    s = np.degrees(np.arctan(np.hypot(gx, gy)))
    a = (np.degrees(np.arctan2(-gx, gy)) + 360) % 360   # verso dove scende il pendio: 0 N, 90 E
    return s, a


# ---------------------------------------------------------------- geometria
def anelli(f):
    """anelli esterni e buchi (Esri: esterni in senso orario)"""
    ext, hol = [], []
    for r in f['geometry']['rings']:
        p = np.asarray(r, float)
        sa = 0.5 * np.sum(p[:-1, 0] * p[1:, 1] - p[1:, 0] * p[:-1, 1])
        (ext if sa < 0 else hol).append(p)
    if not ext:                                         # anelli scritti al contrario
        ext, hol = hol, []
    return ext, hol


def area(ext, hol):
    sa = lambda p: abs(0.5 * np.sum(p[:-1, 0] * p[1:, 1] - p[1:, 0] * p[:-1, 1]))
    return sum(sa(p) for p in ext) - sum(sa(p) for p in hol)


def maschera(ext, hol, xa, ya, res, nx, ny):
    """celle (centri in xa + res i, ya - res j) dentro il poligono"""
    im = Image.new('L', (nx, ny), 0); d = ImageDraw.Draw(im)
    for rings, v in ((ext, 1), (hol, 0)):
        for p in rings:
            d.polygon([((x - xa) / res, (ya - y) / res) for x, y in p], fill=v, outline=v)
    return np.asarray(im, bool)


def misura(ext, hol):
    """dati della valanga dal DTM"""
    P = np.vstack(ext)
    pad = 100
    xa = OX + 5 * math.floor((P[:, 0].min() - pad - OX) / 5); ya = OY - 5 * math.floor((OY - P[:, 1].max() - pad) / 5)
    nx = int((P[:, 0].max() + pad - xa) / 5) + 1; ny = int((ya - P[:, 1].min() + pad) / 5) + 1
    m = maschera(ext, hol, xa, ya, 5, nx, ny)
    if m.sum() < 4:                                     # poligono sottilissimo: almeno il contorno
        m = maschera(ext, [], xa, ya, 5, nx, ny) | ndimage.binary_dilation(maschera(ext, [], xa, ya, 5, nx, ny))
    z, n5 = dtm(xa, ya, nx, ny)
    m &= np.isfinite(z)
    if m.sum() < 4:
        return None
    s, a = slope_aspect(z)
    zz = z[m]; zmax, zmin = float(zz.max()), float(zz.min()); dz = zmax - zmin
    rr, cc = np.nonzero(m)
    it, ib = int(np.argmax(zz)), int(np.argmin(zz))
    L = 5 * math.hypot(rr[it] - rr[ib], cc[it] - cc[ib])
    alfa = math.degrees(math.atan2(dz, L)) if L > 0 else 0.0
    top = m & (z >= zmax - max(REL_BAND * dz, REL_MIN_DROP))
    rel = top & (s >= REL_SLOPE[0]) & (s <= REL_SLOPE[1])
    if rel.sum() < 4:
        rel = top
    ar = np.radians(a[rel])
    esp = (math.degrees(math.atan2(np.sin(ar).mean(), np.cos(ar).mean())) + 360) % 360
    conc = math.hypot(np.sin(ar).mean(), np.cos(ar).mean())          # 1 = tutto nella stessa direzione
    # canalone: TPI (quota - media entro 75 m) lungo la traiettoria (fascia 20-80% del dislivello)
    zf = np.where(np.isfinite(z), z, zmin)
    k = 15; yy, xx = np.mgrid[-k:k + 1, -k:k + 1]; disk = (xx ** 2 + yy ** 2 <= k * k).astype(np.float32); disk /= disk.sum()
    tr = m & (z <= zmax - 0.2 * dz) & (z >= zmin + 0.2 * dz)
    tpi = None
    if tr.sum() >= 10:
        zp = np.pad(zf, k, mode='edge'); mean = signal.fftconvolve(zp, disk, mode='same')[k:-k, k:-k]
        t = (zf - mean)[tr]
        tpi = (float(t.mean()), float((t < 0).mean()))
    return dict(zmax=zmax, zmin=zmin, dz=dz, L=L, alfa=alfa, pend=float(s[rel].mean()), esp=esp, conc=conc,
                tpi=tpi, n5=n5 / max(1, z.size), xt=xa + 5 * cc[it], yt=ya - 5 * rr[it], xb=xa + 5 * cc[ib], yb=ya - 5 * rr[ib])


# ---------------------------------------------------------------- eventi
def morfologia(md, ms, can_dtm):
    """2 canalone, 3 impluvio, 4 pendio aperto, 5 parete con balze (scheda Arpa, distacco o scorrimento);
    senza scheda dal DTM: 1 incanalata (canalone o impluvio: il criterio CANALE non li distingue, confronto con Arpa
    17 dic 2026: 78% degli impluvi e 46% dei pendii aperti risultano incanalati), 0 aperta, -1 non si sa"""
    m = {md, ms} - {None, '99'}
    for k, v in (('03', 2), ('02', 3), ('01', 4), ('04', 5)):
        if k in m:
            return v
    return -1 if can_dtm is None else (1 if can_dtm else 0)


def data_iso(a):
    MESI = ['gennaio', 'febbraio', 'marzo', 'aprile', 'maggio', 'giugno', 'luglio', 'agosto', 'settembre', 'ottobre', 'novembre', 'dicembre']
    y = (a.get('anno') or '').strip(); mm = (a.get('mese') or '').strip().lower(); dd = (a.get('giorno') or '').strip()
    if not y.isdigit():
        return None
    s = y
    if mm in MESI:
        s += '-%02d' % (MESI.index(mm) + 1)
        if dd.isdigit():
            s += '-%02d' % int(dd)
    return s


def main():
    scarica()
    DAN = {r['attributes']['fk_danno']: r['attributes']['d_danno'] for r in leggi('danni')}
    sch = {r['attributes']['code_cate']: r['attributes'] for r in leggi('schede')}
    ev = defaultdict(lambda: defaultdict(set))
    for r in leggi('eventi'):
        a = r['attributes']; d = data_iso(a)
        if d and a['code_cate']:
            ev[a['code_cate']][d].add(a['danni'] or '99')
    rec = defaultdict(dict)
    for r in leggi('eventi_recenti') + leggi('segnalate'):
        a = r['attributes']; d = data_iso(a)
        if d and a['code_cate'] and a.get('descrizione_evento'):
            rec[a['code_cate']].setdefault(d, a['descrizione_evento'].strip())

    items = []                                          # (classe, fonte, feature)
    visti = set()
    for f in leggi('quadro_completo'):                 # un perimetro per sito (le copie ripetute sono identiche)
        k = f['attributes'].get('code_cate')
        if k in visti:
            continue
        visti.add(k)
        c = 1 if 'terreno' in (f['attributes'].get('modacq') or '').lower() else 2
        items.append((c, 0, f))
    for f in leggi('archivio_cuneo'):                  # carte d'archivio: con le documentate da archivio
        a = f['attributes']
        a['denosito'] = a.get('nome_valan') or a.get('nome_val_c')
        items.append((2, 1, f))
    for f in leggi('non_cartografabili'):              # testimonianze senza perimetro: un cerchio sul luogo
        if re.search(r'Francia|Imperia', f['attributes'].get('provincia') or ''):
            continue                                    # fuori dal Piemonte (Valle Roja, Imperia): fuori dalla mappa e dalla griglia
        g = f['geometry']; t = np.linspace(0, -2 * np.pi, 33)
        f = {'attributes': f['attributes'], 'punto': (g['x'], g['y']),
             'geometry': {'rings': [np.c_[g['x'] + R_PUNTO * np.cos(t), g['y'] + R_PUNTO * np.sin(t)].tolist()]}}
        items.append((1, 2, f))
    for f in leggi('non_documentate'):
        items.append((3, 0, f))
    geo = []
    for c, fo, f in items:
        e, h = anelli(f)
        if e:
            geo.append((c, area(e, h), e, h, dict(f['attributes'], _fonte=fo, _punto=f.get('punto'))))
    # numero = priorita': prima la classe 3 grande, per ultima la classe 1 piccola (vince il numero piu' alto)
    geo.sort(key=lambda t: (-t[0], -t[1]))
    if os.environ.get('LIMITE'):                        # prova veloce: solo alcune valanghe
        geo = geo[::max(1, len(geo) // int(os.environ['LIMITE']))]

    campi = ['classe', 'codice', 'nome', 'localita', 'comune', 'q_max', 'q_min', 'dislivello', 'lunghezza', 'ha', 'esposizione',
             'pend_distacco', 'alfa', 'morfologia', 'frequenza', 'eventi', 'x', 'y', 'dtm5', 'fonte']
    righe, conf = [], []
    t0 = time.time()
    for i, (c, ar, e, h, at) in enumerate(geo):
        pt = at['_punto']
        if pt:                                          # segnalazione senza perimetro: solo il luogo e l'evento
            d = (at.get('data') or '').strip().replace('/', '-')
            evs = [[d, [at['danni'].strip()] if (at.get('danni') or '').strip() else []]] if d[:4].isdigit() else []
            righe.append([c, None, None, (at.get('localita') or '').strip() or None, (at.get('comune') or '').strip() or None]
                         + [None] * 8 + [-1, None, evs, round(pt[0]), round(pt[1]), 0, 2])
            continue
        mi = misura(e, h)
        if i % 500 == 0:
            print(f'{i}/{len(geo)} {time.time() - t0:.0f} s', flush=True)
        code = at.get('code_cate') if c < 3 else None
        s = sch.get(code) or {}
        md, ms = s.get('morfod'), s.get('morfos')
        can_arpa = None if (md in (None, '99') and ms in (None, '99')) else ('03' in (md, ms))
        can_dtm = None if (mi is None or mi['tpi'] is None) else (mi['tpi'][0] <= CANALE[0] and mi['tpi'][1] >= CANALE[1])
        can = morfologia(md, ms, can_dtm)
        evs = []
        for d in sorted(ev.get(code, {})):
            dn = sorted(ev[code][d] - {'13', '99'}) if len(ev[code][d]) > 1 else sorted(ev[code][d])
            evs.append([d, [DAN.get(k, k) for k in dn]] + ([rec[code][d]] if d in rec.get(code, {}) else []))
        for d in sorted(set(rec.get(code, {})) - set(ev.get(code, {}))):
            evs.append([d, [], rec[code][d]])
        evs.sort(key=lambda r: r[0])
        r = [c, code, (at.get('denosito') or '').strip() or None, (at.get('localita') or '').strip() or None, (at.get('comune') or '').strip() or None]
        if mi:
            r += [round(mi['zmax']), round(mi['zmin']), round(mi['dz']), round(mi['L'] / 10) * 10, round(ar / 1e4, 1), round(mi['esp']),
                  round(mi['pend'], 1), round(mi['alfa'], 1), can, DEC['frequenz'].get(s.get('frequenz')), evs,
                  round(mi['xt']), round(mi['yt']), round(mi['n5'], 2)]
        else:
            r += [None] * 6 + [None, None, can, DEC['frequenz'].get(s.get('frequenz')), evs, None, None, 0]
        righe.append(r + [at['_fonte']])
        if s and mi:
            conf.append((s.get('quota_max'), s.get('quota_min'), s.get('dinclin'), s.get('esposiz'), can_arpa, can_dtm,
                         mi['zmax'], mi['zmin'], mi['pend'], mi['esp'], mi['n5'], s.get('lrmax'), mi['L'], mi['dz']))

    # ------------------------------------------------------------ raster: 10 m per blocco, 100 m per tutto
    os.makedirs(os.path.join(OUT, 'v10'), exist_ok=True)
    T = {}                                              # blocco -> numero (uint16) 1000x1000
    for i, (c, ar, e, h, at) in enumerate(geo):
        P = np.vstack(e)
        for gx in range(int((P[:, 0].min() - OX) // 10000), int((P[:, 0].max() - OX) // 10000) + 1):
            for gy in range(int((OY - P[:, 1].max()) // 10000), int((OY - P[:, 1].min()) // 10000) + 1):
                xa, ya = OX + gx * 10000 + 5, OY - gy * 10000 - 5          # centri delle celle 10 m
                mk = maschera(e, h, xa, ya, 10, 1000, 1000)
                if not mk.any():
                    continue
                t = T.setdefault((gx, gy), np.zeros((1000, 1000), np.uint16))
                t[mk] = i + 1
    cls = np.array([0] + [g[0] for g in geo], np.uint8)

    def png(idm, path):
        pad = np.pad(idm, 1, mode='edge')
        edge = (idm > 0) & ((pad[:-2, 1:-1] != idm) | (pad[2:, 1:-1] != idm) | (pad[1:-1, :-2] != idm) | (pad[1:-1, 2:] != idm))
        R = cls[idm] + 4 * edge
        Image.fromarray(np.dstack([R, (idm >> 8).astype(np.uint8), (idm & 255).astype(np.uint8)]).astype(np.uint8)).save(path, optimize=True)

    tiles = []
    for (gx, gy), t in sorted(T.items()):
        g = f'{gx}_{gy}'; tiles.append(g); png(t, os.path.join(OUT, 'v10', g + '.png'))
    gxs = [k[0] for k in T]; gys = [k[1] for k in T]
    W, H = (max(gxs) - min(gxs) + 1) * 100, (max(gys) - min(gys) + 1) * 100
    O = np.zeros((H, W), np.uint16)
    for (gx, gy), t in T.items():                       # 100 m: il numero piu' alto nei 10x10 (vince la priorita')
        O[(gy - min(gys)) * 100:(gy - min(gys) + 1) * 100, (gx - min(gxs)) * 100:(gx - min(gxs) + 1) * 100] = t.reshape(100, 10, 100, 10).max(axis=(1, 3))
    png(O, os.path.join(OUT, 'v100.png'))

    meta = {'v': 2, 'fonte': 'Arpa Piemonte - SIVA (CC BY 4.0)', 'griglia': {'x0': OX, 'y0': OY, 'blocco': 10000},
            'v10': {'res': 10, 'w': 1000, 'h': 1000, 'blocchi': tiles},
            'v100': {'x0': OX + min(gxs) * 10000, 'y0': OY - min(gys) * 10000, 'res': 100, 'w': W, 'h': H},
            'classi': {'1': 'documentata sul terreno o da testimonianze', '2': 'documentata da foto aerea e archivio', '3': 'solo da foto aerea'},
            'fonti': FONTI,
            'morfologia': {'2': 'canalone (Arpa)', '3': 'impluvio (Arpa)', '4': 'pendio aperto (Arpa)', '5': 'parete con balze (Arpa)',
                         '1': 'probabilmente incanalata (dal rilievo)', '0': 'probabilmente aperta (dal rilievo)', '-1': 'non si sa'},
            'campi': campi, 'valanghe': righe}
    try:                                                # la carta delle microzone del bollettino usa la stessa griglia 100 m
        if json.load(open(os.path.join(OUT, 'valanghe.json')))['v100'] != meta['v100']:
            print('ATTENZIONE: la griglia 100 m e\' cambiata: rifare le microzone del bollettino (valanghe_microzone.py)')
    except (OSError, ValueError, KeyError):
        pass
    json.dump(meta, open(os.path.join(OUT, 'valanghe.json'), 'w'), ensure_ascii=False, separators=(',', ':'))
    json.dump(conf, open(os.path.join(SIVA, 'confronto_arpa.json'), 'w'))
    print('valanghe', len(righe), 'blocchi 10 m', len(tiles), 'v100', W, 'x', H, f'{time.time() - t0:.0f} s')


if __name__ == '__main__':
    main()
