"""Valanghe giorno per giorno (parte 3 della Issue #45): l'indice meteo di attivita' valanghiva spontanea per microzona del
bollettino, usato ogni ora da meteo-server/valanghe.py (schede "Bollettino valanghe" e "Previsione meteo valanghe").

Uso, in quest'ordine (<lavoro> = cartella di appoggio, fuori dal repository):
  python3 valanghe_giorni.py microzone  <lavoro>            confini delle 14 microzone (EAWS, IT-21) sulla griglia delle valanghe,
                                                            punto alto di ogni zona -> territorio/valanghe/microzone.png e .json
  python3 valanghe_giorni.py meteo      <lavoro> [zone]     CERRA 1985-2020 (dicembre-aprile) e previsioni d'archivio 2024-2026
                                                            nei punti, da Open-Meteo (riprende da dove si e' fermato)
  python3 valanghe_giorni.py bollettini <lavoro>            bollettini CAAML di Arpa Piemonte / AINEVA dal 1 dic 2024
  python3 valanghe_giorni.py modello    <cartella SIVA> <lavoro>
        allena e verifica, scrive meteo-server/valanghe_modello.json
Cosa e' "un giorno con valanghe": un evento del catasto SIVA con giorno, mese e anno, nella microzona del suo sito.
Il catasto e' fatto soprattutto di valanghe grandi o con danni: l'indice dice "giorni da valanghe spontanee importanti",
non il pericolo per lo scialpinista (per quello c'e' il bollettino, che la pagina mostra accanto).
Il punteggio (probabilita' di un giorno con valanghe) ordina i giorni; le soglie fra i gradi 1-2-3-4 sono tarate sui bollettini
veri degli inverni 2024-25 e 2025-26 con le previsioni d'archivio (lo stesso tipo di dato che lo script orario usa ogni giorno),
cosi' l'indice parla la lingua del bollettino. Provato anche un modello allenato solo sui bollettini: ordina i giorni come
questo (AUC 0,83 contro 0,84 sul 2025-26) ma a ruoli scambiati scende a 0,72 (due inverni sono pochi): scartato.
Verifica: un inverno ogni quattro tenuto fuori (CERRA); soglie tarate su un inverno di bollettini e provate sull'altro.
"""
import os, sys, json, glob, time, datetime as dt, importlib.util
import numpy as np
from PIL import Image

QUI = os.path.dirname(os.path.abspath(__file__)); VAL = os.path.join(QUI, 'valanghe')
spec = importlib.util.spec_from_file_location('vm', os.path.join(QUI, '..', 'meteo-server', 'valanghe.py'))
vm = importlib.util.module_from_spec(spec); spec.loader.exec_module(vm)          # stesse formule dello script orario
REG = 'https://regions.avalanches.org/micro-regions/IT-21_micro-regions.geojson.json'
OMA = 'https://archive-api.open-meteo.com/v1/archive'
OMH = 'https://historical-forecast-api.open-meteo.com/v1/forecast'
UA = {'User-Agent': 'piemonte3d-valanghe/1.0'}
R400 = 4                                                              # microzone a 400 m = 4 celle della griglia 100 m


def scarica(u, prova=8):
    import urllib.request
    for t in range(prova):
        try:
            return urllib.request.urlopen(urllib.request.Request(u, headers=UA), timeout=120).read()
        except Exception as e:
            if '404' in str(e): return None
            print('  attendo', str(e)[:80], flush=True); time.sleep(30 * (t + 1))
    raise RuntimeError('troppi errori: rilancia piu\' tardi')


def main_microzone(W):
    from rasterio import features, warp
    from affine import Affine
    f = os.path.join(W, 'microzone.geojson')
    if not os.path.exists(f): open(f, 'wb').write(scarica(REG))
    F = [x for x in json.load(open(f))['features'] if x['properties']['end_date'] is None]
    ids = sorted(x['properties']['id'] for x in F)
    g = json.load(open(os.path.join(VAL, 'valanghe.json')))['v100']
    T = Affine(g['res'], 0, g['x0'], 0, -g['res'], g['y0'])
    sh = [(warp.transform_geom('EPSG:4326', 'EPSG:32632', x['geometry']), ids.index(x['properties']['id']) + 1) for x in F]
    A = features.rasterize(sh, out_shape=(g['h'], g['w']), transform=T, dtype='uint8')
    # quota a 100 m dalle stime della parte 2 (z 25 m per blocco)
    G = json.load(open(os.path.join(VAL, 'valanghe.json')))['griglia']; Z = np.zeros((g['h'], g['w']), np.float32)
    for s in glob.glob(os.path.join(W, '..', 'vpot', 'stima', '*.npz')) + glob.glob(os.path.join(W, 'stima', '*.npz')):
        gx, gy = map(int, os.path.basename(s)[:-4].split('_')); z = np.load(s)['z'].reshape(100, 4, 100, 4).mean(axis=(1, 3))
        c0 = int(round((G['x0'] + gx * G['blocco'] - g['x0']) / 100)); r0 = int(round((g['y0'] - (G['y0'] - gy * G['blocco'])) / 100))
        r1, c1, r2, c2 = max(0, r0), max(0, c0), min(g['h'], r0 + 100), min(g['w'], c0 + 100)
        if r2 > r1 and c2 > c1: Z[r1:r2, c1:c2] = np.maximum(Z[r1:r2, c1:c2], z[r1 - r0:r2 - r0, c1 - c0:c2 - c0])
    punti = {}
    for i, k in enumerate(ids, 1):
        m = (A == i) & (Z > 0); zz = Z[m]; q = np.percentile(zz, 75)       # punto alto: quota del 75-esimo percentile
        r, c = np.nonzero(m & (abs(Z - q) < 50)); rc, cc = np.nonzero(m)
        j = np.argmin((r - rc.mean()) ** 2 + (c - cc.mean()) ** 2)
        x, y = g['x0'] + (c[j] + .5) * 100, g['y0'] - (r[j] + .5) * 100
        lo, la = warp.transform('EPSG:32632', 'EPSG:4326', [x], [y])
        punti[k] = {'x': round(x), 'y': round(y), 'z': round(float(Z[r[j], c[j]])), 'lat': round(la[0], 4), 'lon': round(lo[0], 4)}
        print(k, punti[k], f'{m.sum() / 100:.0f} km2 con DTM', flush=True)
    a4 = A[R400 // 2::R400, R400 // 2::R400]
    Image.fromarray(a4).save(os.path.join(VAL, 'microzone.png'), optimize=True)
    json.dump({'v': 1, 'ids': ids, 'x0': g['x0'], 'y0': g['y0'], 'res': 100 * R400, 'w': a4.shape[1], 'h': a4.shape[0], 'punti': punti,
               'fonte': 'Microzone EAWS (regions.avalanches.org), bollettino valanghe Arpa Piemonte'},
              open(os.path.join(VAL, 'microzone.json'), 'w'), ensure_ascii=False, separators=(',', ':'))


def main_meteo(W, solo=None):
    import urllib.parse
    MZ = json.load(open(os.path.join(VAL, 'microzone.json'))); os.makedirs(os.path.join(W, 'meteo'), exist_ok=True)
    for k in MZ['ids']:
        if solo and k not in solo.split(','): continue
        p = MZ['punti'][k]; f = os.path.join(W, 'meteo', k + '.json')
        d = json.load(open(f)) if os.path.exists(f) else {'zona': k, 'punto': p, 'cerra': {}, 'previsioni': {}}
        richieste = [('cerra', y, OMA, {'models': 'cerra'}) for y in range(1985, 2021)] + \
                    [('previsioni', y, OMH, {}) for y in (2024, 2025)]
        for tipo, y, url, extra in richieste:
            if str(y) in d[tipo]: continue
            u = url + '?' + urllib.parse.urlencode({'latitude': p['lat'], 'longitude': p['lon'], 'elevation': p['z'],
                                                    'start_date': f'{y}-11-17', 'end_date': f'{y + 1}-04-30', 'daily': vm.DAILY,
                                                    'timezone': 'Europe/Rome', **extra})
            d[tipo][str(y)] = json.loads(scarica(u))['daily']; json.dump(d, open(f, 'w')); time.sleep(2)
        print(k, 'ok', flush=True)


def main_bollettini(W):
    os.makedirs(os.path.join(W, 'bollettini'), exist_ok=True); d = dt.date(2024, 12, 1)
    while d <= dt.date.today():
        f = os.path.join(W, 'bollettini', d.isoformat() + '.json')
        if d.month in (12, 1, 2, 3, 4) and not os.path.exists(f):
            b = scarica(vm.AINEVA.format(d=d.isoformat()))
            json.dump(vm.bollettino(json.loads(b)) if b else {}, open(f, 'w')); time.sleep(.5)
        d += dt.timedelta(days=1)
    print('bollettini:', len(glob.glob(os.path.join(W, 'bollettini', '*.json'))))


def righe(serie, inizio='12-01'):
    """(giorno, dati) per i giorni dal 1 dicembre a fine aprile di una serie giornaliera che parte il 17 novembre"""
    for i in range(14, len(serie['time'])):
        if serie['time'][i][5:] < inizio and serie['time'][i][5:7] in ('11', '12'): continue
        yield dt.date.fromisoformat(serie['time'][i]), vm.caratteristiche(serie, i)


def eventi(SIVA):
    """giorni con valanghe documentate per microzona: {(zona, giorno): numero di siti}"""
    MZ = json.load(open(os.path.join(VAL, 'microzone.json'))); A = np.asarray(Image.open(os.path.join(VAL, 'microzone.png')))
    meta = json.load(open(os.path.join(VAL, 'valanghe.json'))); C = meta['campi']; sito = {}
    for r in meta['valanghe']:
        if r[1] and r[C.index('x')] is not None:
            c = int((r[C.index('x')] - MZ['x0']) // MZ['res']); rr = int((MZ['y0'] - r[C.index('y')]) // MZ['res'])
            if 0 <= rr < MZ['h'] and 0 <= c < MZ['w'] and A[rr, c]: sito[r[1]] = MZ['ids'][A[rr, c] - 1]
    MESI = ['gennaio', 'febbraio', 'marzo', 'aprile', 'maggio', 'giugno', 'luglio', 'agosto', 'settembre', 'ottobre', 'novembre', 'dicembre']
    ev = {}
    for f_ in json.load(open(os.path.join(SIVA, 'eventi.json')))['features']:
        a = f_['attributes']; y, m, d = (a['anno'] or '').strip(), (a['mese'] or '').strip().lower(), (a['giorno'] or '').strip()
        if not (y.isdigit() and m in MESI and d.isdigit()) or a['code_cate'] not in sito: continue
        try: day = dt.date(int(y), MESI.index(m) + 1, int(d))
        except ValueError: continue
        ev.setdefault((sito[a['code_cate']], day), set()).add(a['code_cate'])
    return {k: len(v) for k, v in ev.items()}


def main_modello(SIVA, W):
    from sklearn.linear_model import LogisticRegression
    from sklearn.preprocessing import StandardScaler
    from sklearn.metrics import roc_auc_score
    from scipy.stats import spearmanr
    EV = eventi(SIVA); X, y, n, inv, zona = [], [], [], [], []
    for f in sorted(glob.glob(os.path.join(W, 'meteo', '*.json'))):
        d = json.load(open(f))
        for a, s in sorted(d['cerra'].items()):
            for t, x in righe(s):
                k = EV.get((d['zona'], t), 0); X.append(x); y.append(k > 0); n.append(k); inv.append(int(a)); zona.append(d['zona'])
    X, y, n, inv = np.array(X), np.array(y), np.array(n), np.array(inv)
    te = (inv - 1985) % 4 == 2; tr = ~te
    print(f"giorni-zona {len(y):,}, con valanghe documentate {y.sum():,} ({y[tr].sum()} costruzione, {y[te].sum()} verifica)")
    sc_ = StandardScaler().fit(X[tr]); lr = LogisticRegression(max_iter=3000, class_weight='balanced', C=0.3).fit(sc_.transform(X[tr]), y[tr])
    p = lr.predict_proba(sc_.transform(X))[:, 1]
    ris = {'auc_inverni_fuori': round(float(roc_auc_score(y[te], p[te])), 3),
           'auc_regola_neve_3_giorni': round(float(roc_auc_score(y[te], X[te][:, vm.GFEAT.index('hn3')])), 3)}
    print('inverni tenuti fuori:', json.dumps(ris, ensure_ascii=False))
    print('pesi (per una deviazione standard):', {k: round(float(c), 2) for k, c in sorted(zip(vm.GFEAT, lr.coef_[0]), key=lambda t: -abs(t[1]))})
    # scala del bollettino: il punteggio ordina i giorni, le soglie fra i gradi 1-2-3-4 vengono dai bollettini veri (previsioni
    # d'archivio degli inverni 2024-25 e 2025-26, come lo script orario): stesse proporzioni dei gradi del bollettino.
    # Verifica a ruoli scambiati: soglie da un inverno, prova sull'altro.
    B = {os.path.basename(f)[:-5]: json.load(open(f)) for f in glob.glob(os.path.join(W, 'bollettini', '*.json'))}
    pb, gb, ib = [], [], []
    for f in sorted(glob.glob(os.path.join(W, 'meteo', '*.json'))):
        d = json.load(open(f))
        for a, s in d['previsioni'].items():
            for t, x in righe(s):
                b = B.get(t.isoformat(), {}).get(d['zona'])
                if b and max(b['g']) > 0:
                    pb.append(float(lr.predict_proba(sc_.transform([x]))[0, 1])); gb.append(min(max(b['g']), 4)); ib.append(int(a))
    pb, gb, ib = np.array(pb), np.array(gb), np.array(ib)
    tara = lambda P, G: [float(np.quantile(P, q)) for q in np.cumsum([(G == k).mean() for k in (1, 2, 3)])]
    grado = lambda P, S: 1 + sum(P >= t for t in S)
    ris['bollettini'] = {'giorni_zona': int(len(gb)), 'spearman': round(float(spearmanr(pb, gb).correlation), 3),
                         'auc_grado_3_o_piu': round(float(roc_auc_score(gb >= 3, pb)), 3)}
    for a_, b_ in ((2024, 2025), (2025, 2024)):
        c = grado(pb[ib == b_], tara(pb[ib == a_], gb[ib == a_])); G = gb[ib == b_]
        ris['bollettini'][f'soglie_{a_}_prova_{b_}'] = {'esatto': round(float((c == G).mean() * 100)), 'entro_1': round(float((abs(c - G) <= 1).mean() * 100)),
                                                        'tabella': {int(k): [int(((G == k) & (c == j)).sum()) for j in range(1, 5)] for k in range(1, 5)}}
    soglie = tara(pb, gb)
    print('bollettini 2024-26:', json.dumps(ris['bollettini'], ensure_ascii=False))
    json.dump({'feat': vm.GFEAT, 'media': sc_.mean_.round(5).tolist(), 'scala': sc_.scale_.round(5).tolist(),
               'coef': lr.coef_[0].round(5).tolist(), 'b': round(float(lr.intercept_[0]), 5), 'soglie': [round(s, 5) for s in soglie],
               'verifica': ris}, open(os.path.join(QUI, '..', 'meteo-server', 'valanghe_modello.json'), 'w'), ensure_ascii=False, indent=1)


if __name__ == '__main__':
    c = sys.argv[1]
    if c == 'microzone': main_microzone(sys.argv[2])
    elif c == 'meteo': main_meteo(sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else None)   # zone separate da virgole
    elif c == 'bollettini': main_bollettini(sys.argv[2])
    elif c == 'modello': main_modello(sys.argv[2], sys.argv[3])
