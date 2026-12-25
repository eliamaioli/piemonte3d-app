"""Nuvole per la scheda Energia solare: quanta energia del sole passa, ora per ora, in ogni giorno (Eli, 25 dic 2026).

La pagina calcola da sola il sole a cielo sereno (pendenza, ombre); qui si prepara solo k = energia al suolo con le nuvole
diviso energia a cielo sereno, su una griglia di 4 km (circa il pixel di Meteosat in Piemonte), un'ora per riquadro.
- Giorni passati: Meteosat (EUMETView, (c) EUMETSAT), maschera delle nuvole e quota della cima, due immagini l'ora. Ogni nube lascia
  passare una parte del sole secondo la quota della cima (TRASP, tarata sui radiometri ARPA). Dove c'e' l'archivio dei radiometri
  si corregge ora per ora con le stazioni vicine (correggi).
- Oggi: Meteosat fino all'ultima immagine, poi la previsione.
- Prossimi giorni: radiazione prevista da ECMWF IFS (copia Open-Meteo su AWS, si leggono solo i pezzi che servono). AROME 2,5 km e' stato provato
  e scartato: 18-23 dic 2026, previsione del giorno prima, errore medio 0,50 kWh/m2 contro 0,30 di ECMWF (non vede le nubi basse).

File (UTC): AAAA-MM-GG.png, 51 colonne, 67 righe per ognuna delle 18 ore dalle 03 alle 20: R = k x 200, G = quota della cima / 50 m
(0 = niente cima nota), B = k x 200 per chi sta sopra la cima (spesso ci sono altre nuvole piu' in alto; 0 nei file vecchi = pieno sole). Giorni finiti nel ramo storico (sole/), oggi e previsione nel ramo meteo (sole/),
con sole/indice.json: {"giorni": {"AAAA-MM-GG": "r" satellite + radiometri | "s" solo satellite | "o" oggi | "e" ECMWF}}.
La pagina arriva a 10 giorni fa (Eli, 25 dic 2026): ogni giro calcola quelli che mancano; i file piu' vecchi restano in archivio.
exit 0 = nuovo, 1 = niente di nuovo."""
import concurrent.futures, datetime, gzip, io, json, math, os, sys, threading, time, urllib.request
import numpy as np
from PIL import Image
import nuvole

OUT = sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith('--') else 'out'
ST = os.environ.get('STORICO') or os.path.join(OUT, 'storico')
HERE = os.path.dirname(os.path.abspath(__file__))
X0, Y0, GW, GH, GR = nuvole.X0, nuvole.Y0, nuvole.GW, nuvole.GH, nuvole.GR
H0, NH = 3, 18                                              # prima ora UTC e numero di ore
INDIETRO = int(os.environ.get('SOLE_INDIETRO', 10))          # giorni passati che la pagina mostra
TRASP = ([0, 1500, 3000, 5000, 8000, 11000], [.30, .25, .33, .27, .37, .67])   # quota della cima (m) -> parte di sole che passa
SOPRA = .8                                                  # parte di sole per chi sta sopra la cima, senza altre misure (radiometri: 0,75, non 1)
IGNOTA = .32                                                # nuvola senza quota della cima
VERSIONE = 2                                                # da alzare quando cambia il calcolo dei giorni finiti
S3 = 'https://openmeteo.s3.amazonaws.com/data_spatial/ecmwf_ifs/'
D1 = datetime.timedelta(days=1)
XC, YC = X0 + GR * (np.arange(GW) + .5), Y0 - GR * (np.arange(GH) + .5)


# ---- sole e cielo sereno: le stesse formule della pagina (soleSun, soleSky)
def declinazione(day):
    g = 2 * math.pi * (day.timetuple().tm_yday - 1) / 365.25
    de = .006918 - .399912 * math.cos(g) + .070257 * math.sin(g) - .006758 * math.cos(2 * g) + .000907 * math.sin(2 * g) - .002697 * math.cos(3 * g) + .00148 * math.sin(3 * g)
    eot = 229.18 * (.000075 + .001868 * math.cos(g) - .032077 * math.sin(g) - .014615 * math.cos(2 * g) - .040849 * math.sin(2 * g))
    return g, de, eot


def sole(day, h, lat, lon):
    """seno dell'altezza e azimut (gradi da nord) all'ora UTC h (anche frazione)"""
    g, de, eot = declinazione(day); w = np.radians((h - 12 + lon / 15 + eot / 60) * 15); ph = np.radians(lat)
    s = np.sin(ph) * math.sin(de) + np.cos(ph) * math.cos(de) * np.cos(w)
    az = np.degrees(np.arctan2(-math.cos(de) * np.sin(w), np.cos(ph) * math.sin(de) - np.sin(ph) * math.cos(de) * np.cos(w))) % 360
    return s, az


def sereno(day, s, z):
    """ESRA: diretta sul piano orizzontale e diffusa, W/m2"""
    g = declinazione(day)[0]; I0 = 1361 * (1 + .033423 * math.cos(g - .048869)); ok = s > .01; s = np.maximum(s, .01)
    p = np.exp(-z / 8434.5); T = (2.7 - .5 * math.cos(g)) * p; el = np.degrees(np.arcsin(s)); m = p / (s + .50572 * (el + 6.07995) ** -1.6364)
    d = np.where(m <= 20, 1 / (6.6296 + 1.7513 * m - .1202 * m ** 2 + .0065 * m ** 3 - .00013 * m ** 4), 1 / (10.4 + .718 * m))
    tr = -.015843 + .030543 * T + .0003797 * T * T; a0 = np.maximum(.26463 - .061581 * T + .0031408 * T * T, .002 / tr)
    df = I0 * tr * (a0 + (2.0402 + .018945 * T - .011161 * T * T) * s + (-1.3025 + .039231 * T + .0085079 * T * T) * s * s)
    return np.where(ok, I0 * np.exp(-.8662 * T * m * d) * s, 0), np.where(ok, np.maximum(df, 0), 0)


def latlon(x, y):
    from pyproj import Transformer
    lon, lat = Transformer.from_crs(32632, 4326, always_xy=True).transform(x, y)
    return np.asarray(lat), np.asarray(lon)


_ril = {}


def rilievo():
    """quote a 250 m (territorio/sole, Copernicus)"""
    if not _ril:
        d = os.path.join(HERE, '..', 'territorio', 'sole'); m = json.load(open(os.path.join(d, 'rilievo.json')))
        _ril.update(m, z=np.asarray(Image.open(os.path.join(d, 'rilievo.png'))).astype(np.float32) * m['k'])
    return _ril


def quota(x, y):
    m = rilievo(); return m['z'][np.clip(((m['y0'] - np.asarray(y)) / m['res']).astype(int), 0, m['h'] - 1), np.clip(((np.asarray(x) - m['x0']) / m['res']).astype(int), 0, m['w'] - 1)]


def quota_celle():
    n = GR // 250; m = rilievo(); c, r = (X0 - m['x0']) // 250, (m['y0'] - Y0) // 250
    return m['z'][r:r + GH * n, c:c + GW * n].reshape(GH, n, GW, n).mean((1, 3))


def bil(a, x, y):
    """valore della griglia a (ultime due dimensioni GH, GW) nei punti x, y"""
    gi, gj = np.clip((Y0 - y) / GR - .5, 0, GH - 1.001), np.clip((x - X0) / GR - .5, 0, GW - 1.001)
    i, j = gi.astype(int), gj.astype(int); u, v = gi - i, gj - j
    return (a[..., i, j] * (1 - v) + a[..., i, j + 1] * v) * (1 - u) + (a[..., i + 1, j] * (1 - v) + a[..., i + 1, j + 1] * v) * u


def divide(k, gb, gd):
    """k -> diretta e diffusa con le nuvole (CM SAF: diretta x (k - 0,38 (1 - k))^2,5), come nella pagina"""
    b = gb * np.clip(k - .38 * (1 - k), 0, None) ** 2.5
    return b, np.maximum(k * (gb + gd) - b, 0)


# ---- satellite
_leg = []


def immagine(t):
    """(k, cima) di un'immagine Meteosat; None se manca"""
    try:
        clm = nuvole.png('msg_fes:clm', t)
        if clm is None:
            return None
        cl = (clm > 200).all(-1); top = np.zeros(cl.shape)
        if not ((clm.max(-1) > 100).mean() > .5):            # immagine vuota
            return None
        if cl.any():
            cth = nuvole.png('msg_fes:cth', t)
            if cth is not None:
                L, hgt = _leg[0]; px = cth.reshape(-1, 3); d = ((px[:, None] - L[None]) ** 2).sum(-1); q, e = d.argmin(1), d.min(1)
                top = np.where((e < 300) & (px.sum(1) > 0) & ~(px == 255).all(1), hgt[q], 0).reshape(cl.shape) * cl
    except Exception:
        return None
    return np.where(cl, np.where(top > 0, np.interp(top, *TRASP), IGNOTA), 1.), top


def satellite(day, now=None):
    """k e cima (NH, GH, GW), nan dove mancano le immagini"""
    if not _leg:
        _leg.append(nuvole.legend())
    K = np.full((NH, GH, GW), np.nan, np.float32); T = np.zeros((NH, GH, GW), np.float32); la, lo = 45., 7.9
    ts = []
    for n in range(NH):
        if max(sole(day, H0 + n + f, la, lo)[0] for f in (0, .5, 1)) < .01:
            K[n] = 1; continue
        for mi in (15, 45):
            t = datetime.datetime.combine(day, datetime.time(H0 + n, mi))
            if now is None or t < now - datetime.timedelta(minutes=20):
                ts.append((n, t))
    with concurrent.futures.ThreadPoolExecutor(8) as ex:
        R = list(ex.map(lambda q: (q[0], immagine(q[1])), ts))
    for n in range(NH):
        r = [q for m, q in R if m == n and q is not None]
        if r:
            K[n] = np.mean([q[0] for q in r], 0); s = np.sum([q[1] for q in r], 0); c = np.sum([q[1] > 0 for q in r], 0); T[n] = np.where(c > 0, s / np.maximum(c, 1), 0)
    miss = [n for n in range(NH) if np.isnan(K[n]).all()]; have = [n for n in range(NH) if n not in miss]
    if now is None and have:                                # buchi di una o due ore: l'ora piu' vicina
        for n in miss:
            q = min(have, key=lambda a: abs(a - n))
            if abs(q - n) <= 2:
                K[n], T[n] = K[q], T[q]
    return K, T


# ---- radiometri ARPA (ramo storico, stazioni/)
_oriz = {}


def orizzonte(x, y, z):
    k = (x, y)
    if k not in _oriz:
        d = 250 * 1.04 ** np.arange(0, 140); a = np.radians(np.arange(0, 360, 2))[:, None]
        _oriz[k] = np.maximum(((quota(x + np.sin(a) * d, y + np.cos(a) * d) - z - 4) / d).max(1), 0)
    return _oriz[k]


def misure(day):
    """[(x, y, z, [24 valori W/m2, media dell'ora che finisce all'indice])]"""
    try:
        st = json.load(open(os.path.join(ST, 'stazioni.json'))); j = json.load(gzip.open(os.path.join(ST, 'stazioni', f'{day}.json.gz')))['rad']; info = st.get('rad') or {}
        nomi = {k: v for k, v in st.get('t', {}).items()}
    except Exception:
        return []
    import controllo
    bad = controllo.scarti(ST, 'rad'); o = []
    for sid, v in j.items():
        q = info.get(sid) or nomi.get(sid) or next((b for a, b in nomi.items() if a[:6] == sid[:6]), None)
        if q:
            o.append((q[1], q[2], q[3], [np.nan if a is None or f'{day}T{h:02d}:00' in bad.get(sid, ()) else a for h, a in enumerate(v)]))
    return o


def giorno_stazioni(day, st, K, T):
    """per ogni stazione: energia misurata, calcolata con K, a cielo sereno (kWh/m2) nelle ore misurate"""
    r = []
    for x, y, z, v in st:
        la, lo = latlon(x, y); k, t = bil(K, np.float64(x), np.float64(y)), bil(T, np.float64(x), np.float64(y)); hz = orizzonte(x, y, z); m = c = g = 0; n = 0
        for h in range(NH):
            o = v[H0 + h + 1] if H0 + h + 1 < 24 else np.nan
            if not np.isfinite(o) or not np.isfinite(k[h]):
                continue
            f = (np.arange(6) + .5) / 6; s, az = sole(day, H0 + h + f, la, lo); gb, gd = sereno(day, s, z); lit = s / np.sqrt(1 - s * s) > hz[np.round(az / 2).astype(int) % 180]
            if (gb + gd).mean() < 3:
                continue
            kk = 1. if t[h] > 0 and z > t[h] else k[h]; b, d = divide(kk, gb, gd); m += o / 1000; c += (b * lit + d).mean() / 1000; g += (gb * lit + gd).mean() / 1000; n += 1
        r.append((x, y, z, m, c, g, n))
    return np.array(r, float).reshape(-1, 7)


def correggi(day, st, K, T):
    """(K, k sopra la cima) corretti ora per ora coi radiometri. Ogni stazione al sole da' il suo k (quello che riproduce il misurato); la differenza dal satellite si
    sparge in due passi, prima larga (40 km) poi stretta (12 km). None = troppo poche stazioni. Tolta la stazione stessa, 8-24 dic 2026: errore del
    giorno 0,214 kWh/m2 e dell'ora 41 W/m2 (solo satellite 0,30 e 57; con un solo fattore per tutto il giorno, com'era prima, 0,226 e 53).
    Sopra la cima delle nuvole: SOPRA corretto con le stazioni sopra 1.500 m o sopra la cima (errore di k 0,24; dando pieno sole era 0,31)."""
    R = giorno_stazioni(day, st, K, T); c = np.linspace(0, 1.1, 111); q = []
    if not len(R) or (R[:, 6] >= 4).sum() < 15:
        return None
    for (x, y, z, v), g in zip(st, R):
        if g[6] < 4 or g[3] > 1.35 * g[5]:                                     # pochi dati, o sensore sopra il cielo sereno
            continue
        la, lo = latlon(x, y); k, t = bil(K, np.float64(x), np.float64(y)), bil(T, np.float64(x), np.float64(y)); hz = orizzonte(x, y, z); d = np.full(NH, np.nan); ka = np.full(NH, np.nan)
        for h in range(NH):
            o = v[H0 + h + 1] if H0 + h + 1 < 24 else np.nan; s, az = sole(day, H0 + h + (np.arange(6) + .5) / 6, la, lo); gb, gd = sereno(day, s, z)
            lit = s / np.sqrt(1 - s * s) > hz[np.round(az / 2).astype(int) % 180]
            if not np.isfinite(o) or (gb + gd).mean() < 40 or (gb * lit).mean() < .8 * gb.mean():
                continue                                                      # sole basso o stazione in ombra
            b, e = divide(c, gb.mean(), gd.mean()); kk = c[np.argmin(np.abs(b * (gb * lit).mean() / gb.mean() + e - o))]; sopra = t[h] > 0 and z > t[h]
            if not sopra:
                d[h] = kk - k[h]
            if sopra or z > 1500:
                ka[h] = kk - max(k[h], SOPRA) if np.isfinite(k[h]) else np.nan
        q.append((x, y, z, d, ka))
    X = np.array([a[:3] for a in q]); d = np.array([a[3] for a in q]); ok = np.isfinite(d); d = np.where(ok, d, 0); XX, YY = np.meshgrid(XC, YC); C = np.stack([XX, YY, quota_celle()], -1).reshape(-1, 3)
    peso = lambda A, L, V: np.exp(-((A[:, None, 0] - X[:, 0]) ** 2 + (A[:, None, 1] - X[:, 1]) ** 2 + (V * (A[:, None, 2] - X[:, 2])) ** 2) / (2 * L * L))   # V = metri in pianta per metro di dislivello
    media = lambda w, e, ok=ok: (w @ (e * ok)) / (w @ ok.astype(float) + .3)
    a = np.array([a[4] for a in q]); oa = np.isfinite(a); A = np.maximum(K, SOPRA) + media(peso(C, 60e3, 5), np.where(oa, a, 0), oa).T.reshape(K.shape)
    largo = lambda A: media(peso(A, 40e3, 5), d); D = largo(C) + media(peso(C, 12e3, 10), d - largo(X))
    return np.where(np.isnan(K), K, np.clip(K + D.T.reshape(K.shape), .03, 1.05)), np.clip(A, .03, 1.05)


# ---- previsione: radiazione dei modelli (Open-Meteo su AWS), letta a pezzi
class Pezzi:
    """oggetto tipo fsspec per omfiles: legge blocchi da 128 KB con richieste Range e li tiene"""
    B = 131072

    def __init__(self):
        self.c = {}; self.n = {}; self.lock = threading.Lock()

    def size(self, p):
        if p not in self.n:
            with urllib.request.urlopen(urllib.request.Request(p, method='HEAD'), timeout=60) as r:
                self.n[p] = int(r.headers['Content-Length'])
        return self.n[p]

    def cat_file(self, path, start=None, end=None, **k):
        n = self.size(path); start = start or 0; end = n if end is None else min(end, n); o = []
        for b in range(start // self.B, (end - 1) // self.B + 1):
            if (path, b) not in self.c:
                rq = urllib.request.Request(path, headers={'Range': f'bytes={b * self.B}-{min(n, (b + 1) * self.B) - 1}'})
                with urllib.request.urlopen(rq, timeout=60) as r:
                    self.c[path, b] = r.read()
            o.append(self.c[path, b])
        s = start // self.B * self.B; return b''.join(o)[start - s:end - s]


def corsa():
    """cartella e ore dell'ultima corsa di ECMWF IFS"""
    j = json.loads(nuvole.get(S3 + 'latest.json')); t = j['reference_time'].replace(':', '')
    return f"{S3}{t[:4]}/{t[5:7]}/{t[8:10]}/{t[11:15]}Z/", {q.replace('Z', '').replace(':', '') for q in j['valid_times']}


def radiazione(base, t):
    """radiazione globale media (W/m2) del passo che finisce a t, sulle celle da 4 km"""
    import omfiles
    v = omfiles.OmFileReader.from_fsspec(Pezzi(), f'{base}{t:%Y-%m-%dT%H%M}.om').get_child_by_name('shortwave_radiation')
    la, lo = latlon(*np.meshgrid(XC, YC)); pts = []
    for i in range(int((90 - 47) / 180 * 2560), int((90 - 43.5) / 180 * 2560) + 1):   # griglia O1280: 2.560 righe da nord, 20 + 4 i punti nella riga i
        n = 20 + 4 * i; o = 20 * i + 2 * i * (i - 1); a, b = int(6 / 360 * n), int(10 / 360 * n) + 1
        pts.append(np.c_[np.full(b - a, 90 - (i + .5) * 180 / 2560), np.arange(a, b) * 360 / n, np.asarray(v[0:1, o + a:o + b], np.float32).ravel()])
    P = np.concatenate(pts); d = (la[..., None] - P[:, 0]) ** 2 + ((lo[..., None] - P[:, 1]) * .705) ** 2
    k = np.argpartition(d, 4, -1)[..., :4]; w = 1 / (np.take_along_axis(d, k, -1) + 1e-5)
    return (P[:, 2][k] * w).sum(-1) / w.sum(-1)


def previsione(giorni, now, c=None):
    """{giorno: K} con K (NH, GH, GW), nan dove il modello non arriva"""
    Z = quota_celle(); la, lo = latlon(*np.meshgrid(XC, YC)); base, ore = c or corsa(); h1 = datetime.timedelta(hours=1); job = []
    for g in giorni:
        for n in range(NH):
            t = datetime.datetime.combine(g, datetime.time(H0 + n)) + h1
            if max(sole(g, H0 + n + f, 45., 7.9)[0] for f in (0, .5, 1)) < .01 or t < now:
                continue
            q = next((t + p * h1 for p in range(3) if f'{t + p * h1:%Y-%m-%dT%H%M}' in ore), None)      # dopo 90 ore esce ogni 3 ore: media del passo
            if q:
                job.append((g, n, q, 1 if f'{q - h1:%Y-%m-%dT%H%M}' in ore else 3))

    def one(j):
        g, n, q, passo = j; a = None
        for _ in range(3):
            try:
                a = radiazione(base, q); break
            except Exception as e:
                err = e; time.sleep(2)
        if a is None:
            print('  sole: ECMWF', q, err); return j, None
        s = 0; h = (q - datetime.datetime.combine(g, datetime.time())).total_seconds() / 3600
        for f in (np.arange(3 * passo) + .5) / 3:
            gb, gd = sereno(g, sole(g, h - f, la, lo)[0], Z); s = s + (gb + gd) / (3 * passo)
        return j, np.where(s > 15, np.clip(a / np.maximum(s, 15), .03, 1), np.nan)
    o = {g: np.full((NH, GH, GW), np.nan, np.float32) for g in giorni}
    with concurrent.futures.ThreadPoolExecutor(8) as ex:
        for (g, n, q, passo), k in ex.map(one, job):
            if k is not None:
                o[g][n] = k
    for K in o.values():                                    # sole troppo basso per dividere: l'ora accanto, partendo da mezzogiorno
        for n in list(range(NH // 2 - 1, -1, -1)) + list(range(NH // 2, NH)):
            q = n + 1 if n < NH // 2 else n - 1
            K[n] = np.where(np.isnan(K[n]), K[q], K[n])
    return o


# ---- file
def salva(fn, K, T, A=None):
    os.makedirs(os.path.dirname(fn), exist_ok=True); a = np.zeros((NH * GH, GW, 3), np.uint8)
    a[..., 0] = np.clip(np.round(np.nan_to_num(K, nan=1.).reshape(-1, GW) * 200), 0, 255); a[..., 1] = np.clip(np.round(T.reshape(-1, GW) / 50), 0, 255)
    a[..., 2] = np.clip(np.round(np.nan_to_num(np.maximum(K, SOPRA) if A is None else A, nan=1.).reshape(-1, GW) * 200), 1, 255)
    Image.fromarray(a, 'RGB').save(fn, optimize=True)


def passato(day):
    """giorno finito: Meteosat, piu' i radiometri se ci sono. Ritorna la sigla o None"""
    K, T = satellite(day)
    if np.isnan(K).any():
        return None
    C = correggi(day, misure(day), K, T); salva(os.path.join(ST, 'sole', f'{day}.png'), *((K, T) if C is None else (C[0], T, C[1]))); return 's' if C is None else 'r'


def main():
    now = datetime.datetime.now(datetime.timezone.utc).replace(tzinfo=None); oggi = now.date(); D = os.path.join(OUT, 'sole'); os.makedirs(D, exist_ok=True)
    fi = os.path.join(ST, 'sole', 'indice.json')
    try:
        fatti = json.load(open(fi))
    except Exception:
        fatti = {}
    if fatti.pop('versione', 1) != VERSIONE:                 # formula cambiata: i giorni mostrati si rifanno
        fatti = {k: v for k, v in fatti.items() if k < str(oggi - INDIETRO * D1)}
    t0 = time.time(); primo = oggi - INDIETRO * D1
    # giorni finiti: l'ultimo si rifa' quando arrivano i radiometri, poi quelli che mancano dal piu' recente
    da = [d for d in (oggi - n * D1 for n in range(1, INDIETRO + 1)) if str(d) not in fatti or fatti[str(d)] == 's' and (oggi - d).days <= 3]; n = 0
    for d in da:
        if time.time() - t0 > 420:
            break
        s = passato(d); n += 1
        if s:
            fatti[str(d)] = s
    os.makedirs(os.path.dirname(fi), exist_ok=True); json.dump({**fatti, 'versione': VERSIONE}, open(fi, 'w'), separators=(',', ':'), sort_keys=True)
    # oggi e i prossimi giorni
    vivi = {}; G = [oggi + k * D1 for k in range(7)]       # 5 giorni avanti, piu' uno: dopo mezzanotte in Italia e' gia' domani
    try:
        P = previsione(G, now)
    except Exception as e:
        print('  sole: ECMWF non raggiungibile', e); P = {}
    K, T = satellite(oggi, now); C = correggi(oggi, misure(oggi), K, T); K, A = (K, None) if C is None else C
    K = np.where(np.isnan(K), P[oggi], K) if oggi in P else K; P[oggi] = K
    for f in os.listdir(D):
        if f.endswith('.png'):
            os.remove(os.path.join(D, f))
    for d, k in P.items():
        if not np.isnan(k).any():
            salva(os.path.join(D, f'{d}.png'), k, T if d == oggi else np.zeros_like(T), A if d == oggi else None); vivi[str(d)] = 'o' if d == oggi else 'e'
    json.dump({'made': f'{now:%Y-%m-%dT%H:%MZ}', 'grid': {'x0': X0, 'y0': Y0, 'res': GR, 'w': GW, 'h': GH}, 'h0': H0, 'nh': NH, 'v': VERSIONE,
               'giorni': {**{k: v for k, v in fatti.items() if k >= str(primo)}, **vivi}}, open(os.path.join(D, 'indice.json'), 'w'), separators=(',', ':'))
    print(f'  sole: {n} giorni passati rifatti, {len(fatti)} in archivio, vivi {vivi}, {time.time() - t0:.0f} s')
    return 0


if __name__ == '__main__':
    sys.exit(main())
