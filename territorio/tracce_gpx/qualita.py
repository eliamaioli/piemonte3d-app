# Eseguito dentro fai_gpx.py: controllo qualità delle tracce camptocamp/Gulliver,
import collections
# tolta dei doppioni (stesso percorso in più fonti/schede) e scrittura dei GPX scelti.
import numpy as np
from scipy.spatial import cKDTree

def xy(pts):
    a = np.array([[p[0], p[1]] for p in pts], float)
    return np.c_[a[:, 0] * 111320 * math.cos(math.radians(45.2)), a[:, 1] * 110540]

def ricampiona(P, passo=40):
    d = np.r_[0, np.cumsum(np.hypot(*np.diff(P, axis=0).T))]
    if d[-1] < passo: return P
    t = np.arange(0, d[-1], passo)
    return np.c_[np.interp(t, d, P[:, 0]), np.interp(t, d, P[:, 1])]

def quota_max_dtm(pts):
    sub = pts[::2]
    q = [quota(p[0], p[1]) for p in sub]
    if not q or any(x is None for x in q): return None, None
    i = int(np.argmax(q))
    return q[i], xy([sub[i]])[0]

for c in CAND:
    pts = [p for s in c['segs'] for p in s]
    P = xy(pts)
    passi = np.hypot(*np.diff(P, axis=0).T) if len(P) > 1 else np.array([0.])
    L = float(passi.sum()); med = float(np.median(passi)) if len(passi) else 0
    lontano = float(np.hypot(*(P - P[0]).T).max()) if len(P) else 0
    c['L'] = L; c['R'] = ricampiona(P); c['qmax'], c['top'] = quota_max_dtm(pts)
    if c['top'] is None: c['top'] = P[int(np.argmax(np.hypot(*(P - P[0]).T)))]
    motivo = ''
    if L < 400:
        motivo = 'troppo corta'
    elif med < 60 and passi.max() > 1000:
        motivo = f'salto GPS di {passi.max()/1000:.1f} km'
    elif L > 3000 and L / max(2 * lontano, 1) > 3.2:
        motivo = 'giro strano (passa più volte sugli stessi posti o vaga)'
    elif c['card'] and c['card'][0]:
        cx = xy([c['card']])[0]
        if float(np.hypot(*(P - cx).T).min()) > 5000:
            motivo = 'traccia lontana dal punto della scheda'
    if not motivo and c['emax'] and c['qmax'] and c['qmax'] < c['emax'] - 400:
        motivo = f"non arriva in cima (max {c['qmax']:.0f} m invece di {c['emax']} m)"
    c['motivo'] = motivo
    c['tree'] = cKDTree(c['R'])

# doppioni: per ogni cartella, due tracce sono lo stesso percorso se l'80% della più corta
# sta entro 150 m dall'altra, il 70% della più lunga entro 150 m dalla più corta e il punto più alto è lo stesso (entro 300 m)
def frazione(a, b):
    d, _ = b['tree'].query(a['R'], distance_upper_bound=150)
    return float(np.isfinite(d).mean())

def punteggio(c):
    # preferisce: arriva più in alto, poi traccia più densa (registrata), poi camptocamp (licenza libera)
    return ((c['qmax'] or 0) // 50, 1 if c['src'] == 'camptocamp' else 0, -abs(np.log(max(c['L'], 1) / 8000)))

buoni = [c for c in CAND if not c['motivo']]
scelti = {}   # (cartella, id) -> True
for cart in sorted({k for c in buoni for k in c['cats']}):
    G = [c for c in buoni if cart in c['cats']]
    box = np.array([[*c['R'].min(0), *c['R'].max(0)] for c in G])
    par = list(range(len(G)))
    def f(i):
        while par[i] != i: par[i] = par[par[i]]; i = par[i]
        return i
    for i in range(len(G)):
        sov = np.where((box[:, 0] < box[i, 2] + 150) & (box[:, 2] > box[i, 0] - 150) &
                       (box[:, 1] < box[i, 3] + 150) & (box[:, 3] > box[i, 1] - 150))[0]
        for j in sov[sov > i]:
            if G[i]['src'] == G[j]['src']: continue   # ogni sito ha già una scheda per percorso: i doppioni sono tra siti diversi
            a, b = (G[i], G[j]) if G[i]['L'] <= G[j]['L'] else (G[j], G[i])
            if np.hypot(*(a['R'][0] - b['R'][0])) < 1000 and (np.hypot(*(a['top'] - b['top'])) < 300 and frazione(a, b) >= 0.8 and frazione(b, a) >= 0.7):
                par[f(i)] = f(j)
    gruppi = collections.defaultdict(list)
    for i in range(len(G)): gruppi[f(i)].append(G[i])
    for g in gruppi.values():
        best = max(g, key=punteggio)
        best.setdefault('in', []).append(cart)
        for c in g:
            if c is not best:
                c.setdefault('dup', []).append(f"{cart[3:]}: doppione di {best['src']} «{best['nome']}»")

for c in CAND:
    files = []
    for cart in c.get('in', []):
        p = nome_file(os.path.join(cart, c['src'], c['prov']), c['nome'])
        scrivi_gpx(p, c['nome'], c['desc'], c['link'], c['segs'], c['autore'])
        files.append(os.path.relpath(p, out))
    if files: c['row']['traccia_gpx'] = ' ; '.join(files)
    if c['motivo']: c['row']['scartata'] = 'qualità: ' + c['motivo']
    elif c.get('dup') and not files: c['row']['scartata'] = 'doppione: ' + ' | '.join(c['dup'])
for r in righe: r.setdefault('scartata', '')
