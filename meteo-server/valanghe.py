"""Valanghe oggi (pagina: Mappe del territorio > Bollettino valanghe e Previsione meteo valanghe; dal 17 dic 2026, parte 3 della Issue #45).
Per ognuna delle 14 microzone del bollettino valanghe del Piemonte (regioni EAWS IT-21-..):
1. il bollettino valanghe di Arpa Piemonte, pubblicato sulla piattaforma AINEVA in formato CAAML v6 (CC BY 4.0), di oggi e,
   dopo le 17, di domani: grado di pericolo sotto e sopra la quota limite, problemi valanghivi con esposizioni e quote;
2. un grado atteso dal modello meteo (1-4, sulla scala del bollettino) per oggi e i 3 giorni dopo: regressione logistica allenata da
   territorio/valanghe_giorni.py sui giorni con valanghe documentate del SIVA e sul meteo CERRA 1985-2020, applicata alle
   previsioni Open-Meteo (stesse variabili giornaliere) nel punto alto di ogni microzona (territorio/valanghe/microzone.json).
   Coefficienti e soglie delle classi in valanghe_modello.json.
La pagina mette le due cose sul terreno da cui possono partire valanghe (Topografia valanghifera, territorio/valanghe/potenziali/).
Uscita: valanghe/oggi.json; si riscrive solo se cambia qualcosa (bollettino o previsione)."""
import os, sys, json, math, datetime
import numpy as np

QUI = os.path.dirname(os.path.abspath(__file__))
OUT = sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith('--') else 'out'
FORCE = '--force' in sys.argv
AINEVA = 'https://bollettini.aineva.it/albina_files/{d}/{d}_IT-21_it_CAAMLv6.json'
OMF = 'https://api.open-meteo.com/v1/forecast'
DAILY = 'snowfall_sum,rain_sum,temperature_2m_mean,temperature_2m_max,wind_speed_10m_max,wind_direction_10m_dominant,snow_depth_max'
GRADO = {'low': 1, 'moderate': 2, 'considerable': 3, 'high': 4, 'very_high': 5}
ASP = ['N', 'NE', 'E', 'SE', 'S', 'SW', 'W', 'NW']
GFEAT = ['hn1', 'hn3', 'hn7', 'vento_neve3', 'vento3', 'pioggia3', 't_media', 't_max', 'rialzo3', 'hs', 'freddo14', 'disgelo',
         'stagione_sin', 'stagione_cos']


def caratteristiche(daily, i):
    """dati meteo del giorno i (servono i 13 giorni prima) da una serie giornaliera Open-Meteo (CERRA, previsioni d'archivio
    o di oggi: stesse variabili): neve fresca 1/3/7 giorni (cm), neve con vento > 25 km/h in 3 giorni, vento massimo,
    pioggia sulla neve, temperature, rialzo termico, neve al suolo, giorni freddi, primo disgelo, momento della stagione"""
    a = {k: np.array([np.nan if x is None else x for x in v], float) for k, v in daily.items() if k != 'time'}
    sn, rn, tm, tx, ws, hs = (a['snowfall_sum'], a['rain_sum'], a['temperature_2m_mean'], a['temperature_2m_max'],
                              a['wind_speed_10m_max'], a['snow_depth_max'])
    s3 = slice(i - 2, i + 1)
    t = datetime.date.fromisoformat(daily['time'][i]); d0 = datetime.date(t.year if t.month >= 9 else t.year - 1, 12, 1)
    ang = 2 * math.pi * (t - d0).days / 151
    v = [sn[i], np.nansum(sn[s3]), np.nansum(sn[i - 6:i + 1]), np.nansum(sn[s3] * (ws[s3] > 25)), np.nanmax(ws[s3]),
         np.nansum(rn[s3]) * (hs[i] > .3), tm[i], tx[i], tm[i] - np.nanmean(tm[i - 6:i - 2]), hs[i],
         np.sum(tx[max(0, i - 13):i + 1] < -2), float(tx[i] > 0 and np.nanmin(tx[i - 5:i]) < -2), math.sin(ang), math.cos(ang)]
    return np.nan_to_num(np.array(v, float))


def indice(M, x):
    """probabilita' del modello logistico (valanghe_modello.json) e classe 0-3 = grado atteso 1-4 (soglie dai bollettini veri)"""
    z = (x - np.array(M['media'])) / np.array(M['scala'])
    p = 1 / (1 + math.exp(-(float(np.dot(z, M['coef'])) + M['b'])))
    return p, int(sum(p >= s for s in M['soglie']))


def quota(e, k):
    v = (e or {}).get(k)
    if v is None: return None
    try: return int(v)
    except ValueError: return 2000                                    # "treeline": il Piemonte usa numeri, per sicurezza


def bollettino(raw):
    """CAAML v6 -> per microzona: g = [grado sotto, sopra] la quota zb (null = un grado solo), p = problemi [tipo, esposizioni
    (bit 1 N, 2 NE, 4 E ... 128 NW), quota minima, quota massima]"""
    Z = {}
    for b in raw.get('bulletins', []):
        sotto = sopra = 0; zb = None
        for r in b.get('dangerRatings', []):
            g = GRADO.get(r.get('mainValue'), 0); lo, up = quota(r.get('elevation'), 'lowerBound'), quota(r.get('elevation'), 'upperBound')
            if lo is not None: sopra = max(sopra, g); zb = lo
            elif up is not None: sotto = max(sotto, g); zb = up
            else: sotto = max(sotto, g); sopra = max(sopra, g)
        if zb is None: sopra = sotto = max(sotto, sopra)
        P = []
        for p in b.get('avalancheProblems', []):
            m = sum(1 << ASP.index(a) for a in p.get('aspects', []) if a in ASP) or 255
            P.append([p.get('problemType'), m, quota(p.get('elevation'), 'lowerBound') or 0, quota(p.get('elevation'), 'upperBound') or 9999])
        for reg in b.get('regions', []):
            Z[reg['regionID']] = {'g': [sotto, sopra], 'zb': zb, 'p': P}
    return Z


def main():
    import urllib.request, urllib.parse
    from scarica import get
    D = os.path.join(OUT, 'valanghe'); os.makedirs(D, exist_ok=True); f = os.path.join(D, 'oggi.json')
    MZ = json.load(open(os.path.join(QUI, '..', 'territorio', 'valanghe', 'microzone.json')))
    M = json.load(open(os.path.join(QUI, 'valanghe_modello.json')))
    oggi = datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=1))).date()   # ora solare: il bollettino e' d'inverno
    bol = {}
    for d in (oggi, oggi + datetime.timedelta(days=1)):
        try:
            bol[d.isoformat()] = bollettino(json.loads(get(AINEVA.format(d=d.isoformat()), tries=2, timeout=30)))
        except Exception as e:
            print('  valanghe: bollettino', d, 'non disponibile', str(e)[:60])
    ids = MZ['ids']; P = [MZ['punti'][k] for k in ids]
    u = OMF + '?' + urllib.parse.urlencode({'latitude': ','.join(str(p['lat']) for p in P), 'longitude': ','.join(str(p['lon']) for p in P),
                                            'elevation': ','.join(str(round(p['z'])) for p in P), 'daily': DAILY,
                                            'past_days': 14, 'forecast_days': 4, 'timezone': 'Europe/Rome'})
    R = json.loads(get(u, timeout=60)); R = R if isinstance(R, list) else [R]
    giorni = R[0]['daily']['time'][14:18]; prob, cl = {}, {}
    for k, r in zip(ids, R):
        v = [indice(M, caratteristiche(r['daily'], i)) for i in range(14, 18)]
        prob[k] = [round(p, 4) for p, _ in v]; cl[k] = [c for _, c in v]
    new = {'bollettino': bol, 'meteo': {'giorni': giorni, 'classe': cl, 'p': prob}, 'classi': ['1 debole', '2 moderato', '3 marcato', '4 forte'],
           'verifica': {k: M.get('verifica', {}).get(k) for k in ('auc_inverni_fuori',)},
           'fonte': 'Bollettino valanghe: Arpa Piemonte / AINEVA (CC BY 4.0). Meteo: Open-Meteo. Indice: territorio/valanghe_giorni.py'}
    try:
        old = json.load(open(f)); old.pop('t', None)
    except Exception:
        old = None
    if old == new and not FORCE:
        print('  valanghe: niente di nuovo'); return 1
    new['t'] = datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%MZ')
    json.dump(new, open(f, 'w'), ensure_ascii=False, separators=(',', ':'))
    print('  valanghe: bollettino', list(bol), '| indice meteo', giorni[0], {k: cl[k][0] for k in ids})
    return 0


if __name__ == '__main__':
    sys.exit(main())
