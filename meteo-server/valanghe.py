"""Bollettino valanghe (pagina: Mappe del territorio > Bollettino valanghe; dal 17 dic 2026, parte 3 della Issue #45).
Per ognuna delle 14 microzone del bollettino valanghe del Piemonte (regioni EAWS IT-21-..) il bollettino di Arpa Piemonte,
pubblicato sulla piattaforma AINEVA in formato CAAML v6 (CC BY 4.0), di oggi e, dopo le 17, di domani: grado di pericolo sotto
e sopra la quota limite, problemi valanghivi con esposizioni e quote.
La pagina lo mette sul terreno da cui possono partire valanghe (Topografia valanghifera, territorio/valanghe/potenziali/),
con la carta delle microzone territorio/valanghe/microzone.png (territorio/valanghe_microzone.py).
(La "Previsione meteo valanghe", un grado atteso dal meteo previsto, e' rimandata: e' nel ramo riccardo/valanghe-modello-meteo.)
Uscita: valanghe/oggi.json; si riscrive solo se cambia il bollettino. Ogni bollettino resta anche nell'archivio (ramo storico,
bollettino/AAAA-MM-GG.json): i problemi "neve ventata", "strati deboli" e "neve bagnata" servono a controllare le schede neve."""
import os, sys, json, datetime

QUI = os.path.dirname(os.path.abspath(__file__))
OUT = sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith('--') else 'out'
FORCE = '--force' in sys.argv
AINEVA = 'https://bollettini.aineva.it/albina_files/{d}/{d}_IT-21_it_CAAMLv6.json'
GRADO = {'low': 1, 'moderate': 2, 'considerable': 3, 'high': 4, 'very_high': 5}
ASP = ['N', 'NE', 'E', 'SE', 'S', 'SW', 'W', 'NW']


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
    from scarica import get
    D = os.path.join(OUT, 'valanghe'); os.makedirs(D, exist_ok=True); f = os.path.join(D, 'oggi.json')
    oggi = datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=1))).date()   # ora solare: il bollettino e' d'inverno
    giorni = [oggi.isoformat(), (oggi + datetime.timedelta(days=1)).isoformat()]; bol = {}
    for d in giorni:
        try:
            bol[d] = bollettino(json.loads(get(AINEVA.format(d=d), tries=2, timeout=30)))
        except Exception as e:
            print('  valanghe: bollettino', d, 'non disponibile', str(e)[:60])
    if not bol:
        print('  valanghe: nessun bollettino, lascio il file com\'era'); return 1
    if os.environ.get('STORICO'):
        a = os.path.join(os.environ['STORICO'], 'bollettino'); os.makedirs(a, exist_ok=True)
        for d, z in bol.items():
            if z:
                json.dump(z, open(os.path.join(a, d + '.json'), 'w'), separators=(',', ':'), sort_keys=True)
    new = {'giorni': giorni, 'bollettino': bol, 'fonte': 'Bollettino valanghe: Arpa Piemonte / AINEVA (CC BY 4.0)'}
    try:
        old = json.load(open(f)); old.pop('t', None)
    except Exception:
        old = None
    if old == new and not FORCE:
        print('  valanghe: niente di nuovo'); return 1
    new['t'] = datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%MZ')
    json.dump(new, open(f, 'w'), ensure_ascii=False, separators=(',', ':'))
    print('  valanghe: bollettino', list(bol))
    return 0


if __name__ == '__main__':
    sys.exit(main())
