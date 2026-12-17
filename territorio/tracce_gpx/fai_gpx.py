"""Converte il file raccolto nel browser (camptocamp + OSM) in GPX divisi per tipologia.
Uso: python3 -I fai_gpx.py <tracce.json(.gz)> <cartella_uscita>
"""
import sys, json, gzip, os, re, math, csv
from xml.sax.saxutils import escape
import numpy as np, rasterio
from pyproj import Transformer

src, out = sys.argv[1], sys.argv[2]
op = gzip.open if src.endswith('.gz') else open
with op(src, 'rt', encoding='utf-8') as f:
    D = json.load(f)

dtm = rasterio.open('/mnt/project-files/mappa-piemonte-montano/piemonte_dtm_50m.tif')
Z = dtm.read(1)
T = dtm.transform
to32 = Transformer.from_crs(4326, 32632, always_xy=True)
m2ll = Transformer.from_crs(3857, 4326, always_xy=True)

def quota(lon, lat):
    x, y = to32.transform(lon, lat)
    c, r = ~T * (x, y)
    r, c = int(r), int(c)
    if 0 <= r < Z.shape[0] and 0 <= c < Z.shape[1] and Z[r, c] > -1000:
        return float(Z[r, c])
    return None

def slug(s):
    s = re.sub(r"[^\w\- ]+", "", s, flags=re.U).strip().replace(' ', '_')
    return (s or 'senza_nome')[:80]

def lunghezza(segs):
    L = 0
    for s in segs:
        for p1, p2 in zip(s, s[1:]):
            a, b, c, d = p1[0], p1[1], p2[0], p2[1]
            L += math.hypot((c - a) * 111320 * math.cos(math.radians(b)), (d - b) * 110540)
    return L

def unisci(segs):
    """Unisce i pezzi di via che si toccano alle estremità (le relazioni OSM non sono in ordine)."""
    segs = [list(s) for s in segs if len(s) > 1]
    cambiato = True
    while cambiato:
        cambiato = False
        for i in range(len(segs)):
            for j in range(len(segs)):
                if i == j or not segs[i] or not segs[j]:
                    continue
                a, b = segs[i], segs[j]
                if a[-1] == b[0]: segs[i] = a + b[1:]
                elif a[-1] == b[-1]: segs[i] = a + b[::-1][1:]
                elif a[0] == b[-1]: segs[i] = b + a[1:]
                elif a[0] == b[0]: segs[i] = b[::-1] + a[1:]
                else: continue
                segs[j] = None; cambiato = True
            segs = [s for s in segs if s]
            if cambiato: break
    return segs

def scrivi_gpx(path, nome, desc, link, segs, autore):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    L = ['<?xml version="1.0" encoding="UTF-8"?>',
         '<gpx version="1.1" creator="Piemonte3D" xmlns="http://www.topografix.com/GPX/1/1">',
         f'<metadata><name>{escape(nome)}</name><desc>{escape(desc)}</desc>'
         f'<author><name>{escape(autore)}</name></author>' + (f'<link href="{escape(link)}"/>' if link else '') + '</metadata>',
         f'<trk><name>{escape(nome)}</name><desc>{escape(desc)}</desc>']
    for s in segs:
        L.append('<trkseg>')
        for p in s:
            lon, lat = p[0], p[1]
            e = p[2] if len(p) > 2 and p[2] is not None else quota(lon, lat)
            L.append(f'<trkpt lat="{lat:.6f}" lon="{lon:.6f}">' + (f'<ele>{e:.0f}</ele>' if e is not None else '') + '</trkpt>')
        L.append('</trkseg>')
    L.append('</trk></gpx>')
    with open(path, 'w', encoding='utf-8') as f:
        f.write('\n'.join(L))

righe = []
usati = set()
def nome_file(cartella, base):
    p = os.path.join(out, cartella, slug(base) + '.gpx'); k = 2
    while p in usati:
        p = os.path.join(out, cartella, f"{slug(base)}_{k}.gpx"); k += 1
    usati.add(p); return p

def dislivello(segs):
    up = 0
    for s in segs:
        q = [quota(p[0], p[1]) for p in s[::3]]
        q = [x for x in q if x is not None]
        up += sum(max(0, b - a) for a, b in zip(q, q[1:]))
    return up

# ---------- camptocamp ----------
CAT = {'skitouring': '01_Scialpinismo', 'snowshoeing': '02_Ciaspole', 'hiking': '03_Escursionismo',
       'mountain_climbing': '04_Alpinismo', 'snow_ice_mixed': '04_Alpinismo',
       'rock_climbing': '05_Arrampicata', 'ice_climbing': '06_Cascate_di_ghiaccio',
       'via_ferrata': '07_Vie_ferrate', 'mountain_biking': '08_MTB'}

def difficolta(d):
    k = [('ski_rating', 'sci'), ('labande_global_rating', 'Labande'), ('global_rating', 'globale'),
         ('rock_free_rating', 'libera'), ('ice_rating', 'ghiaccio'), ('hiking_rating', ''),
         ('snowshoe_rating', ''), ('via_ferrata_rating', ''), ('mtb_up_rating', 'MTB su'), ('mtb_down_rating', 'MTB giù')]
    return ', '.join((f"{n} {d[c]}" if n else str(d[c])) for c, n in k if d.get(c))

def titolo(d):
    loc = {l['lang']: l for l in d.get('locales', [])}
    l = loc.get('it') or loc.get('fr') or loc.get('en') or next(iter(loc.values()), {})
    t = l.get('title') or ''
    if l.get('title_prefix'): t = f"{l['title_prefix']} - {t}" if t else l['title_prefix']
    return t or f"Itinerario {d['document_id']}"

def geom(gd):
    g = json.loads(gd)
    lines = g['coordinates'] if g['type'] == 'MultiLineString' else [g['coordinates']]
    segs = []
    for ln in lines:
        s = []
        for p in ln:
            lon, lat = m2ll.transform(p[0], p[1])
            e = p[2] if len(p) > 2 and p[2] and p[2] > 0 else None
            s.append((lon, lat, e))
        segs.append(s)
    return segs

CAND = []
C = D.get('c2c', {})
for sid, d in C.get('list', {}).items():
    det = C.get('det', {}).get(sid)
    nome = titolo(d)
    link = f"https://www.camptocamp.org/routes/{d['document_id']}"
    acts = d.get('activities', [])
    segs = None
    if det and det.get('geometry', {}).get('geom_detail'):
        try: segs = geom(det['geometry']['geom_detail'])
        except Exception: segs = None
    diff = difficolta(d)
    desc = f"{', '.join(acts)} | difficoltà: {diff or '-'} | quota {d.get('elevation_min') or '?'}-{d.get('elevation_max') or '?'} m, dislivello {d.get('height_diff_up') or '?'} m | esposizione {','.join(d.get('orientations') or [])} | {link} | dati camptocamp.org CC BY-SA"
    row = {'fonte': 'camptocamp', 'tipologie': ' + '.join(dict.fromkeys(CAT.get(x, x)[3:] for x in acts)),
           'nome': nome, 'provincia': d.get('prov', ''), 'difficolta': diff,
           'quota_min': d.get('elevation_min') or '', 'quota_max': d.get('elevation_max') or '',
           'dislivello_m': d.get('height_diff_up') or '', 'lunghezza_km': round(lunghezza(segs) / 1000, 1) if segs else '',
           'traccia_gpx': 'no (solo scheda)', 'link': link}
    righe.append(row)
    if segs:
        CAND.append(dict(src='camptocamp', nome=nome, prov=d.get('prov', ''), cats=list(dict.fromkeys(CAT[x] for x in acts if x in CAT)),
                         desc=desc, link=link, segs=segs, row=row, autore='camptocamp.org (CC BY-SA)', emax=d.get('elevation_max'), card=None))

# ---------- OpenStreetMap ----------
def osm_nome(t, tipo):
    n = t.get('name') or ''
    ref = t.get('ref') or ''
    if ref and ref not in n: n = f"{ref} {n}".strip()
    if t.get('from') and t.get('to') and (not t.get('name') or len(n) < 12):
        n = f"{n} {t['from']} - {t['to']}".strip()
    return n or t.get('description', '')[:60] or tipo

def raggruppa_vie(lista):
    """Le vie (way) OSM con lo stesso nome diventano una sola traccia."""
    rel = [e for e in lista if e['t'] != 'w']
    gruppi = {}
    for e in lista:
        if e['t'] != 'w': continue
        n = (e.get('tags') or {}).get('name')
        key = n or f"_{e['id']}"
        if key in gruppi: gruppi[key]['g'] += e['g']
        else: gruppi[key] = {'t': 'w', 'id': e['id'], 'tags': dict(e.get('tags') or {}), 'g': list(e['g'])}
    return rel + list(gruppi.values())

O = D.get('osm', {})
SCALA = {'T': 'T_turistico', 'E': 'E_escursionistico', 'EE': 'EE_esperti', 'EEA': 'EEA_attrezzati'}
for k, cartella in [('hiking', '03_Escursionismo/OSM_sentieri'), ('mtb', '08_MTB/OSM'),
                    ('ski', '01_Scialpinismo/OSM'), ('ferrata', '07_Vie_ferrate/OSM')]:
    for e in (raggruppa_vie(O.get(k, [])) if k in ('ferrata', 'ski') else O.get(k, [])):
        t = e.get('tags') or {}
        segs = unisci([[tuple(p) for p in s] for s in e['g']])
        if not segs: continue
        sub = cartella
        if k == 'hiking':
            sc = (t.get('cai_scale') or '').upper()
            sub = os.path.join(cartella, SCALA.get(sc, 'scala_non_indicata'))
        if k == 'ski':
            pt = t.get('piste:type', '')
            if pt in ('hike', 'snowshoe'): sub = '02_Ciaspole/OSM'
            elif pt == 'nordic': sub = '09_Sci_di_fondo/OSM'
        nome = osm_nome(t, k)
        if k == 'ferrata' and not t.get('name'): nome = f"tratto attrezzato {e['id']}"
        link = f"https://www.openstreetmap.org/{'relation' if e['t']=='r' else 'way'}/{e['id']}"
        diff = t.get('cai_scale') or t.get('via_ferrata_scale') or t.get('piste:difficulty') or t.get('mtb:scale') or ''
        desc = f"{k} | difficoltà {diff or '-'} | {t.get('from','')} → {t.get('to','')} | {link} | © OpenStreetMap (ODbL)"
        p = nome_file(sub, nome)
        scrivi_gpx(p, nome, desc, link, segs, '© OpenStreetMap contributors (ODbL)')
        righe.append({'fonte': 'OpenStreetMap', 'tipologie': sub.split('/')[0][3:], 'nome': nome, 'provincia': '',
                      'difficolta': diff, 'quota_min': '', 'quota_max': '', 'dislivello_m': round(dislivello(segs)),
                      'lunghezza_km': round(lunghezza(segs) / 1000, 1),
                      'traccia_gpx': os.path.relpath(p, out), 'link': link})

# ---------- Gulliver.it ----------
GCAT = {'sci-alpinismo': '01_Scialpinismo', 'sci-ripido': '10_Sci_ripido', 'freeride': '11_Freeride',
        'ciaspole': '02_Ciaspole', 'alpinismo': '04_Alpinismo', 'arrampicata': '05_Arrampicata',
        'cascate-di-ghiaccio': '06_Cascate_di_ghiaccio', 'via-ferrata': '07_Vie_ferrate',
        'mountain-bike': '08_MTB', 'fondo': '09_Sci_di_fondo'}
for it in D.get('gulliver', {}).values():
    info = it.get('info') or ['']*5
    luogo = info[1]; prov = luogo.split(',')[0].strip() if ',' in luogo else ''
    nome = it.get('t') or it['u'].rstrip('/').split('/')[-1]
    diff = info[3]; dplus = info[2].replace('D+', '').replace('m', '').strip()
    desc = f"{', '.join(it['cat'])} | {luogo} | difficoltà {diff or '-'} | D+ {dplus or '?'} m | esposizione {info[4] or '-'} | ultima gita {info[0]} | {it['u']} | da Gulliver.it, solo uso personale"
    segs = [[tuple(p) for p in it['g']]] if it.get('g') else None
    row = {'fonte': 'gulliver', 'tipologie': ' + '.join(dict.fromkeys(GCAT.get(x, x)[3:] for x in it['cat'])),
           'nome': nome, 'provincia': prov, 'difficolta': diff, 'quota_min': '', 'quota_max': '',
           'dislivello_m': dplus, 'lunghezza_km': round(lunghezza(segs) / 1000, 1) if segs else '',
           'traccia_gpx': 'no (solo scheda)', 'link': it['u']}
    righe.append(row)
    if segs:
        CAND.append(dict(src='gulliver', nome=nome, prov=prov or 'altro', cats=list(dict.fromkeys(GCAT[x] for x in it['cat'] if x in GCAT)),
                         desc=desc, link=it['u'], segs=segs, row=row, autore='Gulliver.it (uso personale)', emax=None,
                         card=(it.get('lng'), it.get('lat')) if it.get('lat') else None))

exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'qualita.py'), encoding='utf-8').read())

with open(os.path.join(out, 'elenco_tracce.csv'), 'w', newline='', encoding='utf-8-sig') as f:
    w = csv.DictWriter(f, fieldnames=list(righe[0].keys()), delimiter=';')
    w.writeheader(); w.writerows(righe)
print(len(righe), 'righe;', len(usati), 'file GPX')
import collections; print(collections.Counter(r.get('scartata','').split(':')[0] for r in righe if r.get('scartata')))
