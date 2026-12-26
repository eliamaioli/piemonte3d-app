"""Rifugi e bivacchi con telefono per la scheda SOS (tasto SOS sotto il GPS), richiesta di Riccardo 26 dic 2026.

Uso:  python3 rifugi.py <uscita rifugi.json>      (scarica da Overpass)
      python3 rifugi.py <uscita rifugi.json> <file Overpass gia' scaricato .json>

Da OpenStreetMap (ODbL) prende tourism=alpine_hut (rifugi) e tourism=wilderness_hut (bivacchi) nel riquadro del Piemonte
con un margine oltre confine (Valle d'Aosta, Liguria, Lombardia, Francia, Svizzera): in montagna il rifugio piu' vicino
puo' stare dall'altra parte. Per ognuno: tipo, nome, punto (UTM 32N, metri), quota OSM e telefono (phone, contact:phone,
mobile, contact:mobile, emergency:phone: il primo che c'e').

File:  {"v":1, "fonte":"...", "fatto":"AAAA-MM-GG", "r":[[tipo, nome, x, y, quota|null, telefono|""], ...]}
       tipo "r" = rifugio, "b" = bivacco. La pagina lo scarica una volta alla settimana e lo tiene nel telefono,
       cosi' la scheda SOS funziona anche senza rete.
"""
import datetime, json, math, sys, urllib.parse, urllib.request

BBOX = (43.95, 6.55, 46.55, 9.30)   # sud, ovest, nord, est
Q = '[out:json][timeout:120];(nwr["tourism"~"^(alpine_hut|wilderness_hut)$"](%s,%s,%s,%s););out center tags;' % BBOX
TEL = ('phone', 'contact:phone', 'mobile', 'contact:mobile', 'phone:mobile', 'emergency:phone')


def utm32(lat, lon):
    """WGS84 -> UTM 32N, la stessa formula di toUTM in web/index.html."""
    a, f, k0 = 6378137.0, 1 / 298.257223563, 0.9996
    e2 = f * (2 - f); ep2 = e2 / (1 - e2); ph = math.radians(lat); A0 = math.cos(ph) * math.radians(lon - 9); sn = math.sin(ph)
    N = a / math.sqrt(1 - e2 * sn * sn); T = math.tan(ph) ** 2; C = ep2 * math.cos(ph) ** 2
    M = a * ((1 - e2 / 4 - 3 * e2 ** 2 / 64 - 5 * e2 ** 3 / 256) * ph - (3 * e2 / 8 + 3 * e2 ** 2 / 32 + 45 * e2 ** 3 / 1024) * math.sin(2 * ph)
             + (15 * e2 ** 2 / 256 + 45 * e2 ** 3 / 1024) * math.sin(4 * ph) - (35 * e2 ** 3 / 3072) * math.sin(6 * ph))
    x = k0 * N * (A0 + (1 - T + C) * A0 ** 3 / 6 + (5 - 18 * T + T * T + 72 * C - 58 * ep2) * A0 ** 5 / 120) + 500000
    y = k0 * (M + N * math.tan(ph) * (A0 * A0 / 2 + (5 - T + 9 * C + 4 * C * C) * A0 ** 4 / 24 + (61 - 58 * T + T * T + 600 * C - 330 * ep2) * A0 ** 6 / 720))
    return x, y


def quota(v):
    try:
        return round(float(str(v).replace(',', '.').split()[0].rstrip('m')))
    except (ValueError, IndexError):
        return None


def main():
    out = sys.argv[1]
    if len(sys.argv) > 2:
        d = json.load(open(sys.argv[2], encoding='utf-8'))
    else:
        req = urllib.request.Request('https://overpass-api.de/api/interpreter', data=urllib.parse.urlencode({'data': Q}).encode(),
                                     headers={'User-Agent': 'piemonte3d-rifugi'})
        d = json.load(urllib.request.urlopen(req, timeout=180))
    r = []
    for e in d['elements']:
        t = e.get('tags', {}); nm = (t.get('name') or t.get('name:it') or '').strip()
        lat, lon = (e['lat'], e['lon']) if 'lat' in e else (e['center']['lat'], e['center']['lon'])
        if not nm and t.get('tourism') == 'wilderness_hut':
            nm = 'Bivacco'
        if not nm:
            continue
        tel = next((t[k].split(';')[0].strip() for k in TEL if t.get(k)), '')
        x, y = utm32(lat, lon)
        r.append(['r' if t['tourism'] == 'alpine_hut' else 'b', nm, round(x), round(y), quota(t.get('ele')), tel])
    r.sort(key=lambda q: (q[2], q[3]))
    json.dump({'v': 1, 'fonte': 'OpenStreetMap (ODbL), tourism=alpine_hut e wilderness_hut', 'fatto': datetime.date.today().isoformat(), 'r': r},
              open(out, 'w', encoding='utf-8'), ensure_ascii=False, separators=(',', ':'))
    print(len(r), 'rifugi e bivacchi,', sum(1 for q in r if q[5]), 'con telefono ->', out)


if __name__ == '__main__':
    main()
