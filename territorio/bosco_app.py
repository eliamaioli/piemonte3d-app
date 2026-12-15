"""Carta del bosco per la pagina dell'app (scheda "Bosco" tra le mappe del territorio).

Uso:  VER=<n> python3 bosco_app.py <cartella g5> <cartella di bosco.py> <uscita.png>   (VER: aumentarlo a ogni nuova versione,
      la pagina lo usa per non tenere in cache l'immagine vecchia)

Una sola immagine in scala di grigi, griglia 50 m sui 129 blocchi del DTM 5 m (origine e passo in bosco.json):
valore = categoria * 4 + densita'
  categoria 0 = non bosco, 1..18 come terreno/bosco.py (FA CA LC BS AF OV QV AB PS PE QR OS RB PN AN SP AS RI),
            19 = alberi fuori dalla carta (foto 2010 e altezze Meta/WRI entrambe >= 20%; dal 15 dic 2026),
            la piu' frequente nei 10x10 pixel da 5 m della Carta forestale 2016;
  densita' 0 sconosciuta, 1 molto rado (< 20% di chiome), 2 rado (20-55%), 3 fitto (>= 55%),
            dalla stessa combinazione foto 2010 + altezze Meta/WRI usata da terreno.py.

Dettaglio 10 m (richiesta Eli 14 dic 2026): se bosco.py e' stato lanciato anche con N=1000 (cartelle dens10, luce10, alt10)
scrive anche bosco10/<blocco>.png, 1000x1000 celle da 10 m per ogni blocco del DTM 5 m (bordo alto-sinistro = x0-2,5, y0+2,5),
stessa codifica. Categoria = la piu' frequente fra le categorie di bosco nei 2x2 pixel 5 m (bosco se almeno 2 su 4);
densita' = chiome foto e % alberi >= 5 m mediate su 30 m (finestra 3x3) e poi combinate come sopra: su 10 m soli
una cella contiene una o due chiome e la densita' salterebbe tra 0 e 100. La pagina carica questi riquadri solo da vicino.
"""
import json, os, sys
import numpy as np
from PIL import Image

src, bos, out = sys.argv[1:4]
G = json.load(open(os.path.join(src, 'index.json')))['groups']
X0 = min(g['x0'] for g in G) - 2.5; Y1 = max(g['y0'] for g in G) + 2.5
W = int(round((max(g['x0'] for g in G) + 10000 - min(g['x0'] for g in G)) / 50)); H = int(round((max(g['y0'] for g in G) - min(g['y0'] for g in G) + 10000) / 50))
A = np.zeros((H, W), np.uint8)
DENSE, RADO, DARK = 55, 45, 45
FUORI = 19          # alberi fuori dalla carta forestale: foto e altezze d'accordo (entrambe >= 20%), tipo non indicato


def load_cat(n):
    """categoria 5 m: carta forestale + layer Copertura10 (boschi < 20% per la Regione, aggiunto il 15 dic 2026)"""
    k = np.asarray(Image.open(os.path.join(bos, 'cat', n + '.png')))[:2000, :2000]
    f = os.path.join(bos, 'cat10', n + '.png')
    if os.path.exists(f):
        k10 = np.asarray(Image.open(f))[:2000, :2000]; k = np.where(k > 0, k, k10)
    return k
for g in G:
    n = g['g']
    k = load_cat(n)
    cnt = np.stack([(k == c).reshape(200, 10, 200, 10).sum(axis=(1, 3)) for c in range(19)])
    cat = cnt.argmax(0).astype(np.uint8)
    o = np.asarray(Image.open(os.path.join(bos, 'dens', n + '.png'))).astype(np.float32)
    c = np.asarray(Image.open(os.path.join(bos, 'alt', n + '.png'))).astype(np.float32)
    lu = np.asarray(Image.open(os.path.join(bos, 'luce', n + '.png'))).astype(np.float32)
    oo = np.where(o == 255, 0, o); d = np.maximum(oo, c)
    readable = (o != 255) & (lu >= DARK) & (lu != 255)
    d = np.where(readable & (oo < RADO) & (c > oo), np.minimum(d, DENSE - 1), d)
    d = d.reshape(200, 2, 200, 2).mean(axis=(1, 3))
    both = (oo.reshape(200, 2, 200, 2).mean(axis=(1, 3)) >= 20) & (c.reshape(200, 2, 200, 2).mean(axis=(1, 3)) >= 20)
    cat = np.where((cat == 0) & both, FUORI, cat).astype(np.uint8)
    dc = np.where(d >= DENSE, 3, np.where(d >= 20, 2, 1)).astype(np.uint8)
    v = np.where(cat > 0, cat * 4 + dc, 0).astype(np.uint8)
    ox = int(round((g['x0'] - 2.5 - X0) / 50)); oy = int(round((Y1 - g['y0'] - 2.5) / 50))
    A[oy:oy + 200, ox:ox + 200] = np.maximum(A[oy:oy + 200, ox:ox + 200], v)
Image.fromarray(A).save(out, optimize=True)
t10 = []
if os.path.isdir(os.path.join(bos, 'dens10')):
    from scipy import ndimage
    od = os.path.join(os.path.dirname(out) or '.', 'bosco10'); os.makedirs(od, exist_ok=True)
    for g in G:
        n = g['g']
        if not all(os.path.exists(os.path.join(bos, d, n + '.png')) for d in ('dens10', 'alt10', 'luce10')):
            continue
        k = load_cat(n)
        cnt = np.stack([(k == c).reshape(1000, 2, 1000, 2).sum(axis=(1, 3)) for c in range(1, 19)])
        cat = np.where(cnt.max(0) >= 2, cnt.argmax(0) + 1, 0).astype(np.uint8)
        o = np.asarray(Image.open(os.path.join(bos, 'dens10', n + '.png'))).astype(np.float32)
        c = ndimage.uniform_filter(np.asarray(Image.open(os.path.join(bos, 'alt10', n + '.png'))).astype(np.float32), 3, mode='nearest')
        lu = np.asarray(Image.open(os.path.join(bos, 'luce10', n + '.png'))).astype(np.float32)
        oo = ndimage.uniform_filter(np.where(o == 255, 0, o), 3, mode='nearest'); d = np.maximum(oo, c)
        readable = (o != 255) & (lu >= DARK) & (lu != 255)
        d = np.where(readable & (oo < RADO) & (c > oo), np.minimum(d, DENSE - 1), d)
        cat = np.where((cat == 0) & (oo >= 20) & (c >= 20), FUORI, cat).astype(np.uint8)
        dc = np.where(d >= DENSE, 3, np.where(d >= 20, 2, 1)).astype(np.uint8)
        Image.fromarray(np.where(cat > 0, cat * 4 + dc, 0).astype(np.uint8)).save(os.path.join(od, n + '.png'), optimize=True)
        t10.append(n)
json.dump({'x0': X0, 'y0': Y1, 'res': 50, 'w': W, 'h': H, 'v': int(os.environ.get('VER', '1')),
           't10': sorted(t10), 'gx0': 290745.5, 'gy0': 5165173.5, 'gs': 10000}, open(os.path.splitext(out)[0] + '.json', 'w'))
print(W, H, os.path.getsize(out), (A > 0).mean())
