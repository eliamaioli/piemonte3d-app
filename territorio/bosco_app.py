"""Carta del bosco per la pagina dell'app (scheda "Bosco" tra le mappe del territorio).

Uso:  VER=<n> python3 bosco_app.py <cartella g5> <cartella di bosco.py> <uscita.png>   (VER: aumentarlo a ogni nuova versione,
      la pagina lo usa per non tenere in cache l'immagine vecchia)

Una sola immagine in scala di grigi, griglia 50 m sui 129 blocchi del DTM 5 m (origine e passo in bosco.json):
valore = categoria * 4 + densita'
  categoria 0 = non bosco, 1..18 come terreno/bosco.py (FA CA LC BS AF OV QV AB PS PE QR OS RB PN AN SP AS RI),
            la piu' frequente nei 10x10 pixel da 5 m della Carta forestale 2016;
  densita' 0 sconosciuta, 1 molto rado (< 20% di chiome), 2 rado (20-55%), 3 fitto (>= 55%),
            dalla stessa combinazione foto 2010 + altezze Meta/WRI usata da terreno.py.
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
for g in G:
    n = g['g']
    k = np.asarray(Image.open(os.path.join(bos, 'cat', n + '.png')))[:2000, :2000]
    cnt = np.stack([(k == c).reshape(200, 10, 200, 10).sum(axis=(1, 3)) for c in range(19)])
    cat = cnt.argmax(0).astype(np.uint8)
    o = np.asarray(Image.open(os.path.join(bos, 'dens', n + '.png'))).astype(np.float32)
    c = np.asarray(Image.open(os.path.join(bos, 'alt', n + '.png'))).astype(np.float32)
    lu = np.asarray(Image.open(os.path.join(bos, 'luce', n + '.png'))).astype(np.float32)
    oo = np.where(o == 255, 0, o); d = np.maximum(oo, c)
    readable = (o != 255) & (lu >= DARK) & (lu != 255)
    d = np.where(readable & (oo < RADO) & (c > oo), np.minimum(d, DENSE - 1), d)
    d = d.reshape(200, 2, 200, 2).mean(axis=(1, 3))
    dc = np.where(d >= DENSE, 3, np.where(d >= 20, 2, 1)).astype(np.uint8)
    v = np.where(cat > 0, cat * 4 + dc, 0).astype(np.uint8)
    ox = int(round((g['x0'] - 2.5 - X0) / 50)); oy = int(round((Y1 - g['y0'] - 2.5) / 50))
    A[oy:oy + 200, ox:ox + 200] = np.maximum(A[oy:oy + 200, ox:ox + 200], v)
Image.fromarray(A).save(out, optimize=True)
json.dump({'x0': X0, 'y0': Y1, 'res': 50, 'w': W, 'h': H, 'v': int(os.environ.get('VER', '1'))}, open(os.path.splitext(out)[0] + '.json', 'w'))
print(W, H, os.path.getsize(out), (A > 0).mean())
