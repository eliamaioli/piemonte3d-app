"""Precipitazione prevista e ricostruzione 3D del tipo (neve, mista, pioggia, pioggia che gela), comune ad AROME ed ECMWF.

Per ogni colonna della griglia 2,5 km, dal profilo verticale di temperatura e umidita' dei livelli di pressione:
- temperatura di bulbo umido Tw a ogni livello (e' quella che conta per la fusione dei fiocchi che cadono);
- profilo fine ogni 50 m da 0 a 6.000 m; scendendo dall'alto si somma l'energia di fusione I = integrale di max(Tw,0) dz (°C*m):
  neve finche' I < 30 (zW), mista / neve bagnata fra 30 e 225, pioggia sotto zR (I = 225: fiocco fuso del tutto).
  Con il gradiente tipico di bulbo umido (~5 °C/km) zW sta ~110 m e zR ~300 m sotto lo zero di bulbo umido.
- strato freddo al suolo sotto uno strato caldo (Tw < 0 dal basso fino a zF): la pioggia che ci entra gela (gelicidio),
  o rigela in granuli se lo strato freddo e' profondo (area negativa > ~1.400 °C*m, criterio di Bourgouin).
Il confronto con la quota vera del terreno (DTM 5-50 m) lo fa la pagina: il tipo cambia lungo il versante.

Neve asciutta e fredda sopra zD (Tw <= -3 °C), neve umida fra zD e zW.

p.png: per ogni passo una fascia di gh righe, larga 3*gw (riquadri affiancati):
  riquadro 0: R = sqrt(mm/h)*40 (13 = 0,1 mm/h, 40 = 1, 126 = 10, 255 = 40), G = zW/20, B = zR/20
  riquadro 1: R = zF/20 (0 = nessuno), G = Tw minima dello strato freddo (-°C*10), B = zD/20
  riquadro 2: R = graupel % (AROME: graupel/totale; ECMWF: quota convettiva, rovesci), G = frazione neve del modello al suo suolo (%)
Classi (dal basso): pioggia che gela / granuli (z < zF), pioggia (< zR), mista (< zW), neve umida (< zD), neve asciutta fredda;
graupel dove il riquadro 2 R >= 30 e la quota e' sopra zR.
"""
import numpy as np

HS = np.arange(0, 6001, 50, dtype=np.float32)   # fine heights (m)
I_SNOW, I_RAIN = 30., 225.


def wetbulb(T, RH, P):
    """T (°C), RH (%), P (hPa) broadcastable -> wet-bulb temperature (°C), psychrometric equation solved by bisection"""
    T = np.asarray(T, np.float32)
    es = lambda t: 6.112 * np.exp(17.67 * t / (t + 243.5))
    e = es(T) * np.clip(RH, 1, 100) / 100
    lo, hi = T - 35, T.copy()
    for _ in range(22):
        m = (lo + hi) / 2
        f = es(m) - 6.6e-4 * (1 + .00115 * m) * P * (T - m) - e   # > 0: m too warm
        hi = np.where(f > 0, m, hi)
        lo = np.where(f > 0, lo, m)
    return (lo + hi) / 2


def fine(Z, V, lapse=-.0065):
    """values V at model heights Z (nlev, n), lowest first -> at HS (nh, n), linear, extrapolated with a lapse rate outside"""
    nl, n = Z.shape
    H = HS[:, None]
    k = np.clip((Z[None, :, :] <= H[:, None, :]).sum(1) - 1, 0, nl - 2)   # lower level of each height (nh, n)
    c = np.arange(n)[None, :]
    z0, z1, v0, v1 = Z[k, c], Z[k + 1, c], V[k, c], V[k + 1, c]
    out = v0 + (v1 - v0) * (H - z0) / np.maximum(1, z1 - z0)
    out = np.where(H < Z[0], V[0] + lapse * (H - Z[0]), out)
    out = np.where(H >= Z[-1], V[-1] + lapse * (H - Z[-1]), out)
    return out.astype(np.float32)


def layers(Z, T, R, P):
    """Z (m), T (°C), R (%) shaped (nlev, n), P (hPa) list, lowest level first -> zW, zR, zF (m), cold minimum Tw (°C), zD (m)"""
    Tw = wetbulb(T, R, np.asarray(P, np.float32)[:, None])
    F = fine(Z, Tw)                                       # (nh, n)
    nh, n = F.shape
    dz = float(HS[1] - HS[0])
    # melting energy from the top down (snow forms aloft; above 6.000 m everything is frozen in winter)
    I = np.cumsum(np.maximum(F[::-1], 0) * dz, axis=0)[::-1]
    zW = np.zeros(n, np.float32)
    zR = np.zeros(n, np.float32)
    for a in range(nh - 1, -1, -1):                       # first height (from the top) past each threshold
        zW = np.where((zW == 0) & (I[a] >= I_SNOW), HS[a], zW)
        zR = np.where((zR == 0) & (I[a] >= I_RAIN), HS[a], zR)
    zW = np.where(I[-1] >= I_SNOW, HS[-1], zW)            # warm up to 6 km: rain everywhere
    zR = np.where(I[-1] >= I_RAIN, HS[-1], zR)
    # cold layer at the bottom under a warm one: Tw < 0 from 0 m up to zF, rain above it
    cold = F < 0
    run = cold[0].copy()
    zF = np.zeros(n, np.float32)
    tmin = np.zeros(n, np.float32)
    for a in range(nh):
        run &= cold[a]
        zF = np.where(run, HS[a] + dz / 2, zF)
        tmin = np.where(run, np.minimum(tmin, F[a]), tmin)
    ok = (zF > 0) & (zR > zF)                             # the rain really falls into it
    # dry cold snow: from the top down, the first height where Tw rises above -3 °C
    zD = np.zeros(n, np.float32)
    for a in range(nh - 1, -1, -1):
        zD = np.where((zD == 0) & (F[a] > -3), HS[a], zD)
    zD = np.maximum(zD, zW)
    return zW, zR, np.where(ok, zF, 0), np.where(ok, tmin, 0), zD


def band(rate, zW, zR, zF, tmin, zD, graupel, snowfrac, gw, gh):
    """one step -> gh x 3gw x 3 uint8 (see the module docstring)"""
    q = lambda z: np.clip(np.round(z / 20), 0, 255).astype(np.uint8).reshape(gh, gw)
    r = np.clip(np.round(np.sqrt(np.maximum(rate, 0)) * 40), 0, 255).astype(np.uint8).reshape(gh, gw)
    a = np.dstack([r, q(zW), q(zR)])
    pc = lambda v: np.clip(np.round(v), 0, 100).astype(np.uint8).reshape(gh, gw)
    b = np.dstack([q(zF), np.clip(np.round(-tmin * 10), 0, 255).astype(np.uint8).reshape(gh, gw), q(zD)])
    c = np.dstack([pc(graupel), pc(snowfrac), np.zeros((gh, gw), np.uint8)])
    return np.concatenate([a, b, c], axis=1)


def summary(rate, zW, zR):
    m = rate >= .1
    if not m.any():
        return 'nessuna precipitazione'
    return 'precipitazione su %.0f%% dell\'area, max %.1f mm/h; neve sopra %.0f m, pioggia sotto %.0f m (mediane)' % (
        m.mean() * 100, rate.max(), np.median(zW[m]), np.median(zR[m]))
