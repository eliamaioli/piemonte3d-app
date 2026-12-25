// Energia solare: i conti pesanti della scheda (ombre e somma del sole punto per punto), in WebAssembly.
// Lo usa web/index.html (soleCalc) nei worker; compila.sh (qui accanto) lo compila e lo mette nella pagina. Le formule sono spiegate nel README, "Energia solare".
#define V(x) __builtin_floorf(x)
typedef float f32; typedef unsigned char u8;
static inline f32 mx(f32 a, f32 b){ return a > b ? a : b; }
static inline f32 mn(f32 a, f32 b){ return a < b ? a : b; }

// valore di F (campo sulla griglia w x h) in colonna a, riga b
static f32 at(const f32 *F, int w, int h, f32 a, f32 b){
  a = mx(0, mn(w - 1.001f, a)); b = mx(0, mn(h - 1.001f, b)); int k = a, j = b, i = j * w + k; f32 u = a - k, v = b - j;
  return (F[i] * (1 - u) + F[i + 1] * u) * (1 - v) + (F[i + w] * (1 - u) + F[i + w + 1] * u) * v;
}

// righe e colonne scambiate, a blocchi
__attribute__((export_name("scambia"))) void scambia(const f32 *a, f32 *o, int w, int h){
  for (int J = 0; J < h; J += 32) for (int K = 0; K < w; K += 32)
    for (int j = J, je = J + 32 < h ? J + 32 : h; j < je; j++) for (int k = K, ke = K + 32 < w ? K + 32 : w; k < ke; k++) o[k * h + j] = a[j * w + k];
}

// normale del terreno (Horn, 3 x 3)
__attribute__((export_name("pendenza"))) void pendenza(const f32 *z, int w, int h, f32 r, f32 *restrict nx, f32 *restrict ny, f32 *restrict nz){
  for (int j = 0; j < h; j++) {
    const f32 *a = z + (j ? j - 1 : 0) * w, *b = z + j * w, *c = z + (j < h - 1 ? j + 1 : j) * w; f32 hy = 1 / (r * 4 * (f32)((c - a) / w)); f32 *X = nx + j * w, *Y = ny + j * w, *Z = nz + j * w;
#define N(k, l, m, d) { f32 gx = (a[m] + c[m] - a[l] - c[l] + 2 * (b[m] - b[l])) * (d), gy = (c[l] + c[m] - a[l] - a[m] + 2 * (c[k] - a[k])) * hy, q = 1 / __builtin_sqrtf(1 + gx * gx + gy * gy); X[k] = -gx * q; Y[k] = -gy * q; Z[k] = q; }
    f32 d1 = 1 / (r * 4), d2 = 1 / (r * 8); N(0, 0, 1, d1) N(w - 1, w - 2, w - 1, d1)
    for (int k = 1; k < w - 1; k++) N(k, k - 1, k + 1, d2)
  }
}

// dati del passo per la somma dell'energia; li scrive la pagina
static struct {
  const f32 *nx, *ny, *nz, *f0; f32 *E, *T;                    // normali, ombre all'inizio del passo, somme
  f32 sx, sy, sz, dt, b0, b1, b2, b3, zm, soglia;             // sole, durata, diretta = polinomio in (quota - zm), soglia per contare l'ora di sole
  const int *ca, *ra; const f32 *cf, *rf; const f32 *kb, *top;  // posizione di colonne e righe sulla griglia delle nuvole; diretta che passa e cima di ogni cella
  int da, db, cime;                                            // passo fra le celle; cime = 1: qualche cima sta fra le quote del riquadro
  const f32 *ks;                                               // diretta che passa sopra la cima, di ogni cella
} P;
__attribute__((export_name("passo"))) void *passo(void){ return &P; }

static void somma(const f32 *restrict z, const f32 *restrict f1, int w, int j){
  const f32 *restrict nx = P.nx + j * w, *restrict ny = P.ny + j * w, *restrict nz = P.nz + j * w, *restrict f0 = P.f0 + j * w; f32 *restrict E = P.E + j * w, *restrict T = P.T + j * w;
  const f32 sx = P.sx, sy = P.sy, sz = P.sz, dt = P.dt, b0 = P.b0, b1 = P.b1, b2 = P.b2, b3 = P.b3, zm = P.zm, so = P.soglia;
  // l = parte del passo al sole: l'ombra che arriva o se ne va durante il passo conta in proporzione
#define CORPO(VV) f32 c = nx[k] * sx + ny[k] * sy + nz[k] * sz, a = f0[k] - z[k], b = f1[k] - z[k], y = z[k] - zm, d = b0 + y * (b1 + y * (b2 + y * b3)); \
    f32 l = (mx(-a, 0) + mx(-b, 0) + 1e-6f) / (__builtin_fabsf(a) + __builtin_fabsf(b) + 1e-6f), v = d * (VV); E[k] += mx(c, 0) * l * v; T[k] += c > 0 && v > so ? l * dt : 0;
  if (!P.ca) { for (int k = 0; k < w; k++) { CORPO(1) } return; }
  const f32 g = P.rf[j];
  for (int k0 = 0, k1; k0 < w; k0 = k1) {                      // tratti di riga dentro la stessa cella di nuvole
    const int o = P.ra[j] + P.ca[k0], a1 = o + P.da, a2 = o + P.db, a3 = a2 + P.da; k1 = k0 + 1; while (k1 < w && P.ca[k1] == P.ca[k0]) k1++;
    const f32 q0 = P.kb[o], q1 = P.kb[a1], q2 = P.kb[a2], q3 = P.kb[a3], u0 = P.cf[k0], du = k1 - k0 > 1 ? P.cf[k0 + 1] - u0 : 0;
    if (!P.cime) { const f32 p = q0 * (1 - g) + q2 * g, r = q1 * (1 - g) + q3 * g; for (int k = k0; k < k1; k++) { const f32 u = u0 + (k - k0) * du; CORPO(p + (r - p) * u) } }
    else { const f32 t0 = P.top[o], t1 = P.top[a1], t2 = P.top[a2], t3 = P.top[a3], s0 = P.ks[o], s1 = P.ks[a1], s2 = P.ks[a2], s3 = P.ks[a3];   // chi sta sopra la cima ha un cielo suo
      for (int k = k0; k < k1; k++) { const f32 u = u0 + (k - k0) * du, h = z[k]; CORPO(((h > t0 ? s0 : q0) * (1 - u) + (h > t1 ? s1 : q1) * u) * (1 - g) + ((h > t2 ? s2 : q2) * (1 - u) + (h > t3 ? s3 : q3) * u) * g) } }
  }
}

// Ombre: per ogni punto la quota sotto cui e' in ombra = massimo, verso il sole, di (quota - distanza x tan altezza). Si percorre la griglia
// allontanandosi dal sole lungo rette parallele, quindi il tempo non dipende dalla lunghezza delle ombre. s = colonne per riga, dz = calo per riga.
// pz, pf = griglia piu' larga e sue ombre, da cui entrano le montagne lontane (px, py, q = posizione e passo su di essa). con = 1: somma anche l'energia.
__attribute__((export_name("ombra"))) void ombra(const f32 *z, f32 *out, int w, int h, f32 s, f32 dz, int up, f32 *L, const f32 *pz, const f32 *pf, int pw, int ph, f32 px, f32 py, f32 q, int con){
  const f32 sm = s * (h - 1); const int l0 = (int)V(mn(0, sm)) - 1; int a0 = 1, a1 = 0;
  for (int n = 0; n < h; n++) {
    const int j = up ? h - 1 - n : n; const f32 *restrict Z = z + j * w; f32 *restrict O = out + j * w; const f32 sn = s * n; const int i0 = V(sn); const f32 f = sn - i0, e = 1 - f;
    for (int l = i0; l <= i0 + w; l++) {
      if (l >= a0 && l <= a1) { l = a1; continue; }
      f32 v = -1e4f; if (pz) { const f32 x = mx(0, mn(w - 1, l - sn)), a = px + x * q, b = py + j * q; v = at(pf, pw, ph, a, b); const f32 d = Z[(int)(x + .5f)] - at(pz, pw, ph, a, b); if (d < 0) v += d; }   // terreno vero piu' basso di quello largo: niente ombra finta al bordo
      L[l - l0] = v;
    }
    a0 = i0; a1 = i0 + w; f32 *restrict M = L + (i0 - l0);
    for (int k = 0; k < w; k++) O[k] = M[k] * e + M[k + 1] * f;
    M[0] = mx(Z[0], M[0]) - dz; for (int k = 1; k < w; k++) M[k] = mx(Z[k - 1] * f + Z[k] * e, M[k]) - dz; M[w] = mx(Z[w - 1], M[w]) - dz;
    if (con) somma(Z, O, w, j);
  }
}

// alla fine: luce diffusa e riflessa (tabelle per cella di nuvole e fascia di quota da 50 m), e uscita a 2 byte per punto: energia / scala, ore x 10
__attribute__((export_name("chiudi"))) void chiudi(const f32 *z, int w, int h, const f32 *D, const f32 *H, int nb, f32 scala, u8 *out){
  const f32 m = 255 / scala;
  for (int j = 0; j < h; j++) for (int k = 0; k < w; k++) {
    const int i = j * w + k; int b = z[i] / 50; b = b < 0 ? 0 : b > nb - 1 ? nb - 1 : b; f32 d, r;
    if (P.ca) { const int o = (P.ra[j] + P.ca[k]) * nb + b, x = P.da * nb, y = P.db * nb; const f32 u = P.cf[k], v = P.rf[j], p = (1 - u) * (1 - v), q = u * (1 - v), s = (1 - u) * v, t = u * v;
      d = D[o] * p + D[o + x] * q + D[o + y] * s + D[o + x + y] * t; r = H[o] * p + H[o + x] * q + H[o + y] * s + H[o + x + y] * t; } else { d = D[b]; r = H[b]; }
    const f32 e = (P.E[i] + d * (1 + P.nz[i]) * .5f + r * (1 - P.nz[i]) * .5f) * m + .5f, t = P.T[i] * 10 + .5f; u8 *q = out + (k * h + j) * 2; q[0] = e > 255 ? 255 : (int)e; q[1] = (int)t;   // qui righe e colonne sono scambiate
  }
}
