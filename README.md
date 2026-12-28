# Piemonte 3D – pagina della mappa

Questa cartella contiene la pagina (`web/index.html`) dell'app Android *Piemonte 3D*.
All'avvio l'app legge `web/webver.txt`: se il numero è più alto di quello che ha già, scarica la nuova pagina e propone "Ricarica".
Qui non ci sono dati della mappa né foto: solo il codice della pagina.

Per pubblicare una modifica: aggiornare `web/index.html` e aumentare di 1 il numero in `web/webver.txt`.

## Le schede in breve: calcolo → file → pagina

I file del ramo `meteo` sono rifatti ogni ora da `.github/workflows/meteo.yml` (script in `meteo-server/`); quelli di
`territorio/` si calcolano una volta sola e la pagina li legge da `main`. Altimetrica, Pendenze, Esposizione, Aerea,
Sentieri e Nomi usano solo i dati della mappa già nel telefono.

| Scheda | Calcolo | File letti dalla pagina | Cosa mostra |
|---|---|---|---|
| Bosco | `terreno/bosco.py` → `territorio/bosco_app.py` | `territorio/bosco.json`, `bosco.png`, `bosco10/` | tipo e densità del bosco, 50 m (10 m da vicino) |
| Energia solare | nella pagina (worker `soleCalc`); `meteo-server/sole.py` per le nuvole; `territorio/sole_rilievo.py` per le montagne oltre confine | quote della mappa nel telefono; `territorio/sole/rilievo.json`, `rilievo.png`; ramo `meteo`: `sole/indice.json` e `sole/AAAA-MM-GG.png` (oggi e previsione); ramo `storico`: `sole/AAAA-MM-GG.png` (giorni finiti) | energia del sole nel giorno scelto con le nuvole di quel giorno, dal blu al rosso, fino a 5 m |
| Scheda del percorso | nella pagina (nessun calcolo nuovo) | gli stessi file di Valanghe storiche (`v10/`), Topografia valanghifera (`p25/`), Bollettino valanghe, Neve (`ns`, `tv`, `sd`); quote della mappa nel telefono | pannello a lato per un sentiero, una traccia o un percorso disegnato: pendenze ed esposizioni, bollettino e tratti ripidi coincidenti con i suoi problemi, valanghe storiche attraversate, possibili valanghe, neve, cime e rifugi vicini |
| Foto d'inverno | `territorio/inverno.py` (una volta) | `inv/` nei dati della mappa, se c'è; altrimenti ramo `inverno`: `inverno.json`, `overview.jpg`, `o50/`, `go5/` | foto Sentinel-2 invernale al posto di quella estiva |
| Yurta | `territorio/yurta.py` | `territorio/yurta.json` | posti piani 1.850-2.200 m |
| Valanghe storiche | `territorio/valanghe_storico.py` | `territorio/valanghe/valanghe.json`, `v100.png`, `v10/` | perimetri del SIVA di Arpa in 3 classi, scheda al tocco |
| Topografia valanghifera | `territorio/valanghe_potenziali.py` | `territorio/valanghe/potenziali/potenziali.json`, `p100.png`, `p25/` (e la griglia di `valanghe.json`) | stima del terreno da cui possono partire valanghe (viola) e di fin dove arrivano (righe blu), livello al tocco |
| Bollettino valanghe | `meteo-server/valanghe.py` (+ `territorio/valanghe_microzone.py`) | ramo `meteo`: `valanghe/oggi.json`; `territorio/valanghe/microzone.json`, `microzone.png` | bollettino di Arpa Piemonte di oggi e domani per microzona, sul terreno della topografia valanghifera |
| Nuvole previste | `arome.py`, `ecmwf.py` | `b.png`, `c.png` | strati di nubi 3D, nebbia sul terreno |
| Precipitazioni | `arome.py`, `ecmwf.py` + `precip.py` | `p.png` | quantità e tipo lungo il versante |
| Vento previsto | `arome.py`, `ecmwf.py` | `w.png` | 10 m da vicino, 700 hPa da lontano |
| Temperatura | `temp.py` (+ `controllo.py`); previsione `arome.py`, `ecmwf.py` | `temp/meta.json`, `r.png`; `arome/`, `ecmwf/`: `t.png` | adesso a ogni quota; previsione a 12 quote corretta con le stazioni, linea 0 °C = zero termico |
| Vento | `vento.py` | `vento/meta.json`, `v.png`, `q.png` | vento adesso (scie), anemometri al tocco |
| Nuvole adesso | `nuvole.py` (+ strati del modello nella pagina) | `nuvole/meta.json`, `n.png` | in 3D: strati AROME tagliati dove Meteosat vede nubi e alla cima misurata; radiometri al tocco |
| Precipitazioni adesso | `pioggia.py` (+ `comune.py`) | `pioggia/meta.json`, `r.png` | AROME HD dell'ultima ora × fattore dei pluviometri ARPA; tipo dagli strati del modello spostati con la temperatura misurata |
| Neve (riassunto) | `sci.py` | `neve/ns.json`, `ns.png` | tipo di neve in superficie |
| Copertura nevosa | `neve.py` | `neve/meta.json`, `s.png` (+ `rg.png` per la neve bagnata) | cm di neve |
| Neve fresca | `nevefresca.py` (+ `comune.py`) | `neve/hn.json`, `hn.png` | 24/48/72 h |
| Neve ventata | `trasporto.py` | `neve/tv.json`, `tv.png` | accumulo/erosione 72 h |
| Rigelo e croste | `rigelo.py`; `radar.py` solo controllo | `neve/rg.json`, `rg.png`; `radar.json`, `w.png` | asciutta, crosta, bagnata |
| Strati deboli | `rigelo.py` | `neve/sd.json`, `sd.png` | brina, sfaccettati, croste sepolte |

Prodotti ma non mostrati dalla pagina: `neve/tn.png` (tipo della neve caduta in 72 h, per il rischio valanghe) e, in `p.png`,
la quota di neve del modello (terzo riquadro, G). `storico.py` e gli script stessi riempiono l'archivio nel ramo `storico`.
`scarica.py` è lo scaricamento con tentativi usato da tutti gli script (tranne `arome.py`, che scrive i file a pezzi).

Nella pagina le schede meteo e neve usano lo stesso blocco (`layer()`: tasto, primo scaricamento, aggiornamento ogni 10 minuti,
5 per le nuvole) e le stesse funzioni per scaricare e decodificare i PNG (`getJSON`, `getPx`, `dataTex`). Le cinque schede di
dettaglio della neve si accendono solo dalla barra sulla mappa. Lo shader del terreno usa 16 sampler (il sedicesimo dal 17 dic 2026, Valanghe storiche): i telefoni ne accettano 16, non ne restano liberi. Energia solare ha una variante sua (`SOLE`) senza il bosco.

## Meteo (ramo `meteo`)

Il lavoro automatico `.github/workflows/meteo.yml` parte ogni ora (GitHub a volte lo ritarda di 1-2 ore) ed esegue:
- `meteo-server/arome.py`: AROME 0,025° di Météo-France (Licence Ouverte 2.0), oggi e domani ora per ora, più la copertura
  delle nubi basse di AROME HD 0,01° per raffinare le nuvole sotto i 2.500 m;
- `meteo-server/ecmwf.py`: ECMWF IFS 0,1° open data (CC BY 4.0), ogni 3 ore fino a 5 giorni e mezzo.
- `meteo-server/valanghe.py` (dopo `sci.py`): bollettino valanghe, `valanghe/oggi.json` (vedi "Bollettino valanghe" più sotto).

Entrambi calcolano zero termico, inversione e nuvole sul Piemonte montano (griglia UTM 32N di 2,5 km) e pubblicano nel ramo `meteo`
le cartelle `arome/` ed `ecmwf/`:
- `meta.json`: corsa, ore, griglia;
- `a.png`: zero termico/20 m, cima dell'aria sotto 0 °C/20 m, copertura totale %;
- `b.png`: base/20 m, cima/20 m dello strato nuvoloso, nubi alte %;
- `c.png`: copertura % a 12 quote (500-6.000 m), per le nuvole 3D (AROME su griglia 1,25 km).
- `p.png`: precipitazione e tipo ricostruito in 3D (`meteo-server/precip.py`). Dal profilo di temperatura e umidità dei
  livelli di pressione si calcola la temperatura di bulbo umido e, scendendo dall'alto, l'energia di fusione dei fiocchi:
  neve asciutta sopra la quota dove il bulbo umido supera -3 °C, neve umida, mista (fiocchi che fondono), pioggia sotto la quota
  di fusione completa; se al suolo c'è uno strato sotto 0 °C sotto uno strato caldo, pioggia che gela o granuli di ghiaccio.
  Graupel: AROME ha il campo graupel, ECMWF no (si usa la parte convettiva, rovesci). La pagina confronta queste quote con la
  quota vera del terreno, quindi il tipo cambia lungo il versante, e fa cadere fiocchi o gocce del tipo che arriva al suolo in quel punto (non cambiano tipo in aria).
  AROME archivia anche, ogni ora (prime 6 ore di ogni corsa), `storico/graupel/` e `storico/precip_tipo/` nel ramo `storico`.

Ogni ora della previsione è una fascia di righe delle immagini. Si pubblica solo quando c'è una corsa nuova.
Per rifare il calcolo subito: Actions → meteo → Run workflow.
Tempo: ogni script ha il suo limite (`run <minuti> script.py`), ma il calcolo in tutto non supera 80 minuti (il lavoro ne ha 100):
finito il tempo gli script rimasti si saltano con un avviso e si pubblica quello che è pronto; le schede saltate tengono i file dell'ora prima.

## Copertura nevosa, prima "Neve al suolo" (ramo `meteo`, cartella `neve/`)

`meteo-server/neve.py` parte con lo stesso lavoro orario e stima i cm di neve al suolo per quota, esposizione e luogo:
- misure: nivometri automatici ARPA Piemonte (altezza neve ogni 30 minuti);
- dove c'è neve: Sentinel-2 L2A (classe neve della SCL, 20 m, specchio AWS), solo foto successive all'ultima nevicata vista dalle stazioni
  e non più vecchie di 10 giorni; nei boschi (ESA WorldCover) il satellite vede le chiome, quindi lì "senza neve" non vale;
- formula: neve = b × (quota efficace − z0) / 1000 × fattore locale, con quota efficace = quota − 870 m × min(pendenza/20°, 1) × (1 − cos esposizione)/2
  (i versanti sud perdono la neve come se fossero 870 m più in basso: misurato da Sentinel-2 l'11 dic 2026); b e z0 adattati
  alle stazioni a ogni corsa; fattore locale = misura/stima delle stazioni entro ~20 km.
  Poi il satellite: copertura < 20% = niente neve, altrimenti almeno 3 cm per la copertura.

File: `meta.json` (parametri, fattore locale su griglia 2,5 km, stazioni, errore lascia-una-fuori) e `s.png` (copertura neve
satellite 0..200, 255 = non visto, griglia UTM 100 m). La pagina applica la formula a ogni pixel del terreno 3D.
Prova del 14 dic 2026: errore medio 7 cm sulle stazioni (lasciandone fuori una alla volta), contro 12 cm di ICON-2I e 19 cm di ICON-CH1.


## Neve bagnata dal radar (ramo `meteo`, `neve/w.png` e `neve/radar.json`)

`meteo-server/radar.py` usa le immagini radar grezze Sentinel-1 (GRD, bucket AWS `sentinel-s1-l1c`, accesso anonimo):
calibrazione sigma0, geocodifica inversa sul DEM Copernicus GLO-30, maschere di ombra/layover e boschi, e il metodo di
Nagler (rapporto con la mediana dei passaggi d'autunno della stessa orbita, sotto -2 dB = neve bagnata), solo dove l'aria
all'ora del passaggio è sopra -2 °C o lo è stata sopra 0 °C nelle 6 ore prima (277 termometri ARPA, profilo con inversione
+ stazioni vicine, errore medio 1,3-2 °C). Il radar vede attraverso le nuvole ma solo la neve bagnata: quella asciutta è
trasparente. Prima corsa ~25 minuti (riferimenti d'autunno di 5 orbite, conservati con actions/cache), poi ~1 minuto per passaggio nuovo.
Prova 7→13 dic 2026 (vento forte da ovest il 9-11): nessuna differenza radar fra versanti esposti e riparati, quindi il radar
non è usato per la neve ventata.

## Temperatura adesso e archivio delle stazioni (ramo `meteo`, `temp/` e `storico/`)
Dal 14 dic 2026 l'archivio giornaliero delle stazioni (`storico/stazioni/AAAA-MM-GG.json.gz`) contiene anche `vr` (raffica, m/s) e `rad` (radiazione globale, W/m2), oltre a t, hs, vv, dv, ur, p.


Nel pannello il meteo ha un tasto per variabile (temperatura, vento, nuvole, precipitazioni) e una sola barra del tempo: a sinistra **Adesso** (misurato), a destra le **previsioni** (a righe, AROME poi ECMWF). La neve è una sezione a parte.

**Temperatura prevista** (`t.png` di `arome/` ed `ecmwf/`, `arome.temp_levels`): per ogni cella di 2,5 km la temperatura vicino al suolo a 12 quote (250…4.500 m, `meta.t`), aria libera dai livelli di pressione più lo scarto della temperatura a 2 m del modello alla sua quota del suolo (ricavata dalla pressione al suolo), che si attenua allontanandosi da quella quota (700 m). Codifica: 4 riquadri × RGB per passo, (T + 50) × 2,5. La pagina aggiunge la differenza misurato − modello all'ora dei termometri, che si spegne in 12 ore (e-folding): niente salto fra Adesso e le prime ore. Prova del 15 dic 2026 alle 22 (forte inversione): AROME errore medio 2,7 °C, ECMWF 3,4 °C sulle 268 stazioni, prima della correzione.

`meteo-server/temp.py` (ogni ora) legge i termometri ARPA Piemonte dell'ultima ora completa:
- **profilo con la quota**: due rette che si incontrano alla quota di rottura (200–2.900 m), così entra l'inversione termica;
- **differenze locali**: lo scarto di ogni stazione dal profilo, distribuito su una griglia di 2,5 km (pesi su ~20 km).

`temp/meta.json` ha i coefficienti del profilo e le stazioni. `temp/r.png` contiene gli scarti, in decimi di °C + 12,7. La pagina applica la formula a ogni pixel con la sua quota e disegna la linea degli 0 °C. Errore tipico, togliendo una stazione alla volta: circa 1,5 °C. Per confronto, AROME sbaglia di 2,5 °C (14 dic 2026: troppo caldo in pianura, troppo freddo fra 1.200 e 2.500 m).

**Archivio** (ramo `storico`). Cresce con commit normali: ogni ora si caricano solo i file nuovi.
- `temp/AAAA-MM-GG.json` + `temp/AAAA-MM-GG/HH.png` contengono le **temperature ricostruite** di ogni ora (UTC): coefficienti del profilo `[zb, c0, c1, c2, stazioni, errore]` e scarti come in `r.png`. Con il DEM danno la temperatura su ogni versante a qualunque ora passata. Al primo giro si ricostruiscono anche i 7 giorni che ARPA tiene in linea.
- `neve/AAAA-MM-GG/meta.json` contiene la **neve al suolo** del giorno, cioè la formula, il fattore locale e i nivometri, insieme ai passaggi radar (`radar`). Le immagini satellite `neve/s-<data>.png` e radar `neve/w-<data>.png` si salvano solo quando cambiano, e `meta.json` indica quale usare (`s_png`, `w_png`). Viene riscritto al massimo ogni 6 ore e resta l'ultimo.
- `stazioni/AAAA-MM-GG.json.gz` contiene i valori orari grezzi di ogni stazione ARPA (temperatura `t`, neve `hs`, vento `vv`/`dv`, umidità `ur`, pioggia `p`). `stazioni.json` ha nomi, coordinate UTM e quote.

## Vento adesso (ramo `meteo`, `vento/`)

`meteo-server/vento.py` gira ogni ora e prende il vento a 10 m e le raffiche dell'ora attuale da **AROME HD 1,3 km**, usando la corsa più recente nella copia Open-Meteo su AWS S3. Sopra applica la correzione del rilievo di MicroMet (Liston & Elder 2006) sul DEM a 100 m:
- più vento sui versanti esposti al vento e sulle creste convesse (curvatura su 300 m);
- meno vento sottovento e negli avvallamenti;
- direzione deviata lungo il pendio.

Il risultato è in `vento/v.png`, su una griglia di 200 m: R = u·4+128, G = v·4+128 (m/s verso est e verso nord), B = raffica·2. In `vento/meta.json` ci sono le ore e gli anemometri ARPA. La pagina colora per intensità, con le classi del bollettino in km/h, e disegna scie che scorrono col vento.

**Verifica** fatta su 5 ore ventose del 10-11 dic 2026 e su circa 75 anemometri:

| Modello | Errore medio | Direzione entro 45° |
|---|---|---|
| AROME HD | 1,7 m/s | 66 % |
| AROME 2,5 km | 1,7 m/s | 66 % |
| ICON-CH1 | 2,5 m/s | 60 % |
| ICON-2I | 2,4 m/s | 59 % |

La correzione del rilievo migliora un poco le stazioni sopra i 1.500 m. Spalmare gli scarti delle stazioni sui dintorni invece peggiora il risultato, perché il vento misurato è troppo locale: per questo gli anemometri si mostrano al tocco e non si mescolano al modello. I venti termici sotto la scala di AROME HD non ci sono.

**Archivio** (ramo `storico`, `vento/AAAA-MM-GG/HH.png`): ogni 3 ore si salva il campo AROME HD ritagliato sul Piemonte e si ricalcola la mappa a 200 m con il DEM.

## Nuvole adesso (ramo `meteo`, `nuvole/`)

`meteo-server/nuvole.py` gira ogni ora e prende da **Meteosat** (EUMETSAT, EUMETView WMS, gratuito, © EUMETSAT) l'immagine più recente, che esce ogni 15 minuti, di due prodotti:
- la maschera delle nuvole (Cloud Mask);
- la quota della cima (Cloud Top Height).

Il server le restituisce già riproiettate su una griglia UTM di 4 km, circa la dimensione del pixel Meteosat in Piemonte. Le immagini sono colorate, quindi la quota si legge confrontando il colore con la barra della legenda (da 320 a 16.000 m, lineare).

Il satellite vede **la cima delle nubi, non la base**. La pagina usa la cima per tre cose:
- distinguere nubi basse, medie e alte;
- lasciare al sole i versanti più alti della cima (mare di nubi);
- disegnare i cirri, che il satellite conta come nuvola anche quando lasciano passare il sole.

Al tocco la pagina mostra anche il **sole misurato** dal radiometro ARPA più vicino (`radd`, 64 stazioni): radiazione misurata divisa per quella a cielo sereno. In fondo valle d'inverno un valore basso può voler dire ombra.

`nuvole/n.png`: R = 255 nuvola / 1 sereno / 0 senza dato, G = quota della cima / 50 m. L'archivio va nel ramo `storico`, in `nuvole/AAAA-MM-GG/HHMM.png`, circa 2 KB a immagine.
- Riquadri (25 dic): la quota della cima esce a blocchi di 3 x 3 pixel (~9 x 12 km). `ncStep` sfuma la copertura (0,6 pixel da 4 km) e, livello per livello, la quota di pixel che hanno nube lì (1,3 pixel): non fa la media delle altezze. Controllo del 25 dic 07:45 UTC: disegno e satellite discordano su circa 1% dei pixel; i salti netti tra celle vicine passano da 1.106 a 13.
- Ora dell'immagine (25 dic): se l'immagine chiesta non c'è ancora, il WMS risponde con quella prima senza dirlo. `latest` legge l'ora vera dalle GetCapabilities (la più vecchia tra CLM e CTH).
- Velo di cirri (25 dic): attraverso i cirri sottili Meteosat vede anche il suolo e dà una cima troppo bassa (di solito 3-6 km, a volte sotto 3 km: alle 9:30 UTC 270 pixel su 363) o nessuna. `cirrus` lo riconosce dall'immagine MTG "tipo di nube" (rosso = 1,38 µm, riflesso solo dalle nubi alte; verde e blu chiari insieme = nube spessa) e lo scrive nel canale B di `n.png` (1 = no, 255 = sì, 0 = non si sa: senza sole). `ncStep` disegna quel velo in alto; dove B è 0 decide dal modello (nubi alte e niente fino a quella quota). Soglie provate solo sulle immagini del 25 dic alle 8:00, 8:30, 9:00 e 9:30 UTC. Oltre 12.000 m la mappa ha un solo colore: il tocco scrive "oltre 12.000 m".
- La barra scrive l'ora dell'immagine ("SATELLITE DELLE ...") quando le nuvole di Adesso sono accese.
- Controllo con i radiometri ARPA (20-24 dic, ore 11-13 UTC): dove Meteosat dà sereno sole pieno nell'83% dei casi (106), dove dà nube nel 29% (742). "Nube" comprende i veli sottili che lasciano passare il sole.
- Quote lette dai colori: sulla mappa alcuni colori differiscono dalla legenda (1.500-2.300 m e oltre 12.700 m). Con il limite di prima restavano senza quota 908 pixel di nube su 2.032, ora 95.

## Neve fresca 24/48/72 h (sezione Neve, `neve/hn.png` + `neve/hn.json`)

`meteo-server/nevefresca.py` gira ogni ora. Il primo problema è che l'aumento dei nivometri da solo non basta: dall'8 al 14 dic 2026, senza nessuna precipitazione, i sensori ARPA si sono mossi ogni giorno fino a 15-25 cm, per vento, assestamento e rumore.

**Stazioni.** L'altezza neve viene prima smussata con una mediana mobile su 5 ore. Conta la somma delle salite di almeno 3 cm (dal minimo al massimo che segue; sommando ogni piccolo aumento, 72 ore davano il doppio), e un aumento orario conta solo se in quell'ora precipita davvero, cioè se vale almeno una di queste due condizioni, anche nell'ora prima o dopo:
- AROME HD alla stazione segna almeno 0,1 mm;
- un pluviometro ARPA entro 10 km segna almeno 0,2 mm.

Con questo filtro, il 14 dic il massimo in 24 h è 3 cm (Passo del Moro), contro 17 cm senza filtro.

**Mappa a 100 m.** Somma ora per ora la precipitazione di AROME HD moltiplicata per due fattori:
- la quota di neve sul totale, che dipende dalla temperatura di ogni quota rifatta dai termometri: tutta neve sotto -0,5 °C, tutta pioggia sopra +1,5 °C;
- i centimetri per mm d'acqua, dalla densità della neve nuova di Hedstrom & Pomeroy: 67,9 + 51,3·exp(T/2,6) kg/m³.

Poi la mappa viene corretta con le stazioni, usando il rapporto misurato/calcolato distribuito su circa 20 km (`comune.Nevicata`, vedi "Revisione delle schede neve" del 25 dic 2026).

**Archivio.** Le precipitazioni orarie di AROME HD sono nel ramo `storico`, in `precip/AAAA-MM-GG/HH.png` (0,1 mm). Le ore che mancano vengono scaricate dalla copia Open-Meteo su AWS.

Nella pagina è la scheda **Neve fresca** della sezione Neve, con le finestre 24, 48 e 72 ore.

## Neve ventata 72 h (sezione Neve, `neve/tv.png` + `neve/tv.json`)
`meteo-server/trasporto.py` gira ogni ora e rifà il bilancio delle ultime 72 ore a passi di 3 ore, sul DTM a 100 m, come SnowTran-3D in piccolo.
- Vento: AROME HD a 10 m (archivio `storico/vento/`, oppure la copia Open-Meteo su AWS) con la correzione del terreno di MicroMet già usata per lo strato Vento.
- Neve che il vento può sollevare: la neve fresca di ogni passo (come in `nevefresca.py`) e fino a 3 cm di neve vecchia, solo dove la superficie è sciolta. Dal 14 dic 2026 lo stato della superficie viene dal bilancio di energia di `rigelo.py` (che gira prima e lascia lo stato ogni 3 ore in `/tmp/rg_lift.npz`): almeno 0,3 mm fusi dall'ultima nevicata = crosta o bagnata, non si muove; con 2 cm di neve nuova sopra torna sciolta. Così un versante al sole fa crosta anche con l'aria sotto zero e uno in ombra resta sciolto anche con l'aria sopra zero. Dove manca, vale la vecchia regola (aria sopra 0 °C = crosta).
- Soglia del vento a 10 m: 5 m/s (18 km/h) su neve di meno di 24 ore, poi verso Li & Pomeroy (1997) per la neve vecchia asciutta (~8-9 m/s); mai su crosta.
- Trasporto Q = 2,2e-6 (U^4,04 - Ut^4,04) kg/m/s (Pomeroy & Male 1992), medio sulle raffiche: scarto = (raffica − media) / 3 dal campo delle raffiche di AROME HD. In montagna la media dell'ora resta spesso sotto la soglia mentre le raffiche portano via la neve. Niente trasporto nel bosco (carta del bosco, dal 30 % di chiome).
- Dove va la neve: indice di riparo di Winstral (l'angolo più alto verso il terreno entro 300 m sopravento, `riparo()`). Sul terreno esposto (creste, versanti sopravento) il vento si carica in 100 m (`FETCH`, tarato sui nivometri del 21 dic 2026); la neve cade dove il terreno è riparato (sottovento alle creste, conche), prima nei punti più vicini (`porta()`, exp(-d / 200 m)), mai oltre 45-55° di pendenza. È una lastra da 250 kg/m3 e non supera mai la neve tolta.
- `tv.png`: R = accumulo netto cm, G = erosione netta cm, B = ore di trasporto. `tv.json`: versanti caricati sopra 1.800 m per esposizione, anemometri (ore oltre 18 km/h, massimo, raffica, 1 se forse gelato).
- Gli anemometri ARPA non correggono la mappa: anche un solo fattore regionale per passo (misurato / calcolato sopra 1.500 m) peggiorava l'errore lascia-una-fuori (12-14 dic 2026: 2,31 -> 2,36 m/s). Il fattore resta in `tv.json` come controllo.
- Primo episodio vero: 20-21 dic 2026, vedi "Revisione delle schede neve".

## Rigelo e croste (sezione Neve, `neve/rg.png` + `neve/rg.json`)
`meteo-server/rigelo.py` gira ogni ora e ricalcola, ora per ora per gli ultimi 7 giorni sul DTM a 100 m, l'energia che riceve la superficie della neve a 0 °C. Non basta la linea dello zero termico: al sole la neve fonde anche con l'aria sotto zero, e di notte col cielo sereno rigela anche con l'aria sopra zero.
- Aria: temperatura ricostruita dai termometri ARPA (archivio di `temp.py`); umidità mediana delle stazioni sopra 1.000 m; vento AROME HD.
- Sole: posizione del sole, pendenza ed esposizione, ombre delle montagne (orizzonte in 16 direzioni fino a 12 km, in cache) × nuvole e cielo sereno della scheda Energia solare (`sole.py`: Meteosat corretto ora per ora con i radiometri ARPA, cielo sereno secondo la quota). Per i giorni senza quel file: radiometri ARPA entro ~15 km e nubi AROME HD (`storico/nubi_hd/`).
- Albedo: 0,85 sulla neve nuova, cala fino a 0,55 su quella vecchia bagnata (prima 0,75 sempre).
- Onde lunghe: cielo sereno di Brutsaert, più nuvole (AROME HD di notte, radiometri di giorno), parte del terreno col fattore di vista del cielo.
- Energia > 0: la superficie fonde (acqua nello strato superficiale). Energia < 0: l'acqua rigela (crosta, ~1 cm per mm d'acqua, stima grossolana). Un ciclo = fusione di almeno 0,1 mm seguita da rigelo completo.
- `rg.png`: R = cicli in 7 giorni, G = stato (0 senza neve, 1 asciutta: mai fusa in 7 giorni o con almeno 3 cm di neve nuova sopra, 2 crosta, 3 bagnata adesso), B = mm fusi nelle ultime 24 h ×10 se bagnata, cm di crosta ×10 se crosta.
- Confronto col radar Sentinel-1 (12-14 dic 2026, neve sopra 1.500 m): alle 13 UTC del 13 dic il modello dà la superficie in fusione sul 51 % dei punti che il radar vede bagnati e sul 19 % di quelli asciutti, alle 17 UTC 19 % contro 4 %.

## Strati deboli (sezione Neve, `neve/sd.png` + `neve/sd.json`, calcolati da `rigelo.py`)
Dalle stesse ore del rigelo (finestra dalle 00 UTC di 7 giorni fa; lo stato a inizio finestra è letto dall'archivio `storico/strati/AAAA-MM-GG.png`, salvato ogni giorno, così gli strati sepolti restano anche dopo 7 giorni):
- **brina di superficie**: notti serene (nubi < 40 %), calme (vento AROME HD < 3 m/s), con la superficie più fredda dell'aria e vapore che vi si deposita; ~0,3 mm per ora buona, spazzata via oltre 6 m/s, sparisce se la superficie fonde. Temperatura della superficie dal bilancio di energia;
- **cristalli sfaccettati**: ore con gradiente nel manto (0 °C al suolo meno la superficie, diviso l'altezza neve dello strato Neve al suolo) da 0,1 °C/cm (non conta) a 0,2 (ora piena); con almeno 48 ore piene la superficie è "sfaccettata"; un gradiente debole (< 0,05) li arrotonda e la fusione li cancella;
- **croste** di rigelo (sopra);
- **sepolti** quando nevica: ≥2 cm sulla brina, ≥10 cm sugli sfaccettati, ≥5 cm su una crosta. La nevicata è quella di `comune.Nevicata`, uguale per tutte le schede. `storico/strati/versione.txt` dice con quale calcolo sono stati salvati gli strati: quando cambia (`VERS_STRATI`), il giro dopo li rifà dal primo giorno dell'archivio.
- `sd.png`: R = brina in superficie mm ×10, G = brina sepolta mm ×10, B = bit 1 brina in superficie, 2 brina sepolta, 4 superficie sfaccettata, 8 sfaccettati sepolti, 16 crosta sepolta, 32 manto sotto 100 cm, 64 gradiente oltre 0,2 °C/cm. Sono indizi dal modello, non osservazioni.

## Correzioni dopo la revisione delle schede (14 dic 2026, pagina 73)

- `comune.py`: una sola **neve presente** per Rigelo, Neve ventata e Strati deboli (Neve al suolo ≥ 5 cm, oppure ≥ 2 cm di neve fresca in 72 h; prima solo dove il satellite vedeva neve, che lasciava fuori il 31 %) e una sola **nevicata** (`Nevicata`): AROME HD ora per ora corretto con i pluviometri ARPA (somme su 5 ore), fattore archiviato in `storico/precip_fattore/`. *Dal 25 dic 2026 la neve si corregge con i nivometri e i pluviometri valgono solo per la pioggia, vedi "Revisione delle schede neve".*
- `rigelo.py`: al massimo 3 mm d'acqua liquida in superficie (il resto entra nel manto, `acqua_nel_manto_24h_mm_max`); di notte le nuvole vengono da Meteosat (`storico/meteosat_clm/`, come la scheda Nuvole adesso).
- `controllo.py` (gira dentro `temp.py`): **controllo delle stazioni**. Scarta i valori senza senso prima di ogni scheda (fuori scala, sensore fermo, picchi isolati, anemometro gelato, pluviometro bloccato o isolato, radiometro con sole di notte o sopra il cielo sereno); l'archivio grezzo resta com'è. Le temperature sempre lontane dalle vicine vengono solo segnalate (in Piemonte inversioni e fondovalle freddi danno davvero 5-9 °C). Risultato in `storico/controllo/scarti.json` e `AAAA-MM-GG.json`.
- Pagina: neve bagnata in un solo dato (stato "bagnata" del rigelo, con la sua ora; tratteggio in Neve al suolo, colore in Rigelo, radar Sentinel-1 solo come controllo nel tocco); tasti "Nuvole previste" / "Nuvole adesso"; ora dei dati in Neve fresca, Neve ventata e Strati deboli.

## Neve (riassunto per lo sci) e vento a particelle (14 dic 2026, pagina 74)

- `sci.py` (dopo `trasporto.py`): scheda **Neve** = che neve trovi in superficie, messa insieme dalle altre schede della stessa ora (copertura nevosa, neve fresca, rigelo e croste, neve ventata, brina), così non si contraddicono. 11 classi: poca neve, bagnata pesante, trasformata molle, accumulo da vento, polvere, dura erosa, crosta portante (≥ 3 cicli o ≥ 4 mm rigelati), crosta che si rompe, brina, vecchia farinosa (sfaccettata), vecchia compatta. `neve/ns.png`: R classe, G spessore cm, B neve fresca 72 h cm; `neve/ns.json` con l'ora. Il vecchio tasto "Neve al suolo" si chiama ora "Copertura nevosa".
- Vento: al posto delle frecce, scie bianche che scorrono sul terreno col vento di `vento.py`, più veloci e lunghe dove è forte, con velocità sullo schermo che cresce come vento^1,6 per far vedere la differenza (solo attorno alla zona inquadrata; 1.800 scie sul telefono, 3.000 sul PC).

## Nebbia e nubi basse sul terreno (14 dic 2026, pagina 79)
- "Nuvole previste": sotto 1.250 m non ci sono più fogli piatti a quota fissa (a 250-1000 m tagliavano la pianura: riquadri a gradini, bordi, righe). La copertura AROME/ECMWF a 500 e 1000 m è disegnata direttamente sul terreno (uFog/uFD nello shader del terreno), con bordi irregolari e sfumata in salita (500 m fino a 650-900 m, 1000 m fino a 1100-1300 m); più grigia se sopra ci sono altre nubi.
- Gli strati 3D da 1.250 a 7.000 m restano come prima. Patch: patch_nebbia2.py.

## Sezione Neve riordinata (15 dic 2026, pagina 80)
- Nella sezione Neve si vede solo la miniatura "Neve"; toccandola si aprono sotto ("Neve in dettaglio") Copertura nevosa, Neve fresca, Neve ventata, Rigelo e croste e Strati deboli, che restano aperte finché una scheda neve è accesa ("Neve" ha una cornice mentre è accesa una di dettaglio).
- Una sola scheda neve accesa per volta: accendendone una si spegne l'altra (i colori si coprivano).
- Toccando la mappa con "Neve" accesa compare "perché? apri <scheda>": passa alla scheda che spiega quel tipo di neve (bagnata/trasformata/croste → Rigelo e croste, accumulo/dura erosa → Neve ventata, polvere → Neve fresca, brina/vecchia farinosa → Strati deboli, poca neve/vecchia compatta → Copertura nevosa) e mostra subito i dati dello stesso punto; "‹ tipo di neve" riporta indietro.
- Il riquadro del tocco resta dentro lo schermo (le righe lunghe vanno a capo). Patch: patch_neve_sezione.py.
- Barra neve sulla mappa: quando è accesa una scheda neve compare in basso (sopra la barra delle ore, se c'è) una fila Neve | Copertura · Fresca | Ventata · Rigelo · Strati con icone colorate; si cambia scheda senza aprire la tendina, il riquadro del tocco si aggiorna allo stesso punto, sotto c'è la legenda della scheda (con 24/48/72 h per la neve fresca) e l'ora dei dati; la × spegne tutte le schede neve. Patch: patch_barra_neve.py (dopo patch_neve_sezione.py).
- Pagina 84 (richiesta Eli): le cinque schede di dettaglio non si aprono più nella tendina (solo nella barra in basso), × rossa fuori dal riquadro sopra l'angolo destro, legende della barra intere (vanno a capo). Patch: patch_barra_neve2.py.

## Posti per la yurta (Mappe del territorio > Yurta, 15 dic 2026, pagina 85)

`territorio/yurta.py` calcola una volta sola `territorio/yurta.json` (la pagina lo legge da `main`, come la carta del bosco).
Un posto va bene se: quota 1.850-2.200 m; pendenza fino a 3° (DTM 5 m) su almeno un quadrato di 10 x 10 m, dove sta la yurta
di raggio 4 m (50 m²); non nel bosco fitto (chiome >= 55% o sconosciute: sotto le chiome fitte il LiDAR può sbagliare la quota),
il bosco rado va bene; alberi (arbusteti esclusi) entro 150 m; sentiero o pista OSM (non EEA) entro 100 m, raggiungibile
senza passare su pendenze oltre 25°; fuori da acqua, costruito e ghiaccio (ESA WorldCover 2021) e dalle traiettorie delle valanghe
(`terreno/terreno.py`). I laghi "spianati" nel DTM (quota identica al millimetro su >= 20 celle, letta dal WCS della Regione)
sono tolti anche quando WorldCover non li vede (bacini, laghetti).
Punteggio 0-100: 30% quanto è piano, 25% superficie, 20% vicinanza al bosco, 25% vicinanza al sentiero.
Risultato del 15 dic 2026 (carta del bosco con Copertura10): 1.212 posti, 68 ha piani. Nella pagina: pallini colorati per punteggio, da vicino (sotto 6 km) le celle
piane da 5 m, cursori per pendenza media, distanza dal bosco e dal sentiero e superficie minima (in un riquadro fisso sulla mappa,
in basso a destra, visibile finché Yurta è acceso; nel pannello restano legenda e conteggio); tocca un posto per i dettagli.
Rifare il calcolo: `python3 territorio/yurta.py <g5> <uscita di terreno.py con t5/ e bosco/> <cartella con trails/> territorio/yurta.json`.

## Valanghe storiche (Mappe del territorio > Valanghe storiche, 17 dic 2026)

`territorio/valanghe_storico.py` riporta sulla mappa il SIVA (Sistema Informativo Valanghe) di Arpa Piemonte, licenza CC BY 4.0,
scaricato dai servizi `rischi_naturali/SIVA` e `SIVA_catasto` del webgis di Arpa. I perimetri sono in tre classi, tenute separate:
1. **documentata sul terreno o da testimonianze** (layer "Valanghe documentate", acquisizione "Terreno e archivio");
2. **da foto aerea e archivio** (stesso layer, acquisizione "Fotointerpretazione e archivio");
3. **solo da foto aerea** (layer "Valanghe non documentate": senza nome né scheda).

Dal 17 dic 2026 entrano tutte le valanghe documentate del SIVA, non solo il layer "Valanghe documentate":
- i perimetri vengono dal "quadro completo" del catasto (`SIVA_catasto/5`): il layer documentate più 55 siti del modello AFRA
  verificati sul terreno (Valsesia, Valstrona; classe 1). Le copie ripetute dello stesso sito, identiche, si contano una volta;
- l'**Archivio storico topografico valanghe della Provincia di Cuneo** (`SIVA/19`, 145 perimetri, classe 2, con la fonte nella scheda);
- le **segnalazioni storiche non cartografabili** (`SIVA/18`, 170 in Piemonte su 190: le altre sono in Valle Roja e in Liguria; quasi tutte del 1800-1900): senza perimetro, sono un cerchio
  di 50 m sul luogo (classe 1) con data e danni. La Topografia valanghifera non le usa come zone di distacco;
- le **valanghe segnalate** 2018-2026 (`SIVA_catasto/2`) aggiungono agli eventi le descrizioni che mancano negli eventi recenti.

Lo scaricamento confronta il numero di elementi con quello del server di Arpa e riscarica se non torna (il 17 dic una pagina
incompleta aveva lasciato fuori 111 valanghe documentate, 111 schede e 124 eventi).

Il perimetro è il limite massimo noto raggiunto dalla neve, non una singola valanga. Per ogni perimetro lo script misura sul DTM
della Regione (5 m, 50 m dove il 5 m manca): quota massima (distacco) e minima (arresto), dislivello, lunghezza in pianta dal punto
più alto a quello di arresto, area, pendenza ed esposizione medie della zona di distacco (parte alta, ultimo 30% del dislivello,
celle a 28-60°), angolo alfa (atan del dislivello sulla lunghezza in pianta), forma del percorso (canalone, impluvio, pendio
aperto o parete dalla scheda Arpa; senza scheda dal DTM "probabilmente incanalata" se la traiettoria corre in media almeno 2 m
sotto il terreno nel raggio di 75 m: il criterio non distingue il canalone dall'impluvio, confrontato con Arpa vede incanalati
il 78% degli impluvi e il 46% dei pendii aperti).
Confronto con le quote e le pendenze delle schede Arpa (circa 4.000 valanghe documentate): quota di distacco con scarto tipico
13 m (83% entro 50 m), quota di arresto 8 m (91% entro 50 m), pendenza del distacco 2,9° (72% entro 5°), esposizione entro 45°
nell'88% dei casi. Dalla scheda Arpa prende la
frequenza; dal catasto gli eventi con la data e i danni (la tabella ha una riga per tipo di danno: un evento = una data) e la
descrizione degli eventi 2018-2025. I campi a codice della scheda sono decodificati confrontandoli con le schede online di Arpa.

Nella pagina: perimetri colorati per classe con il bordo pieno, sopra qualunque mappa; tocca una valanga per la scheda.
La scheda mostra solo eccezionalità (dalla frequenza di Arpa: frequente, periodica, eccezionale, storica), come è stata
rilevata (misurata sul terreno o da testimonianze, da immagine cioè foto aerea, da carta d'archivio) e l'ultimo evento noto;
quote, pendenza, angolo alfa, forma ed elenco degli eventi stanno in "Dettagli", chiuso (richiesta di Eli, 18 dic 2026).
Lo shader usa un solo sampler in più (16 su 16): un atlante con tutta l'area a 100 m e, da vicino (sotto 15 km), una finestra
di 20 x 20 km a 10 m. Il byte della texture tiene la classe (1-3) e il bordo (+4); i bit da 8 in su restano liberi per le stime.
Rifare il calcolo: `python3 territorio/valanghe_storico.py <cartella dei dati della mappa con g5/ e t50/> <cartella SIVA> territorio/valanghe`
(la cartella SIVA si riempie da sola la prima volta).

## Topografia valanghifera (Mappe del territorio > Topografia valanghifera, 17 dic 2026)

Stima statistica, non sostituisce il bollettino valanghe: dice dove il terreno è *adatto* alle valanghe, non se oggi c'è pericolo.
(Prima si chiamava "Valanghe potenziali": script e file mantengono quel nome.) `territorio/valanghe_potenziali.py` impara dal terreno delle valanghe documentate dal SIVA (vedi sopra) e lo cerca altrove.

**Come funziona, in parole semplici.** La montagna è divisa in celle di 25 m. Per ogni cella lo script guarda il terreno: quota,
pendenza (media, massima, quanta parte è tra 28° e 60°), esposizione, forma del versante (concavo, convesso, canale, cresta),
quanto è in alto rispetto ai dintorni, il vento che porta neve (indice di Winstral), i segni già calcolati da
`terreno/terreno.py` e il bosco della Carta forestale 2016 (`territorio/bosco10`): quota di cella per tipo (sempreverdi, larice
e cembro, latifoglie, arbusteti di ontano verde, alberi fuori carta) e per densità (fitto, rado, molto rado), bosco nei 125 m
attorno e quota rispetto al limite del bosco. Le celle "sì" sono la parte alta delle valanghe documentate (classi 1 e 2); le celle "no" sono
dentro l'area che Arpa e la Provincia di Cuneo hanno davvero controllato e lontane da ogni valanga (fuori dall'area mappata
"nessuna valanga" vuol dire solo "nessuno ha guardato", e lì non si impara niente). Una regressione logistica impara quanto pesa
ogni dato; poi la stima vale solo dove `terreno.py` vede già una possibile zona di distacco (30-60°).
**Distacco** in 3 livelli: probabile / possibile / poco probabile = le soglie che sulle valli di costruzione ritrovano il 60, 80
e 90% delle valanghe. **Arrivo**: da ogni cella di distacco almeno possibile si segue la discesa con la linea dell'energia
(come in `terreno.py`). L'angolo alfa non è più uno solo per tutta la regione: lo suggerisce il terreno del percorso di ogni
cella di distacco (vedi sotto, 18 dic 2026), con tre livelli: frequente (metà delle valanghe vere arriva almeno lì), raro (tre su
quattro), eccezionale (diciannove su venti).

**Arrivo che dipende dal terreno (richiesta di Eli, 18 dic 2026, #60).** Le valanghe vere arrivavano spesso più lontano della
stima: con l'angolo unico (30,6° / 26,6° / 21,9°) l'arrivo frequente ritrovava solo il 72% degli arresti veri, peggio in pendio
aperto (71%) e nelle valanghe corte (59%). Ora c'è un passo in più, `taratura`: per ognuna delle 3.944 valanghe documentate si
cerca l'angolo che, con lo stesso calcolo della linea dell'energia, fa arrivare dal suo distacco vero al suo punto più basso, e
lo si lega al terreno del percorso (modello alfa-beta, come in Norvegia e in Svizzera), sulle valli di costruzione:
alfa = a + b·beta + c·TPI + d·ln(L + 25 m), dove beta è l'angolo dal distacco al punto in cui, scendendo per la linea di massima
pendenza, la pendenza va sotto i 10°; L la lunghezza fino a lì; TPI quanto il percorso sta sotto i dintorni entro 150 m (canale) o
sopra (dosso). Il beta conta più di tutto (alfa ≈ 0,85·beta). I livelli spostano l'angolo dei quantili degli scarti (0 / −2,0 /
−6,1°). Coefficienti e verifica in `<lavoro>/alfa_terreno.json` (e in `potenziali.json`, campo `alfa_terreno`). Sulle valli
tenute fuori l'errore sull'angolo scende da 5,8° a 3,5°. Arrivo, stesse 1.684 valanghe: arresto vero dentro l'arrivo frequente /
raro / eccezionale nell'84 / 92 / 96% dei casi (prima 72 / 88 / 95%), con il 48,6 / 53,3 / 58,3% del terreno fuori dai perimetri
(prima 43,7 / 50,3 / 55,9%). Arrivo frequente per forma: canalone 88% (prima 84%), impluvio 86% (77%), pendio aperto 80% (71%);
valanghe sotto i 500 m 68% (59%). A parità di terreno segnato il guadagno è piccolo (con l'angolo unico, per
segnare il 48,6% si ritroverebbe circa l'84%); il cambio vero è che le linee si allungano dove il terreno lascia correre la
valanga (beta basso, percorsi lunghi e incanalati) e restano corte sui pendii che finiscono subito in piano. Provata anche la
variante con un angolo solo per ogni zona di distacco (dalla sua cella più alta): 79 / 87 / 94% con il 45,9 / 50,0 / 56,4%, non
tenuta.

**Ricalcolo con tutte le valanghe documentate (17 dic 2026, sera, #54).** Rifatto con le valanghe storiche complete (le 111
che mancavano, i 55 siti AFRA e i 145 perimetri dell'archivio di Cuneo; le segnalazioni senza perimetro non sono etichette).
Sulle stesse 5 valli tenute fuori, ora 1.676 valanghe:

| metodo | valanghe ritrovate | terreno di montagna segnato | AUC |
|---|---|---|---|
| regola fissa 30-60° | 89% | 55,4% | 0,656 |
| solo pendenza (logistica) | 81% | 43,7% | 0,671 |
| **terreno + bosco (scelto)** | **80%** | **24,1%** | **0,884** |
| + rugosità / WorldCover / Sentinel-2 / tutto il suolo | 80-81% | 23,8-24,0% | 0,884 |

A parità di terreno con la regola fissa (55,4%) il modello ritrova il 96% contro l'89%. Per valle: Ossola 89%, Valle di Susa
79%, Valle di Viù 79%, Valsesia 77%, Valle Gesso 77%. Il terreno segnato sale (20,8% → 24,1%) perché la soglia ritrova l'80%
delle valanghe delle valli di costruzione, che ora sono più numerose e più varie. Arrivo (1.684 valanghe): arresto vero dentro
l'arrivo frequente / raro / eccezionale nel 72 / 88 / 95% dei casi, con il 43,7 / 50,3 / 55,9% del terreno fuori dai perimetri.
Cosa conta: quota 0,18, posizione sul versante 0,15, forma 0,05, pendenza 0,02. Il suolo continua a non aiutare.
I numeri qui sotto sono della prima versione (4.096 valanghe documentate).

**Verifica onesta, a valli intere.** Il modello è costruito senza 5 valli (Ossola, Valsesia, Valle di Susa, Valle Gesso, Valle di Viù;
la Val Maira resta tra quelle di costruzione) e provato solo lì, su 1.447 valanghe che non ha mai visto. Una valanga è "ritrovata"
se almeno metà della sua zona di distacco è segnata.

| metodo | valanghe ritrovate | terreno di montagna segnato |
|---|---|---|
| regola fissa 30-60° | 90% | 56% |
| solo pendenza (logistica) | 79% | 42% |
| **logistica su tutti i dati, bosco della carta compreso, + filtro 30-60° (scelto)** | **79%** | **21%** |
| gradient boosting (alberi) | uguale alla logistica a parità di terreno, ma la soglia scelta in costruzione non tiene sulle valli nuove | |

A parità di terreno segnato (22%, modello senza la carta del bosco) la regola fissa ritrova il 70%, la sola pendenza il 39%, la
logistica l'80%. Per valle (modello scelto): Ossola 86%, Valle di Viù 86%, Valle di Susa 79%, Valsesia 74%, Valle Gesso 74%.
Arrivo, stesse valli (1.453 valanghe): il punto di arresto vero è dentro l'arrivo frequente nel 70% dei casi, raro 87%,
eccezionale 95%; in cambio l'arrivo copre il 40/46/51% del terreno fuori dai perimetri noti (molti fondovalle sono raggiunti
"in teoria": la linea dell'energia non conosce le opere di difesa).
Cosa conta di più (perdita di AUC mescolando un gruppo di dati, valli tenute fuori): quota 0,19 (le valanghe partono soprattutto
tra 2.000 e 2.400 m), posizione sul versante 0,14, forma 0,05, pendenza fine 0,02; bosco, esposizione e vento quasi niente, a
parità del resto. **Il bosco della carta (tipo e densità)** è nel modello ma cambia poco: 79% di valanghe ritrovate con il 20,8%
di terreno, contro 80% con il 21,8% senza. I pesi hanno il verso giusto (bosco fitto sempreverde attorno: meno probabile;
arbusteti di ontano verde attorno: più probabile; conta soprattutto la quota rispetto al limite del bosco), ma le zone di
distacco sono quasi tutte sopra il bosco e la quota lo dice già. **Freno del bosco sull'arrivo** (la linea dell'energia scende
di più nel bosco fitto, pieno nei sempreverdi, meno in latifoglie e larice, niente negli arbusteti), provato e tenuto a zero:
con il freno più leggero l'arrivo frequente ritrova il 66% degli arresti veri invece del 70% e risparmia solo l'1,7% di terreno,
peggio che cambiare l'angolo alfa; le valanghe documentate attraversano spesso il bosco della carta (i corridoi delle valanghe
grandi). Lo script lo lascia regolabile (`FRENO=frequente,raro,eccezionale`).
Senza la quota servirebbe segnare il 31% del terreno per ritrovare lo stesso 79%.
**Tipo di suolo (richiesta di Eli, 17 dic 2026), provato e non tenuto.** Tre aggiunte al modello di distacco, provate una alla volta
sulle stesse 5 valli tenute fuori: (1) rugosità dal DTM 5 m (deviazione standard del residuo dopo un filtro di 15 e 25 m,
VRM su 3x3 e 5x5 celle); (2) prato, roccia, ghiacciaio e arbusti da ESA WorldCover 2021 (10 m; la Carta forestale del Piemonte
ha solo le classi del bosco, il suo WMS non ha prati né rocce); (3) verde estivo da Sentinel-2 (mediana dell'NDVI delle 12
scene meno nuvolose di luglio-agosto 2023 e 2024, senza nuvole, ombre e neve; quota di cella verde e quota nuda).

| modello di distacco | valanghe ritrovate | terreno segnato | AUC |
|---|---|---|---|
| **terreno + bosco (scelto)** | **78,9%** | **20,8%** | **0,880** |
| + rugosità | 78,4% | 20,6% | 0,880 |
| + copertura WorldCover | 78,3% | 20,7% | 0,880 |
| + verde Sentinel-2 | 78,9% | 20,8% | 0,880 |
| + tutto il suolo | 78,4% | 20,6% | 0,879 |

Perdita di AUC mescolando il gruppo: rugosità 0,000, WorldCover 0,004, Sentinel-2 −0,005, tutto il suolo −0,003. Le
differenze stanno dentro un punto in totale e dentro 3 punti per valle, in tutti e due i versi (a parità di terreno tutte
le varianti ritrovano il 79%): il suolo non aiuta (la pendenza fine e la quota dicono già dove
c'è roccia o prato) e resta fuori dal modello. Lo script tiene i comandi `suolo` e `verde` e le varianti in `verifica` per rifare
la prova.
**Bordo dei blocchi dell'arrivo**: la linea dell'energia si calcola su blocchi da 10 km con 2,5 km di margine (prima 1 km). Righe
blu diverse ai due lati di un confine di blocco: 19,0% (prima 19,9%), contro 17,4% tra colonne vicine dentro i blocchi; con 5 km
di margine il risultato è identico a 2,5 km. Il resto della differenza viene dalla stima di distacco, fatta a blocchi.
**Provati e scartati**: nomi dei luoghi (toponimi "valanga", "lavina": in OSM troppo pochi), copertura del suolo ESA WorldCover
come regola fissa (gli arbusteti di ontano verde, segno classico di valanghe frequenti, non si distinguono: 0,03% del terreno), clima della neve
per blocco da CERRA (scelto con Eli di stimare solo la topografia valanghifera; il clima serve al giorno per giorno, parte 3).

Nella pagina: viola sfumato (più carico = più probabile) e righe blu dove arrivano, senza bordo, sotto
le valanghe storiche che restano a colori pieni con il bordo. Nessun sampler in più: stesso atlante delle storiche, livello di
distacco nei bit 8-16 e di arrivo nei bit 32-128 del byte. All'accensione le righe blu mostrano solo l'arrivo frequente;
la casella "mostra anche l'arrivo raro ed eccezionale (caso peggiore)" nella legenda aggiunge gli altri due (più fitte = più
frequenti; uniform `uVpA`). Al tocco: livelli (l'arrivo solo se mostrato) e l'avviso fisso.
Rifare il calcolo (servono g5/ della mappa, t5/ e sx/ di `terreno.py`, la cartella SIVA e una cartella di lavoro), in quest'ordine:
`celle`, `bosco`, `verifica`, `arrivo`, `mappa` (vedi l'intestazione dello script); circa un'ora su 4 core. Solo per le prove:
`suolo`, `verde scarica` / `verde celle` (prima di `verifica`, aggiungono le colonne del suolo) e `confini` (dopo `arrivo`).

## Scheda Valanghe (Neve > Valanghe, 17 dic 2026)

Nella tendina c'è un solo tasto, **Valanghe**, accanto a Neve (dal 25 dic 2026; prima era in "Mappe del territorio"). Accende una barra sulla mappa (come quella della neve) con quattro opzioni:
**Bollettino** (accesa all'apertura), **Valanghe storiche**, **Possibili valanghe** (la Topografia valanghifera: script e file
mantengono il nome `potenziali`) e **Quantificazione del rischio** (per ora vuota). Le prime tre si accendono e si spengono una
per una; sotto le opzioni ci sono legende e note di quelle accese; la × spegne tutto. La barra sale sopra la barra della neve e
quella del meteo quando sono aperte.

## Bollettino valanghe (Neve > Valanghe > Bollettino, 17 dic 2026)

Il bollettino del giorno, disegnato solo sul terreno da cui possono partire valanghe (distacco della topografia valanghifera)
e, a righe, dove arrivano: arrivo frequente con grado 1-2, anche raro con grado 3, anche eccezionale con grado 4 o più.
Nessun sampler in più: la carta delle 14 microzone del bollettino (400 m, `territorio/valanghe/microzone.png`) sta nell'angolo
libero dell'atlante delle valanghe `uVA`; il giorno scelto va in `uVB[15]` (grado sotto e sopra, quota limite) e `uVP[15]`
(fino a 4 problemi per microzona, uno per numero: esposizioni + 256·quota bassa/100 + 16384·quota alta/100).

`meteo-server/valanghe.py`, ogni ora nel lavoro `meteo`, scrive `valanghe/oggi.json` (solo se cambia; se non trova nessun
bollettino lascia il file com'era): il bollettino di Arpa Piemonte sulla piattaforma AINEVA (CAAML v6, CC BY 4.0,
`bollettini.aineva.it/albina_files/<giorno>/<giorno>_IT-21_it_CAAMLv6.json`), di oggi e di domani quando esce (verso le 17).
Per microzona: grado sotto e sopra la quota limite e problemi valanghivi con esposizioni e quote. Nella pagina: colori EAWS
del grado alla quota del punto, pieni dove esposizione e quota sono quelle di un problema, più tenui altrove; al tocco
microzona, grado e problemi.

Le microzone (`microzone.png` e `.json`) si rifanno con `python3 territorio/valanghe_microzone.py <lavoro>` solo se cambiano
le microzone EAWS o la griglia 100 m di `valanghe.json` (la carta deve coprire la stessa area).

La "Previsione meteo valanghe" (un grado atteso dal meteo previsto, regressione sui giorni con valanghe del SIVA e sul meteo
CERRA 1985-2020) è rimandata, su richiesta di Eli: script `territorio/valanghe_giorni.py` e `meteo-server/valanghe_modello.json`
sono nel ramo `riccardo/valanghe-modello-meteo`.

## Tracce GPX per sport (Sentieri > Tracce GPX, 17 dic 2026)

Tocca **Tracce GPX** nel gruppo Sentieri della tendina: sotto compaiono 8 sotto-schede (Scialpinismo, Sci ripido, Ciaspole,
Alpinismo, Vie ferrate, MTB, Escursionismo, Sci di fondo). Ogni sport acceso disegna le sue tracce sulla mappa con un colore;
toccando una traccia si apre il profilo altimetrico con nome, difficoltà, lunghezza, salita e il link alla scheda d'origine.

**Fonti.** camptocamp.org (licenza CC BY-SA), percorsi segnati di OpenStreetMap (ODbL: scialpinismo, ciaspole, ferrate, MTB,
fondo; i sentieri escursionistici OSM restano nella scheda Sentieri) e Gulliver.it. Le tracce Gulliver non hanno una licenza
libera: **non sono nel repository**. Esiste una copia locale completa, `tracce/tracce.json` nella cartella dei dati Piemonte3D
(uso personale, si passa a mano o da Drive): se c'è, la pagina usa quella; altrimenti scarica quella pubblica da `main`.

**Calcolo** (fatto una volta, `territorio/tracce_gpx/`): i dati sono raccolti dal browser (camptocamp con la sua API, OSM con
Overpass, Gulliver dalle schede), perché dal container quei siti non rispondono. Poi:
1. `fai_gpx.py` + `qualita.py` fanno un GPX per itinerario, scartano le tracce con salti GPS oltre 1 km, giri strani (lunghezza
   oltre 3,2 volte l'andata e ritorno), troppo corte, lontane dal punto della scheda o che non arrivano alla quota della cima.
   Tolgono anche i doppioni tra siti diversi: stessa partenza (entro 1 km), stesso punto più alto (entro 300 m) e percorso
   sovrapposto (80%/70% entro 150 m). Resta la traccia che arriva più in alto.
2. `prepara_pagina.py` semplifica le tracce (15 m, 25 m per MTB ed escursionismo), mette le quote del DTM 50 m e scrive
   **un solo file** `territorio/tracce/tracce.json` con tutte le tracce pubbliche (camptocamp + OSM, senza doppioni) e la copia
   locale completa `tracce.json` con anche Gulliver. Toglie i percorsi OSM che stanno per l'80% su una gita camptocamp (e,
   nella copia locale, anche su una gita Gulliver): resta la gita completa.

**File.** `territorio/tracce/tracce.json` (circa 535 kB):
`{"v":2,"t":[[sport, nome, fonte, difficoltà, salita_m, lunghezza_m, link, [[x,y,h, dx,dy,dh, ...], ...]], ...]}`, con sport
`sa sr ci al fe mb es fo`, x e y UTM 32N in metri e h quota in metri. Dopo il primo punto ci sono le differenze. La pagina lo
scarica da `main` (cache di un giorno) la prima volta che si accende uno sport. Le linee usano `thick()` come i sentieri: nessuna texture nello shader del terreno.

**Limite.** Nell'app il link alla scheda non si apre: `shouldOverrideUrlLoading` blocca gli indirizzi esterni. Serve una
modifica Java, che spetta a Eli (vedi Issue #52).

## Scheda SOS (tasto rosso sotto il GPS, 26 dic 2026, Issue #62 idea 1)

Il tasto **SOS** apre a tutto schermo quello che l'operatore del 112 chiede se la posizione automatica del telefono non arriva.
Funziona senza rete.
- **Posizione**: la scheda accende il GPS da sola (alta precisione, nessuna posizione vecchia) e dice in chiaro come sta: verde
  se è recente e precisa; gialla se cerca il segnale o è sui ±20-50 m; rossa se manca, se il permesso è negato, se è più vecchia
  di 2 minuti o peggio di ±50 m. Mentre cerca usa l'ultima posizione del GPS della mappa, se c'è, e lo scrive.
- **Coordinate**: gradi decimali grandi, la stessa cosa scritta come si legge al telefono («quarantaquattro virgola sei sei…»),
  gradi primi secondi, UTM 32T. Quota dal DTM (e quota GPS se il telefono la dà).
- **Vicino a**: cima, colle, lago o rifugio più vicino dei nomi della mappa; località e paese più vicini (paese = località OSM
  importanti), con distanza, direzione e dislivello.
- **Rifugi e bivacchi più vicini**: i 3 più vicini, più il primo con il telefono entro 25 km se nessuno dei 3 ce l'ha.
  File `territorio/rifugi.json` fatto da `python3 territorio/rifugi.py territorio/rifugi.json` (Overpass, OpenStreetMap ODbL,
  `tourism=alpine_hut` e `wilderness_hut` nel Piemonte con un margine oltre confine):
  `{"v":1,"fonte","fatto","r":[[tipo "r"|"b", nome, x, y UTM 32N, quota|null, telefono|""], ...]}`, circa 75 kB.
  La pagina lo scarica 15 s dopo l'avvio, una volta alla settimana, e lo tiene nel telefono (`p3d_rifugi`); se non c'è mai stata
  rete usa i rifugi dei nomi della mappa, senza telefono, e lo dice. Il 26 dic: 1.270 rifugi e bivacchi, 577 con telefono.
- **Radio**: nessuna fonte pubblica dà frequenze dei rifugi piemontesi o del Soccorso Alpino. La scheda indica solo PMR446
  canale 8 sottotono 16 (Rete Radio Montana, non ufficiale) e il Canale E 161,300 MHz (Valle d'Aosta, Svizzera, Alta Savoia;
  in Piemonte non risulta), con questi avvisi.
- **Copia i dati**: copia tutto come testo, da incollare in un messaggio. Si chiude con ✕, «Chiudi» o il tasto indietro.

Tasto 112, SMS di posizione e "trovami" richiedono Java: restano a Eli (Issue #62).

## Foto d'inverno (Aerea > Foto d'inverno, 26 dic 2026)

Non esiste un'ortofoto invernale della Regione: la foto viene dal satellite **Sentinel-2** (Copernicus, 10 m per pixel, libera
con attribuzione «contiene dati Copernicus Sentinel modificati»). `territorio/inverno.py` legge le bande 4-3-2 della scena L2A
(non il TCI, che satura a riflettanza 0,2 e appiattisce la neve) dal catalogo pubblico di Microsoft Planetary Computer
(token anonimo, nessun account) e le ritaglia sugli **stessi riquadri delle foto estive**: `overview.jpg` (stessa misura),
`o50/<f>.jpg` (2048 px, ~10 m) e `go5/<g>.jpg` (1024 px, ~10 m). Le tessere Sentinel-2 del fuso 32 sono già in UTM 32N: nessuna
riproiezione. Giorno principale 31 marzo 2025 (quasi senza nuvole su tutto il Piemonte); nuvole e buchi presi dal 19, 4 e 6
marzo 2025 (maschera SCL); dove non c'è nulla di buono resta la foto estiva. `inverno.json` = `{giorno, date, fonte}`.
Circa 25 minuti: `python3 territorio/inverno.py <cartella Piemonte3D> <uscita> [--date 2025-03-31,...]`.

Nella pagina cambia **solo il file della foto**: l'UV dei riquadri non dipende dalla misura in pixel, quindi la foto
d'inverno si appoggia agli stessi riquadri, nessun sampler in più nello shader (sono già 16) e nessun lavoro a ogni immagine.
`fotoT()` carica la foto della stagione accesa (se quella d'inverno non arriva, resta l'estiva) e la segna con
`userData.inv`; `invSync()`, chiamata dal `lod`, sostituisce una alla volta le foto dell'altra stagione già sullo schermo
(panoramica, riquadri da 50 m, blocchi da 5 m), così il cambio non ricarica le quote. Con la foto d'inverno il tasto Foto HD
non c'è. Si cerca prima `inv/` nella cartella dei dati della mappa e poi il ramo `inverno` del repository su GitHub; scelta
salvata in `p3d_inverno`.

## Vista ripresa, I miei punti e GPX importati (26 dic 2026)

Niente calcolo e niente file nel repository: tutto resta nel telefono (`localStorage` della pagina, come Le mie tracce).

- **Vista ripresa.** Ogni 3 secondi, e quando l'app va in secondo piano, la pagina salva il punto guardato e la posizione della
  camera (`p3d_vista`). Alla riapertura la mappa riparte da lì invece che dalla vista di tutto il Piemonte.
- **I miei punti** (Sentieri > I miei punti). Si tiene premuto il dito sulla mappa (~0,5 s, `ptLong`); toccando uno spillo il riquadro mostra il nome
  e «Elimina» (secondo tocco per conferma). Nella tendina c'è
  anche «Salva la mia posizione» (GPS). Il nome di partenza è «Vicino a …» (il nome OSM più vicino) e si cambia con ✎.
  Sulla mappa sono spilli arancioni con il nome, nascosti dietro le montagne come i nomi; toccando uno spillo il riquadro
  mostra il suo nome. File nel telefono: `p3d_punti` = `[{id, n: nome, X, Y: UTM 32N in metri, q: quota in metri}, ...]`.
- **Importa un file GPX** (Sentieri > Le mie tracce). Tracce e percorsi (`trk`, `rte`) diventano tracce di Le mie tracce
  (profilo, km, salita, discesa; il tempo solo se il GPX ha gli orari), i waypoint (`wpt`) diventano I miei punti. Le quote
  vengono dal DTM, i punti fuori dalla mappa interrompono la linea, punti più vicini di 5 m saltati, al massimo circa 8.000
  punti per traccia (la memoria della pagina è di pochi MB).

- **Disegna un percorso** (Sentieri > Le mie tracce). Ogni tocco sulla mappa mette un punto; fra due punti la linea va dritta e
  prende la quota del DTM ogni 20 m, così km, salita, discesa e profilo sono subito quelli veri. «Togli l'ultimo punto» e «Annulla»;
  «Fine e salva» lo mette fra le tracce con `dis: 1`.
- **Linea a puntini.** I percorsi disegnati (previsti) sono sempre a puntini, quelli registrati o importati continui; il tasto
  «Linea a puntini» mette a puntini tutte le tracce (`p3d_puntini`). Puntini di misura fissa sullo schermo, disegnati dallo shader
  con la distanza lungo la linea (stessa geometria di `thick()`): niente lavoro a ogni immagine e nessuna texture.

**Limite.** Il tasto usa `<input type="file">`: nel browser funziona, nell'app si apre la scelta del file solo se il
`WebChromeClient` dell'app gestisce `onShowFileChooser`. Se nell'app il tasto non fa nulla serve quella modifica Java (spetta a Eli).

## Pulizia delle schede (15 dic 2026)
- Pagina: un solo blocco per scaricare, decodificare, accendere e aggiornare le schede meteo e neve (prima 9 copie quasi uguali);
  una sola ricerca della stazione più vicina per il tocco; tolti i 5 tasti nascosti "Neve in dettaglio", 3 uniform dello shader
  non più letti, la decodifica della "neve del modello" mai mostrata, due funzioni dei sentieri mai chiamate. Rigelo e croste
  scrive l'ora come le altre schede (ora del telefono, prima "+1" fisso). Legende di Altimetrica e Pendenze accanto alle altre
  di "Mappe del territorio". Controllata nel browser headless: tutte le schede danno le stesse immagini e gli stessi valori al tocco.
- Calcolo orario: `scarica.py` al posto di 6 copie della funzione di scaricamento; tolto il trasloco dell'archivio dal ramo
  `meteo` (servito una volta, 14 dic) da `storico.py`; import e variabili inutilizzati.

## Energia solare (Mappe del territorio > Energia solare, 25 dic 2026)

Energia (kWh/m² di terreno, sul piano del versante) che ogni punto riceve dal sole in tutto il giorno scelto, **con le nuvole di quel giorno** (tasto Nuvole
acceso) o a cielo sereno (spento). Il cursore va da 10 giorni fa a 5 giorni avanti; dove le nuvole mancano la barra lo scrive e il valore è a cielo sereno.
Conta altezza del sole, pendenza, esposizione, quota e ombre delle montagne; non conta alberi, case e neve (riflesso del suolo fisso al 20%).

- Si calcola sul telefono in tre worker, due se ha pochi core (`soleCalc`), riquadro per riquadro con le quote della mappa (5 m, 50 m, 250 m), solo a mappa ferma
  e solo mentre la scheda è accesa. Prima i riquadri da 50 m vicini, poi quelli da 5 m; intanto si vede il colore del riquadro più largo.
  I giorni già visti restano in memoria finché c'è posto; le nuvole dei giorni accanto si leggono in anticipo.
- Ombre e somma punto per punto sono in C, `territorio/sole/sole.c`. **Dopo una modifica** si lancia `territorio/sole/compila.sh` (clang e lld), che lo compila in WebAssembly
  e aggiorna la riga `const SOLW` di `index.html`: una versione con SIMD e una senza, per i telefoni che non lo hanno.
- Passi di circa 20 minuti dall'alba al tramonto. `ombra` (in `sole.c`) percorre la griglia allontanandosi dal sole: il tempo non dipende dalla lunghezza
  delle ombre. Le montagne lontane entrano dal bordo: griglia da 50 m fino a 6 km, da 250 m fino a 45 km. Se l'ombra arriva a metà di un passo conta la frazione.
- Oltre confine il DTM della Regione non c'è: `territorio/sole/rilievo.png` (Copernicus GLO-90 a 250 m, `territorio/sole_rilievo.py`). Senza rete quelle montagne mancano.
- Sole diretto e luce diffusa: modello ESRA, torbidità di Linke 2,2 d'inverno e 3,2 d'estate, che cala con la quota. La luce diffusa conta
  l'inclinazione del versante ma non le montagne attorno, quindi in fondo alle valli strette è un po' alta.
- Colori: cambiano scala col giorno. Blu = versante nord a 45°, rosso = la pendenza verso sud che quel giorno prende di più (a 2.000 m). I valori sono sotto la barra.
- Shader: variante `SOLE` (come `STRATI`), una texture per riquadro (R = energia, G = ore di sole x 10). Il codice del bosco lì non c'è, quindi i sampler restano al massimo 16.

Prove del 25 dic 2026. Calcolo contro raggi tracciati punto per punto (900 punti da 5 m, Monviso e alta Val Susa, tre giorni): errore mediano 0,02-0,03 kWh/m²,
ore di sole circa 10 minuti in meno. Contro il giorno migliore dell'8-24 dicembre di 63 radiometri ARPA:
rapporto calcolato / misurato mediano 1,03 sotto i 1.000 m e 0,95 sopra, entro ±15% in 54 su 63. Nelle 15 stazioni dove le montagne tolgono più del 7% il rapporto è 1,01
(senza ombre sarebbe 1,14). Fuori posto la Diga del Chiotas (0,6 contro 1,7): alle coordinate della stazione le montagne coprono il sole fino a mezzogiorno
sia nel DTM della Regione sia in Copernicus, quindi forse la posizione è imprecisa. D'estate non ci sono ancora misure in archivio per un confronto.

Versione in C del 25 dic 2026: stessi valori di quella in JavaScript (differenza massima 0,004 kWh/m² sull'energia d'inverno e d'estate, sereno e con nuvole), un riquadro da 5 m in circa 0,2 s
invece di 0,6-1,9 s nel container. Controllo da capo a fondo, `soleCalc` con i file delle nuvole pubblicati, 15-24 dicembre, 616 giornate di radiometro: misurato in media
1,03 kWh/m², calcolato 0,98, errore medio 0,17 (0,94 a cielo sereno). Questi radiometri correggono anche le nuvole: lontano da una stazione vale l'errore di 0,21 più sotto. Le stazioni che si scostano di più:
Rocca dell'Abisso (-0,6), Sestriere Banchetta (-0,4) e Gran Vaudala (-0,4). I radiometri sono orizzontali: l'energia sui versanti inclinati viene dal modello, senza una misura con cui confrontarla.

## Motore 3D della pagina (terreno)

- Riquadri: panoramica 250 m, 50 m, 5 m (`sync`/`lod`). `cutGrid` (nei worker) divide ogni riquadro in blocchi di 128 celle e calcola l'errore di quota di ogni maglia più larga (2, 4... 32 celle).
- `lodMesh`, prima di ogni immagine: salta i blocchi fuori vista o coperti da un riquadro più fine e per gli altri sceglie la maglia più larga con errore sotto ~1 pixel (`LODQ`). Con Pendenze ed Esposizione le maglie restano più fitte.
- Fessure: ogni blocco ha una "gonna" verso il basso e il riquadro meno dettagliato passa un poco sotto il bordo di quello più fine (`setH`).
- Profondità normale (non logaritmica): `cam.near` segue la distanza dal terreno. Le linee sul terreno si avvicinano un poco alla camera (`PIUVICINO`).
- Risoluzione (`RES`): la tela resta sempre a piena risoluzione. In movimento `drawScene` disegna in un'immagine più piccola (`RT`) e la ingrandisce; `resAuto` regola la misura (da 1,5 a 1) e poi il dettaglio delle maglie (`RES.q`) secondo i tempi veri. Da ferma: una sola immagine a piena risoluzione.
- Shader del terreno: tre varianti (`stratiCheck`): leggera; `NUBI`, leggera con ombra delle nuvole e nebbia al suolo, quando sono accese solo le nuvole; `STRATI`, completa, con le altre schede. Sul telefono la completa costa molto più degli strati di nuvole (misure del 25 dic). `keepQ` le prepara una alla volta quando la mappa è ferma.
- Arrivo dei dettagli: le foto si leggono nei worker insieme alle copie ridotte (mipmap) e passano alla scheda grafica a piccole strisce, anche in movimento (`pumpUploads`). Ogni riquadro nuovo parte dalla foto che copre e sfuma nella sua (`fadeIn`, `SFUMA`; non con una scheda accesa). Da ferma l'immagine piena sfuma sopra quella ridotta (`drawMix`).
- In anticipo: durante lo zoom `lod` chiede i riquadri del punto tra le dita alla distanza a cui si arriverà tra poco; da ferma `preRead` tiene già letti i file vicini (max 70 MB, compressi). Le foto vanno sulla scheda grafica dalla copia più piccola alla più grande: il riquadro compare a metà risoluzione e poi si affina (`nitide`).
- Tempi veri (HMD XR21, prova 5): lettura di una foto ~0,1 s, apertura a 4096 px 0,6-1,2 s, quote da 5 m fino a 1,4 s. Per questo le foto si aprono prima a 2048 px con `ImageDecoder`, il riquadro compare subito sul rilievo da 50 m (`provv`) e riceve quote (`takeOver`) e foto intera (`fullTex`) quando sono pronte. I quarti di riquadro servono solo con le foto HD accese.
- Gesti: un dito tiene il punto toccato sotto il dito (scia a tempo, `flingStep`); due dita: zoom e rotazione attorno al punto tra le dita, oppure inclinazione. Si misurano dall'inizio del gesto, quindi non dipendono da quota, distanza o immagini al secondo. La mappa segue le dita a ogni immagine con un ritardo di ~30 ms (`gestStep`) e si ferma dolcemente. `recenter` riporta il centro della vista sul terreno. `OrbitControls` resta per mouse e touchpad.
- Nuvole 3D (`DECK`): fogli orizzontali ogni 250 m tra 1.250 e 7.000 m. La forma viene da un'immagine di rumore ripetibile, calcolata una volta in `deckNoise` e letta 2 volte per punto. La stessa immagine disegna la nebbia al suolo. In movimento (`deckFew`) se ne disegnano 12, ognuno denso come due; da ferma 24. Oltre 120 km di distanza sono sempre 12.
- Le curve di livello sono a tasto (`#cvOn`), spente di partenza. Ombre del rilievo: `uRel` 0,5.

### Le nuvole (`meteo-server/sole.py`, ogni ora)

- Il file di un giorno dice, ogni ora e ogni 4 km, che parte dell'energia passa (k = energia con le nuvole / energia a cielo sereno) e la quota della cima delle nuvole.
- Giorni finiti: Meteosat (EUMETView, © EUMETSAT), maschera e cima delle nuvole due volte l'ora; quanto sole passa dipende dalla cima (`TRASP`), poi si corregge
  ora per ora con i radiometri ARPA (`correggi`): la differenza fra k misurato e k del satellite si sparge attorno alle stazioni, prima su 40 km e poi su 12 km. L'archivio dei radiometri parte dall'8 dic 2026: i giorni prima hanno solo il satellite.
- Oggi: satellite fino all'ultima immagine, poi previsione. Prossimi 5 giorni: radiazione prevista da ECMWF IFS (copia Open-Meteo su AWS).
- La pagina arriva a 10 giorni fa: ogni giro calcola i giorni che mancano (`INDIETRO`), quindi il primo giro li riempie tutti. I file più vecchi restano nell'archivio.
- Nella pagina (`soleNuv`, `soleCalc`): la luce diretta cala come (k - 0,38 (1 - k))^2,5 (CM SAF), il resto è diffusa. Chi sta sopra la cima delle nuvole ha un k suo (canale B)
  (non per la previsione, che non dà la cima). Con le nuvole le ore di sole contano sopra 120 W/m² di diretta.
- La scala dei colori va dalle zone più coperte alle più serene di quel giorno (la pianura conta in piano): due giorni diversi hanno scale diverse.

Verifica sui radiometri ARPA, 8-24 dic 2026, energia del giorno (kWh/m²): errore medio 0,76 a cielo sereno, 0,30 col solo Meteosat, 0,21 con Meteosat e
radiometri (ogni stazione stimata senza usare sé stessa). Previsione del giorno prima, 18-23 dic: ECMWF 0,30, AROME 0,50 (non usato).
`TRASP` è tarata solo su dicembre: rifare il confronto quando l'archivio ha giorni estivi.

Il 18 dic 2026 (segnalato da Eli il 25) la pianura di Cuneo era una macchia rossa piatta. La schiarita c'era davvero (Cuneo, Fossano e Costigliole 0,8-0,9 kWh/m², Novara quasi zero),
ma fino ad allora i radiometri davano un solo fattore per tutto il giorno, il satellite vedeva sereno anche dopo che il sole era sparito e la scala si fermava a 0,6 kWh/m².
Con la correzione ora per ora, 8-24 dic, togliendo la stazione stessa: errore del giorno 0,214 kWh/m² (prima 0,226, solo satellite 0,30), errore dell'ora 41 W/m² (prima 53, solo satellite 57).
Da capo a fondo, 15-24 dic: errore medio 0,14 kWh/m² (prima 0,17).
Lo stesso giorno attorno al Monviso c'erano macchie rosse a gradini: sopra la cima delle nuvole si dava pieno sole, ma nelle 205 ore di radiometro sopra la cima passa in media il 75% (ci sono altre nuvole più in alto).
Ora vale l'80%, corretto con le stazioni alte: errore di k 0,24 invece di 0,31. Tempi sul telefono di Eli (pagina 106, 25 dic): cambio di giorno 0,6 s su tutta la regione, 1,0-1,5 s da vicino. Se cambia il calcolo dei giorni finiti si alza `VERSIONE` in `sole.py`: i 10 giorni mostrati si rifanno al primo giro.

## Revisione delle schede neve (25-26 dic 2026)

Nata da un caso di Eli: domenica 20 dic 2026, dopo una nevicata nella notte e vento in quota, Neve ventata non segnava niente. Il calcolo di quel giorno
è stato rifatto dall'archivio (`ORA=2026-12-20T18:00 STORICO=<ramo storico> python3 nevefresca.py out --force`, poi `rigelo.py`, `trasporto.py`, `sci.py`;
in `out/neve/` servono `meta.json` e `s.png` di quel giorno). Gli errori erano a catena:

1. **Neve fresca 4-5 volte troppo bassa.** La neve si correggeva con i pluviometri, che sotto zero gelano (misurato / AROME HD: 2-9 % sotto 0 °C) e che
   ARPA pubblica una volta l'ora ma con la pioggia di **10 minuti** ("Livello pioggia sui 10 minuti"), letta come se fosse di un'ora. Ora la neve si corregge con la salita dei
   nivometri in 24 ore e la pioggia con i pluviometri × 6, solo sopra +1 °C (`comune.Nevicata`). 48 nivometri, 20 dic alle 18 UTC, mediane: 24 h misurati 13 cm, prima 2, ora 14;
   72 h misurati 32, prima 6, ora 34. Togliendo la stazione stessa, notte 19-20 dic: errore medio 10,4 -> 7,7 cm. Lo stesso × 6 vale per Precipitazioni adesso.
2. **Crosta anche sotto la neve nuova.** La superficie tornava sciolta solo con 1 cm di neve in una sola ora, e lo stato "crosta" restava per 7 giorni qualunque cosa cadesse sopra:
   con 15 cm di neve nuova la scheda Neve diceva "crosta" sull'80 % della neve sopra 1.500 m.
3. **Neve ventata: accumuli 10 volte troppo bassi** anche con la neve giusta (vedi la sezione sopra): ora indice di riparo, raffiche, bosco.
4. **Strati deboli:** ogni ora con gradiente oltre 0,1 °C/cm contava per intero e la fusione non cancellava gli sfaccettati: il 25 dic risultava "sfaccettato" il 93 % della neve, anche quella bagnata.
5. **Rigelo:** usava ancora le nubi di AROME; ora le nuvole corrette di Energia solare, il cielo sereno secondo la quota, l'albedo che invecchia e l'ombra del bosco.
6. **Controllo stazioni:** un nivometro (Niquidetto) ha segnato 180 cm per 7 ore con 25 cm a terra; ora valori così sono scartati, anche in Copertura nevosa.

7. **Anemometri gelati:** durante la nevicata del 18-20 dic i più alti si sono coperti di brina (Capanna Margherita 0 km/h, Rocca dell'Abisso raffica massima 20 km/h con 77-94 km/h
   a Limone, Malanotte e Colle della Lombarda). Non correggevano la mappa, ma il riquadro del tocco li citava come prova che non c'era vento. Ora `gelati` in `trasporto.py` li segna.

Prima e dopo, territorio vicino alle stazioni ARPA:

| | prima | dopo |
|---|---|---|
| 20 dic, versanti caricati (almeno 5 cm), sopra 2.300 m | 0 % ovunque | N 11 %, NE 12 %, NO 7 %, E 7 %, S e SO 0,2 % |
| 20 dic, neve sopra 1.500 m con superficie asciutta / crosta | 18 % / 82 % | 92 % / 8 % |
| 20 dic, scheda Neve sopra 1.500 m: polvere | 17 % | 85 % |
| 25 dic (vento da nord, fino a 8-12 °C a 1.500-2.000 m), versanti caricati sopra 1.800 m | - | SE 5 %, S 4 %, E 3 %, SO 2 % |
| 21 dic, versanti caricati sopra 2.300 m | meno di 0,3 % | N 7 %, NE 10 %, E 8 %, NO 3 % |

Il 21 dic i nivometri esposti hanno perso neve senza fusione (Vaccarone 37 cm, Lago Dietro La Torre 23, Passo del Moro 18, Gastaldi 13,5): lì il calcolo dà erosione fino a 41, 11, 9 e 26 cm.
Il verso è giusto, ma le quantità restano incerte.

Confronto con dati non usati nel calcolo:

- **Bollettini valanghe AINEVA/Arpa.** Il 20 dic parlano di neve rimaneggiata dal vento da sud, neve ventata sopra 2.100-2.600 m su O, NO, N, NE, E e SE (non su S e SO) e neve fresca
  spesso sopra una crosta dura: le esposizioni calcolate sono le stesse (S e SO 0,2 %). Nelle zone del nord danno 50-70 cm in tre giorni sopra 1.500 m; la mappa
  (Pennine e Lepontine, 1.500-3.000 m) ha mediana 36 cm e un quarto delle celle oltre 63 (prima 6 e 11). Il 25 dic, con vento da nord, il calcolo carica soprattutto SE, S ed E, il bollettino (che conta anche gli accumuli
  più vecchi di 72 ore) da NO a SE: l'accordo è solo parziale.
- **Pioggia giornaliera ufficiale ARPA** (`utility.arpa.piemonte.it/meteoidro/dati_giornalieri_meteo/`), 16-20 dic, 393 giornate di pluviometro con almeno 5 mm: misurato / somma dei nostri
  valori orari = 6,1; con il × 6 l'errore medio scende da 13,1 a 2,4 mm.

Dati ancora da raccogliere: stazioni svizzere SLF IMIS (`measurement-api.slf.ch`, 38 nivometri vicini al confine, solo le ultime 24 ore, quindi da archiviare ogni ora) e stazioni della Valle d'Aosta.
I dati nivologici giornalieri di ARPA si fermano al 30 giugno 2026.

Provato e scartato: vento AROME HD a 100 m al posto di quello a 10 m sulle creste (15 anemometri sopra 1.800 m, 18-25 dic: errore 2,1 -> 2,9 m/s). Le raffiche a 10 m
sono il dato del modello che segue meglio gli anemometri (correlazione 0,61 contro 0,35 del vento medio).
Limiti: la taratura del trasporto viene da un solo episodio; il vento è quello di AROME HD a passi di 3 ore; un nivometro misura un punto, la mappa 100 m.
Per controllare i prossimi episodi `valanghe.py` salva ogni bollettino in `storico/bollettino/AAAA-MM-GG.json` (problemi "neve ventata", "strati deboli", "neve bagnata").

## Scheda del percorso (Sentieri, 28 dic 2026, #98)

Sotto il profilo di un sentiero, di una traccia (registrata, importata, disegnata) o di una traccia GPX per sport, il tasto
«Scheda del percorso» apre un pannello a lato. Il percorso viene diviso in campioni ogni ~20 m e per ognuno la pagina legge:

- **pendenza ed esposizione** dalle quote della mappa nel telefono (gradiente su ±5 m, sempre dentro lo stesso riquadro del terreno;
  se il riquadro caricato è poco dettagliato la scheda lo dice);
- **valanghe storiche** dai riquadri `v10/` (10 m) toccati dal percorso, altrimenti da `v100.png`; **possibili valanghe** da `p25/`;
- **bollettino**: microzona e grado alla quota del campione; un campione è un *tratto ripido coincidente* se la pendenza è
  almeno 30° e la sua esposizione e la sua quota sono quelle di un problema del bollettino (esclusi «nessun problema evidente» e
  «situazione favorevole»); i campioni a meno di 60 m l'uno dall'altro formano un tratto;
- **neve** da `ns`, `tv`, `sd` della cartella `neve/` del ramo `meteo` (stesse soglie delle schede: accumulo e erosione ≥ 2 cm);
- bosco, temperatura e vento solo se quelle schede sono già state aperte (dati già in memoria).

Salita e discesa con una soglia di 5 m, tempo a piedi con la regola DIN 33466. La scheda non scarica file nuovi: usa gli stessi
indirizzi delle altre schede (quindi la stessa cache) e nessuna texture dello shader.
