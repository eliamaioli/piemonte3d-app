# Piemonte 3D – pagina della mappa

Questa cartella contiene la pagina (`web/index.html`) dell'app Android *Piemonte 3D*.
All'avvio l'app legge `web/webver.txt`: se il numero è più alto di quello che ha già, scarica la nuova pagina e propone "Ricarica".
Qui non ci sono dati della mappa né foto: solo il codice della pagina.

Per pubblicare una modifica: aggiornare `web/index.html` e aumentare di 1 il numero in `web/webver.txt`.

## Meteo (ramo `meteo`)

Il lavoro automatico `.github/workflows/meteo.yml` parte ogni ora (GitHub a volte lo ritarda di 1-2 ore) ed esegue:
- `meteo-server/arome.py`: AROME 0,025° di Météo-France (Licence Ouverte 2.0), oggi e domani ora per ora, più la copertura
  delle nubi basse di AROME HD 0,01° per raffinare le nuvole sotto i 2.500 m;
- `meteo-server/ecmwf.py`: ECMWF IFS 0,1° open data (CC BY 4.0), ogni 3 ore fino a 5 giorni e mezzo.

Entrambi calcolano zero termico, inversione e nuvole sul Piemonte montano (griglia UTM 32N di 2,5 km) e pubblicano nel ramo `meteo`
le cartelle `arome/` ed `ecmwf/`:
- `meta.json`: corsa, ore, griglia;
- `a.png`: zero termico/20 m, cima dell'aria sotto 0 °C/20 m, copertura totale %;
- `b.png`: base/20 m, cima/20 m dello strato nuvoloso, nubi alte %;
- `c.png`: copertura % a 12 quote (500-6.000 m), per le nuvole 3D (AROME su griglia 1,25 km).

Ogni ora della previsione è una fascia di righe delle immagini. Si pubblica solo quando c'è una corsa nuova.
Per rifare il calcolo subito: Actions → meteo → Run workflow.

## Neve al suolo (ramo `meteo`, cartella `neve/`)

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

Nel pannello il meteo è diviso in **Previsioni** (zero termico, nuvole) e **Situazione attuale** (temperatura, neve al suolo, neve bagnata).

`meteo-server/temp.py` (ogni ora) legge i termometri ARPA Piemonte dell'ultima ora completa:
- **profilo con la quota**: due rette che si incontrano alla quota di rottura (200–2.900 m), così entra l'inversione termica;
- **differenze locali**: lo scarto di ogni stazione dal profilo, distribuito su una griglia di 2,5 km (pesi su ~20 km).

`temp/meta.json` ha i coefficienti del profilo e le stazioni. `temp/r.png` contiene gli scarti, in decimi di °C + 12,7. La pagina applica la formula a ogni pixel con la sua quota e disegna la linea degli 0 °C. Errore tipico, togliendo una stazione alla volta: circa 1,5 °C. Per confronto, AROME sbaglia di 2,5 °C (14 dic 2026: troppo caldo in pianura, troppo freddo fra 1.200 e 2.500 m).

**Archivio** (ramo `storico`). Cresce con commit normali: ogni ora si caricano solo i file nuovi.
- `temp/AAAA-MM-GG.json` + `temp/AAAA-MM-GG/HH.png` contengono le **temperature ricostruite** di ogni ora (UTC): coefficienti del profilo `[zb, c0, c1, c2, stazioni, errore]` e scarti come in `r.png`. Con il DEM danno la temperatura su ogni versante a qualunque ora passata. Al primo giro si ricostruiscono anche i 7 giorni che ARPA tiene in linea.
- `neve/AAAA-MM-GG/meta.json` contiene la **neve al suolo** del giorno, cioè la formula, il fattore locale e i nivometri, insieme ai passaggi radar (`radar`). Le immagini satellite `neve/s-<data>.png` e radar `neve/w-<data>.png` si salvano solo quando cambiano, e `meta.json` indica quale usare (`s_png`, `w_png`). Viene riscritto al massimo ogni 6 ore e resta l'ultimo.
- `stazioni/AAAA-MM-GG.json.gz` contiene i valori orari grezzi di ogni stazione ARPA (temperatura `t`, neve `hs`, vento `vv`/`dv`, umidità `ur`, pioggia `p`). `stazioni.json` ha nomi, coordinate UTM e quote.
