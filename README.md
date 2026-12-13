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
