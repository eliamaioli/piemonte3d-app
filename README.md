# Piemonte 3D – pagina della mappa

Questa cartella contiene la pagina (`web/index.html`) dell'app Android *Piemonte 3D*.
All'avvio l'app legge `web/webver.txt`: se il numero è più alto di quello che ha già, scarica la nuova pagina e propone "Ricarica".
Qui non ci sono dati della mappa né foto: solo il codice della pagina.

Per pubblicare una modifica: aggiornare `web/index.html` e aumentare di 1 il numero in `web/webver.txt`.

## Meteo (ramo `meteo`)

Ogni ora il lavoro automatico `.github/workflows/meteo.yml` esegue:
- `meteo-server/arome.py`: AROME 0,025° di Météo-France (Licence Ouverte 2.0), oggi e domani, ora per ora;
- `meteo-server/ecmwf.py`: ECMWF IFS 0,1° open data (CC BY 4.0), ogni 3 ore fino a 5 giorni e mezzo.

Entrambi calcolano zero termico, inversione e nuvole su una griglia UTM 32N di 2,5 km sul Piemonte montano
e pubblicano nel ramo `meteo` le cartelle `arome/` ed `ecmwf/` (`meta.json`, `a.png`, `b.png`), che la pagina legge.
Si pubblica solo quando c'è una corsa nuova. Per rifare il calcolo subito: Actions → meteo → Run workflow.
