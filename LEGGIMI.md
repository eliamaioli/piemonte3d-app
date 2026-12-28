# Ramo `inverno`: foto d'inverno della mappa (solo dati)

Foto satellitari Sentinel-2 del 31 marzo 2025 (nuvole riempite con il 4, 6 e 19 marzo 2025), tagliate sugli stessi
riquadri delle foto estive della mappa: `overview.jpg`, `o50/<f>.jpg` (2048 px, ~10 m), `go5/<g>.jpg` (1024 px, ~10 m).
`inverno.json` dice il giorno e le date usate. La pagina (`web/index.html`, tasto «Foto d'inverno») le legge da qui
quando nei dati della mappa non c'è la cartella `inv/`.

Calcolate con `territorio/inverno.py` del ramo `main`; si rifanno con lo script, non a mano. Niente PR su questo ramo.

Contiene dati Copernicus Sentinel modificati (2025), elaborati da Copernicus/ESA.
