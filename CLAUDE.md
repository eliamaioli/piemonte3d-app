# Regole per chi lavora su questo repository (persone e Claude)

Questo file lo leggono in automatico le sessioni di Claude di tutti quelli che lavorano qui.
Scrivi sempre in italiano: messaggi di commit, titoli e testo delle PR, commenti nel codice e risposte.
Una guida più breve per le persone è in `CONTRIBUTING.md`.

## Com'è fatto il progetto

- `web/index.html` è tutta la pagina della mappa 3D (WebGL, un solo file grande). L'app Android *Piemonte 3D* la carica.
- `web/webver.txt` è un numero intero (la "pagina"). All'avvio l'app lo scarica da `raw.githubusercontent.com/.../main/web/webver.txt`:
  se è più alto di quello che ha già, scarica la nuova `index.html` e propone "Ricarica". Quindi **ogni commit su `main` che cambia
  `webver.txt` arriva subito sui telefoni**.
- `meteo-server/`: script Python lanciati ogni ora da `.github/workflows/meteo.yml`. Scrivono i risultati nel ramo `meteo`
  (e l'archivio nel ramo `storico`). Un push su `main` che tocca `meteo-server/` o il workflow fa ripartire il calcolo con `--force`.
- `terreno/` e `territorio/`: calcoli fatti una volta (bosco, yurta); la pagina legge i file di `territorio/` da `main`.
- `README.md`: per ogni scheda, quale script la calcola, quali file legge la pagina e cosa mostra. Leggilo prima di toccare una scheda
  e aggiornalo quando cambi la catena calcolo → file → pagina.
- La parte Java dell'app (APK), i dati della mappa (DTM, foto, sentieri) e la chiave di firma **non sono in questo repository**.

## Regole per lavorare in parallelo senza conflitti

1. **Mai commit o push diretti su `main`, `meteo` o `storico`.** Ogni lavoro sta su un ramo suo
   (per esempio `nome/scheda-vento`, oppure il ramo `claude/...` che la sessione ha assegnato) e arriva su `main` solo con una pull request.
   `meteo` e `storico` li scrive solo il workflow automatico.
2. **Una Issue per ogni lavoro, con assegnatario.** Prima di iniziare, controlla le Issue aperte e le PR aperte:
   se qualcuno sta già lavorando sulla stessa scheda o sulla stessa parte di `index.html`, non toccarla e chiedi.
   Scrivi nella Issue quali schede/funzioni pensi di modificare. Nella PR scrivi `Chiude #N`.
3. **`web/webver.txt` non si cambia nelle PR.** Lo alza solo Eli (o il suo Claude, quando Eli chiede di unire una PR),
   subito prima del merge: si aggiorna il ramo da `main`, si mette in `webver.txt` il numero di `main` + 1, si unisce.
   Così due PR non alzano mai lo stesso numero e non vanno in conflitto. Se una PR cambia `webver.txt`, va tolto.
4. **PR piccole e unite presto.** Un argomento per PR. Prima di aprirla (e prima di chiedere il merge) aggiorna il ramo da `main`
   (`git fetch origin main && git merge origin/main`) e risolvi i conflitti sul tuo ramo. Non fare force-push su rami di altri.
5. **`index.html` è un file solo e grande: modifiche chirurgiche.** Non riformattare, non riordinare, non rinominare cose che
   non servono al tuo lavoro: ogni riga spostata è un conflitto in più per l'altro. Una nuova scheda usa gli helper comuni
   già presenti (`layer()`, `getJSON`, `getPx`, `dataTex`, `snowLoad`, `nearest`...) invece di copiarne di nuovi.
6. **Java, APK e chiave di firma restano a Eli.** Solo Eli costruisce e distribuisce l'APK. Gli altri cambiano solo la pagina
   e gli script. Se un lavoro ha bisogno di una modifica Java, scrivilo nella Issue e fermati lì.
7. **Il merge lo fa Eli.** Nessuno unisce le PR di altri, e un Claude non unisce nulla se una persona non glielo chiede.

## Cose da sapere prima di cambiare la pagina

- **Il telefono accetta al massimo 16 sampler** nello shader del terreno (Adreno). Il PC e il browser headless ne accettano 32,
  quindi lì l'errore non si vede ma sul telefono la mappa sparisce. Dal 17 dic 2026 lo shader ne usa 16 (tutti: l'ultimo è l'atlante delle valanghe `uVA`): prima di aggiungere una texture
  contali (`getActiveUniform` dopo `linkProgram`) e, se serve, unisci le texture in un atlante come `uMT`.
- La fluidità sul telefono è la priorità: niente lavoro pesante a ogni frame.
- Prova sempre la modifica in un browser (anche headless con Playwright) prima di aprire la PR, e metti nella PR
  una o due schermate e cosa hai provato. Per provare la pagina con la mappa servono i dati della mappa
  (cartella `Piemonte3D` che Eli condivide su Drive) serviti da un server locale insieme a `web/index.html`.
- I file del ramo `meteo` si possono usare in locale con `git archive origin/meteo` invece di scaricarli ogni volta.
