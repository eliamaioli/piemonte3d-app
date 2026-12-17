# Come contribuire a Piemonte 3D

Ciao! Questa è la guida breve per lavorare al progetto insieme a Eli, ognuno con il suo Claude, senza pestarsi i piedi.
Le regole complete (che il tuo Claude legge da solo) sono in `CLAUDE.md`.

## Una volta sola: prepararsi

1. Accetta l'invito come collaboratore del repository che ti arriva da GitHub.
2. Su claude.ai collega il tuo account GitHub (https://claude.ai/connect-github) e apri una sessione di Claude Code
   su `eliamaioli/piemonte3d-app`. Se Claude non vede il repository, avvisa Eli.
3. Chiedi a Eli la cartella dei dati della mappa (Drive) se vuoi provare la pagina in locale con il terreno vero.

## Ogni volta che inizi un lavoro

1. **Guarda le Issue e le PR aperte.** Se qualcuno sta già lavorando sulla stessa scheda, scegli altro o chiedi.
2. **Apri una Issue** (o prendi una esistente) e assegnala a te. Scrivi in due righe cosa vuoi fare e quali schede tocchi.
3. **Lavora su un ramo tuo**, mai su `main`. Se usi Claude, digli: *"lavora sulla Issue #N"*: le regole le trova in `CLAUDE.md`.
4. **Non cambiare `web/webver.txt`.** Lo alza Eli quando unisce la tua PR (è il numero che fa aggiornare l'app sui telefoni).
5. **Apri una pull request piccola**, aggiornata da `main`, con `Chiude #N`, una schermata e cosa hai provato.
6. **Eli la guarda e la unisce.** Se ti chiede modifiche, falle sullo stesso ramo.

## Cosa resta a Eli

- Unire le PR e alzare `webver.txt`.
- La parte Java dell'app, l'APK e la chiave di firma: tu cambi solo la pagina (`web/index.html`) e gli script.

## Consigli

- Una PR = un argomento. Meglio tre PR piccole che una grande: `index.html` è un file solo e le PR grandi vanno in conflitto.
- Non riformattare né riordinare codice che non c'entra con il tuo lavoro.
- Prima di aggiungere texture allo shader del terreno leggi la nota sui 16 sampler in `CLAUDE.md`: sul telefono la mappa può sparire.
- Scriviamo tutto in italiano.

---

## Per Eli: proteggere `main` (da fare una volta a mano)

1. **Invita l'amico:** Settings → Collaborators → *Add people* → il suo nome utente GitHub.
2. **Regola su `main`:** Settings → Rules → Rulesets → *New ruleset* → *New branch ruleset*.
   - Nome: `proteggi main`. Enforcement status: **Active**.
   - Bypass list: *Add bypass* → **Repository admin** (cioè tu: così puoi ancora unire le PR tue e dei tuoi Claude
     senza doverle approvare da solo, cosa che GitHub non permette).
   - Target branches: *Add target* → **Include default branch**.
   - Spunta **Restrict deletions**, **Block force pushes**, **Require a pull request before merging**
     con *Required approvals* = **1**.
   - *Create*. Da quel momento l'amico non può scrivere su `main` né unire una PR senza la tua approvazione.
3. (Facoltativo) Settings → General → Pull Requests: lascia solo **Allow squash merging** e spunta
   **Always suggest updating pull request branches** e **Automatically delete head branches**.
4. Non mettere regole sui rami `meteo` e `storico`: il calcolo automatico ci scrive ogni ora.

**Quando unisci una PR** (a mano o chiedendolo al tuo Claude): aggiorna il ramo da `main`, metti in `web/webver.txt`
il numero di `main` + 1, poi *Squash and merge*. L'app sui telefoni propone "Ricarica" al prossimo avvio.
