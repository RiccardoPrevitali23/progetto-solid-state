# k·p Explorer — istruzioni per Claude

App desktop in Python/Tkinter per il corso di Fisica dello Stato Solido (Politecnico di Torino):
dal cristallo alla massa efficace con il metodo k·p (slide Lecture 05d), più fononi e calore specifico.
Repository: https://github.com/RiccardoPrevitali23/progetto-solid-state

Chi ti manda questo file di solito vuole **installare e avviare l'app**. Aiutalo così:

- **Se sei in una chat e non puoi eseguire comandi:** chiedi il sistema operativo (Windows, macOS, Linux).
  Poi dai **un comando alla volta** e chiedi di incollare l'output prima di passare al successivo.
  Rispondi in italiano se l'utente scrive in italiano.
- **Se puoi eseguire comandi (Claude Code):** esegui tu i passi qui sotto nella cartella del repository.
  Chiedi prima di installare programmi sul sistema (Python, Git).

## 1. Scaricare il progetto

- Con Git: `git clone https://github.com/RiccardoPrevitali23/progetto-solid-state.git` e poi `cd progetto-solid-state`.
- Senza Git: dalla pagina del repository, pulsante verde «Code» → «Download ZIP», poi estrarre lo ZIP.
  Nel terminale bisogna entrare nella cartella estratta (`cd` seguito dal percorso).

## 2. Python con Tk 8.6

Serve Python 3.9 o successivo **con Tk 8.6** (la libreria delle finestre).

- **macOS:** il `python3` di Apple (Command Line Tools, percorso `/usr/bin/python3` o
  `/Library/Developer/CommandLineTools/...`) ha Tk 8.5: l'app si apre con un aspetto semplificato e senza
  tema scuro. Consiglia di installare Python da https://www.python.org/downloads/macos/ (installer `.pkg`),
  di chiudere e riaprire il Terminale e di usare poi `python3.13` (o la versione installata).
- **Windows:** Python da https://www.python.org/downloads/windows/ spuntando «Add python.exe to PATH».
  In PowerShell si usa il comando `py`.
- **Linux:** serve il pacchetto Tk (es. `python3-tk` su Debian/Ubuntu).

Controllo della versione di Tk (deve stampare 8.6.x):
- macOS/Linux: `python3.13 -c "import tkinter; print(tkinter.Tcl().eval('info patchlevel'))"`
- Windows: `py -c "import tkinter; print(tkinter.Tcl().eval('info patchlevel'))"`

## 3. Ambiente virtuale e librerie (nella cartella del progetto)

- macOS/Linux:
  ```
  python3.13 -m venv .venv
  .venv/bin/python -m pip install -r requirements.txt
  ```
- Windows (PowerShell):
  ```
  py -m venv .venv
  .venv\Scripts\python.exe -m pip install -r requirements.txt
  ```

Se `.venv` esiste già ma è stato creato con un Python con Tk 8.5, va cancellato (`rm -rf .venv`, su Windows
`Remove-Item -Recurse -Force .venv`) e ricreato.

## 4. Verifica

Con il Python dell'ambiente (mai con il `python3` di sistema, che darebbe `ModuleNotFoundError: numpy`):
- macOS/Linux: `.venv/bin/python test_regressions.py`
- Windows: `.venv\Scripts\python.exe test_regressions.py`

Deve stampare «18 test superati». Gli altri test sono `test_kp.py`, `test_crystal.py`, `test_engine.py`,
`test_phonons.py`.

## 5. Avvio

- macOS/Linux: `.venv/bin/python kp_app.py`
- Windows: `.venv\Scripts\python.exe kp_app.py` (oppure doppio clic su `avvia_windows.bat`)

Le volte successive bastano `cd` nella cartella e il comando di avvio.

## Errori frequenti

| Messaggio | Causa e soluzione |
| --- | --- |
| `ModuleNotFoundError: No module named 'numpy'` | Test o app lanciati con il Python di sistema: usare `.venv/bin/python` (Windows `.venv\Scripts\python.exe`). |
| Avviso «Tk … è troppo vecchio» nella barra in basso, oppure `version conflict for package "Tk"` | Python di Apple con Tk 8.5: installare Python da python.org e ricreare `.venv`. |
| `cd: no such file or directory` | Il terminale non è nella cartella giusta: cercarla, ad esempio con `ls`, ed entrare con `cd`. |
| «py» non è riconosciuto (Windows) | Python non installato o non nel PATH: reinstallarlo spuntando «Add python.exe to PATH» e riaprire PowerShell. |
| `git: command not found` | Usare «Download ZIP» dalla pagina del repository. |

## Dopo l'avvio

L'app si apre con GaAs già caricato. Un percorso di prova di 5 minuti:
1. passo 2 «Bande» → «Calcola le bande»;
2. passo 3 «k·p» → punto Γ, massa efficace della banda di conduzione;
3. sempre al passo 3, nella scheda dei parametri di Kane presi dal pseudopotenziale → «Usa questi valori al passo 4 →»;
4. passo 4 «Masse e DOS»;
5. passo 5 «Fononi»: dispersione, trasporto, Debye vs Einstein.

Il pulsante «Guida» in alto spiega i cinque passi e i livelli di affidabilità A/B/C; il README spiega
modelli, fonti dei dati e limiti.

Limiti noti, da non presentare come errori di installazione:
- per i metalli di transizione (Cu, Fe, Ti…) la valenza non è contata e la gap non è indicata (scelta voluta, spiegata nella scheda);
- il tight-binding di Vogl per ZnTe è segnalato «da verificare» nell'app.

## Regole del progetto (se l'utente chiede modifiche al codice)

- Nessun parametro numerico inventato: ogni valore ha una fonte (file in `data/`) oppure è marcato «da verificare».
- Livelli di affidabilità A/B/C come nel README; spiegazioni in italiano con riferimento alle slide 05d.
- Ogni correzione di un bug ha un test in `test_regressions.py`.
