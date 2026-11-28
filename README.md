# k·p Explorer

App desktop per il corso di Fisica dello Stato Solido: dal cristallo alla massa efficace.
Si costruisce il cristallo, si calcolano le bande e si applica il metodo k·p delle slide
(Lecture 05d, pp. 33–48) in un punto qualsiasi della zona di Brillouin.

## Installazione

Serve **Python 3.9 o successivo con Tkinter**.

**macOS (Homebrew).** Il Python di Apple ha un Tk vecchio che disegna finestre vuote, quindi conviene usare quello di Homebrew:
```
brew install python@3.13 python-tk@3.13
cd percorso/della/cartella
python3.13 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

**Windows.** Vedi la sezione [Windows: installazione e avvio passo per passo](#windows-installazione-e-avvio-passo-per-passo).

Le dipendenze sono `numpy`, `matplotlib`, `spglib`, `seekpath`, `gemmi` e `sv-ttk`. Hanno tutte wheel per Python 3.13 su macOS arm64 e Windows.

## Avvio

- **macOS:** doppio clic su `avvia_mac.command` (la prima volta: Impostazioni di Sistema → Privacy e sicurezza → *Apri comunque*), oppure `python kp_app.py` con l'ambiente attivo.
- **Windows:** doppio clic su `avvia_windows.bat`, oppure i comandi della [sezione Windows](#windows-installazione-e-avvio-passo-per-passo).

I launcher usano `.venv` se esiste e, se manca qualcosa, installano i requisiti.

**Test:** `python test_kp.py`, `python test_crystal.py`, `python test_engine.py`.

## Windows: installazione e avvio passo per passo

**1. Programmi da installare (una volta sola)**
- **Python 3.11, 3.12 o 3.13** da [python.org/downloads](https://www.python.org/downloads/). Nella prima schermata dell'installer spunta **«Add python.exe to PATH»**. Tkinter è incluso.
- **Git** da [git-scm.com/download/win](https://git-scm.com/download/win) (opzioni predefinite). Serve solo per scaricare e aggiornare l'app; se non lo vuoi, vedi il punto 2b.

**Accesso.** Il repository è privato: il proprietario deve aggiungerti come collaboratore (GitHub → *Settings* → *Collaborators*) e tu devi accettare l'invito. La prima volta che scarichi, Git apre il browser per il login a GitHub.

**2a. Prima volta, con Git.** Apri **PowerShell** (tasto Start → scrivi «PowerShell») e incolla:
```powershell
cd ~
git clone -b progetto-finale https://github.com/RiccardoPrevitali23/progetto-solid-state.git kp-explorer
cd kp-explorer
py -m venv .venv
.venv\Scripts\python.exe -m pip install -r requirements.txt
.venv\Scripts\python.exe kp_app.py
```

**2b. Prima volta, senza Git.** Fatti mandare lo ZIP del ramo `progetto-finale` (su GitHub: scegli il ramo, poi *Code* → *Download ZIP*) ed estrailo, per esempio in `Documenti`. In PowerShell:
```powershell
cd "$HOME\Documents\progetto-solid-state-progetto-finale"
py -m venv .venv
.venv\Scripts\python.exe -m pip install -r requirements.txt
.venv\Scripts\python.exe kp_app.py
```
Adatta il percorso dopo `cd` alla cartella dove hai estratto lo ZIP.

**3. Le volte successive**
```powershell
cd ~\kp-explorer
git pull
.venv\Scripts\python.exe kp_app.py
```
In alternativa: doppio clic su `avvia_windows.bat` nella cartella dell'app (crea l'ambiente e installa i requisiti se mancano).

**Problemi frequenti**
- *«py» non è riconosciuto*: Python non è installato o non è nel PATH. Reinstallalo spuntando «Add python.exe to PATH», chiudi e riapri PowerShell. Se il comando `py` non c'è ma `python` sì, usa `python -m venv .venv`.
- *Si apre il Microsoft Store quando scrivi `python`*: è un alias di Windows. Usa `py`, oppure disattiva l'alias in Impostazioni → App → Impostazioni app avanzate → Alias di esecuzione delle app.
- *«git» non è riconosciuto*: installa Git (punto 1) e riapri PowerShell, oppure usa lo ZIP (punto 2b).
- *Errore di login o «Repository not found» con `git clone`*: non hai ancora accettato l'invito da collaboratore, oppure hai fatto il login con un altro account GitHub.
- Non serve attivare l'ambiente con `Activate.ps1`: i comandi sopra usano direttamente `.venv\Scripts\python.exe`, così si evita il blocco degli script di PowerShell.

## Flusso d'uso

La barra in alto mostra i quattro passi: ✓ = fatto, 🔒 = bloccato (il motivo compare passando il mouse). In ogni passo un riquadro azzurro spiega cosa fare.

1. **Cristallo.** Si fissa solo la geometria. Ci sono quattro ingressi:
   - *Materiale dal database*;
   - *Reticolo + base*: tutti gli atomi della cella convenzionale; la centratura F, I o C aggiunge da sola le copie traslate;
   - *Gruppo spaziale + Wyckoff*: solo gli atomi non equivalenti; le operazioni di simmetria (gemmi) generano gli altri;
   - *CIF*, per esempio dal [Crystallography Open Database](https://www.crystallography.net).

   Ciascun costruttore ha un esempio da caricare (NaCl per il reticolo, rutilo per il gruppo spaziale) e riporta quanti atomi ha generato. La base si modifica con pulsanti espliciti: aggiungi, aggiorna la riga selezionata, elimina (anche con Canc), svuota. Sono accettate le frazioni (1/4).

   L'app verifica la simmetria con spglib, standardizza la cella primitiva e costruisce il percorso nella zona di Brillouin con seekpath (convenzione HPKOT). La scheda del materiale è a riquadri: simmetria, cella, atomi, elettroni di valenza, confronto col database e modelli applicabili con il loro livello. I dettagli tecnici sono richiudibili.
2. **Bande.** La legenda dei livelli A/B/C è sempre visibile. I modelli sono elencati con una descrizione; quelli non applicabili sono disattivati e ne viene spiegato il motivo. I parametri compaiono solo per il modello scelto (form factor, empty-core, Vogl, Harrison + NIST, V0, E_cut).
   - I riquadri sopra il grafico riportano gap, tipo di gap, posizione di cima e fondo, modello e confronto.
   - Il confronto sovrappone un secondo modello (tratteggio), ognuno riferito alla propria cima della valenza.
   - Le bande si esportano in PNG, SVG o CSV.
3. **k·p.** k0 si sceglie con i pulsanti dei punti ad alta simmetria, con un clic nella zona di Brillouin o con un clic sul grafico delle bande del passo 2. Poi «Cosa vuoi calcolare?» offre due strade:
   - *massa di una banda* non degenere: tensore di massa al 2° ordine (slide p. 48), con le masse principali e le bande che pesano di più;
   - *gruppo di bande*: partizione di Löwdin, con o senza bande remote. Ci sono tre scelte rapide: cima della valenza, valenza + conduzione come il Kane, oppure bande scelte a mano.

   Il grafico confronta k·p e bande complete; la zona rossa indica dove l'errore supera la soglia. Per diamante e zincoblenda c'è il riquadro «Parametri di Kane dal pseudopotenziale»: il pulsante «Usa questi valori al passo 4» li trasferisce e apre il passo 4.
4. **Masse e DOS** (solo diamante e zincoblenda). I parametri di Kane stanno a sinistra, con la fonte in uso (Vurgaftman / dal pseudopotenziale / a mano), «Applica» e «Ripristina». I modelli delle slide sono tre: formule di p. 41, Kane 8×8 e 8×8 con bande remote. Si possono visualizzare:
   - cursore con tabella di E, v_g, massa di curvatura e massa di velocità;
   - massa in funzione della gap;
   - superfici isoenergetiche;
   - densità degli stati.

Si può salvare e ricaricare l'intera configurazione in JSON. Il tema chiaro o scuro vale anche per i grafici.

## Solutori e livelli di affidabilità

| Livello | Significato | Solutori |
|---|---|---|
| **A** | parametri empirici pubblicati, quantitativo | pseudopotenziale di Cohen–Bergstresser, tight-binding sp³s* di Vogl, Kane con i parametri di Vurgaftman |
| **B** | modello per atomo, solo qualitativo | pseudopotenziale empty-core (Ashcroft) con schermo di Thomas–Fermi; tight-binding con i coefficienti universali di Harrison e le energie atomiche LDA del NIST |
| **C** | didattico | elettrone quasi libero (V uniforme sulla prima stella di G, fattore di struttura reale); elettrone libero |

**Limiti**
- Reticolo e base fissano simmetria e zona di Brillouin, **non le energie**. Senza parametri empirici le bande sono solo qualitative (B) o didattiche (C).
- Il Kane 8×8 vale solo per diamante e zincoblenda vicino a Γ.
- Il pseudopotenziale non include lo spin-orbita (Δ = 0).
- Il pseudopotenziale locale di Cohen–Bergstresser dà E_P ≈ 18 eV per il GaAs, contro 28.8 eV di Vurgaftman.
- Il tight-binding di Vogl non riproduce alcuni livelli profondi in X della loro Tabella 2 (fino a 0.6 eV).
- Tight-binding di livello B: le energie atomiche ε_s, ε_p sono gli autovalori LDA del NIST, più superficiali dei valori Hartree-Fock con cui Harrison calibrò i suoi coefficienti. È una variante qualitativa, e con la base sp³ minima il Si risulta con il minimo della conduzione in L. Il NIST riporta solo gli orbitali occupati, quindi per i gruppi 1, 2 e 12 ε_p va inserito a mano.
- Pseudopotenziale di livello B: i raggi r_c dell'empty-core vanno inseriti a mano da una fonte.

## Fonti dei dati

Verificati sulle fonti originali:
- M. L. Cohen, T. K. Bergstresser, *Band structures and pseudopotential form factors for fourteen semiconductors of the diamond and zinc-blende structures*, Phys. Rev. **141**, 789 (1966): form factor (Tab. II), costanti reticolari e splitting (Tab. I).
- P. Vogl, H. P. Hjalmarson, J. D. Dow, *A semi-empirical tight-binding theory of the electronic structure of semiconductors*, J. Phys. Chem. Solids **44**, 365 (1983): parametri sp³s* (Tab. 1), lunghezze di legame ed energie di riferimento (Tab. 2).
- I. Vurgaftman, J. R. Meyer, L. R. Ram-Mohan, *Band parameters for III–V compound semiconductors and their alloys*, J. Appl. Phys. **89**, 5815 (2001): GaAs, InAs, InP, GaSb, InSb.
- W. A. Harrison, *Tight-binding theory of molecules and solids*, Pure Appl. Chem. **61**, 2161 (1989): coefficienti universali η.
- M. J. Mehl et al., *The AFLOW Library of Crystallographic Prototypes: Part 1*, Comput. Mater. Sci. **136**, S1 (2017): prototipi. Le posizioni sono verificate da `test_crystal.py` con spglib, a partire dal label.
- B. A. Foreman, Phys. Rev. B **56**, R12748 (1997): rinormalizzazione di E_P.
- S. Kotochigova, Z. H. Levine, E. L. Shirley, M. D. Stiles, C. W. Clark, *Atomic Reference Data for Electronic Structure Calculations*, NIST Standard Reference Database 141 (doi:10.18434/T4ZP4F); Phys. Rev. A **55**, 191 (1997): autovalori LDA degli orbitali s e p di valenza per 45 elementi.

**Da verificare.** Le costanti reticolari dei preset che non vengono dalle fonti sopra (metalli, ionici, wurtzite, rutilo, grafite, β-Sn) sono segnate ⚠ nell'interfaccia e `params_verified: false` in `data/materials.json`.

Software usato: spglib (A. Togo et al.), seekpath (Y. Hinuma et al., Comput. Mater. Sci. **128**, 140 (2017)), gemmi.

## Struttura

| File | Contenuto |
|---|---|
| `kp_app.py` | finestra: barra dei passi, tema, file, parametri di Kane |
| `kp_step1.py` … `kp_step4.py` | i quattro passi (cristallo, bande, k·p, modelli delle slide) |
| `ui_widgets.py` | componenti dell'interfaccia e tema dei grafici |
| `crystal.py` | cristallo, simmetria, zona di Brillouin, database, scheda |
| `epm.py` | onde piane e pseudopotenziali |
| `kp_general.py` | k·p generale e partizione di Löwdin |
| `tb.py` | tight-binding di Slater-Koster |
| `kp_core.py` | Kane 8×8, formule delle slide, superfici e DOS |
| `data/` | prototipi, materiali e parametri, con le fonti |
| `test_*.py` | test |
