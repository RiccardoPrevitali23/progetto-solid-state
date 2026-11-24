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

**Windows.** Installa Python da python.org (spunta *Add Python to PATH*), poi nella cartella:
```
python -m venv .venv
.venv\Scripts\activate
pip install -r requirements.txt
```

Le dipendenze sono `numpy`, `matplotlib`, `spglib`, `seekpath`, `gemmi` e `sv-ttk`. Hanno tutte wheel per Python 3.13 su macOS arm64 e Windows.

## Avvio

- **macOS:** doppio clic su `avvia_mac.command` (la prima volta: Impostazioni di Sistema → Privacy e sicurezza → *Apri comunque*), oppure `python kp_app.py` con l'ambiente attivo.
- **Windows:** doppio clic su `avvia_windows.bat`.

I launcher usano `.venv` se esiste e, se manca qualcosa, installano i requisiti.

**Test:** `python test_kp.py`, `python test_crystal.py`, `python test_engine.py`.

## Flusso d'uso

1. **Cristallo.** Ci sono quattro ingressi: *Preset*, *Manuale* (reticolo di Bravais, parametri e base), *Gruppo spaziale* (numero o simbolo H-M più le posizioni di Wyckoff) e *CIF* (per esempio dal [Crystallography Open Database](https://www.crystallography.net)).
   - L'app verifica la simmetria con spglib, standardizza la cella primitiva e costruisce il percorso nella zona di Brillouin con seekpath (convenzione HPKOT). La trasformazione applicata alla cella viene mostrata nella scheda.
   - La scheda descrittiva riporta gruppo spaziale, gruppo puntuale, inversione, cella convenzionale e primitiva, elettroni di valenza, il confronto col database e i solutori applicabili.
   - Nella stessa schermata ci sono i parametri elettronici, precompilati dove esistono dati verificati.
2. **Bande.** Sono attivi solo i solutori applicabili; il più accurato è il predefinito. Il percorso è quello di seekpath, con le etichette dei punti. Si può controllare la convergenza in E_cut, sovrapporre un secondo solutore ed esportare in PNG, SVG o CSV.
3. **k·p.** Si sceglie k0 cliccando sulla zona di Brillouin o sul grafico delle bande, e poi un blocco di bande.
   - Una banda non degenere dà il tensore di massa al 2° ordine (slide p. 48). Più bande danno la partizione di Löwdin, con o senza bande remote.
   - Il grafico confronta k·p e bande complete ed evidenzia dove l'errore supera la soglia.
   - Per diamante e zincoblenda, E_G ed E_P calcolati in Γ si possono copiare nei parametri del Kane.
4. **Masse e DOS** (solo diamante e zincoblenda): i modelli delle slide (formule di p. 41, Kane 8×8, 8×8 con bande remote), con cursore (E, v_g, massa di curvatura e massa di velocità), massa in funzione della gap, superfici isoenergetiche e densità degli stati.

Si può salvare e ricaricare l'intera configurazione in JSON e passare dal tema chiaro a quello scuro.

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
| `kp_app.py` | interfaccia a passi |
| `kp_step4.py` | passo 4 (modelli delle slide) |
| `ui_widgets.py` | componenti dell'interfaccia |
| `crystal.py` | cristallo, simmetria, zona di Brillouin, database, scheda |
| `epm.py` | onde piane e pseudopotenziali |
| `kp_general.py` | k·p generale e partizione di Löwdin |
| `tb.py` | tight-binding di Slater-Koster |
| `kp_core.py` | Kane 8×8, formule delle slide, superfici e DOS |
| `data/` | prototipi, materiali e parametri, con le fonti |
| `test_*.py` | test |
