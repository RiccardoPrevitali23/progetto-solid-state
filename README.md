# k·p Explorer

App desktop per esplorare il metodo k·p (Fisica dello Stato Solido, Lecture 05d pp. 33–48):
bande di conduzione, heavy hole, light hole e split-off vicino a Γ in semiconduttori a gap diretta.

## Installazione (una volta sola)

1. Installa **Python 3.9 o successivo** da https://www.python.org/downloads/
   (su Windows spunta *"Add Python to PATH"*). Tkinter è già incluso.
2. Apri un terminale nella cartella dell'app e lancia:
   ```
   pip install -r requirements.txt
   ```

## Avvio

- **Windows:** doppio clic su `avvia_windows.bat`
- **macOS:** doppio clic su `avvia_mac.command` (la prima volta: tasto destro → Apri)
- **Da terminale:** `python kp_app.py`

Per controllare la fisica: `python test_kp.py`

## I tre modelli

| Modello | Cosa fa | Cosa mostra |
|---|---|---|
| **Slide** (tratteggio) | Formule di p. 41: perturbazioni al 2° ordine | Bande paraboliche e isotrope |
| **Kane 8×8 esatto** (puntini) | Stessa fisica, matrice 8×8 diagonalizzata esattamente | Non-parabolicità a k grandi |
| **8×8 + bande remote** (continuo) | Aggiunge le bande lontane (parametri di Luttinger) | Heavy hole corretta, anisotropia [100]/[110]/[111] |

Nella tabella sotto il grafico ci sono le masse efficaci in Γ dei tre modelli, confrontate con i valori di letteratura.
La seconda scheda mostra come la massa dell'elettrone dipende dalla gap.

## Struttura dei file

- `kp_core.py`: fisica (hamiltoniana 8×8, spin-orbita, masse, parametri dei materiali)
- `kp_app.py`: interfaccia grafica (Tkinter + matplotlib)
- `test_kp.py`: controlli di coerenza

## Fonti dei parametri

I. Vurgaftman, J. R. Meyer, L. R. Ram-Mohan, *Band parameters for III–V compound semiconductors
and their alloys*, J. Appl. Phys. **89**, 5815 (2001). Valori a 0 K.
La rinormalizzazione di E_P segue B. A. Foreman, Phys. Rev. B **56**, R12748 (1997).

## Creare un eseguibile (facoltativo)

```
pip install pyinstaller
pyinstaller --onefile --windowed kp_app.py
```
L'eseguibile viene creato in `dist/` e gira senza Python installato,
ma solo sul sistema operativo su cui l'hai creato.
