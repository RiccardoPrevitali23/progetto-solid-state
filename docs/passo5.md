# Passo 5 — Fononi, trasporto e modelli termici

## 1. Architettura

```
kp_app.py ──┬── Step1..3Mixin, Step4 ...
            └── Step5 (kp_step5.py) ── phonons.py ── crystal.py (cella primitiva, percorso HPKOT)
                                    └─ data/phonons_literature.json
```

| Pezzo | Ruolo |
|---|---|
| `phonons.py` | motore numerico senza Tk: matrice dinamica, modelli (Keating, molle centrali), LO–TO, velocità di gruppo, PHDOS, C_V di Debye, Einstein e del modello |
| `kp_step5.py` | classe `Step5` (come `Step4`): pannello laterale, tre schede, stato salvabile; `transport_comments()` scrive i commenti ed è provata senza interfaccia |
| `data/phonons_literature.json` | parametri e frequenze di confronto, ognuno con la sua fonte e il flag `verified` |

**Stato condiviso con i passi 1–4** (letto, mai modificato):
- `app.crystal`, `app.std` (cella primitiva e percorso di seekpath, gli stessi delle bande), `app.card` (sistema cristallino, tipo elettronico, elettroni di valenza), `app.material` (dati del database);
- `app.bands` del passo 2: gap, `k_vbm`, `k_cbm`. Quando il passo 2 ricalcola, `Step5.on_bands()` aggiorna i commenti sul trasporto.

**Sblocco.** Il passo 5 si sblocca in `set_crystal` appena il cristallo è valido. Non dipende dal vincolo tetraedrico del passo 4: la dinamica reticolare vale per qualsiasi cristallo.

**Thread.** `Step5.compute()` legge e controlla i parametri nel thread della GUI. Poi passa a `app.worker` una funzione pura: modello, percorso, griglia, PHDOS, Θ_D. Il risultato torna nel thread della GUI, che disegna. Le letture al clic (velocità di gruppo in un q) e le curve di Debye ed Einstein sono leggere e restano nel thread della GUI.

**Tema.** Tutti i grafici usano `fresh()` e i colori di `PAL`; `App.redraw_all()` richiama `Step5.redraw()`. Le due figure sono registrate in `app.figs` e le toolbar sono create con `make_toolbar`.

**Salvataggio.** `settings["phonons"] = Step5.get_state()`: modello, parametri come testo, LO–TO sì/no, griglia, unità, T, Θ_D e Θ_E con la loro origine, filtri. `set_state()` ignora le chiavi assenti, quindi i file salvati prima del passo 5 si aprono come prima. Il formato resta alla versione 1.

## 2. Equazioni e algoritmi

**Molle generalizzate.** Tutti i modelli scrivono l'energia armonica come
U = ½ Σ_t k_t s_t²,  s_t = Σ_e c_e · u(a_e, R_e).
Con u(a,R) = e_a e^{iq·(R+τ_a)}/√M_a la matrice dinamica è
D(q) = Σ_t k_t w_t* w_tᵀ,  (w_t)_{aα} = Σ_{e: a_e=a} c_{eα} e^{iq·(R_e+τ_a)}/√M_a.
- È hermitiana e semidefinita positiva per costruzione. La regola di somma acustica (ω = 0 in Γ) vale perché Σ_e c_e = 0.
- ω² sono gli autovalori di D/u (u = unità di massa atomica), con k in N/m. Le masse sono i pesi atomici standard (IUPAC) di gemmi.
- La griglia di q è vettorizzata (`numpy.linalg.eigh` su blocchi di matrici).

**Keating** (diamante, zincoblenda):
U = (3/16) Σ_i Σ_j α/d² (r_ij² − d²)² + (3/8) Σ_i Σ_{j<k} β/d² (r_ij·r_ik + d²/3)².
Linearizzando attorno all'equilibrio:
- ogni coppia ordinata è una molla k = 3α/2 su r̂·(u_j − u_i);
- ogni angolo è una molla k = 3β/4 su [r_ik·(u_j−u_i) + r_ij·(u_k−u_i)]/d.

Con questa normalizzazione C11 = (α+3β)/a, C12 = (α−β)/a e C44 = 4αβ/[a(α+β)]. `test_phonons.py` lo verifica dalle velocità del suono, C44 compreso, che contiene il rilassamento interno.

**Molle centrali.** Per ogni coppia nel guscio s di vicini (distanze entro il 3% = stesso guscio) c'è una molla K_s su ê·(u_b − u_a).
- Livello B: K₁ è scelta in modo che Θ_D del modello sia uguale a quella sperimentale. Θ_D scala come √K₁, quindi K₁ = (Θ_exp/Θ₁)², dove Θ₁ è la Θ_D calcolata con K₁ = 1 N/m.

**Splitting LO–TO** (cristalli polari biatomici):
D_NA = e²/(ε₀Ω) · Z̃_a Z̃_b (q̂ q̂ᵀ)/√(M_a M_b) · e^{−(q/q_c)²},  con Z̃ = Z*/√ε∞.
- Z̃² = μ (ω_LO² − ω_TO²)_sper ε₀Ω/e², quindi in Γ il modo LO sale esattamente di ω²_LO − ω²_TO sperimentale.
- q̂ in Γ è la direzione del percorso.
- q_c è un quarto del vettore reciproco più corto: è un'interpolazione, non una somma di Ewald.

**Rami acustici e ottici.**
- I 3 acustici sono i modi del primo punto con il massimo peso sulle traslazioni rigide (e_a ∝ √M_a). Dentro ogni gruppo degenere gli autovettori vengono prima ruotati con una SVD.
- I rami si seguono lungo il percorso con la massima sovrapposizione |⟨e(q_i)|e(q_{i+1})⟩|², con un'assegnazione golosa. Dove il percorso salta (U|K) si riparte dall'ordine per energia.
- L/T: la frazione longitudinale è Σ_a |q̂·e_a|².

**Velocità di gruppo** (Hellmann–Feynman):
∂ω/∂q_j = ⟨e|∂D/∂q_j|e⟩ / (2ω),
con ∂D/∂q per differenze centrali (h = 10⁻⁴ Å⁻¹). Nei sottospazi degeneri gli autovettori diagonalizzano ∂D/∂q lungo il percorso (perturbazioni degeneri). In Γ si valuta a q = 2·10⁻³ Å⁻¹ lungo il percorso.

**Velocità del suono e Θ_D del modello.**
- v_b = ω_b(δq·n̂)/δq per i 3 acustici, con δq = 2·10⁻³ Å⁻¹ e la correzione LO–TO spenta.
- Media su 100 direzioni (sfera di Fibonacci): v_m⁻³ = ⟨Σ_b v_b⁻³⟩/3.
- Θ_D = ħ v_m (6π² n)^{1/3}/k_B, con n = atomi per volume.

**Densità degli stati e C_V del modello.**
- Griglia di Monkhorst–Pack n³ (senza Γ per n pari).
- PHDOS: allargamento gaussiano (σ = 1.2% della frequenza massima), normalizzato a 3 stati per atomo.
- C_V/3Nk_B = ⟨x² eˣ/(eˣ−1)²⟩ sui modi della griglia, con x = ħω/k_BT. Sotto T_min = ħω_min/k_B la griglia è troppo rada e la curva non viene disegnata.

**Debye ed Einstein** (per atomo, normalizzati a 3Nk_B):
- Debye: C/3Nk_B = 3 (T/Θ_D)³ ∫₀^{Θ_D/T} x⁴eˣ/(eˣ−1)² dx. Si integra con Gauss–Legendre a 400 nodi fino a min(Θ_D/T, 60); oltre, l'integrando è trascurabile.
- Einstein: C/3Nk_B = x² eˣ/(eˣ−1)², con x = Θ_E/T, scritto con `expm1` per non andare in overflow.
- Debye + Einstein per N atomi per cella: (1/N)·Debye(T, Θ_D N^{−1/3}) + ((N−1)/N)·Einstein(T, Θ_E). La sfera di Debye degli acustici ha il volume della zona di Brillouin, quindi il limite T³ resta quello del Debye completo.
- Θ_E predefinita: ħ√⟨ω²⟩/k_B dal modello (solo gli ottici se N > 1). Riproduce il primo termine dello sviluppo di alta temperatura. In alternativa √(3/5)·Θ_D, che ha lo stesso ⟨ω²⟩ del Debye.

## 3. Piano di implementazione (un commit per fase)

1. **Motore e dati.** `phonons.py`, `data/phonons_literature.json`, `test_phonons.py`. I test coprono:
   - regola di somma acustica;
   - costanti elastiche di Keating;
   - confronto con Si sperimentale;
   - fcc analitico, ω_L(X)² = 8K/M;
   - velocità di gruppo contro differenze finite;
   - salto LO–TO;
   - limiti di Debye ed Einstein;
   - C_V e normalizzazione della PHDOS;
   - rami acustici come traslazioni.
2. **Interfaccia.** `kp_step5.py`, collegamenti in `kp_app.py` (5 passi, sblocco, tema, salvataggio) e in `kp_step2.py` (aggiornamento dei commenti quando cambiano le bande).
3. **Documentazione.** README (flusso, limiti, fonti, struttura), guida in app, questo file.

## 4. Cosa resta fuori, di proposito

- Nessuna stima numerica di κ_lat o della mobilità: servirebbero il parametro di Grüneisen e i potenziali di deformazione, che non sono nel database.
- Nessun modello a ioni rigidi con somme di Ewald: lontano da Γ lo splitting LO–TO è interpolato.
- Le costanti di forza dei metalli non vengono da fit su neutroni: il livello B usa solo Θ_D.
