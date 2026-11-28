"""
kp_step5.py - Passo 5 "Fononi": dispersione fononica lungo il percorso della zona di
Brillouin, commenti sul trasporto (reticolare ed elettronico) e confronto fra i modelli
di Debye ed Einstein per il calore specifico. Vale per qualsiasi cristallo; il livello
di affidabilita' dipende dai parametri disponibili.
"""

from __future__ import annotations

import math
import tkinter as tk
from tkinter import ttk

import numpy as np
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg

import crystal as C
import phonons as P
from ui_widgets import (LEVEL_CHIP, PAL, Banner, Section, SliderEntry, Tile, chip, clean_number, fresh,
                        make_toolbar, themed, tip)

KEATING = P.PHONON_DATA["keating"]
LOTO = P.PHONON_DATA["lo_to"]
REF = P.PHONON_DATA["reference_frequencies"]
KITTEL = P.PHONON_DATA["debye_kittel"]

ACOUSTIC_COLOR = "#1f6fd1"
OPTICAL_COLOR = "#d1495b"
CMP_COLOR = "#8a8f98"
H_PLANCK = 2 * math.pi * P.HBAR
UNITS = {"THz": 1.0, "meV": H_PLANCK * 1e12 / P.MEV, "cm⁻¹": 1e12 / (299792458.0 * 100)}
DULONG_PETIT = 3 * P.R_GAS          # J/(mol K) per mole di atomi

MODELS = ("keating", "theta", "springs")
MODEL_NAME = {"keating": "Keating (valence force field)",
              "theta": "Molle centrali scalate su Θ_D",
              "springs": "Molle centrali (didattico)"}
MODEL_DESC = {
    "keating": "Una molla sulla lunghezza dei legami (α) e una sull'angolo fra legami (β): il modello minimo per "
               "diamante e zincoblenda. Con i parametri di Martin (1970), fittati sulle costanti elastiche, le "
               "velocità del suono sono quantitative; i rami TA al bordo di zona escono troppo alti (fino a quasi "
               "il doppio) e gli ottici del 5–20%.",
    "theta": "Molle centrali fra primi e secondi vicini; la costante K₁ è fissata in modo che la temperatura di "
             "Debye del modello sia quella sperimentale (Kittel). Il rapporto K₂/K₁ è una scelta: la forma "
             "della dispersione è qualitativa.",
    "springs": "Molle centrali fra i primi gusci di vicini, per qualsiasi cristallo. Senza K₁ le frequenze sono "
               "in unità ridotte ν/ν₀. Serve a vedere quanti rami ci sono, dove sono gli acustici e come "
               "si piegano al bordo di zona, non per i numeri.",
}
LEVEL_OF = {"keating": "A", "theta": "B", "springs": "C"}
STATE_STYLE = {"verified": ("verificato", "#2e7d32"), "unverified": ("da verificare", "#b26a00"),
               "choice": ("scelta", "#5f6b7a"), "manual": ("da verificare", "#b26a00"),
               "empty": ("vuoto", "#8a8f98"), "derived": ("calcolato", "#2e7d32")}
MANUAL_TIP = "Valore inserito o modificato a mano: da verificare su una fonte."


def _fmt(v, nd=4):
    return "" if v is None else f"{v:.{nd}g}"


def _float(s, what, positive=True, allow_empty=False):
    s = clean_number(s)
    if s == "":
        if allow_empty:
            return None
        raise ValueError(f"{what}: manca il valore.")
    try:
        v = float(s)
    except ValueError:
        raise ValueError(f"{what}: '{s}' non è un numero.")
    if positive and v <= 0:
        raise ValueError(f"{what} deve essere positivo.")
    if not math.isfinite(v):
        raise ValueError(f"{what}: valore non finito.")
    return v


# ---------------------------------------------------------------------------
# Tabella dei parametri con fonte ed errore accanto a ogni campo
# ---------------------------------------------------------------------------
class ParamGrid(ttk.Frame):
    """Righe: etichetta | campo | unità | stato (fonte). Errore in rosso sotto la riga."""

    def __init__(self, master, on_edit=None):
        super().__init__(master)
        self.on_edit = on_edit
        self.rows = {}

    def set_fields(self, fields):
        for w in self.winfo_children():
            w.destroy()
        self.rows = {}
        for i, f in enumerate(fields):
            ttk.Label(self, text=f["label"]).grid(row=2 * i, column=0, sticky="w", padx=(0, 4), pady=(3, 0))
            v = tk.StringVar(value=f.get("value", ""))
            e = ttk.Entry(self, textvariable=v, width=8, justify="right")
            e.grid(row=2 * i, column=1, sticky="w", pady=(3, 0))
            tip(e, f.get("tip", ""))
            ttk.Label(self, text=f.get("unit", ""), style="Muted.TLabel").grid(row=2 * i, column=2, sticky="w",
                                                                            padx=(3, 6), pady=(3, 0))
            txt, col = STATE_STYLE[f.get("state", "empty")]
            st = chip(self, txt, col, f.get("src", ""))
            st.grid(row=2 * i, column=3, sticky="w", pady=(3, 0))
            err = ttk.Label(self, style="Warn.TLabel", wraplength=280, justify="left")
            self.rows[f["key"]] = dict(var=v, entry=e, chip=st, err=err, row=2 * i + 1, field=dict(f),
                                       orig=f.get("value", ""))
            v.trace_add("write", lambda *a, k=f["key"]: self._edited(k))

    def _edited(self, key):
        r = self.rows[key]
        manual = r["var"].get().strip() != r["orig"]
        st = "manual" if manual else r["field"].get("state", "empty")
        txt, col = STATE_STYLE[st]
        r["chip"].configure(text=txt, bg=col)
        r["chip"].tooltip.text = MANUAL_TIP if manual else r["field"].get("src", "")
        self.error(key, "")
        if self.on_edit:
            self.on_edit(key)

    def error(self, key, text):
        r = self.rows[key]
        r["err"].configure(text=("⚠ " + text) if text else "")
        if text:
            r["err"].grid(row=r["row"], column=0, columnspan=4, sticky="w")
        else:
            r["err"].grid_remove()

    def raw(self):
        return {k: r["var"].get() for k, r in self.rows.items()}

    def set_raw(self, values):
        for k, v in values.items():
            if k in self.rows:
                self.rows[k]["var"].set(v)

    def is_manual(self, key):
        return key in self.rows and self.rows[key]["var"].get().strip() != self.rows[key]["orig"]

    def any_manual(self):
        return any(self.is_manual(k) for k in self.rows)


# ---------------------------------------------------------------------------
# Commenti sul trasporto (testo, separato dall'interfaccia per poterlo provare)
# ---------------------------------------------------------------------------
def transport_comments(x):
    """x: dict con le grandezze disponibili (vedi Step5._transport_inputs). Ritorna [(titolo, testo)]."""
    out = []
    T = x["T"]
    if not x.get("stable", True):
        out.append(("Attenzione", "Il modello ha modi a frequenza nulla o immaginaria: velocità, gap fra i rami e "
                                  "temperature caratteristiche qui sotto non sono affidabili finché non aggiungi le "
                                  "molle mancanti."))
    th = x.get("theta_lit") or x.get("theta_model")
    hyp = [f"modello armonico «{x['model_name']}» (livello {x['level']})",
           "fononi non interagenti: lo scattering si discute, non si calcola"]
    # ---------------- reticolare
    p = []
    if x.get("reduced"):
        p.append("Frequenze in unità ridotte (manca K₁): velocità del suono e Θ_D non hanno ancora un valore in "
                 "unità fisiche. I commenti qui sotto restano validi in forma qualitativa.")
    elif x.get("vL"):
        ta = (f"v_TA = {x['vT1']:.0f} m/s (due rami degeneri)." if abs(x["vT2"] / x["vT1"] - 1) < 5e-3
              else f"v_TA = {x['vT1']:.0f} e {x['vT2']:.0f} m/s.")
        p.append(f"Velocità del suono lungo {x['vdir']} (pendenza dei rami acustici in Γ, v = dω/dq): "
                 f"v_LA = {x['vL']:.0f} m/s, {ta}"
                 + (f" Media di Debye su tutte le direzioni: v_m = {x['vm']:.0f} m/s." if x.get("vm") else ""))
    if th and not x.get("reduced"):
        src = "sperimentale (Kittel)" if x.get("theta_lit") else "del modello"
        extra = (f" (il modello dà {x['theta_model']:.0f} K)" if x.get("theta_lit") and x.get("theta_model") else "")
        p.append(f"Temperatura di Debye {src}: Θ_D = {th:.0f} K{extra}.")
    if x.get("vg_ac") is not None and not x.get("reduced"):
        p.append(f"Nel modello cinetico κ_lat = ⅓ Σ C_λ v_λ ℓ_λ pesano i modi con velocità di gruppo grande. Lungo "
                 f"il percorso la |v_g| media è {x['vg_ac']:.0f} m/s per i rami acustici"
                 + (f" e {x['vg_op']:.0f} m/s per gli ottici: il calore lo trasportano soprattutto gli acustici."
                    if x.get("vg_op") is not None else "."))
    out.append(("Velocità del suono e temperatura di Debye", " ".join(s for s in p if s)))

    p = []
    if th and not x.get("reduced"):
        r = T / th
        if r < 0.05:
            p.append(f"T = {T:.0f} K, cioè T/Θ_D = {r:.3f} ≪ 1: sono eccitati solo fononi acustici con q piccolo. "
                     "I processi umklapp richiedono fononi con q dell'ordine di metà zona e sono congelati: il loro "
                     "peso cala come e^(−Θ_D/bT), con b di ordine unitario. Il cammino libero medio diventa lungo e "
                     "κ è limitata da bordi del campione, isotopi e difetti; segue C_V ∝ T³.")
        elif r < 0.5:
            p.append(f"T/Θ_D = {r:.2f}: regime intermedio. Gli umklapp si accendono rapidamente al crescere di T. "
                     "Il massimo di κ(T) cade di solito più in basso, dove il limite dei bordi lascia il posto "
                     "all'umklapp; qui κ già decresce con T.")
        else:
            p.append(f"T/Θ_D = {r:.2f}: sono popolati fononi in tutta la zona. L'umklapp domina, il cammino libero "
                     "medio va come 1/T e, con C_V vicino al limite di Dulong–Petit, κ_lat ∝ 1/T.")
    else:
        p.append("Senza una temperatura di Debye in kelvin non si può dire in che regime di temperatura sei.")
    p.append("L'umklapp esiste solo grazie all'anarmonicità: in un cristallo perfettamente armonico i fononi non si "
             "diffondono e κ sarebbe infinita. La misura dell'anarmonicità è il parametro di Grüneisen γ, che "
             "non è nel database: per questo l'app non stima κ (nei modelli di tipo Slack κ cresce con Θ_D³ e "
             "cala come 1/γ²).")
    out.append(("Scattering umklapp e temperatura", " ".join(p)))

    p = []
    if x["N"] == 1:
        p.append("Un atomo per cella primitiva: ci sono solo i 3 rami acustici, nessun ramo ottico.")
    elif x.get("gap") is not None:
        u = x["unit"]
        if x["gap"] > 0:
            p.append(f"Tra il massimo degli acustici e il minimo degli ottici c'è un gap di {x['gap']*x['uf']:.2f} {u}. "
                     "Un processo a tre fononi acustico + acustico → ottico conserva l'energia solo se la somma "
                     "arriva ai rami ottici: un gap ampio (atomi di massa molto diversa) toglie canali di scattering "
                     "e tende ad alzare κ.")
        else:
            p.append(f"I rami ottici più bassi scendono sotto il massimo degli acustici (sovrapposizione di "
                     f"{-x['gap']*x['uf']:.2f} {u}): più canali di scattering a tre fononi, e κ ne risente.")
        if x.get("vg_op") is not None and x.get("vg_ac"):
            p.append(f"Gli ottici hanno una velocità di gruppo media pari al {100*x['vg_op']/x['vg_ac']:.0f}% di "
                     "quella degli acustici: trasportano poco calore, ma fanno da bersaglio per i fononi acustici.")
    out.append(("Rami ottici", " ".join(p)))

    # ---------------- elettronico
    p = []
    e = x.get("elec")
    if x.get("metal"):
        p.append("Metallo" + (" con banda semipiena (numero dispari di elettroni per cella)" if x.get("odd") else "")
                 + ": la resistività dovuta ai fononi cresce come T per T ≳ Θ_D (il numero di fononi è ∝ T) e "
                 "come T⁵ per T ≪ Θ_D (Bloch–Grüneisen): a bassa T solo fononi con q piccolo, che deviano poco "
                 "gli elettroni.")
        if th and not x.get("reduced"):
            p.append(f"Con Θ_D = {th:.0f} K e T = {T:.0f} K sei nel regime "
                     + ("lineare in T." if T > 0.5 * th else ("di Bloch–Grüneisen (T⁵)." if T < 0.1 * th
                                                              else "di raccordo fra i due andamenti.")))
    elif e is None:
        p.append("Calcola le bande al passo 2 per collegare i fononi alla struttura elettronica (gap diretta o "
                 "indiretta, metallo o isolante).")
    elif e.get("gap") is None:
        p.append("Le bande del passo 2 non danno una gap (numero di elettroni di valenza non noto o dispari).")
    else:
        kind = "diretta" if e["direct"] else "indiretta"
        p.append(f"Dal passo 2 ({e['model']}): gap {kind} di {e['gap']:.2f} eV.")
        if not e["direct"] and e.get("q_ph") is not None:
            ph = ", ".join(f"{lab} {E:.1f}" for lab, E in e["q_ph"])
            p.append(f"Nella transizione indiretta il fonone fornisce il momento q = k_CBM − k_VBM "
                     f"(|q| = {e['q_abs']:.2f} 2π/a riportato nella prima zona). A quel q il modello dà "
                     f"ħω = {ph} meV"
                     + (" (con Keating i TA di bordo zona escono troppo alti)" if x.get("keating") else "")
                     + ": energie molto minori della gap, quindi il fonone serve per il momento, non per "
                     "l'energia. Lo stesso vale per lo scattering intervalle degli elettroni.")
        elif e["direct"]:
            p.append("Gap diretta: l'assorbimento al bordo non ha bisogno di fononi; i fononi entrano nello "
                     "scattering dei portatori e nell'allargamento delle righe.")
    if not x.get("metal"):
        if x.get("polar"):
            s = ("Cristallo polare: i modi LO portano un campo elettrico macroscopico che diffonde gli elettroni "
                 "(scattering ottico polare di Fröhlich), di solito il meccanismo dominante a temperatura ambiente "
                 "nei semiconduttori polari.")
            if x.get("E_LO") is not None:
                kT = P.KB * T / P.MEV
                n = P.occupation(x["E_LO"] * P.MEV, T)
                s += (f" ħω_LO = {x['E_LO']:.1f} meV ({x['E_LO_src']}); a T = {T:.0f} K k_BT = {kT:.1f} meV e "
                      f"l'occupazione dei fononi LO è N_LO = {n:.2f}: "
                      + ("emissione e assorbimento sono entrambi attivi." if n > 0.1 else
                         "ci sono pochi fononi LO, conta soprattutto l'emissione da parte di elettroni caldi."))
            s += (" Si aggiunge lo scattering acustico per potenziale di deformazione (μ ∝ T^(−3/2) per bande "
                  "paraboliche) e, nei cristalli senza centro di inversione, quello piezoelettrico.")
            p.append(s)
        else:
            p.append("Cristallo non polare (un solo elemento): niente scattering di Fröhlich. A bassa T domina lo "
                     "scattering acustico per potenziale di deformazione (μ_ac ∝ T^(−3/2)); a T più alte contano "
                     "anche i fononi ottici e, se il minimo della conduzione non è in Γ (valli multiple), lo "
                     "scattering intervalle.")
    p.append("Nessuna stima della mobilità: servirebbero potenziali di deformazione, masse efficaci e costanti "
             "dielettriche, che qui non ci sono.")
    out.append(("Trasporto elettronico (legame con i passi 2–4)", " ".join(p)))
    out.append(("Ipotesi", "; ".join(hyp) + "."))
    return out


# ---------------------------------------------------------------------------
# Passo 5
# ---------------------------------------------------------------------------
class Step5:
    def __init__(self, app):
        self.app = app
        self.res = None
        self.cmp = None
        self.model_key = None
        self.cursor_i = None
        self._fields_for = None
        self._pending = None
        self._dragT = False
        self._theta_src, self._theta_default, self._theta_chip0 = {}, {}, {}

    # ================================================================== pannello laterale
    def build_side(self, parent):
        s = Section(parent, "Modello dei fononi", tooltip="Livello A/B/C come al passo 2.")
        s.pack(fill="x")
        self.model = tk.StringVar(value="springs")
        self.model_rows = {}
        for key in MODELS:
            f = ttk.Frame(s.body)
            f.pack(fill="x", pady=(4, 2))
            top = ttk.Frame(f)
            top.pack(fill="x")
            rb = ttk.Radiobutton(top, text=MODEL_NAME[key], value=key, variable=self.model,
                                 command=self._model_changed)
            rb.pack(side="left")
            ch = chip(top, LEVEL_OF[key], LEVEL_CHIP[LEVEL_OF[key]])
            ch.pack(side="left", padx=6)
            ttk.Label(f, text=MODEL_DESC[key], style="Hint.TLabel", wraplength=270,
                      justify="left").pack(anchor="w", padx=(26, 0))
            why = ttk.Label(f, style="Warn.TLabel", wraplength=270, justify="left")
            why.pack(anchor="w", padx=(26, 0))
            self.model_rows[key] = (rb, ch, why)

        s = Section(parent, "Parametri del modello",
                    tooltip="Ogni valore ha la sua fonte. Se lo modifichi diventa «da verificare».")
        s.pack(fill="x")
        self.par_note = ttk.Label(s.body, style="Hint.TLabel", wraplength=280, justify="left")
        self.par_note.pack(anchor="w")
        self.grid = ParamGrid(s.body)
        self.grid.pack(fill="x", pady=(4, 0))
        self.nac_on = tk.BooleanVar(value=True)
        self.cb_nac = ttk.Checkbutton(s.body, text="Splitting LO–TO (cristalli polari)", variable=self.nac_on,
                                      command=self.compute)
        self.cb_nac.pack(anchor="w", pady=(6, 0))
        tip(self.cb_nac, "Correzione non analitica in Γ: il modo LO sale di ω²_LO − ω²_TO sperimentale. Esatta in "
                         "Γ; lontano da Γ la correzione viene smorzata con una gaussiana (interpolazione, non un "
                         "modello a ioni rigidi completo).")
        self.nac_why = ttk.Label(s.body, style="Hint.TLabel", wraplength=280, justify="left")
        self.nac_why.pack(anchor="w")
        r = ttk.Frame(s.body)
        r.pack(fill="x", pady=(8, 0))
        tip(ttk.Button(r, text="Calcola", style="Accent.TButton", command=self.compute),
            "Dispersione, densità degli stati e grandezze termiche (in background).").pack(side="left")
        tip(ttk.Button(r, text="Ripristina", command=self._reset_params),
            "Torna ai valori della fonte.").pack(side="left", padx=4)

        s = Section(parent, "Temperatura", tooltip="Usata nei commenti sul trasporto e nel cursore di Debye/Einstein.")
        s.pack(fill="x")
        self.s_T = SliderEntry(s.body, "T [K]", 1, 1500, 300, "{:.0f}", self._T_changed,
                               "Temperatura per i commenti sul trasporto e per il confronto Debye/Einstein. "
                               "Puoi anche cliccare sul grafico del calore specifico.")
        self.s_T.pack(fill="x", pady=2)

        s = Section(parent, "Grafico della dispersione")
        s.pack(fill="x")
        r = ttk.Frame(s.body)
        r.pack(fill="x")
        ttk.Label(r, text="Unità").pack(side="left")
        self.unit = tk.StringVar(value="THz")
        self.cb_unit = ttk.Combobox(r, textvariable=self.unit, values=list(UNITS), state="readonly", width=7)
        self.cb_unit.pack(side="left", padx=6)
        self.cb_unit.bind("<<ComboboxSelected>>", lambda e: self.redraw())
        self.show_ac, self.show_op = tk.BooleanVar(value=True), tk.BooleanVar(value=True)
        self.show_exp, self.show_dos = tk.BooleanVar(value=True), tk.BooleanVar(value=True)
        for v, t, h in ((self.show_ac, "Rami acustici", "I 3 rami con ω → 0 in Γ (1 LA, 2 TA)."),
                        (self.show_op, "Rami ottici", "I 3N − 3 rami con ω ≠ 0 in Γ (N = atomi della cella)."),
                        (self.show_exp, "Dati sperimentali", "Frequenze misurate nei punti di alta simmetria, se nel "
                                                             "database (archivio Ioffe)."),
                        (self.show_dos, "Densità degli stati accanto", "PHDOS del modello, per atomo.")):
            tip(ttk.Checkbutton(s.body, text=t, variable=v, command=self.redraw), h).pack(anchor="w")
        self.s_mesh = SliderEntry(s.body, "Griglia per DOS e C_V (n)", 6, 24, 14, "{:.0f}", None,
                                  "Punti q: n × n × n nella zona di Brillouin. Più alto = DOS più liscia, più lento. "
                                  "Premi «Calcola» per applicarlo.")
        self.s_mesh.pack(fill="x", pady=(6, 2))
        r = ttk.Frame(s.body)
        r.pack(fill="x", pady=(4, 0))
        tip(ttk.Button(r, text="Fissa come confronto", command=self.freeze_compare),
            "Memorizza la dispersione attuale: cambia i parametri, ricalcola e la vedi tratteggiata.").pack(side="left")
        tip(ttk.Button(r, text="Togli", command=self.clear_compare), "Rimuove il confronto.").pack(side="left", padx=4)
        self.cmp_lbl = ttk.Label(s.body, style="Hint.TLabel", wraplength=280, justify="left")
        self.cmp_lbl.pack(anchor="w")

    # ================================================================== area principale
    def build_main(self, parent):
        self.banner = Banner(parent, "Passo 5 — Fononi: dispersione ω(q) sullo stesso percorso delle bande, "
                                     "commenti sul trasporto e calore specifico. Clic sul grafico = leggi frequenza, "
                                     "energia e velocità di gruppo in quel q.")
        self.banner.pack(fill="x", pady=(0, 6))
        self.warn = Banner(parent, "", kind="warn")
        nb = self.nb = ttk.Notebook(parent)
        nb.pack(fill="both", expand=True)

        # --- scheda 1: dispersione
        t1 = ttk.Frame(nb)
        nb.add(t1, text="  Dispersione fononica  ")
        tiles = ttk.Frame(t1)
        tiles.pack(fill="x", pady=(4, 4))
        self.t_numax = Tile(tiles, "Frequenza massima")
        self.t_gap = Tile(tiles, "Gap acustico–ottico", tooltip="Minimo dei rami ottici − massimo degli acustici, "
                                                                "su tutta la griglia della zona di Brillouin.")
        self.t_theta = Tile(tiles, "Θ_D del modello", tooltip="Dalle velocità del suono mediate sulle direzioni "
                                                              "(limite di bassa temperatura).")
        self.t_vs = Tile(tiles, "Velocità del suono")
        self.t_stab = Tile(tiles, "Stabilità", tooltip="ω² < 0 = modo instabile; ω = 0 fuori da Γ = modo senza "
                                                       "forza di richiamo (mancano molle).")
        for t in (self.t_numax, self.t_gap, self.t_theta, self.t_vs, self.t_stab):
            t.pack(side="left", fill="both", expand=True, padx=3)
        bottom = ttk.Frame(t1)
        bottom.pack(side="bottom", fill="x", pady=(4, 0))
        self.insp_title = ttk.Label(bottom, style="H3.TLabel", wraplength=1000, justify="left")
        self.insp_title.pack(fill="x", anchor="w")
        self.insp_title.bind("<Configure>", lambda e: self.insp_title.configure(wraplength=max(300, e.width - 10)))
        cols = ("modo", "ramo", "nu", "E", "vg", "vp")
        self.insp = ttk.Treeview(bottom, columns=cols, show="headings", height=6)
        for c, t, w in (("modo", "Modo", 90), ("ramo", "Ramo", 90), ("nu", "ν [THz]", 90), ("E", "ħω [meV]", 90),
                        ("vg", "|v_g| [m/s]", 100), ("vp", "v_g lungo il percorso [m/s]", 170)):
            self.insp.heading(c, text=t)
            self.insp.column(c, width=w, anchor="center")
        self.insp.pack(fill="x")
        tip(self.insp, "v_g = ∇_q ω con il teorema di Hellmann–Feynman (dD/dq tra gli autovettori). Nei punti "
                       "degeneri gli autovettori sono scelti lungo la direzione del percorso. In Γ i valori sono "
                       "presi appena fuori da Γ.")
        self.fig = Figure(figsize=(9, 4.6), dpi=100)
        self.canvas = FigureCanvasTkAgg(self.fig, master=t1)
        make_toolbar(self.canvas, t1)
        self.canvas.get_tk_widget().pack(fill="both", expand=True)
        self.canvas.mpl_connect("button_press_event", self._disp_click)

        # --- scheda 2: trasporto
        t2 = ttk.Frame(nb)
        nb.add(t2, text="  Trasporto  ")
        tiles = ttk.Frame(t2)
        tiles.pack(fill="x", pady=(4, 4))
        self.tt_v = Tile(tiles, "v_LA / v_TA")
        self.tt_vm = Tile(tiles, "Media di Debye v_m")
        self.tt_th = Tile(tiles, "Θ_D")
        self.tt_r = Tile(tiles, "T / Θ_D")
        self.tt_lo = Tile(tiles, "ħω_LO / k_BT", tooltip="Solo per i cristalli polari.")
        for t in (self.tt_v, self.tt_vm, self.tt_th, self.tt_r, self.tt_lo):
            t.pack(side="left", fill="both", expand=True, padx=3)
        fr = ttk.Frame(t2)
        fr.pack(fill="both", expand=True)
        self.txt = themed(tk.Text(fr, wrap="word", relief="flat", padx=12, pady=10, height=20,
                                  font=("TkDefaultFont", 10)), "text")
        sb = ttk.Scrollbar(fr, orient="vertical", command=self.txt.yview)
        self.txt.configure(yscrollcommand=sb.set)
        sb.pack(side="right", fill="y")
        self.txt.pack(side="left", fill="both", expand=True)
        self.txt.tag_configure("h", font=("TkDefaultFont", 11, "bold"), spacing1=8, spacing3=3)
        self.txt.tag_configure("p", spacing3=4, lmargin1=4, lmargin2=4)

        # --- scheda 3: Debye vs Einstein
        t3 = ttk.Frame(nb)
        nb.add(t3, text="  Debye vs Einstein  ")
        top = ttk.Frame(t3)
        top.pack(fill="x", pady=(4, 2))
        self.th_vars, self.th_chips, self.th_err = {}, {}, {}
        for col, (k, lab, t) in enumerate((("D", "Θ_D [K]", "Temperatura di Debye: ħω_D/k_B, con ω_D fissata "
                                                              "dal numero di modi (3 per atomo)."),
                                            ("E", "Θ_E [K]", "Temperatura di Einstein: ħω_E/k_B, la frequenza "
                                                             "unica di tutti gli oscillatori."))):
            f = ttk.Frame(top)
            f.grid(row=0, column=col, sticky="w", padx=(0, 18))
            ttk.Label(f, text=lab).pack(side="left")
            v = tk.StringVar()
            e = tip(ttk.Entry(f, textvariable=v, width=8, justify="right"), t)
            e.pack(side="left", padx=4)
            e.bind("<Return>", lambda ev: self._theta_edited())
            e.bind("<FocusOut>", lambda ev: self._theta_edited())
            c = chip(f, "", "#8a8f98")
            c.pack(side="left")
            self.th_vars[k], self.th_chips[k] = v, c
            self.th_err[k] = ttk.Label(top, style="Warn.TLabel")
            self.th_err[k].grid(row=1, column=col, sticky="w")
        tip(ttk.Button(top, text="Ripristina", command=lambda: self._theta_defaults(force=True)),
            "Torna ai valori della fonte o del modello.").grid(row=0, column=2, sticky="w")
        opts = ttk.Frame(t3)
        opts.pack(fill="x")
        opts2 = ttk.Frame(t3)
        opts2.pack(fill="x", pady=(2, 0))
        self.c_D, self.c_E, self.c_DE = tk.BooleanVar(value=True), tk.BooleanVar(value=True), tk.BooleanVar(value=True)
        self.c_M, self.c_g, self.c_log = tk.BooleanVar(value=True), tk.BooleanVar(value=True), tk.BooleanVar(value=False)
        self.cv_unit = tk.StringVar(value="norm")
        for v, t, h in ((self.c_D, "Debye", "Fononi acustici con ω = v q fino a ω_D."),
                        (self.c_E, "Einstein", "Tutti i 3N modi alla stessa frequenza ω_E."),
                        (self.c_DE, "Debye (acustici) + Einstein (ottici)", "Per più atomi per cella: Debye sui 3 "
                         "rami acustici, Einstein sui 3N − 3 ottici."),
                        (self.c_M, "Modello del passo 5", "C_V esatto (armonico) dalla dispersione calcolata."),
                        (self.c_g, "Densità degli stati g(ν)", "Pannello a destra."),
                        (self.c_log, "Assi logaritmici", "Mostra bene T³ contro e^(−Θ_E/T) a bassa temperatura.")):
            cb = tip(ttk.Checkbutton(opts if v in (self.c_D, self.c_E, self.c_DE, self.c_M) else opts2, text=t,
                                     variable=v, command=self.redraw_thermal), h)
            cb.pack(side="left", padx=(0, 10))
            if v is self.c_DE:
                self.cb_DE = cb
            if v is self.c_M:
                self.cb_M = cb
        for val, t in (("norm", "C_V / 3Nk_B"), ("mol", "J/(mol·K)")):
            ttk.Radiobutton(opts2, text=t, value=val, variable=self.cv_unit,
                            command=self.redraw_thermal).pack(side="left", padx=(10, 0))
        bottom = ttk.Frame(t3)
        bottom.pack(side="bottom", fill="x", pady=(4, 0))
        tiles = ttk.Frame(bottom)
        tiles.pack(fill="x")
        self.tc_D = Tile(tiles, "Debye")
        self.tc_E = Tile(tiles, "Einstein")
        self.tc_diff = Tile(tiles, "Scarto Einstein − Debye", tooltip="(C_E − C_D) / C_D alla temperatura del cursore.")
        self.tc_DE = Tile(tiles, "Debye + Einstein")
        self.tc_M = Tile(tiles, "Modello armonico")
        for t in (self.tc_D, self.tc_E, self.tc_diff, self.tc_DE, self.tc_M):
            t.pack(side="left", fill="both", expand=True, padx=3)
        self.th_comment = ttk.Label(bottom, style="Hint.TLabel", wraplength=1050, justify="left")
        self.th_comment.pack(fill="x", anchor="w", pady=(4, 0))
        self.th_comment.bind("<Configure>", lambda e: self.th_comment.configure(wraplength=max(300, e.width - 10)))
        self.fig2 = Figure(figsize=(9, 4.2), dpi=100)
        self.canvas2 = FigureCanvasTkAgg(self.fig2, master=t3)
        make_toolbar(self.canvas2, t3)
        self.canvas2.get_tk_widget().pack(fill="both", expand=True)
        self.canvas2.mpl_connect("button_press_event", self._th_press)
        self.canvas2.mpl_connect("motion_notify_event", self._th_motion)
        self.canvas2.mpl_connect("button_release_event", lambda e: setattr(self, "_dragT", False))
        nb.bind("<<NotebookTabChanged>>", lambda e: self.redraw())

    # ================================================================== contesto
    def _material(self):
        return self.app.material

    def _models(self):
        """Disponibilità, livello e motivo di ogni modello per il cristallo corrente."""
        cr, m = self.app.crystal, self._material()
        out = {}
        tetra = C.is_tetrahedral_fcc(cr)
        key = (m or {}).get("formula") if m and m.get("prototype") in ("diamond", "zincblende") else None
        kd = KEATING["materials"].get(key) if key else None
        if not tetra:
            out["keating"] = dict(ok=False, level="-", why="Solo diamante e zincoblenda: servono 4 primi vicini "
                                                              "tetraedrici per ogni atomo.")
        elif kd:
            out["keating"] = dict(ok=True, level="A", key=key,
                                  why="" if kd["verified"] else "Valori di Martin non ricontrollati su una seconda "
                                                                "fonte: da verificare.")
        else:
            out["keating"] = dict(ok=True, level="-", key=None,
                                  why="Parametri di Martin non nel database per questo cristallo: inserisci α e β "
                                      "da una fonte.")
        els = sorted(set(cr.species))
        kt = KITTEL["elements"].get(els[0]) if len(els) == 1 and m else None
        if kt and kt.get("only_prototype") and m.get("prototype") != kt["only_prototype"]:
            kt = None
        if kt:
            out["theta"] = dict(ok=True, level="B", el=els[0],
                                why="" if kt["verified"] else "La fonte non indica l'allotropo: Θ_D da verificare.")
        elif len(els) == 1:
            out["theta"] = dict(ok=True, level="-", el=els[0],
                                why="Θ_D sperimentale non nel database per questo cristallo: inseriscila da una fonte.")
        else:
            out["theta"] = dict(ok=False, level="-", why="Una sola Θ_D non basta a fissare le molle di un composto.")
        out["springs"] = dict(ok=True, level="C", why="")
        return out

    def on_crystal(self):
        self.res = None
        self.cmp = None
        self.cursor_i = None
        self._theta_src, self._theta_default, self._theta_chip0 = {}, {}, {}
        for k in ("D", "E"):
            self.th_vars[k].set("")
        self.cmp_lbl.configure(text="")
        av = self._models()
        self._avail = av
        for key, (rb, ch, why) in self.model_rows.items():
            a = av[key]
            rb.state(["!disabled"] if a["ok"] else ["disabled"])
            if a["level"] in "ABC" and a["level"] != "-":
                lv, col = a["level"], LEVEL_CHIP[a["level"]]
            else:
                lv, col = ("manuale", LEVEL_CHIP["C"]) if a["ok"] else ("–", LEVEL_CHIP["-"])
            ch.configure(text=lv, bg=col)
            why.configure(text=a["why"])
        best = next((k for k in MODELS if av[k]["ok"] and av[k]["level"] in ("A", "B")), "springs")
        self.model.set(best)
        self._model_changed(compute=False)
        self._clear_plots("Premi «Calcola» o apri questo passo per calcolare i fononi.")
        self._theta_defaults(force=True)

    def on_bands(self):
        if self.res:
            self.update_transport()

    def on_show(self):
        if self.res is None and self.app.crystal is not None:
            self.compute()
        else:
            self.redraw()

    # ================================================================== parametri
    def _fields(self, key):
        cr, m = self.app.crystal, self._material()
        a = self._avail[key]
        if key == "keating":
            kd = KEATING["materials"].get(a.get("key")) if a.get("key") else None
            st = "verified" if kd and kd["verified"] else ("unverified" if kd else "empty")
            src = KEATING["source"] + ". " + KEATING["check"] if kd else "Nessun valore nel database."
            al = kd["alpha"] if kd else None
            be = kd["alpha"] * kd["beta_over_alpha"] if kd else None
            f = [dict(key="alpha", label="α (legame)", unit="N/m", value=_fmt(al), state=st, src=src,
                      tip="Costante di stiramento del legame (Keating)."),
                 dict(key="beta", label="β (angolo)", unit="N/m", value=_fmt(be), state=st, src=src,
                      tip="Costante di flessione dell'angolo fra legami (Keating).")]
            if len(set(cr.species)) == 2:
                lt = LOTO["materials"].get(a.get("key")) if a.get("key") else None
                s2 = "verified" if lt else "empty"
                src2 = (f"{LOTO['source']}: {lt['ref']}" if lt else
                        "Non nel database: lascia vuoto (niente splitting) o inserisci ν_TO e ν_LO misurati.")
                f += [dict(key="nu_TO", label="ν_TO(Γ) sper.", unit="THz", value=_fmt(lt and lt["nu_TO"]), state=s2,
                           src=src2, tip="Frequenza TO misurata in Γ: serve solo per l'ampiezza dello splitting."),
                      dict(key="nu_LO", label="ν_LO(Γ) sper.", unit="THz", value=_fmt(lt and lt["nu_LO"]), state=s2,
                           src=src2, tip="Frequenza LO misurata in Γ.")]
            return f, ("Valence force field di Keating. Le frequenze di confronto sperimentali (se presenti) sono "
                       "segnate nel grafico.")
        if key == "theta":
            kt = KITTEL["elements"].get(a.get("el")) if a["level"] == "B" else None
            st = ("verified" if kt["verified"] else "unverified") if kt else "empty"
            return [dict(key="theta", label="Θ_D sperimentale", unit="K", value=_fmt(kt and kt["theta"]), state=st,
                         src=KITTEL["source"] + ". " + KITTEL["note"] if kt else "Inserisci Θ_D da una fonte.",
                         tip="Fissa K₁: la Θ_D di bassa temperatura del modello viene resa uguale a questa."),
                    dict(key="r2", label="K₂ / K₁", unit="", value="0.5", state="choice",
                         src="Rapporto scelto per avere un reticolo stabile anche in bcc e cubico semplice; "
                             "non è un dato sperimentale.", tip="Molle verso i secondi vicini, in unità di K₁."),
                    dict(key="r3", label="K₃ / K₁", unit="", value="0", state="choice",
                         src="Terzo guscio: 0 = assente.", tip="Molle verso i terzi vicini, in unità di K₁.")], (
                "Molle centrali; la scala delle frequenze viene dalla Θ_D sperimentale.")
        return [dict(key="K1", label="K₁ (1° guscio)", unit="N/m", value="", state="empty",
                     src="Vuoto = frequenze in unità ridotte ν/ν₀ con ν₀ = √(K₁/u)/2π.",
                     tip="Costante delle molle verso i primi vicini. Lascia vuoto per le unità ridotte."),
                dict(key="r2", label="K₂ / K₁", unit="", value="0.5", state="choice",
                     src="Scelta didattica (con le sole molle ai primi vicini bcc, cubico semplice e salgemma "
                         "non sono stabili).", tip="Molle verso i secondi vicini, in unità di K₁."),
                dict(key="r3", label="K₃ / K₁", unit="", value="0", state="choice", src="Terzo guscio: 0 = assente.",
                     tip="Molle verso i terzi vicini: servono quando restano modi a frequenza nulla.")], (
            "Molle centrali sui gusci di vicini del cristallo (distanze entro il 3% = stesso guscio).")

    def _model_changed(self, compute=True):
        key = self.model.get()
        if not self._avail[key]["ok"]:
            return
        fields, note = self._fields(key)
        self.grid.set_fields(fields)
        self._fields_for = key
        self.par_note.configure(text=note)
        cr = self.app.crystal
        polar = key == "keating" and len(set(cr.species)) == 2
        self.cb_nac.state(["!disabled"] if polar else ["disabled"])
        self.nac_why.configure(text="" if polar else (
            "Splitting LO–TO: solo per cristalli polari con due atomi per cella nel modello di Keating."
            if key == "keating" else "Splitting LO–TO: disponibile solo con il modello di Keating."))
        if compute and self.app.step == 4:
            self.compute()

    def _reset_params(self):
        self._model_changed(compute=True)

    def _gather(self):
        """Legge e controlla i parametri; errori accanto ai campi. Ritorna dict o None."""
        key = self.model.get()
        raw = self.grid.raw()
        out, ok = {}, True

        def get(k, what, **kw):
            nonlocal ok
            try:
                return _float(raw.get(k, ""), what, **kw)
            except ValueError as e:
                self.grid.error(k, str(e))
                ok = False
                return None

        if key == "keating":
            out["alpha"], out["beta"] = get("alpha", "α"), get("beta", "β")
            if "nu_TO" in raw:
                to = get("nu_TO", "ν_TO", allow_empty=True)
                lo = get("nu_LO", "ν_LO", allow_empty=True)
                if ok and (to is None) != (lo is None):
                    self.grid.error("nu_LO" if lo is None else "nu_TO", "Servono entrambe le frequenze (o nessuna).")
                    ok = False
                elif ok and to is not None and lo <= to:
                    self.grid.error("nu_LO", "Nei cristalli polari ν_LO > ν_TO (relazione di Lyddane–Sachs–Teller).")
                    ok = False
                out["loto"] = (to, lo) if ok and to is not None else None
        elif key == "theta":
            out["theta"] = get("theta", "Θ_D")
            if out["theta"] and out["theta"] > 1e4:
                self.grid.error("theta", "Θ_D oltre 10⁴ K non ha senso fisico per un solido.")
                ok = False
            out["r2"], out["r3"] = get("r2", "K₂/K₁", positive=False), get("r3", "K₃/K₁", positive=False)
        else:
            out["K1"] = get("K1", "K₁", allow_empty=True)
            out["r2"], out["r3"] = get("r2", "K₂/K₁", positive=False), get("r3", "K₃/K₁", positive=False)
        for k in ("r2", "r3"):
            if ok and out.get(k) is not None and out[k] < 0:
                self.grid.error(k, "Una molla negativa rende il reticolo instabile: usa un valore ≥ 0.")
                ok = False
        if not ok:
            self.app.status("⚠ Parametri del passo 5 non validi: vedi i messaggi accanto ai campi.")
            return None
        out["model"] = key
        out["manual"] = self.grid.any_manual()
        return out

    # ================================================================== calcolo
    def compute(self):
        if self.app.crystal is None:
            return
        par = self._gather()
        if par is None:
            return
        cr, std = self.app.crystal, self.app.std
        prim = std["primitive"]
        av = self._avail[par["model"]]
        n_mesh = int(round(self.s_mesh.get()))
        use_nac = self.nac_on.get()
        mat_name = self.app.card["name"]

        def job(progress):
            ks, xs, ticks, labels, _ = C.kpath(cr, std=std)
            key = par["model"]
            info = {}
            if key == "keating":
                level = "A" if av["level"] == "A" and not par["manual"] else "manuale"
                model = P.keating_model(prim, par["alpha"], par["beta"], name=MODEL_NAME[key], level=level)
                if par.get("loto") and use_nac:
                    model.set_nac(P.nac_charges_from_splitting(prim, *par["loto"]))
                    info["loto"] = par["loto"]
            elif key == "theta":
                ks3 = [1.0, par["r2"], par["r3"]]
                m1 = P.spring_model_n(prim, ks3)
                th1, _ = m1.debye_temperature(60)
                if not th1:
                    raise ValueError("Con questi rapporti K₂/K₁, K₃/K₁ il reticolo ha modi acustici instabili o "
                                     "nulli: non si può scalare su Θ_D. Aumenta K₂/K₁.")
                K1 = (par["theta"] / th1)**2
                info["K1"] = K1
                level = "B" if av["level"] == "B" and not par["manual"] else "manuale"
                model = P.spring_model_n(prim, [K1, K1 * par["r2"], K1 * par["r3"]], name=MODEL_NAME[key],
                                         level=level)
            else:
                K1 = par["K1"]
                model = P.spring_model_n(prim, [K1 or 1.0, (K1 or 1.0) * par["r2"], (K1 or 1.0) * par["r3"]],
                                         name=MODEL_NAME[key], level="C", reduced=K1 is None)
            progress(0.1)
            path = P.phonon_path(model, ks, xs, progress=lambda f: progress(0.1 + 0.3 * f))
            W = model.mesh_frequencies(n_mesh, progress=lambda f: progress(0.4 + 0.5 * f))
            grid, g = P.phdos(W)
            th, vm = model.debye_temperature(100)
            cubic = self.app.card["crystal_system"] == "cubico"
            vdir = np.array([1.0, 0, 0]) if cubic else path["dirs"][0]
            vs = model.sound_velocities(vdir)
            progress(1.0)
            return dict(model=model, ks=ks, xs=xs, ticks=ticks, labels=labels, path=path, W=W, dos=(grid, g),
                        theta=th, vm=vm, vs=vs, vdir=vdir, cubic=cubic, info=info, par=par, name=mat_name,
                        n_mesh=n_mesh)

        def done(res, dt):
            self.res = res
            self.cursor_i = None
            self.app._refresh_stepper()
            self._summaries()
            self._theta_defaults()
            self.redraw()
            self.update_transport()
            m = res["model"]
            self.app.status(f"Fononi calcolati: {m.name} (livello {m.level}), {3*m.N} rami, "
                            f"griglia {n_mesh}³ in {dt:.2f} s.")

        self.worker_run(job, done)

    def worker_run(self, job, done):
        self.app.worker.run(job, done, lambda e: self.app.error("Fononi", e), "fononi")

    # ================================================================== riepiloghi
    def _summaries(self):
        r = self.res
        m = r["model"]
        W = r["W"]
        nu = W / (2 * np.pi * 1e12)
        unit, uf = self._unit()
        numax = nu.max()
        self.t_numax.set(f"{numax*uf:.3g} {unit}", "" if m.reduced else f"{numax*UNITS['meV']:.1f} meV")
        s = np.sort(nu, axis=1)
        if m.N > 1:
            gap = s[:, 3:].min() - s[:, :3].max()
            r["gap"] = gap
            self.t_gap.set(f"{gap*uf:.3g} {unit}" if gap > 0 else "nessuno",
                           "" if gap > 0 else f"ottici sotto gli acustici di {-gap*uf:.3g} {unit}")
        else:
            r["gap"] = None
            self.t_gap.set("—", "un atomo per cella: niente ottici")
        lit = self._theta_lit()
        if m.reduced or not r["theta"]:
            self.t_theta.set("—", "serve K₁ in N/m" if m.reduced else "acustici instabili o nulli")
        else:
            self.t_theta.set(f"{r['theta']:.0f} K", f"Kittel: {lit[0]:.0f} K" if lit else "nessun dato sperimentale")
        vd = self._vdir_label()
        if m.reduced:
            self.t_vs.set("—", "serve K₁ in N/m")
        else:
            self.t_vs.set(f"{r['vs']['L']:.0f} / {r['vs']['T1']:.0f} m/s", f"LA / TA lungo {vd}")
        wmax = abs(W).max()
        neg = int((W < -1e-3 * wmax).sum())
        zero = int((np.abs(W) < 1e-3 * wmax).sum())
        r["stable"] = not (neg or zero)
        if neg:
            self.t_stab.set("instabile", f"{neg} modi con ω² < 0 sulla griglia")
        elif zero:
            self.t_stab.set("modi a ω = 0", f"{zero} modi senza forza di richiamo: aggiungi K₃ o un altro guscio")
        else:
            self.t_stab.set("stabile", "ω² > 0 su tutta la griglia")
        msg = []
        if neg or zero:
            msg.append("Il modello ha modi " + ("instabili (ω² < 0, disegnati con frequenza negativa)" if neg else
                                                "con frequenza nulla fuori da Γ") +
                       ": mancano molle che diano rigidità a quelle deformazioni (es. strati non collegati, "
                       "rotazioni di gruppi di atomi). Aggiungi K₃/K₁ o cambia modello.")
        if m.level == "manuale":
            msg.append("Parametri inseriti o modificati a mano: risultati da verificare.")
        if msg:
            self.warn.set(" ".join(msg))
            self.warn.pack(fill="x", pady=(0, 6), before=self.nb)
        else:
            self.warn.pack_forget()
        self.banner.set(self._banner_text())

    def _banner_text(self):
        r = self.res
        m = r["model"]
        src = {"A": "parametri pubblicati, numeri confrontabili con gli esperimenti",
               "B": "scala dalla Θ_D sperimentale, forma qualitativa",
               "C": "didattico", "manuale": "parametri inseriti a mano"}[m.level]
        extra = ""
        if r["info"].get("loto"):
            extra = f" Splitting LO–TO da ν_TO = {r['info']['loto'][0]:g}, ν_LO = {r['info']['loto'][1]:g} THz."
        if r["info"].get("K1"):
            extra = f" K₁ = {r['info']['K1']:.3g} N/m ricavata da Θ_D."
        return (f"{r['name']} · {m.name} · livello {m.level} ({src}) · {3*m.N} rami: 3 acustici"
                + (f" + {3*m.N-3} ottici" if m.N > 1 else "") + f".{extra} Clic sul grafico per leggere un punto.")

    def _theta_lit(self):
        av = self._avail.get("theta", {})
        kt = KITTEL["elements"].get(av.get("el")) if av.get("level") == "B" else None
        return (kt["theta"], kt["verified"]) if kt else None

    def _vdir_label(self):
        r = self.res
        if r["cubic"]:
            return "[100]"
        lab = r["labels"]
        return f"{lab[0]}→{lab[1].split('|')[0]}" if len(lab) > 1 else "il primo tratto del percorso"

    def _unit(self):
        if self.res and self.res["model"].reduced:
            return "ν₀", 1 / (math.sqrt(1 / P.AMU) / (2 * np.pi * 1e12))
        u = self.unit.get()
        return u, UNITS[u]

    # ================================================================== disegno
    def _clear_plots(self, text):
        for fig, cv in ((self.fig, self.canvas), (self.fig2, self.canvas2)):
            fresh(fig)
            fig.text(0.5, 0.5, text, ha="center", va="center", color=PAL["muted"], fontsize=11)
            cv.draw_idle()
        for t in (self.t_numax, self.t_gap, self.t_theta, self.t_vs, self.t_stab):
            t.set("—", "")
        self.insp.delete(*self.insp.get_children())
        self.insp_title.configure(text="")
        self.txt.configure(state="normal")
        self.txt.delete("1.0", "end")
        self.txt.configure(state="disabled")
        self.warn.pack_forget()

    def redraw(self):
        if not self.res:
            return
        tab = self.nb.index("current")
        if tab == 0:
            self.draw_dispersion()
        elif tab == 2:
            self.redraw_thermal()

    def draw_dispersion(self):
        r = self.res
        m = r["model"]
        unit, uf = self._unit()
        fresh(self.fig)
        dos = self.show_dos.get()
        if dos:
            gs = self.fig.add_gridspec(1, 2, width_ratios=(4.2, 1), wspace=0.04)
            ax = self.ax = self.fig.add_subplot(gs[0])
            axd = self.fig.add_subplot(gs[1], sharey=ax)
        else:
            ax = self.ax = self.fig.add_subplot(111)
            axd = None
        xs = r["xs"]
        Wt = r["path"]["Wt"] / (2 * np.pi * 1e12) * uf
        ac = r["path"]["acoustic"]
        brk = self._breaks()
        if self.cmp and self.cmp["xs"].shape == xs.shape:
            cx, cW = self._split(xs, self.cmp["Wt"] * uf / self.cmp["uf0"], brk)
            for b in range(cW.shape[1]):
                ax.plot(cx, cW[:, b], "--", color=CMP_COLOR, lw=1.2, zorder=1)
        px, pW = self._split(xs, Wt, brk)
        for b in range(Wt.shape[1]):
            is_ac = ac[b]
            if (is_ac and not self.show_ac.get()) or (not is_ac and not self.show_op.get()):
                continue
            ax.plot(px, pW[:, b], color=ACOUSTIC_COLOR if is_ac else OPTICAL_COLOR, lw=1.9, zorder=3)
        for t in r["ticks"]:
            ax.axvline(t, color=PAL["grid"], lw=0.8, zorder=0)
        ax.axhline(0, color=PAL["grid"], lw=0.8)
        ax.set_xticks(r["ticks"])
        ax.set_xticklabels(r["labels"])
        ax.set_xlim(xs[0], xs[-1])
        ax.set_ylabel("ν / ν₀  (ν₀ = √(K₁/u)/2π)" if m.reduced else f"Frequenza [{unit}]")
        ax.set_title(f"{r['name']} · {m.name} (livello {m.level})")
        handles = [Line2D([], [], color=ACOUSTIC_COLOR, lw=2.2, label="acustici (LA, TA)")]
        if m.N > 1:
            handles.append(Line2D([], [], color=OPTICAL_COLOR, lw=2.2, label=f"ottici ({3*m.N-3})"))
        ref = self._ref_points()
        if ref and self.show_exp.get() and not m.reduced:
            xx, yy = zip(*ref["pts"])
            ax.plot(xx, np.array(yy) * uf, "D", ms=6, mfc=PAL["window"], mec=PAL["fg"], mew=1.3, zorder=6,
                    clip_on=False)
            handles.append(Line2D([], [], ls="", marker="D", ms=6, mfc=PAL["window"], mec=PAL["fg"],
                                  label=f"sperimentale ({ref['ref']})"))
        if self.cmp:
            handles.append(Line2D([], [], color=CMP_COLOR, ls="--", lw=1.4, label=f"confronto: {self.cmp['label']}"))
        ax.legend(handles=handles, loc="upper right", fontsize=8.5)
        top = max(Wt.max(), max(yy) * uf if ref and self.show_exp.get() and not m.reduced else 0) * 1.08
        bot = min(0, Wt.min() * 1.08)
        ax.set_ylim(bot, top)
        if axd is not None:
            grid, g = r["dos"]
            ax_y = grid * uf
            axd.fill_betweenx(ax_y, 0, g / uf, color=PAL["accent"], alpha=0.25, lw=0)
            axd.plot(g / uf, ax_y, color=PAL["accent"], lw=1.4)
            axd.set_title(f"PHDOS / atomo [1/{unit}]", fontsize=9.5)
            axd.tick_params(labelleft=False)
            axd.set_xlim(left=0)
        if self.cursor_i is not None:
            ax.axvline(xs[self.cursor_i], color=PAL["star"], lw=1.5, zorder=5)
        self.fig.subplots_adjust(left=0.08, right=0.98, top=0.92, bottom=0.11)
        self.canvas.draw_idle()

    def _breaks(self):
        """Indici i in cui il percorso salta (es. "U|K"): fra i-1 e i non si traccia la linea."""
        ks = self.res["ks"]
        step = np.median(np.linalg.norm(np.diff(ks, axis=0), axis=1))
        return [i for i in range(1, len(ks)) if np.linalg.norm(ks[i] - ks[i - 1]) > 5 * step + 1e-9]

    @staticmethod
    def _split(xs, Y, brk):
        if not brk:
            return xs, Y
        xs2, Y2, last = [], [], 0
        for i in brk:
            xs2 += [xs[last:i], [np.nan]]
            Y2 += [Y[last:i], np.full((1, Y.shape[1]), np.nan)]
            last = i
        xs2.append(xs[last:])
        Y2.append(Y[last:])
        return np.concatenate(xs2), np.vstack(Y2)

    def _ref_points(self):
        m = self._material()
        if not m or not self.res or self.res["model"].N != 2:
            return None
        key = m.get("formula") if m.get("prototype") in ("diamond", "zincblende") else None
        d = REF["materials"].get(key)
        if not d:
            return None
        pts = []
        for x, lab in zip(self.res["ticks"], self.res["labels"]):
            for name in lab.split("|"):
                k = "GAMMA" if name == "Γ" else name
                for v in d.get(k, {}).values():
                    pts.append((x, v))
        return dict(pts=pts, ref=d["ref"]) if pts else None

    # ------------------------------------------------------------ ispezione
    def _disp_click(self, event):
        if not self.res or event.inaxes is not getattr(self, "ax", None) or event.button != 1:
            return
        if self.canvas.toolbar.mode:
            return
        i = int(np.argmin(np.abs(self.res["xs"] - event.xdata)))
        self.cursor_i = i
        self.inspect(i)
        self.draw_dispersion()

    def inspect(self, i):
        r = self.res
        m = r["model"]
        q, d = r["ks"][i], r["path"]["dirs"][i]
        w, v, V = m.group_velocity(q, d)
        perm = r["path"]["perm"][i]
        ac = r["path"]["acoustic"]
        branch_of = {int(perm[b]): b for b in range(len(perm))}
        fl = P.longitudinal_fraction(V, d, m.N)
        ac_modes = [j for j in range(len(w)) if ac[branch_of.get(j, j)]]
        iL = max(ac_modes, key=lambda j: fl[j]) if ac_modes else None
        labels = [("LA" if j == iL else "TA") if j in ac_modes else
                  (("LO" if fl[j] > 0.5 else "TO") if m.N == 2 else ("ottico L" if fl[j] > 0.5 else "ottico T"))
                  for j in range(len(w))]
        frac = q @ np.linalg.inv(m.prim.reciprocal())
        a = (4 * m.prim.volume)**(1 / 3) if r["cubic"] else None
        qtxt = f"q = ({frac[0]:+.3f}, {frac[1]:+.3f}, {frac[2]:+.3f}) in unità dei vettori reciproci"
        if a and self.app.card["bravais"].startswith("cF"):
            qq = q / (2 * np.pi / a)
            qtxt += f" = ({qq[0]:+.3f}, {qq[1]:+.3f}, {qq[2]:+.3f}) 2π/a"
        qtxt += f";  |q| = {np.linalg.norm(q):.4f} Å⁻¹"
        near = min(zip(r["ticks"], r["labels"]), key=lambda t: abs(t[0] - r["xs"][i]))
        if abs(near[0] - r["xs"][i]) < 1e-6:
            qtxt = f"Punto {near[1]}: " + qtxt
        if np.linalg.norm(q) < 2e-3:
            qtxt += "  (in Γ: valori appena fuori da Γ lungo il percorso)"
        self.insp_title.configure(text=qtxt)
        self.insp.delete(*self.insp.get_children())
        for j in range(len(w)):
            b = branch_of.get(j, j)
            nu = w[j] / (2 * np.pi * 1e12)
            if m.reduced:
                nu_s, E_s, vg, vp = f"{nu*self._unit()[1]:.4f} ν₀", "—", "—", "—"
            else:
                nu_s, E_s = f"{nu:.3f}", f"{nu*UNITS['meV']:.2f}"
                vg, vp = f"{np.linalg.norm(v[j]):.0f}", f"{v[j] @ d:+.0f}"
            self.insp.insert("", "end", values=[labels[j], "acustico" if ac[b] else "ottico", nu_s, E_s, vg, vp])

    # ================================================================== trasporto
    def _transport_inputs(self):
        r = self.res
        m = r["model"]
        app = self.app
        unit, uf = self._unit()
        x = dict(T=self.s_T.get(), model_name=m.name, level=m.level, reduced=m.reduced, N=m.N, unit=unit, uf=uf,
                 gap=r.get("gap"), stable=r.get("stable", True), keating=m.name.startswith("Keating"))
        lit = self._theta_lit()
        x["theta_lit"] = lit[0] if lit else None
        x["theta_model"] = r["theta"] if not m.reduced else None
        if not m.reduced:
            x.update(vL=r["vs"]["L"], vT1=r["vs"]["T1"], vT2=r["vs"]["T2"], vm=r["vm"], vdir=self._vdir_label())
        # velocita' di gruppo medie lungo il percorso (derivata lungo la coordinata del percorso)
        Wt, xs = r["path"]["Wt"], r["xs"]
        dx = np.diff(xs) * 1e10
        ok = dx > 1e-12
        dW = np.abs(np.diff(Wt, axis=0))[ok] / dx[ok][:, None]
        ac = r["path"]["acoustic"]
        if not m.reduced:
            x["vg_ac"] = float(dW[:, ac].mean())
            x["vg_op"] = float(dW[:, ~ac].mean()) if m.N > 1 else None
        etype = app.card.get("electronic_type")
        nv = app.card.get("n_valence_primitive")
        x["odd"] = bool(nv and nv % 2)
        x["metal"] = etype == "metal" or x["odd"]
        x["polar"] = len(set(app.crystal.species)) > 1
        if x["polar"] and m.N == 2:
            w0 = r["path"]["W"]
            gi = [i for i in range(len(r["ks"])) if np.linalg.norm(r["ks"][i]) < 1e-9]
            if gi and not m.reduced:
                E_mod = w0[gi[0]].max() / (2 * np.pi * 1e12) * UNITS["meV"]
                lt = r["info"].get("loto")
                if lt:
                    x["E_LO"] = lt[1] * UNITS["meV"]
                    x["E_LO_src"] = f"sperimentale; il modello con lo splitting dà {E_mod:.1f} meV"
                else:
                    x["E_LO"] = E_mod
                    x["E_LO_src"] = "dal modello, senza splitting LO–TO"
        x["elec"] = self._electronic(r)
        return x

    def _electronic(self, r):
        b = self.app.bands
        if not b:
            return None
        e = b.get("edges")
        from kp_step2 import SOLVER_NAMES
        out = dict(model=SOLVER_NAMES.get(b["main"], b["main"]), gap=None)
        if not e:
            return out
        kv, kc = b["ks"][e["k_vbm"]], b["ks"][e["k_cbm"]]
        out.update(gap=e["gap"], direct=bool(np.linalg.norm(kv - kc) < 1e-6))
        if not out["direct"] and not r["model"].reduced:
            m = r["model"]
            q = P.reduce_to_bz(kc - kv, m.prim)
            a = (4 * m.prim.volume)**(1 / 3) if self.app.card["bravais"].startswith("cF") else (m.prim.volume)**(1 / 3)
            dq = q / (np.linalg.norm(q) or 1)
            w, V = m.solve(q[None], dq[None], vectors=True)
            labs, _ = P.mode_labels(m, V[0], dq, w[0])
            out["q_ph"] = [(lab, ww / (2 * np.pi * 1e12) * UNITS["meV"]) for lab, ww in zip(labs, w[0])]
            out["q_abs"] = np.linalg.norm(q) / (2 * np.pi / a)
        return out

    def update_transport(self):
        if not self.res:
            return
        x = self._transport_inputs()
        m = self.res["model"]
        self.txt.configure(state="normal")
        self.txt.delete("1.0", "end")
        for h, p in transport_comments(x):
            if p:
                self.txt.insert("end", h + "\n", "h")
                self.txt.insert("end", p + "\n", "p")
        self.txt.configure(state="disabled")
        if m.reduced:
            for t in (self.tt_v, self.tt_vm):
                t.set("—", "serve K₁ in N/m")
        else:
            self.tt_v.set(f"{x['vL']:.0f} / {x['vT1']:.0f} m/s", f"lungo {x['vdir']}")
            self.tt_vm.set(f"{x['vm']:.0f} m/s" if x.get("vm") else "—", "⟨Σ v⁻³⟩/3 sulle direzioni")
        th = x["theta_lit"] or x["theta_model"]
        self.tt_th.set(f"{th:.0f} K" if th else "—", "Kittel" if x["theta_lit"] else ("modello" if th else ""))
        self.tt_r.set(f"{x['T']/th:.2f}" if th else "—", f"T = {x['T']:.0f} K")
        if x.get("E_LO") is not None:
            kT = P.KB * x["T"] / P.MEV
            self.tt_lo.set(f"{x['E_LO']/kT:.2f}", f"ħω_LO = {x['E_LO']:.1f} meV, k_BT = {kT:.1f} meV")
        else:
            self.tt_lo.set("—", "cristallo non polare" if not x["polar"] else "")

    def _T_changed(self):
        if self._pending:
            self.app.after_cancel(self._pending)
        self._pending = self.app.after(60, self._T_apply)

    def _T_apply(self):
        self._pending = None
        if self.res:
            self.update_transport()
        if self.nb.index("current") == 2:
            self.redraw_thermal()

    # ================================================================== Debye vs Einstein
    def _theta_defaults(self, force=False):
        """Θ_D: Kittel se disponibile, altrimenti dal modello; Θ_E: dal modello (ħ√⟨ω²⟩/k_B degli ottici,
        o di tutti i modi con un atomo per cella), altrimenti √(3/5) Θ_D (stesso ⟨ω²⟩ del Debye)."""
        r = self.res
        phys = r is not None and not r["model"].reduced
        lit = self._theta_lit() if getattr(self, "_avail", None) else None
        for k in ("D", "E"):
            if not force and self._theta_src.get(k) == "manual":
                continue
            val, src, st = None, "", "empty"
            if k == "D":
                if lit:
                    val, src, st = lit[0], "Kittel", "verified" if lit[1] else "unverified"
                elif phys and r["theta"]:
                    val, src, st = r["theta"], "dal modello", "derived"
            else:
                if phys:
                    N = r["model"].N
                    val = P.theta_einstein_from(r["W"], optical_only=N > 1, N=N)
                    src, st = ("modello: ħ√⟨ω²⟩ ottici" if N > 1 else "modello: ħ√⟨ω²⟩"), "derived"
                else:
                    try:
                        thD = float(clean_number(self.th_vars["D"].get()))
                        val, src, st = math.sqrt(3 / 5) * thD, "√(3/5)·Θ_D", "derived"
                    except ValueError:
                        pass
            self.th_vars[k].set(f"{val:.0f}" if val else "")
            self._theta_default[k] = self.th_vars[k].get()
            self._theta_src[k] = st
            txt = {"verified": f"{src} · verificato", "unverified": f"{src} · da verificare",
                   "derived": src, "empty": "inserisci un valore"}[st]
            bg = STATE_STYLE["verified" if st in ("verified", "derived")
                             else ("unverified" if st == "unverified" else "empty")][1]
            self.th_chips[k].configure(text=txt, bg=bg)
            self._theta_chip0[k] = (st, txt, bg)
            self.th_err[k].configure(text="")
        if self.nb.index("current") == 2:
            self.redraw_thermal()

    def _theta_edited(self):
        for k in ("D", "E"):
            v = self.th_vars[k].get().strip()
            if v and v != self._theta_default.get(k, "") and self._theta_src.get(k) != "manual":
                self._theta_src[k] = "manual"
                self.th_chips[k].configure(text="a mano · da verificare", bg=STATE_STYLE["manual"][1])
            elif v == self._theta_default.get(k) and self._theta_src.get(k) == "manual" and k in self._theta_chip0:
                self._theta_src[k], txt, bg = self._theta_chip0[k]
                self.th_chips[k].configure(text=txt, bg=bg)
        self.redraw_thermal()

    def _thetas(self):
        out = {}
        for k, name in (("D", "Θ_D"), ("E", "Θ_E")):
            try:
                v = _float(self.th_vars[k].get(), name, allow_empty=True)
                if v is not None and v > 1e5:
                    raise ValueError(f"{name} oltre 10⁵ K non ha senso fisico.")
                out[k] = v
                self.th_err[k].configure(text="")
            except ValueError as e:
                out[k] = None
                self.th_err[k].configure(text="⚠ " + str(e))
        return out

    def redraw_thermal(self):
        th = self._thetas()
        T0 = self.s_T.get()
        r = self.res
        N = r["model"].N if r else len(self.app.std["primitive"].species) if self.app.std else 1
        phys = r is not None and not r["model"].reduced
        self.cb_DE.state(["!disabled"] if N > 1 else ["disabled"])
        self.cb_M.state(["!disabled"] if phys else ["disabled"])
        fresh(self.fig2)
        if self.c_g.get():
            gs = self.fig2.add_gridspec(1, 2, width_ratios=(1.6, 1), wspace=0.28)
            ax = self.ax_cv = self.fig2.add_subplot(gs[0])
            axg = self.fig2.add_subplot(gs[1])
        else:
            ax = self.ax_cv = self.fig2.add_subplot(111)
            axg = None
        scale = DULONG_PETIT if self.cv_unit.get() == "mol" else 1.0
        tops = [t for t in (th["D"], th["E"]) if t]
        Tmax = max([1.5 * max(tops) if tops else 600, 1.15 * T0, 50])
        log = self.c_log.get()
        T = np.geomspace(max(Tmax / 2000, 0.5), Tmax, 500) if log else np.linspace(Tmax / 500, Tmax, 500)
        vals = {}
        if th["D"] and self.c_D.get():
            ax.plot(T, P.cv_debye(T, th["D"]) * scale, color=ACOUSTIC_COLOR, lw=2, label=f"Debye (Θ_D = {th['D']:.0f} K)")
        if th["E"] and self.c_E.get():
            ax.plot(T, P.cv_einstein(T, th["E"]) * scale, "--", color="#e07b00", lw=2,
                    label=f"Einstein (Θ_E = {th['E']:.0f} K)")
        if N > 1 and th["D"] and th["E"] and self.c_DE.get():
            ax.plot(T, P.cv_debye_einstein(T, th["D"], th["E"], N) * scale, ":", color="#2a9d3a", lw=2.2,
                    label=f"Debye (3 acustici) + Einstein ({3*N-3} ottici)")
        if phys and self.c_M.get():
            # sotto T_min la griglia finita non ha modi abbastanza bassi: la curva sarebbe sottostimata
            wpos = r["W"][r["W"] > 0]
            t_min = P.HBAR * wpos.min() / P.KB
            Tm = T[::5][T[::5] >= t_min]
            ax.plot(Tm, P.cv_model(Tm, r["W"]) * scale, color=PAL["fg"], lw=1.2, alpha=0.8,
                    label=f"modello armonico, griglia {r['n_mesh']}³ (da {t_min:.0f} K)")
        ax.axhline(scale, color=PAL["muted"], lw=0.9, ls="-.")
        ax.text(T[-1], scale * 1.01, "Dulong–Petit", ha="right", va="bottom", fontsize=8.5, color=PAL["muted"])
        ax.axvline(T0, color=PAL["star"], lw=1.5)
        if log:
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.set_ylim(1e-6 * scale, 1.4 * scale)
        else:
            ax.set_ylim(0, 1.12 * scale)
            ax.set_xlim(0, Tmax)
        ax.set_xlabel("T [K]")
        ax.set_ylabel("C_V / 3Nk_B" if scale == 1 else "C_V [J/(mol·K)], mole di atomi")
        ax.set_title("Calore specifico a volume costante")
        ax.grid(True, alpha=0.5)
        if ax.get_legend_handles_labels()[0]:
            ax.legend(fontsize=8.5, loc="lower right")
        if not tops:
            ax.text(0.5, 0.5, "Inserisci Θ_D e Θ_E in kelvin", transform=ax.transAxes, ha="center",
                    color=PAL["muted"])
        if axg is not None:
            self._draw_g(axg, th, N, r if phys else None)
        self.fig2.subplots_adjust(left=0.07, right=0.98, top=0.9, bottom=0.12)
        self.canvas2.draw_idle()
        # letture al cursore
        cD = P.cv_debye(T0, th["D"]) if th["D"] else None
        cE = float(P.cv_einstein(T0, th["E"])) if th["E"] else None
        f = lambda c: "—" if c is None else (f"{c*scale:.4g}" + (" J/(mol·K)" if scale != 1 else ""))
        self.tc_D.set(f(cD), f"T = {T0:.0f} K")
        self.tc_E.set(f(cE), f"T = {T0:.0f} K")
        self.tc_diff.set(f"{100*(cE-cD)/cD:+.1f} %" if cD and cE is not None and cD > 1e-12 else "—")
        if N > 1 and th["D"] and th["E"]:
            self.tc_DE.set(f(float(P.cv_debye_einstein(T0, th["D"], th["E"], N))), f"{N} atomi per cella")
        else:
            self.tc_DE.set("—", "un atomo per cella" if N == 1 else "")
        self.tc_M.set(f(float(P.cv_model([T0], r["W"])[0])) if phys else "—",
                      "" if phys else "serve un modello in unità fisiche")
        self.th_comment.configure(text=self._thermal_comment(th, T0, N, cD, cE))

    def _draw_g(self, axg, th, N, r):
        h_kb = H_PLANCK / P.KB * 1e12              # K per THz
        if r is not None:
            grid, g = r["dos"]
            axg.fill_between(grid, 0, g, color=PAL["fg"], alpha=0.15, lw=0)
            axg.plot(grid, g, color=PAL["fg"], lw=1.2, label="modello")
        top = 0
        if th["D"] and self.c_D.get():
            nuD = th["D"] / h_kb
            nu = np.linspace(0, nuD, 200)
            axg.plot(nu, 9 * nu**2 / nuD**3, color=ACOUSTIC_COLOR, lw=2, label="Debye")
            axg.plot([nuD, nuD], [9 / nuD, 0], color=ACOUSTIC_COLOR, lw=2)
            top = max(top, 9 / nuD)
        if th["E"] and self.c_E.get():
            nuE = th["E"] / h_kb
            axg.axvline(nuE, color="#e07b00", ls="--", lw=2, label="Einstein: δ(ν − ν_E), peso 3")
        if N > 1 and th["D"] and th["E"] and self.c_DE.get():
            nua = th["D"] * N**(-1 / 3) / h_kb
            nu = np.linspace(0, nua, 150)
            axg.plot(nu, 9 / N * nu**2 / nua**3, ":", color="#2a9d3a", lw=2.2, label="acustici (Debye)")
        axg.set_xlabel("ν [THz]")
        axg.set_ylabel("g(ν) per atomo [1/THz]")
        axg.set_title("Densità degli stati vibrazionali")
        axg.set_ylim(bottom=0)
        axg.set_xlim(left=0)
        if axg.get_legend_handles_labels()[0]:
            axg.legend(fontsize=8, loc="upper left")

    def _thermal_comment(self, th, T0, N, cD, cE):
        s = ("Bassa T: Debye dà C_V ∝ T³ perché i modi acustici hanno ω = v q fino a frequenza zero, quindi a "
             "qualunque T c'è una frazione ∝ T³ di modi eccitati; Einstein mette tutti i modi a ω_E e per "
             "T ≪ Θ_E crolla come (Θ_E/T)² e^(−Θ_E/T) (con gli assi logaritmici si vede bene). Alta T: ogni modo "
             f"vale k_B e C_V → 3Nk_B = {DULONG_PETIT:.1f} J/(mol·K) per mole di atomi (Dulong–Petit). ")
        if N > 1:
            s += (f"Con {N} atomi per cella i 3 rami acustici seguono bene Debye, mentre i {3*N-3} ottici, quasi "
                  "piatti, sono meglio descritti da Einstein: la combinazione tiene il T³ giusto e la salita dovuta "
                  "agli ottici. ")
        if th["D"] and cD is not None and cE is not None:
            reg = "bassa" if T0 < 0.1 * th["D"] else ("alta" if T0 > th["D"] else "intermedia")
            s += f"A T = {T0:.0f} K (T/Θ_D = {T0/th['D']:.2f}, temperatura {reg}): Debye {cD:.3f}, Einstein {cE:.3f}."
        return s

    def _th_press(self, event):
        if event.inaxes is getattr(self, "ax_cv", None) and event.button == 1 and not self.canvas2.toolbar.mode:
            self._dragT = True
            self._set_T(event.xdata)

    def _th_motion(self, event):
        if self._dragT and event.inaxes is getattr(self, "ax_cv", None) and event.xdata:
            self._set_T(event.xdata)

    def _set_T(self, x):
        if x and x > 0:
            self.s_T.set(float(x))
            self._T_changed()

    # ================================================================== confronto
    def freeze_compare(self):
        if not self.res:
            self.app.status("Calcola prima i fononi.")
            return
        r = self.res
        unit, uf = self._unit()
        self.cmp = dict(xs=r["xs"].copy(), Wt=r["path"]["Wt"] / (2 * np.pi * 1e12) * uf, uf0=uf,
                        label=f"{r['model'].name}" + (" (modificato)" if r["model"].level == "manuale" else ""))
        self.cmp_lbl.configure(text=f"Confronto memorizzato: {self.cmp['label']}. Ora cambia modello o parametri "
                                    "e premi «Calcola».")
        self.redraw()

    def clear_compare(self):
        self.cmp = None
        self.cmp_lbl.configure(text="")
        self.redraw()

    # ================================================================== salvataggio
    def get_state(self):
        return dict(model=self.model.get(), params=self.grid.raw(), nac=self.nac_on.get(),
                    mesh=int(round(self.s_mesh.get())), unit=self.unit.get(), T=self.s_T.get(),
                    theta_D=self.th_vars["D"].get(), theta_E=self.th_vars["E"].get(),
                    theta_src=dict(self._theta_src),
                    show=dict(ac=self.show_ac.get(), op=self.show_op.get(), exp=self.show_exp.get(),
                              dos=self.show_dos.get()))

    def set_state(self, st):
        """Riapplica uno stato salvato; le chiavi mancanti (file di versioni precedenti) restano ai valori
        predefiniti."""
        if not st:
            return
        key = st.get("model")
        if key in MODELS and self._avail.get(key, {}).get("ok"):
            self.model.set(key)
            self._model_changed(compute=False)
            self.grid.set_raw(st.get("params", {}))
        self.nac_on.set(bool(st.get("nac", True)))
        if st.get("mesh"):
            self.s_mesh.set(float(st["mesh"]))
        if st.get("unit") in UNITS:
            self.unit.set(st["unit"])
        if st.get("T"):
            self.s_T.set(float(st["T"]))
        for k, v in st.get("show", {}).items():
            var = dict(ac=self.show_ac, op=self.show_op, exp=self.show_exp, dos=self.show_dos).get(k)
            if var is not None:
                var.set(bool(v))
        src = st.get("theta_src", {})
        for k, name in (("D", "theta_D"), ("E", "theta_E")):
            if src.get(k) == "manual" and st.get(name):
                self.th_vars[k].set(st[name])
                self._theta_src[k] = "manual"
                self.th_chips[k].configure(text="a mano · da verificare", bg=STATE_STYLE["manual"][1])
        self.res = None
