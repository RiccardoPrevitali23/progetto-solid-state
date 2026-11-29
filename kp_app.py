"""
k·p Explorer - dal cristallo alla massa efficace.

Flusso a passi:  1 Cristallo  ->  2 Bande  ->  3 k·p  ->  4 Masse e DOS  ->  5 Fononi
Avvio:  python kp_app.py
Requisiti: Python 3.9+ con Tkinter, numpy, matplotlib, spglib, seekpath, gemmi, sv-ttk

Struttura: questo file contiene la finestra (barra dei passi, tema, file, guida) e i
parametri di Kane del passo 4; i passi sono in kp_step1..5.py (fononi: phonons.py).
"""

from __future__ import annotations

import os
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

import numpy as np
import matplotlib
matplotlib.use("TkAgg")
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg

import crystal as C
import kp_core as K
import kp_general as KP
from kp_step1 import Step1Mixin
from kp_step2 import Step2Mixin
from kp_step3 import Step3Mixin
from kp_step4 import Step4
from kp_step5 import Step5
from ui_widgets import (restore_chips, LEVEL_CHIP, PAL, ScrollFrame, Section, ToolTip, Worker, chip, clean_number, make_toolbar,
                        set_theme, tip)

try:
    import sv_ttk
except ImportError:                      # l'app funziona anche senza il tema
    sv_ttk = None

KANE_DATA = C.load_json("kane_vurgaftman_2001.json")

STEPS = ["Cristallo", "Bande", "k·p", "Masse e DOS", "Fononi"]
STEP_TIPS = ["Scegli o costruisci il cristallo e controlla la scheda del materiale.",
             "Bande lungo il percorso della zona di Brillouin, con il modello scelto.",
             "Sviluppo k·p in un punto k0: masse efficaci e validità dell'approssimazione.",
             "Modelli delle slide (Kane 8×8): bande, masse, superfici isoenergetiche, DOS.",
             "Dispersione fononica, commenti sul trasporto, calore specifico (Debye ed Einstein)."]
LOCK_REASON = {1: "Prima costruisci un cristallo valido al passo 1.",
               2: "Prima calcola le bande al passo 2.",
               3: "Il passo 4 usa il modello di Kane: vale solo per diamante e zincoblenda (reticolo cF tetraedrico).",
               4: "Prima costruisci un cristallo valido al passo 1."}
KANE_FIELDS = (
    ("Necessari", (("Eg0", "E_G [eV]", "Gap diretta in Γ a 0 K."),
                   ("Delta", "Δ [eV]", "Separazione spin-orbita della valenza in Γ."),
                   ("Ep", "E_P [eV]", "Energia di Kane E_P = 2|⟨S|p_x|X⟩|²/m0 (slide 05d p. 41)."))),
    ("Bande remote (facoltativi)", (("me", "m_e [m0]", "Massa dell'elettrone di letteratura (rinormalizzazione)."),
                                    ("g1", "γ1", "Parametro di Luttinger."), ("g2", "γ2", "Parametro di Luttinger."),
                                    ("g3", "γ3", "Parametro di Luttinger."),
                                    ("F", "F", "Contributo delle bande remote alla massa dell'elettrone."))),
    ("Temperatura (facoltativi)", (("alpha", "α [eV/K]", "Coefficiente di Varshni."),
                                   ("beta", "β [K]", "Coefficiente di Varshni."))),
)
KANE_SOURCE = {"lit": ("Vurgaftman 2001 · verificato", "#2e7d32"),
               "epm": ("E_G, E_P dal pseudopotenziale", "#b26a00"),
               "manual": ("valori inseriti a mano", "#5f6b7a"),
               None: ("mancano E_G, Δ o E_P", "#b42318")}

HELP = """\
k·p EXPLORER — COME SI USA

La barra in alto mostra i cinque passi: ✓ = fatto, 🔒 = bloccato (passa il
mouse per sapere perché). In ogni passo il riquadro azzurro dice cosa fare.

1  CRISTALLO
   Quattro modi: materiale dal database, «Reticolo + base» (tutti gli atomi
   della cella, la centratura aggiunge le copie), «Gruppo spaziale + Wyckoff»
   (solo gli atomi non equivalenti, la simmetria genera gli altri), file CIF.
   L'app verifica la simmetria (spglib), standardizza la cella primitiva e
   costruisce il percorso nella zona di Brillouin (seekpath, convenzione HPKOT).
   Reticolo e base fissano simmetria e zona di Brillouin, NON le energie.

2  BANDE
   Il modello ha un livello di affidabilità:
   A = parametri empirici pubblicati (Cohen-Bergstresser 1966, Vogl 1983,
       Vurgaftman 2001): numeri confrontabili con gli esperimenti;
   B = modello per atomo (empty-core, Harrison + NIST): solo qualitativo;
   C = elettrone libero / quasi libero: didattico.
   «Confronta» sovrappone un secondo modello (tratteggio); ogni modello ha lo
   zero sulla propria cima della valenza.

3  k·p
   Il metodo delle slide 05d pp. 33-40, 48 in un punto k0 qualsiasi, con le
   autofunzioni del pseudopotenziale:
     p_nm = Σ_G c*_nG c_mG ħ(k0+G)
     (m0/m*)_ij = δ_ij + (2/m0) Σ_m Re(p^i_nm p^j_mn)/(E_n − E_m)
   «Massa di una banda»: formula al 2° ordine (banda non degenere).
   «Gruppo di bande»: partizione di Löwdin; con lo stato s e la tripletta p in
   Γ si ritrova il Kane 8×8 senza spin-orbita.
   Il grafico confronta k·p (tratteggio) e bande complete (continuo); la zona
   rossa è dove l'errore supera la soglia.

4  MASSE E DOS (solo diamante/zincoblenda)
   Formule di p. 41, Kane 8×8 esatto, 8×8 + bande remote (Luttinger), con
   cursore, massa vs gap, superfici isoenergetiche e densità degli stati.
   I parametri di Kane sono a sinistra, con la loro fonte.

5  FONONI (qualsiasi cristallo)
   Dispersione ω(q) sullo stesso percorso delle bande, con matrice dinamica
     D_ab(q) = Σ_R Φ_ab(R) e^{iq·(R+τ_b−τ_a)} / √(M_a M_b),   ω² = autovalori.
   A = Keating (diamante/zincoblenda, parametri di Martin 1970), con splitting
       LO–TO dalle frequenze sperimentali in Γ nei cristalli polari;
   B = molle centrali scalate sulla Θ_D sperimentale (Kittel), un elemento;
   C = molle centrali didattiche (senza K₁: unità ridotte).
   Clic sul grafico: ν, ħω e velocità di gruppo v_g = ∇_q ω (Hellmann–Feynman).
   «Trasporto»: velocità del suono, regime di umklapp, Fröhlich vs potenziale
   di deformazione, fononi per la gap indiretta (dalle bande del passo 2).
   «Debye vs Einstein»: C_V(T), con cursore; Debye per gli acustici +
   Einstein per gli ottici nei cristalli con più atomi.

LIMITI
 - Il pseudopotenziale non include lo spin-orbita (Δ = 0).
 - Fononi: modello armonico; nessuna stima di κ o mobilità (mancano γ di
   Grüneisen e potenziali di deformazione). Keating sovrastima i TA di bordo zona.
 - Il pseudopotenziale locale di Cohen-Bergstresser sottostima E_P
   (GaAs: 18 eV contro 28.8 eV di Vurgaftman).
 - I valori marcati "da verificare" non sono stati controllati su una fonte.
"""


class App(Step1Mixin, Step2Mixin, Step3Mixin, tk.Tk):
    def __init__(self):
        super().__init__()
        self.title("k·p Explorer — dal cristallo alla massa efficace")
        self.geometry("1400x900")
        self.minsize(1120, 740)
        self.theme = "light"
        self._theme_ok, self._tk_note = bool(sv_ttk), ""
        if sv_ttk:
            try:
                sv_ttk.set_theme("light")
            except tk.TclError:
                # es. Python di Apple su macOS: Tk 8.5, mentre sv-ttk richiede Tk 8.6
                self._theme_ok = False
                self._tk_note = (f"Tk {self.tk.eval('info patchlevel')} è troppo vecchio per il tema dell'app: aspetto "
                                 "semplificato e niente tema scuro. Installa Python da python.org (Tk 8.6) e ricrea "
                                 ".venv (vedi README).")
        set_theme("light")
        self._styles()
        self.crystal = self.material = self.card = self.std = self.bands = self.pw = None
        self.kane_source = None
        self._kp_visited = False
        self.unlocked = {0: True, 1: False, 2: False, 3: False, 4: False}
        self.step = 0
        self.figs = []

        self._build_topbar()
        self._build_statusbar()
        body = ttk.Frame(self)
        body.pack(fill="both", expand=True)
        self.side_host = ttk.Frame(body)
        self.side_host.pack(side="left", fill="y")
        ttk.Separator(body, orient="vertical").pack(side="left", fill="y")
        self.main_host = ttk.Frame(body, padding=(10, 8))
        self.main_host.pack(side="left", fill="both", expand=True)
        self.worker = Worker(self, self._busy, self._progress)
        self.bind_all("<<NotebookTabChanged>>", lambda e: ToolTip.hide_all(), add="+")

        self.sides = [ScrollFrame(self.side_host, width=330) for _ in STEPS]
        self.mains = [ttk.Frame(self.main_host) for _ in STEPS]
        self.step4 = Step4(self)
        self.step5 = Step5(self)
        self._build_step1()
        self._build_step2()
        self._build_step3()
        self._build_kane_section(self.sides[3].inner)
        self.step4.build_side(self.sides[3].inner)
        self.step4.build_main(self.mains[3])
        self.step5.build_side(self.sides[4].inner)
        self.step5.build_main(self.mains[4])
        self.figs += [(self.step4.fig, self.step4.canvas), (self.step4.fig2, self.step4.canvas2),
                      (self.step4.fig3, self.step4.canvas3), (self.step5.fig, self.step5.canvas),
                      (self.step5.fig2, self.step5.canvas2)]
        self._theme_canvases()
        self.show_step(0)
        self.load_preset(self.preset_names.index("GaAs"))
        if self._tk_note:
            self.after(800, lambda: self.status("⚠ " + self._tk_note))
            self.btn_theme.state(["disabled"])

    # ================================================================== stile
    def _styles(self):
        st = ttk.Style(self)
        f = "TkDefaultFont"
        st.configure("Section.TButton", anchor="w", font=(f, 10, "bold"))
        st.configure("Step.TButton", padding=(12, 5))
        st.configure("H2.TLabel", font=(f, 13, "bold"))
        st.configure("H3.TLabel", font=(f, 10, "bold"))
        st.configure("Big.TLabel", font=(f, 13))
        st.configure("Hint.TLabel", foreground=PAL["muted"], font=(f, 9))
        st.configure("Muted.TLabel", foreground=PAL["muted"])
        st.configure("Warn.TLabel", foreground=PAL["warn_fg"], font=(f, 9))
        if not sv_ttk:
            st.configure("Accent.TButton", font=(f, 10, "bold"))

    def _theme_canvases(self):
        for sf in self.sides:
            sf.canvas.configure(background=PAL["window"])

    def toggle_theme(self):
        if not self._theme_ok:
            self.status("⚠ " + self._tk_note)
            return
        self.theme = "dark" if self.theme == "light" else "light"
        if sv_ttk:
            sv_ttk.set_theme(self.theme)
        set_theme(self.theme)
        self._styles()
        self._theme_canvases()
        self.btn_theme.configure(text="☀  Tema chiaro" if self.theme == "dark" else "☾  Tema scuro")
        self.redraw_all()
        self.after_idle(restore_chips)          # dopo che Tk ha finito di ricolorare

    def redraw_all(self):
        for fig, canvas in self.figs:              # figure ancora vuote: almeno lo sfondo
            fig.set_facecolor(PAL["window"])
            canvas.draw_idle()
        if self.card:
            self.draw_structure()
            self.fill_card()
        if self.bands:
            self.draw_bands()
        if self.step == 2 and getattr(self, "_kp_EP", None) is not None:
            self._k0_changed()
        if self.step4.ctx:
            self.step4.redraw()
        self.step5.redraw()
        self._update_kane_chip()

    def _figure(self, parent, size=(8, 4.8), toolbar=True):
        fig = Figure(figsize=size, dpi=100)
        fig.set_facecolor(PAL["window"])
        canvas = FigureCanvasTkAgg(fig, master=parent)
        if toolbar:
            make_toolbar(canvas, parent)
        canvas.get_tk_widget().pack(fill="both", expand=True)
        self.figs.append((fig, canvas))
        return fig, canvas

    # ================================================================== barre
    def _build_topbar(self):
        bar = ttk.Frame(self, padding=(10, 8))
        bar.pack(fill="x")
        ttk.Label(bar, text="k·p Explorer", style="H2.TLabel").pack(side="left", padx=(0, 18))
        self.step_btns, self.step_tips = [], []
        for i, name in enumerate(STEPS):
            b = ttk.Button(bar, text=name, style="Step.TButton", command=lambda i=i: self.show_step(i))
            b.pack(side="left", padx=(0, 2))
            self.step_btns.append(b)
            self.step_tips.append(ToolTip(b, STEP_TIPS[i]))
            if i < len(STEPS) - 1:
                ttk.Label(bar, text="›", style="Muted.TLabel").pack(side="left", padx=3)
        for txt, cmd, t in (("Guida", self.show_help, "Come si usa l'app, livelli di affidabilità, limiti."),
                            ("Salva…", self.save_config, "Salva cristallo e parametri in un file JSON."),
                            ("Apri…", self.load_config, "Carica una configurazione salvata (JSON).")):
            tip(ttk.Button(bar, text=txt, command=cmd), t).pack(side="right", padx=2)
        self.btn_theme = tip(ttk.Button(bar, text="☾  Tema scuro", command=self.toggle_theme),
                             "Alterna tema chiaro e scuro (anche i grafici).")
        self.btn_theme.pack(side="right", padx=(2, 10))
        ttk.Separator(self, orient="horizontal").pack(fill="x")

    def _refresh_stepper(self):
        done = [self.crystal is not None, self.bands is not None, self._kp_visited, False,
                self.step5.res is not None]
        for i, b in enumerate(self.step_btns):
            locked = not self.unlocked[i]
            icon = "🔒 " if locked else ("✓ " if done[i] and i != self.step else "")
            b.configure(text=f"{icon}{i+1} · {STEPS[i]}",
                        style="Accent.TButton" if i == self.step else "Step.TButton")
            b.state(["disabled"] if locked else ["!disabled"])
            self.step_tips[i].text = LOCK_REASON[i] if locked else STEP_TIPS[i]

    def _build_statusbar(self):
        bar = ttk.Frame(self, padding=(10, 4))
        bar.pack(fill="x", side="bottom")
        ttk.Separator(self, orient="horizontal").pack(fill="x", side="bottom")
        self.st_mat = ttk.Label(bar, text="—", style="H3.TLabel")
        self.st_mat.pack(side="left", padx=(0, 12))
        self.st_sg = ttk.Label(bar, text="", style="Muted.TLabel")
        self.st_sg.pack(side="left", padx=(0, 12))
        self.st_level = chip(bar, "", LEVEL_CHIP["C"])
        self.st_level.pack(side="left", padx=(0, 12))
        self.st_time = ttk.Label(bar, text="", style="Muted.TLabel")
        self.st_time.pack(side="right", padx=(8, 0))
        self.prog = ttk.Progressbar(bar, length=120, mode="determinate", maximum=1.0)
        self.prog.pack(side="right")
        self.st_msg = ttk.Label(bar, text="", style="Muted.TLabel")
        self.st_msg.pack(side="left", fill="x", expand=True)

    def _busy(self, on, label):
        if on:
            self.prog.configure(value=0)
            self.st_time.config(text=f"calcolo: {label}…")
            self.config(cursor="watch")
        else:
            self.prog.configure(value=1.0)
            self.st_time.config(text=f"tempo di calcolo {label}")
            self.config(cursor="")

    def _progress(self, f):
        self.prog.configure(value=f)

    def set_level(self, level, text=None):
        self.st_level.configure(text=text or f"modello di livello {level}", bg=LEVEL_CHIP.get(level, LEVEL_CHIP["C"]))
        self.st_level.tooltip.text = "A = parametri empirici pubblicati, B = modello per atomo (qualitativo), " \
                                     "C = didattico. Spiegazione completa al passo 2."

    def status(self, msg):
        self.st_msg.config(text=msg)

    def error(self, title, exc):
        msg = str(exc)
        if not isinstance(exc, (C.CrystalError, ValueError)):
            msg = f"{type(exc).__name__}: {exc}"
        messagebox.showerror(title, msg)
        self.status("✖ " + msg)

    # ================================================================== passi
    def show_step(self, i):
        ToolTip.hide_all()                 # il widget sotto il mouse sparisce senza evento <Leave>
        if not self.unlocked[i]:
            self.status("🔒 " + LOCK_REASON.get(i, ""))
            self.bell()
            return
        for s in self.sides:
            s.pack_forget()
        for m in self.mains:
            m.pack_forget()
        self.sides[i].pack(fill="y", expand=True)
        self.mains[i].pack(fill="both", expand=True)
        self.step = i
        self._refresh_stepper()
        if i == 2:
            self.prepare_kp()
        if i == 3:
            self.step4.redraw_soon()
        if i == 4:
            self.step5.on_show()

    def unlock(self, i, on=True):
        self.unlocked[i] = on
        self._refresh_stepper()

    def set_crystal(self, cr, keep_editor=False):
        self.status("Verifica della simmetria…")

        def job(progress):
            return C.material_card(cr), cr.standard()

        def done(res, dt):
            card, std = res
            self.crystal, self.card, self.std = cr, card, std
            self.material = card["database"]["material"] if card["database"]["status"] == "presente" else None
            self.bands = self.pw = None
            self._kp_EP = None
            self._kp_visited = False
            self._kp_mode_set = False
            self.k0_custom, self.k0_name = None, "Γ"
            self._fill_editor_from(cr, set_current=not keep_editor)
            self._reset_solver_params()
            self.reset_kane()
            self.draw_structure()
            self.fill_card()
            self._update_solver_choices()
            self.unlock(1, True)
            self.unlock(2, False)
            self.unlock(3, C.is_tetrahedral_fcc(cr))
            self.step5.on_crystal()
            self.unlock(4, True)
            self.st_mat.config(text=f"{card['name']} ({card['formula']})")
            self.st_sg.config(text=f"{card['spacegroup']} (n. {card['sg_number']})")
            self.status(card["database"]["text"])
            cb = getattr(self, "_after_crystal", None)
            self._after_crystal = None
            if cb:
                cb()
            if self.step != 0:
                self.show_step(0)

        def err(e):
            self._after_crystal = None
            self.error("Cristallo non valido", e)

        self.worker.run(job, done, err, "simmetria")

    # ================================================================== parametri di Kane (passo 4)
    def _build_kane_section(self, parent):
        s = Section(parent, "Parametri di Kane", tooltip="Usati da tutti i modelli del passo 4.")
        s.pack(fill="x")
        r = ttk.Frame(s.body)
        r.pack(fill="x", pady=(0, 4))
        ttk.Label(r, text="Fonte:").pack(side="left")
        self.kane_chip = chip(r, "", LEVEL_CHIP["C"])
        self.kane_chip.pack(side="left", padx=6)
        self.kane_vars = {}
        for title, fields in KANE_FIELDS:
            ttk.Label(s.body, text=title, style="H3.TLabel").pack(anchor="w", pady=(6, 0))
            g = ttk.Frame(s.body)
            g.pack(fill="x")
            for i, (k, lab, t) in enumerate(fields):
                v = tk.StringVar()
                ttk.Label(g, text=lab).grid(row=i // 2, column=(i % 2) * 2, sticky="w", padx=(0, 4))
                tip(ttk.Entry(g, textvariable=v, width=8), t + " Vuoto = non disponibile.").grid(
                    row=i // 2, column=(i % 2) * 2 + 1, padx=(0, 10), pady=1)
                self.kane_vars[k] = v
        r = ttk.Frame(s.body)
        r.pack(fill="x", pady=(8, 0))
        tip(ttk.Button(r, text="Applica", style="Accent.TButton", command=lambda: self.apply_kane(edited=True)),
            "Ridisegna il passo 4 con questi valori.").pack(side="left")
        self.btn_kane_reset = tip(ttk.Button(r, text="Ripristina", command=lambda: (self.reset_kane(), self.status(
            "Parametri di Kane riportati ai valori della fonte."))),
            "Torna ai valori di letteratura (Vurgaftman 2001), se il materiale li ha.")
        self.btn_kane_reset.pack(side="left", padx=4)
        tip(ttk.Button(s.body, text="Prendi E_G ed E_P dal pseudopotenziale", command=self.kane_from_epm),
            "Calcola in Γ E_G e E_P = 4C Σ|p^x_sv|² dalle autofunzioni a onde piane (come al passo 3). "
            "Δ resta quello inserito (0 se vuoto): il pseudopotenziale non ha spin-orbita.").pack(fill="x", pady=(6, 0))

    def _kane_strings(self):
        return {k: v.get().strip() for k, v in self.kane_vars.items()}

    def reset_kane(self):
        data = (self.material or {}).get("data", {})
        for v in self.kane_vars.values():
            v.set("")
        if "kane" in data:
            k = KANE_DATA["materials"][data["kane"]]
            for key in self.kane_vars:
                if key in k:
                    self.kane_vars[key].set(f"{k[key]:g}")
            self.kane_source, self.kane_ref, self._kane_lit = "lit", dict(k), data["kane"]
        else:
            self.kane_source, self.kane_ref, self._kane_lit = None, None, None
        self._kane_set = self._kane_strings()
        self.btn_kane_reset.state(["!disabled"] if self.kane_ref else ["disabled"])
        self.apply_kane()

    def set_kane_values(self, Eg, Ep, source, level=None):
        prev = self.step4.ctx
        self._kane_epm_level = level
        self.kane_vars["Eg0"].set(f"{Eg:.4f}")
        self.kane_vars["Ep"].set(f"{Ep:.3f}")
        if not self.kane_vars["Delta"].get().strip():
            self.kane_vars["Delta"].set("0")
        self.kane_source = source
        self._kane_set = self._kane_strings()
        self.apply_kane()
        was = f" (prima: E_G = {prev['Eg0']:.3f} eV, E_P = {prev['Ep']:.1f} eV)" if prev else ""
        self.status(f"Passo 4: ora E_G = {Eg:.3f} eV ed E_P = {Ep:.2f} eV dal pseudopotenziale{was}. "
                    "«Ripristina» torna ai valori di letteratura.")

    def _source_text(self):
        if self.kane_source == "lit":
            return f"Vurgaftman 2001 ({self._kane_lit}, verificato)"
        if self.kane_source == "epm":
            lvl = getattr(self, "_kane_epm_level", None) or (self.card or {}).get("solvers", {}).get(
                "epm", {}).get("level", "A")
            return ("E_G ed E_P dal pseudopotenziale" if lvl == "A" else
                    f"E_G ed E_P da un modello di livello {lvl}: solo qualitativo e didattico")
        return "valori inseriti a mano"

    def kane_context(self):
        def val(k):
            s = clean_number(self.kane_vars[k].get())
            return float(s) if s else None
        vals = {k: val(k) for k in self.kane_vars}
        if None in (vals["Eg0"], vals["Delta"], vals["Ep"]):
            return None
        if vals["Eg0"] <= 0:
            raise ValueError("E_G deve essere > 0: con E_G ≤ 0 (gap nulla o invertita, come nell'α-Sn) le formule "
                             "delle slide divergono e il modello di Kane del passo 4 non si applica.")
        if vals["Delta"] < 0 or vals["Ep"] < 0:
            raise ValueError("Δ ed E_P non possono essere negativi (E_P = 2|⟨S|p_x|X⟩|²/m0 ≥ 0).")
        if not self.card or not C.is_tetrahedral_fcc(self.crystal):
            return None
        a_nm = (4 * self.std["primitive"].volume)**(1 / 3) / 10
        remote = None
        if all(vals[k] is not None for k in ("g1", "g2", "g3", "F", "me")):
            # I parametri di Luttinger sono fittati insieme a E_G, Delta, E_P della stessa fonte: i termini
            # delle bande remote si ricavano da quel set, poi restano fissi se E_G o E_P cambiano.
            ref = self.kane_ref or vals
            remote = dict(Eg0=ref["Eg0"], Delta=ref["Delta"], Ep=ref["Ep"], F=vals["F"], me=vals["me"],
                          g1=vals["g1"], g2=vals["g2"], g3=vals["g3"])
        return dict(name=self.card["name"], Eg0=vals["Eg0"], Delta=vals["Delta"], Ep=vals["Ep"], a_nm=a_nm,
                    alpha=vals["alpha"], beta=vals["beta"] if vals["alpha"] is not None else None,
                    remote=remote, remote_source="Vurgaftman 2001" if self.kane_ref else "valori inseriti",
                    remote_literature=self.kane_source == "lit",
                    hybrid_note=(K.hybrid_remote_note(self.kane_source == "lit", remote["Ep"], vals["Ep"])
                                 if remote and self.kane_ref else None),
                    source=self._source_text())

    def apply_kane(self, edited=False):
        if edited and self._kane_strings() != getattr(self, "_kane_set", None):
            self.kane_source = "manual"
            self._kane_set = self._kane_strings()
        try:
            ctx = self.kane_context()
        except ValueError as e:
            msg = str(e) if "E_G" in str(e) or "Δ" in str(e) else "Parametri di Kane non validi: usa numeri."
            self.status("⚠ " + msg)
            self.step4.set_context(None, msg, can_fetch=False)
            self._update_kane_chip(None)
            return
        self._update_kane_chip(ctx)
        if not self.crystal or not C.is_tetrahedral_fcc(self.crystal):
            self.step4.set_context(None, "Il modello di Kane vale solo per diamante e zincoblenda.", can_fetch=False)
            return
        epm_ok = self.card["solvers"]["epm"]["level"] == "A"
        self.step4.set_context(ctx, ("Per questo materiale non ci sono parametri di Kane nel database. Puoi "
                                     "scriverli a sinistra (E_G, Δ, E_P) oppure ricavare E_G ed E_P dal "
                                     "pseudopotenziale."
                                     if epm_ok else "Scrivi E_G, Δ ed E_P a sinistra (servono per il modello di Kane). "
                                     "Il pseudopotenziale di livello A non è disponibile per questo materiale."),
                               can_fetch=epm_ok)
        if edited and ctx:
            self.status("Parametri di Kane applicati.")
        elif edited:
            self.status("⚠ Servono almeno E_G, Δ ed E_P.")

    def _update_kane_chip(self, ctx="?"):
        if not hasattr(self, "kane_chip"):
            return
        if ctx == "?":
            ctx = self.step4.ctx
        key = self.kane_source if ctx else None
        txt, col = KANE_SOURCE[key]
        self.kane_chip.configure(text=txt, bg=col)

    def kane_from_epm(self, go=False):
        if not self.card or not C.is_tetrahedral_fcc(self.crystal):
            return
        par = self._gather()
        nv = (self.card.get("n_valence_primitive") or 0) // 2
        prim = self.std["primitive"]
        ready = self.pw if self.pw is not None and self.bands and self.bands["main"] == "epm" else None

        def job(progress):
            model = ready if ready is not None else self._build_model("epm", prim, par)
            return KP.gamma_kane_params(model, nv)

        def done(k, dt):
            self.set_kane_values(Eg=k["Eg"], Ep=k["Ep"], source="epm", level=self.card["solvers"]["epm"]["level"])
            if go or self.step != 3:
                self.show_step(3)

        self.worker.run(job, done, lambda e: self.error("Parametri dal pseudopotenziale", e), "E_G, E_P")

    # ================================================================== file
    def save_config(self):
        if not self.crystal:
            return
        path = filedialog.asksaveasfilename(defaultextension=".json", filetypes=[("Configurazione", "*.json")])
        if not path:
            return
        settings = dict(kane=self._kane_strings(), kane_source=self.kane_source, solver=self.solver.get(),
                        ecut=self.s_ecut.get(), nbands=self.s_nb.get(), V0=self.s_V0.get(),
                        emptycore=self.ec_table.rows(), tb=self.tb_table.rows(), phonons=self.step5.get_state())
        C.save_config(path, self.crystal, settings)
        self.status(f"Configurazione salvata: {os.path.basename(path)}")

    def load_config(self):
        path = filedialog.askopenfilename(filetypes=[("Configurazione", "*.json")])
        if not path:
            return
        try:
            cr, st = C.load_config(path)
        except Exception as e:
            self.error("Configurazione non valida", e)
            return
        self._after_crystal = lambda: self._apply_settings(st)
        self.set_crystal(cr)

    def _apply_settings(self, st):
        for k, v in st.get("kane", {}).items():
            if k in self.kane_vars:
                self.kane_vars[k].set(v)
        if st.get("kane_source") in KANE_SOURCE:
            self.kane_source = st["kane_source"]
        self._kane_set = self._kane_strings()
        for tbl, rows in ((self.ec_table, st.get("emptycore")), (self.tb_table, st.get("tb"))):
            if rows:
                tbl.set_rows(rows)
        if st.get("solver") in self.solver_rows:
            self.solver.set(st["solver"])
        self.s_ecut.set(st.get("ecut", self.s_ecut.get()))
        self.s_nb.set(st.get("nbands", self.s_nb.get()))
        self.s_V0.set(st.get("V0", self.s_V0.get()))
        self.apply_kane()
        self.step5.set_state(st.get("phonons"))       # assente nei file salvati prima del passo 5
        self.status("Configurazione caricata.")

    def show_help(self):
        win = tk.Toplevel(self)
        win.title("Guida")
        txt = tk.Text(win, wrap="word", width=84, height=46, padx=14, pady=12, relief="flat",
                      bg=PAL["card"], fg=PAL["fg"], font=("TkDefaultFont", 10))
        txt.insert("1.0", HELP)
        txt.config(state="disabled")
        bar = ttk.Frame(win)
        bar.pack(side="bottom", fill="x", padx=10, pady=8)
        ttk.Button(bar, text="Chiudi", style="Accent.TButton", command=win.destroy).pack(side="right")
        ttk.Label(bar, text="Esc per chiudere", style="Muted.TLabel").pack(side="right", padx=8)
        txt.pack(fill="both", expand=True)
        for seq in ("<Escape>", "<Command-w>", "<Control-w>"):
            try:
                win.bind(seq, lambda e: win.destroy())
            except tk.TclError:              # <Command-w> esiste solo su macOS
                pass
        win.focus_set()


if __name__ == "__main__":
    App().mainloop()
