"""
k·p Explorer - dal cristallo alla massa efficace.

Flusso a passi:  1 Cristallo  ->  2 Bande  ->  3 k·p  ->  4 Masse e DOS
Avvio:  python kp_app.py
Requisiti: Python 3.9+ con Tkinter, numpy, matplotlib, spglib, seekpath, gemmi, sv-ttk
"""

from __future__ import annotations

import csv
import os
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

import numpy as np
import matplotlib
matplotlib.use("TkAgg")
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

import crystal as C
import epm
import kp_general as KP
import tb as TB
from kp_step4 import Step4
from ui_widgets import (LEVEL_COLORS, MODEL_LABEL, MODEL_STYLE, ScrollFrame, Section, SliderEntry,
                        Worker, band_color, tip)

try:
    import sv_ttk
except ImportError:                      # l'app funziona anche senza il tema
    sv_ttk = None

CB_DATA = C.load_json("epm_cohen_bergstresser_1966.json")
VOGL_DATA = C.load_json("tb_vogl_1983.json")
KANE_DATA = C.load_json("kane_vurgaftman_2001.json")

STEPS = ["1  Cristallo", "2  Bande", "3  k·p", "4  Masse e DOS"]
SOLVER_NAMES = {"epm": "Pseudopotenziale (onde piane)", "tb": "Tight-binding", "nfe": "Elettrone quasi libero",
                "free": "Elettrone libero"}
ELEMENT_COLORS = ["#4f7cc9", "#d9822b", "#3aa76d", "#b8457e", "#7b61c9", "#c9b33a", "#3a9fb8", "#a65a3a"]

HELP = """\
k·p EXPLORER — COME SI USA

1  CRISTALLO
   Scegli un materiale preimpostato, costruisci il cristallo a mano
   (reticolo di Bravais + base, oppure gruppo spaziale + posizioni di
   Wyckoff) o importa un file CIF (es. dal Crystallography Open Database).
   L'app verifica la simmetria (spglib), standardizza la cella primitiva e
   costruisce il percorso nella zona di Brillouin (seekpath, convenzione
   HPKOT). La scheda mostra tutto quello che si sa PRIMA di calcolare.

   Reticolo e base fissano simmetria e zona di Brillouin, NON le energie:
   per le bande servono un potenziale o parametri empirici.

2  BANDE
   Solo i solutori applicabili al cristallo sono attivi. Livello:
   A = parametri empirici pubblicati (Cohen-Bergstresser 1966, Vogl 1983,
       Vurgaftman 2001), quantitativo;
   B = modello per atomo (empty-core, Harrison), qualitativo;
   C = elettrone libero / quasi libero, didattico.

3  k·p
   Il metodo delle slide 05d pp. 33-40 applicato in un punto k0 qualsiasi,
   con le autofunzioni del pseudopotenziale:
     p_nm = Σ_G c*_nG c_mG ħ(k0+G)
     (m0/m*)_ij = δ_ij + (2/m0) Σ_m Re(p^i_nm p^j_mn)/(E_n − E_m)
   Per bande degeneri: partizione di Löwdin su un blocco di bande. Con il
   blocco s+p in Γ si ritrova il Kane 8×8 (senza spin-orbita).
   Il grafico confronta k·p (tratteggio) e bande complete (continuo) ed
   evidenzia dove l'errore supera la soglia.

4  MASSE E DOS (solo diamante/zincoblenda)
   I modelli delle slide: formule di p. 41, Kane 8×8 esatto, 8×8 + bande
   remote (parametri di Luttinger), con cursore, massa vs gap, superfici
   isoenergetiche e densità degli stati.

LIMITI
 - Il pseudopotenziale non include lo spin-orbita (Δ = 0).
 - Il pseudopotenziale locale di Cohen-Bergstresser sottostima E_P
   (GaAs: 18 eV contro 28.8 eV di Vurgaftman).
 - I valori marcati "da verificare" non sono stati controllati su una fonte.
"""


class App(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title("k·p Explorer — dal cristallo alla massa efficace")
        self.geometry("1360x880")
        self.minsize(1100, 720)
        self.theme = "light"
        if sv_ttk:
            sv_ttk.set_theme("light")
        self._styles()
        self.crystal = None
        self.material = None
        self.card = None
        self.std = None
        self.bands = None
        self.pw = None
        self.unlocked = {0: True, 1: False, 2: False, 3: False}
        self.step = 0
        self.figs = []

        self._build_topbar()
        self._build_statusbar()
        body = ttk.Frame(self)
        body.pack(fill="both", expand=True)
        self.side_host = ttk.Frame(body)
        self.side_host.pack(side="left", fill="y")
        ttk.Separator(body, orient="vertical").pack(side="left", fill="y")
        self.main_host = ttk.Frame(body, padding=(8, 6))
        self.main_host.pack(side="left", fill="both", expand=True)
        self.worker = Worker(self, self._busy, self._progress)

        self.sides = [ScrollFrame(self.side_host, width=330) for _ in STEPS]
        self.mains = [ttk.Frame(self.main_host) for _ in STEPS]
        self.step4 = Step4(self)
        self._build_step1()
        self._build_step2()
        self._build_step3()
        self.step4.build_side(self.sides[3].inner)
        self.step4.build_main(self.mains[3])
        self.figs += [(self.step4.fig, self.step4.canvas), (self.step4.fig2, self.step4.canvas2),
                      (self.step4.fig3, self.step4.canvas3)]
        self.show_step(0)
        self.load_preset(self.preset_names.index("GaAs"))

    # ================================================================== stile
    def _styles(self):
        st = ttk.Style(self)
        st.configure("Section.TButton", anchor="w", font=("TkDefaultFont", 10, "bold"))
        st.configure("Step.TButton", padding=(14, 6))
        st.configure("StepOn.TButton", padding=(14, 6), font=("TkDefaultFont", 10, "bold"))
        st.configure("Muted.TLabel", foreground="#6b6b6b")
        st.configure("Warn.TLabel", foreground="#9a6a00")
        st.configure("Err.TLabel", foreground="#a32d2d")

    def _mpl_theme(self, fig):
        dark = self.theme == "dark"
        fg, bg = ("#e6e6e6", "#1c1c1c") if dark else ("#222222", "#ffffff")
        fig.set_facecolor(bg)
        for ax in fig.axes:
            ax.set_facecolor(bg)
            for sp in getattr(ax, "spines", {}).values():
                sp.set_color(fg)
            ax.tick_params(colors=fg, which="both")
            ax.xaxis.label.set_color(fg)
            ax.yaxis.label.set_color(fg)
            if hasattr(ax, "zaxis"):
                ax.zaxis.label.set_color(fg)
            ax.title.set_color(fg)

    def toggle_theme(self):
        self.theme = "dark" if self.theme == "light" else "light"
        if sv_ttk:
            sv_ttk.set_theme(self.theme)
        self._styles()
        bg = ttk.Style(self).lookup("TFrame", "background") or ("#1c1c1c" if self.theme == "dark" else "#fafafa")
        fg = "#e6e6e6" if self.theme == "dark" else "#222222"
        for sf in self.sides:
            sf.canvas.configure(background=bg)
        for w in (self.card_txt, self.kp_txt):
            w.configure(background=bg, foreground=fg, insertbackground=fg)
        self.lb_bands.configure(background=bg, foreground=fg)
        self.redraw_all()

    def redraw_all(self):
        if self.card:
            self.draw_structure()
        if self.bands:
            self.draw_bands()
        if self.step == 2 and self.pw is not None:
            self.update_kp()
        if self.step4.ctx:
            self.step4.redraw()
        for fig, canvas in self.figs:
            self._mpl_theme(fig)
            canvas.draw_idle()

    def _figure(self, parent, size=(8, 4.8), toolbar=True):
        fig = Figure(figsize=size, dpi=100)
        canvas = FigureCanvasTkAgg(fig, master=parent)
        if toolbar:
            NavigationToolbar2Tk(canvas, parent).update()
        canvas.get_tk_widget().pack(fill="both", expand=True)
        self.figs.append((fig, canvas))
        return fig, canvas

    # ================================================================== barre
    def _build_topbar(self):
        bar = ttk.Frame(self, padding=(8, 6))
        bar.pack(fill="x")
        self.step_btns = []
        for i, name in enumerate(STEPS):
            b = ttk.Button(bar, text=name, style="Step.TButton", command=lambda i=i: self.show_step(i))
            b.pack(side="left", padx=(0, 2))
            self.step_btns.append(b)
            if i < len(STEPS) - 1:
                ttk.Label(bar, text="›").pack(side="left", padx=2)
        tips = ["Costruisci o scegli il cristallo e controlla la scheda.",
                "Bande lungo il percorso della zona di Brillouin (si sblocca col cristallo).",
                "k·p in un punto k0 dalle autofunzioni del pseudopotenziale (si sblocca dopo le bande).",
                "Modelli delle slide: Kane 8×8, masse, superfici e DOS (solo diamante/zincoblenda)."]
        for b, t in zip(self.step_btns, tips):
            tip(b, t)
        for txt, cmd, t in (("Guida", self.show_help, "Come si usa l'app, livelli di affidabilità, limiti."),
                            ("Tema", self.toggle_theme, "Alterna tema chiaro e scuro."),
                            ("Apri…", self.load_config, "Carica una configurazione salvata (JSON)."),
                            ("Salva…", self.save_config, "Salva cristallo e parametri in un file JSON.")):
            tip(ttk.Button(bar, text=txt, command=cmd), t).pack(side="right", padx=2)
        ttk.Separator(self, orient="horizontal").pack(fill="x")

    def _build_statusbar(self):
        bar = ttk.Frame(self, padding=(8, 3))
        bar.pack(fill="x", side="bottom")
        self.st_mat = ttk.Label(bar, text="—")
        self.st_mat.pack(side="left", padx=(0, 14))
        self.st_sg = ttk.Label(bar, text="")
        self.st_sg.pack(side="left", padx=(0, 14))
        self.st_level = tk.Label(bar, text="", padx=8, pady=1)
        self.st_level.pack(side="left", padx=(0, 14))
        tip(self.st_level, "Livello di affidabilità del solutore attivo: A = parametri empirici pubblicati, "
                           "B = modello per atomo (qualitativo), C = didattico.")
        self.st_msg = ttk.Label(bar, text="", style="Muted.TLabel")
        self.st_msg.pack(side="left", fill="x", expand=True)
        self.st_time = ttk.Label(bar, text="")
        self.st_time.pack(side="right", padx=(8, 0))
        self.prog = ttk.Progressbar(bar, length=120, mode="determinate", maximum=1.0)
        self.prog.pack(side="right")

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
        fg, bg = LEVEL_COLORS.get(level, LEVEL_COLORS["C"])
        self.st_level.config(text=text or f"Livello {level}", fg=fg, bg=bg)

    def status(self, msg):
        self.st_msg.config(text=msg)

    def error(self, title, exc):
        msg = str(exc)
        if not isinstance(exc, (C.CrystalError, ValueError)):
            msg = f"{type(exc).__name__}: {exc}"
        messagebox.showerror(title, msg)
        self.status(msg)

    # ================================================================== passi
    def show_step(self, i):
        if not self.unlocked[i]:
            hints = {1: "Prima costruisci un cristallo valido al passo 1.",
                     2: "Prima calcola le bande al passo 2.",
                     3: "Il passo 4 vale solo per diamante/zincoblenda con E_G ed E_P disponibili."}
            self.status(hints.get(i, ""))
            self.bell()
            return
        for s in self.sides:
            s.pack_forget()
        for m in self.mains:
            m.pack_forget()
        self.sides[i].pack(fill="y", expand=True)
        self.mains[i].pack(fill="both", expand=True)
        self.step = i
        for j, b in enumerate(self.step_btns):
            b.configure(style="StepOn.TButton" if j == i else "Step.TButton")
            b.state(["!disabled"] if self.unlocked[j] else ["disabled"])
        if i == 2:
            self.prepare_kp()
        if i == 3:
            self.step4.redraw_soon()

    def unlock(self, i, on=True):
        self.unlocked[i] = on
        self.step_btns[i].state(["!disabled"] if on else ["disabled"])

    # ================================================================== passo 1
    def _build_step1(self):
        side = self.sides[0].inner
        s = Section(side, "Ingresso", tooltip="Tre modi per costruire il cristallo.")
        s.pack(fill="x")
        self.mode = tk.StringVar(value="preset")
        row = ttk.Frame(s.body)
        row.pack(fill="x")
        for n, (val, txt, t) in enumerate((("preset", "Preset", "Materiali con dati verificati e prototipi comuni (AFLOW)."),
                            ("manual", "Manuale", "Reticolo di Bravais + parametri + base atomica."),
                            ("sg", "Gruppo spaziale", "Gruppo spaziale + posizioni dell'unità asimmetrica (Wyckoff)."),
                            ("cif", "CIF", "Importa un file CIF (es. Crystallography Open Database)."))):
            tip(ttk.Radiobutton(row, text=txt, value=val, variable=self.mode, command=self._mode_changed), t).grid(
                row=n // 2, column=n % 2, sticky="w", padx=(0, 10), pady=1)
        self.mode_frames = {}
        # --- preset
        f = ttk.Frame(s.body)
        self.mode_frames["preset"] = f
        mats = C.materials()
        self.preset_names = [m["name"] for m in mats]
        self.preset_var = tk.StringVar()
        disp = [f"{m['name']} — {m['formula']} ({C.prototypes()[m['prototype']]['strukturbericht']})"
                + ("" if m["params_verified"] else "  ⚠") for m in mats]
        self.preset_cb = ttk.Combobox(f, values=disp, state="readonly", height=20)
        self.preset_cb.pack(fill="x", pady=(6, 2))
        self.preset_cb.bind("<<ComboboxSelected>>", lambda e: self.load_preset(self.preset_cb.current()))
        tip(self.preset_cb, "⚠ = costante reticolare da verificare (non controllata su una fonte).")
        # --- manuale / gruppo spaziale
        f = ttk.Frame(s.body)
        self.mode_frames["manual"] = f
        self.mode_frames["sg"] = f
        r = ttk.Frame(f)
        r.pack(fill="x", pady=(6, 2))
        self.brav_row = r
        self.lbl_bravais = ttk.Label(r, text="Reticolo di Bravais")
        self.lbl_bravais.pack(side="left")
        self.bravais = tk.StringVar(value="cF")
        self.cb_bravais = ttk.Combobox(r, textvariable=self.bravais, values=list(C.BRAVAIS), width=6, state="readonly")
        self.cb_bravais.pack(side="right")
        self.cb_bravais.bind("<<ComboboxSelected>>", lambda e: self._lock_params())
        tip(self.cb_bravais, "Simbolo di Pearson: c/t/o/h/m/a = cubico, tetragonale, ortorombico, esagonale, "
                             "monoclino, triclino; P/I/F/C/R = centratura.")
        self.sg_var = tk.StringVar(value="216")
        self.sg_var.trace_add("write", lambda *a: self._lock_params())
        r2 = ttk.Frame(f)
        self.sg_row = r2
        ttk.Label(r2, text="Gruppo spaziale (n. o H-M)").pack(side="left")
        tip(ttk.Entry(r2, textvariable=self.sg_var, width=10), "Numero (1-230) o simbolo Hermann-Mauguin, es. 'F -4 3 m'.").pack(side="right")
        grid = ttk.Frame(f)
        grid.pack(fill="x", pady=2)
        self.cell_grid = grid
        self.cell_vars = {}
        for i, (k, lab) in enumerate((("a", "a [Å]"), ("b", "b [Å]"), ("c", "c [Å]"),
                                      ("alpha", "α [°]"), ("beta", "β [°]"), ("gamma", "γ [°]"))):
            v = tk.StringVar(value={"alpha": "90", "beta": "90", "gamma": "90"}.get(k, "5.64"))
            ttk.Label(grid, text=lab).grid(row=i // 3 * 2, column=i % 3, sticky="w", padx=2)
            e = ttk.Entry(grid, textvariable=v, width=8)
            e.grid(row=i // 3 * 2 + 1, column=i % 3, padx=2, pady=(0, 4))
            tip(e, "Bloccato quando la simmetria lo fissa.")
            self.cell_vars[k] = (v, e)
        ttk.Label(f, text="Base atomica (coordinate frazionarie)").pack(anchor="w", pady=(4, 0))
        self.basis = ttk.Treeview(f, columns=("el", "x", "y", "z"), show="headings", height=5)
        for c, w in (("el", 60), ("x", 70), ("y", 70), ("z", 70)):
            self.basis.heading(c, text={"el": "Elem."}.get(c, c))
            self.basis.column(c, width=w, anchor="center")
        self.basis.pack(fill="x")
        tip(self.basis, "Per il modo 'Manuale' le coordinate sono nella cella convenzionale e vengono replicate "
                        "con la centratura; per 'Gruppo sp.' vengono replicate con le operazioni di simmetria.")
        r = ttk.Frame(f)
        r.pack(fill="x", pady=2)
        self.new_atom = [tk.StringVar(value=x) for x in ("Ga", "0.25", "0.25", "0.25")]
        for v, w in zip(self.new_atom, (5, 6, 6, 6)):
            ttk.Entry(r, textvariable=v, width=w).pack(side="left", padx=1)
        tip(ttk.Button(r, text="+", width=2, command=self._add_atom), "Aggiungi l'atomo alla base.").pack(side="left", padx=2)
        tip(ttk.Button(r, text="−", width=2, command=self._del_atom), "Rimuovi l'atomo selezionato.").pack(side="left")
        tip(ttk.Button(f, text="Costruisci e verifica", command=self.apply_manual),
            "Costruisce il cristallo e ne verifica la simmetria con spglib.").pack(fill="x", pady=(4, 0))
        # --- CIF
        f = ttk.Frame(s.body)
        self.mode_frames["cif"] = f
        tip(ttk.Button(f, text="Apri file CIF…", command=self.open_cif),
            "Legge cella, gruppo spaziale e posizioni con gemmi.").pack(fill="x", pady=(6, 2))
        self.cif_lbl = ttk.Label(f, text="", style="Muted.TLabel", wraplength=290)
        self.cif_lbl.pack(anchor="w")
        self._mode_changed()

        # --- parametri elettronici
        s = Section(side, "Parametri elettronici", tooltip="Parametri dei solutori, precompilati dove esistono dati verificati.")
        s.pack(fill="x")
        self.el_source = ttk.Label(s.body, style="Muted.TLabel", wraplength=300, justify="left")
        self.el_source.pack(anchor="w")
        ttk.Label(s.body, text="Kane / modelli delle slide", font=("TkDefaultFont", 10, "bold")).pack(anchor="w", pady=(6, 0))
        g = ttk.Frame(s.body)
        g.pack(fill="x")
        self.kane_vars = {}
        fields = (("Eg0", "E_G [eV]", "Gap diretta in Γ a 0 K."), ("Delta", "Δ [eV]", "Separazione spin-orbita."),
                  ("Ep", "E_P [eV]", "Energia di Kane E_P = 2|⟨S|p_x|X⟩|²/m0."),
                  ("me", "m_e [m0]", "Massa dell'elettrone di letteratura (per la rinormalizzazione)."),
                  ("g1", "γ1", "Parametro di Luttinger."), ("g2", "γ2", "Parametro di Luttinger."),
                  ("g3", "γ3", "Parametro di Luttinger."), ("F", "F", "Contributo delle bande remote alla conduzione."),
                  ("alpha", "α [eV/K]", "Coefficiente di Varshni."), ("beta", "β [K]", "Coefficiente di Varshni."))
        for i, (k, lab, t) in enumerate(fields):
            v = tk.StringVar()
            ttk.Label(g, text=lab).grid(row=i // 2, column=(i % 2) * 2, sticky="w", padx=(0, 3))
            tip(ttk.Entry(g, textvariable=v, width=7), t + " Vuoto = non disponibile.").grid(row=i // 2, column=(i % 2) * 2 + 1, padx=(0, 6), pady=1)
            self.kane_vars[k] = v
        r = ttk.Frame(s.body)
        r.pack(fill="x", pady=(4, 0))
        tip(ttk.Button(r, text="Applica", command=self.apply_kane), "Usa questi valori al passo 4.").pack(side="left")
        tip(ttk.Button(r, text="Ripristina valori del materiale", command=self.reset_electronic),
            "Torna ai valori della fonte (Vurgaftman 2001) o li svuota.").pack(side="left", padx=4)
        ttk.Label(s.body, text="Pseudopotenziale", font=("TkDefaultFont", 10, "bold")).pack(anchor="w", pady=(8, 0))
        self.epm_info = ttk.Label(s.body, style="Muted.TLabel", wraplength=300, justify="left")
        self.epm_info.pack(anchor="w")
        self.ec_table = ttk.Treeview(s.body, columns=("el", "Z", "rc"), show="headings", height=3)
        for c, t in (("el", "Elem."), ("Z", "valenza Z"), ("rc", "r_c [Å]")):
            self.ec_table.heading(c, text=t)
            self.ec_table.column(c, width=80, anchor="center")
        self.ec_table.pack(fill="x")
        self.ec_table.bind("<Double-1>", lambda e: self._edit_cell(self.ec_table, e))
        tip(self.ec_table, "Empty-core di Ashcroft (livello B): doppio clic per modificare. r_c va preso da una fonte "
                           "(es. tabelle di Ashcroft o Harrison).")
        ttk.Label(s.body, text="Tight-binding", font=("TkDefaultFont", 10, "bold")).pack(anchor="w", pady=(8, 0))
        self.tb_info = ttk.Label(s.body, style="Muted.TLabel", wraplength=300, justify="left")
        self.tb_info.pack(anchor="w")
        self.tb_table = ttk.Treeview(s.body, columns=("el", "es", "ep"), show="headings", height=3)
        for c, t in (("el", "Elem."), ("es", "ε_s [eV]"), ("ep", "ε_p [eV]")):
            self.tb_table.heading(c, text=t)
            self.tb_table.column(c, width=80, anchor="center")
        self.tb_table.pack(fill="x")
        self.tb_table.bind("<Double-1>", lambda e: self._edit_cell(self.tb_table, e))
        tip(self.tb_table, "Energie atomiche ε_s, ε_p per i coefficienti universali di Harrison (livello B). "
                           "Precompilate con gli autovalori LDA del NIST (Standard Reference Database 141); "
                           "doppio clic per modificare (es. con i valori Hartree-Fock del libro di Harrison).")

        # --- area principale
        main = self.mains[0]
        r = ttk.Frame(main)
        r.pack(side="bottom", fill="x", pady=4)
        self.btn_go2 = tip(ttk.Button(r, text="Calcola le bande  →", command=lambda: (self.show_step(1), self.compute_bands())),
                           "Passa al passo 2 e calcola con il solutore predefinito.")
        self.btn_go2.pack(side="right")
        card = ttk.Frame(main)
        card.pack(side="bottom", fill="x", pady=(6, 0))
        top = ttk.Frame(main)
        top.pack(fill="both", expand=True)
        left = ttk.Frame(top)
        left.pack(side="left", fill="both", expand=True)
        right = ttk.Frame(top)
        right.pack(side="left", fill="both", expand=True)
        self.show_prim = tk.BooleanVar(value=True)
        r = ttk.Frame(left)
        r.pack(fill="x")
        ttk.Label(r, text="Cella e atomi", font=("TkDefaultFont", 10, "bold")).pack(side="left")
        tip(ttk.Checkbutton(r, text="mostra cella primitiva", variable=self.show_prim, command=self.draw_structure),
            "Cella primitiva standardizzata da seekpath (tratteggio).").pack(side="right")
        self.fig_cell, self.cv_cell = self._figure(left, (4.4, 3.2))
        ttk.Label(right, text="Zona di Brillouin e percorso (HPKOT)", font=("TkDefaultFont", 10, "bold")).pack(anchor="w")
        self.fig_bz, self.cv_bz = self._figure(right, (4.4, 3.2))
        self.card_txt = tk.Text(card, height=12, wrap="word", relief="flat", padx=8, pady=6, font=("TkDefaultFont", 10))
        self.card_txt.pack(fill="x")
        for tag, fg, bg in (("ok", "#1e7d32", "#e3f2e5"), ("warn", "#7a5200", "#fff4d6"), ("no", "#3c3c3c", "#ececec"),
                            ("err", "#8a1c1c", "#fbe3e3")):
            self.card_txt.tag_configure(tag, foreground=fg, background=bg)
        self.card_txt.tag_configure("h", font=("TkDefaultFont", 12, "bold"))
        self.card_txt.tag_configure("b", font=("TkDefaultFont", 10, "bold"))
        self.card_txt.tag_configure("m", foreground="#6b6b6b")

    def _mode_changed(self):
        for f in set(self.mode_frames.values()):
            f.pack_forget()
        m = self.mode.get()
        self.mode_frames[m].pack(fill="x")
        if m == "sg":
            self.brav_row.pack_forget()
            self.sg_row.pack(fill="x", pady=(6, 2), before=self.cell_grid)
        elif m == "manual":
            self.sg_row.pack_forget()
            self.brav_row.pack(fill="x", pady=(6, 2), before=self.cell_grid)
        self._lock_params()

    def _lock_params(self):
        if self.mode.get() == "sg":
            try:
                import gemmi
                s = self.sg_var.get().strip()
                g = gemmi.find_spacegroup_by_number(int(s)) if s.isdigit() else gemmi.find_spacegroup_by_name(s)
                system = C.crystal_system_of(g.number)
            except Exception:
                system = "triclino"
        else:
            system = C.BRAVAIS[self.bravais.get()][0]
        free = C.SYSTEMS[system]["free"]
        for k, (v, e) in self.cell_vars.items():
            e.state(["!disabled"] if k in free else ["disabled"])

    def _add_atom(self):
        try:
            el = self.new_atom[0].get().strip()
            xyz = [float(v.get().replace(",", ".")) for v in self.new_atom[1:]]
        except ValueError:
            self.status("Coordinate non valide: usa numeri (es. 0.25).")
            return
        if el not in C.Z_OF:
            self.status(f"Elemento sconosciuto: '{el}'.")
            return
        self.basis.insert("", "end", values=[el] + [f"{x:g}" for x in xyz])

    def _del_atom(self):
        for i in self.basis.selection():
            self.basis.delete(i)

    def _edit_cell(self, tree, event):
        row = tree.identify_row(event.y)
        col = tree.identify_column(event.x)
        if not row or col == "#1":
            return
        x, y, w, h = tree.bbox(row, col)
        idx = int(col[1:]) - 1
        vals = list(tree.item(row, "values"))
        e = ttk.Entry(tree)
        e.insert(0, vals[idx])
        e.place(x=x, y=y, width=w, height=h)
        e.focus()

        def done(_=None):
            vals[idx] = e.get()
            tree.item(row, values=vals)
            e.destroy()
        e.bind("<Return>", done)
        e.bind("<FocusOut>", done)

    def _cell_params(self):
        p = {}
        for k, (v, e) in self.cell_vars.items():
            if e.instate(["!disabled"]):
                try:
                    p[k] = float(v.get().replace(",", "."))
                except ValueError:
                    raise C.CrystalError(f"Parametro {k} non valido: '{v.get()}'.")
                if k in "abc" and p[k] <= 0:
                    raise C.CrystalError(f"Il parametro {k} deve essere positivo.")
        return p

    def _basis_list(self):
        out = []
        for i in self.basis.get_children():
            el, x, y, z = self.basis.item(i, "values")
            out.append((el, [float(x), float(y), float(z)]))
        return out

    def apply_manual(self):
        try:
            p = self._cell_params()
            if self.mode.get() == "sg":
                s = self.sg_var.get().strip()
                cr = C.from_spacegroup(int(s) if s.isdigit() else s, p, self._basis_list())
            else:
                cr = C.from_manual(self.bravais.get(), p, self._basis_list())
        except Exception as e:
            self.error("Cristallo non valido", e)
            return
        self.set_crystal(cr)

    def open_cif(self):
        path = filedialog.askopenfilename(title="Apri file CIF", filetypes=[("CIF", "*.cif"), ("Tutti i file", "*")])
        if not path:
            return
        try:
            cr = C.from_cif(path)
        except Exception as e:
            self.error("CIF non valido", e)
            return
        self.cif_lbl.config(text=os.path.basename(path))
        self.set_crystal(cr)

    def load_preset(self, idx):
        m = C.materials()[idx]
        self.preset_cb.current(idx)
        self.set_crystal(C.build_material(m))

    def _fill_editor_from(self, cr):
        """Copia il cristallo nell'editor manuale (per modificarlo partendo da un preset)."""
        a, b, c, al, be, ga = C.cell_params(cr.lattice)
        for k, v in zip(("a", "b", "c", "alpha", "beta", "gamma"), (a, b, c, al, be, ga)):
            self.cell_vars[k][0].set(f"{v:.4f}".rstrip("0").rstrip("."))
        self.basis.delete(*self.basis.get_children())
        sym = cr.symmetry()
        seen = set()
        for s, f, eq in zip(cr.species, cr.frac, sym["equivalent"]):
            if eq in seen:
                continue
            seen.add(eq)
            self.basis.insert("", "end", values=[s] + [f"{x:.4f}".rstrip("0").rstrip(".") or "0" for x in f])
        self.sg_var.set(str(sym["number"]))
        pearson = {"cubico": "c", "tetragonale": "t", "ortorombico": "o", "esagonale": "h", "trigonale": "h",
                   "monoclino": "m", "triclino": "a"}[sym["crystal_system"]]
        cen = sym["international"][0]
        self.bravais.set(pearson + (cen if pearson + cen in C.BRAVAIS else "P"))

    def set_crystal(self, cr):
        self.status("Verifica della simmetria…")

        def job(progress):
            card = C.material_card(cr)
            std = cr.standard()
            return card, std

        def done(res, dt):
            card, std = res
            self.crystal, self.card, self.std = cr, card, std
            m = card["database"]["material"] if card["database"]["status"] == "presente" else None
            self.material = m
            self.bands = None
            self.pw = None
            self.unlock(1, True)
            self.unlock(2, False)
            self._fill_editor_from(cr)
            self.reset_electronic()
            self.draw_structure()
            self.fill_card()
            self._update_solver_choices()
            self.st_mat.config(text=f"{card['name']} ({card['formula']})")
            self.st_sg.config(text=f"{card['spacegroup']} ({card['sg_number']})")
            sv = card["solvers"][card["default_solver"]]
            self.set_level(sv["level"])
            self.status(card["database"]["text"])

        def err(e):
            self.error("Cristallo non valido", e)

        self.worker.run(job, done, err, "simmetria")

    def reset_electronic(self):
        m = self.material
        data = (m or {}).get("data", {})
        a_nm = (4 * self.std["primitive"].volume)**(1 / 3) / 10 if self.std else None
        for v in self.kane_vars.values():
            v.set("")
        if "kane" in data:
            k = KANE_DATA["materials"][data["kane"]]
            for key in self.kane_vars:
                if key in k:
                    self.kane_vars[key].set(f"{k[key]:g}")
            self.kane_source = f"Vurgaftman 2001 ({data['kane']}, verificato)"
            self.kane_ref = dict(k)            # set di riferimento per i termini delle bande remote
        else:
            self.kane_source = None
            self.kane_ref = None
        src = []
        if "epm" in data:
            ff = CB_DATA["materials"][data["epm"]]
            self.epm_info.config(text=(f"Cohen-Bergstresser 1966 ({data['epm']}), livello A: "
                                       f"V_S(3,8,11) = {ff['VS']['3']:+.2f}, {ff['VS']['8']:+.2f}, {ff['VS']['11']:+.2f} Ry; "
                                       f"V_A(3,4,11) = {ff['VA']['3']:+.2f}, {ff['VA']['4']:+.2f}, {ff['VA']['11']:+.2f} Ry"
                                       + (f" ({ff['note']})" if "note" in ff else "")))
            src.append("pseudopotenziale: Cohen-Bergstresser 1966")
        else:
            self.epm_info.config(text="Nessun form factor empirico: livello B (empty-core). Compila Z e r_c.")
        self.ec_table.delete(*self.ec_table.get_children())
        if self.crystal:
            for el in sorted(set(self.crystal.species), key=lambda s: C.Z_OF[s]):
                z = C.valence_electrons(el)
                self.ec_table.insert("", "end", values=[el, "" if z is None else z, ""])
        nist = C.nist_levels()
        if "tb" in data:
            self.tb_info.config(text=f"Vogl et al. 1983 sp3s* ({data['tb']}), livello A. La tabella sotto "
                                     "(NIST LDA) serve solo per il confronto con Harrison.")
            src.append("tight-binding: Vogl 1983")
        else:
            self.tb_info.config(text="Livello B: coefficienti universali di Harrison (1989) con le energie atomiche "
                                     "LDA del NIST (SRD 141). Variante: Harrison usava valori Hartree-Fock. "
                                     "Celle vuote = orbitale non occupato nell'atomo: inseriscile a mano.")
        self.tb_table.delete(*self.tb_table.get_children())
        if self.crystal:
            for el in sorted(set(self.crystal.species), key=lambda s: C.Z_OF[s]):
                n = nist.get(el, {})
                es = n.get("eps_s_eV")
                ep = n.get("eps_p_eV")
                self.tb_table.insert("", "end", values=[el, "" if es is None else f"{es:.3f}",
                                                        "" if ep is None else f"{ep:.3f}"])
        if self.kane_source:
            src.append("Kane: " + self.kane_source)
        if m and not m["params_verified"]:
            src.append("costante reticolare DA VERIFICARE")
        self.el_source.config(text=("Fonti: " + "; ".join(src)) if src else "Nessun dato empirico per questa struttura.")
        self.apply_kane(quiet=True)

    def kane_context(self):
        def val(k):
            s = self.kane_vars[k].get().strip().replace(",", ".")
            return float(s) if s else None
        vals = {k: val(k) for k in self.kane_vars}
        if None in (vals["Eg0"], vals["Delta"], vals["Ep"]):
            return None
        if not self.card or not C.is_tetrahedral_fcc(self.crystal):
            return None
        a_nm = (4 * self.std["primitive"].volume)**(1 / 3) / 10
        remote = None
        if all(vals[k] is not None for k in ("g1", "g2", "g3", "F", "me")):
            # I parametri di Luttinger sono fittati insieme a E_G, Delta, E_P della stessa fonte: i termini
            # delle bande remote si ricavano da quel set, poi restano fissi se E_G o E_P cambiano.
            ref = getattr(self, "kane_ref", None) or vals
            remote = dict(Eg0=ref["Eg0"], Delta=ref["Delta"], Ep=ref["Ep"], F=vals["F"], me=vals["me"],
                          g1=vals["g1"], g2=vals["g2"], g3=vals["g3"])
        return dict(name=self.card["name"], Eg0=vals["Eg0"], Delta=vals["Delta"], Ep=vals["Ep"], a_nm=a_nm,
                    alpha=vals["alpha"], beta=vals["beta"] if vals["alpha"] is not None else None,
                    remote=remote,
                    remote_source="Vurgaftman 2001" if getattr(self, "kane_ref", None) else "valori inseriti",
                    source=self.kane_source or "valori inseriti a mano / dal pseudopotenziale")

    def apply_kane(self, quiet=False):
        try:
            ctx = self.kane_context()
        except ValueError:
            self.status("Parametri del Kane non validi: usa numeri.")
            return
        self.unlock(3, ctx is not None)
        if ctx:
            self.step4.set_context(ctx)
            if not quiet:
                self.status("Parametri del Kane applicati al passo 4.")
        elif not quiet:
            self.status("Il passo 4 richiede diamante/zincoblenda e almeno E_G, Δ, E_P.")

    # ------------------------------------------------------------ disegni passo 1
    def draw_structure(self):
        if not self.crystal:
            return
        cr, std = self.crystal, self.std
        fig = self.fig_cell
        fig.clear()
        ax = fig.add_subplot(111, projection="3d")
        L = cr.lattice
        corners = np.array([[i, j, k] for i in (0, 1) for j in (0, 1) for k in (0, 1)])

        def edges(lat, style, color, lw):
            for a in corners:
                for b in corners:
                    if np.sum(np.abs(a - b)) == 1 and tuple(a) < tuple(b):
                        p, q = a @ lat, b @ lat
                        ax.plot(*zip(p, q), style, color=color, lw=lw)
        edges(L, "-", "0.45", 1.0)
        if self.show_prim.get():
            import spglib
            prim = spglib.standardize_cell(cr.spg_cell, to_primitive=True, no_idealize=True, symprec=1e-3)
            if prim is not None:                       # stesso orientamento della cella disegnata
                edges(np.array(prim[0]), "--", "#c0392b", 0.9)
        els = sorted(set(cr.species), key=lambda s: C.Z_OF[s])
        pts, cols = [], []
        for s, f in zip(cr.species, cr.frac):
            imgs = [f]
            for d in range(3):                       # atomi sulle facce/spigoli: aggiungo le immagini
                imgs += [g + np.eye(3)[d] for g in imgs if abs(g[d]) < 1e-6]
            for g in imgs:
                pts.append(g @ L)
                cols.append(ELEMENT_COLORS[els.index(s) % len(ELEMENT_COLORS)])
        pts = np.array(pts)
        ax.scatter(*pts.T, s=90, c=cols, edgecolors="k", depthshade=True)
        for s in els:
            ax.scatter([], [], [], s=60, c=ELEMENT_COLORS[els.index(s) % len(ELEMENT_COLORS)], edgecolors="k", label=s)
        ax.legend(loc="upper left", fontsize=8)
        ext = np.ptp(np.vstack([pts, corners @ L]), axis=0)
        ax.set_box_aspect(tuple(np.maximum(ext, 1e-3)))
        ax.set_xlabel("x [Å]")
        ax.set_ylabel("y [Å]")
        ax.set_zlabel("z [Å]")
        ax.set_title(f"{self.card['name']}: cella convenzionale ({len(cr.species)} atomi)"
                     + ("\n--- primitiva" if self.show_prim.get() else ""), fontsize=9)
        self._mpl_theme(fig)
        self.cv_cell.draw_idle()

        fig = self.fig_bz
        fig.clear()
        ax = fig.add_subplot(111, projection="3d")
        self._draw_bz(ax)
        self._mpl_theme(fig)
        self.cv_bz.draw_idle()

    def _draw_bz(self, ax, pick=False, k0=None):
        prim = self.std["primitive"]
        B = prim.reciprocal()
        verts, faces = C.brillouin_zone(B)
        polys = [verts[f] for f in faces]
        ax.add_collection3d(Poly3DCollection(polys, facecolor="#7aa6d9", alpha=0.12, edgecolor="#4a6f99", lw=0.7))
        pc = self.std["point_coords"]
        used = sorted({p for seg in self.std["path"] for p in seg})
        for p1, p2 in self.std["path"]:
            a, b = np.array(pc[p1]) @ B, np.array(pc[p2]) @ B
            ax.plot(*zip(a, b), color="#c0392b", lw=1.6)
        P = np.array([np.array(pc[p]) @ B for p in used])
        sc = ax.scatter(*P.T, s=28, c="#c0392b", picker=pick, pickradius=6)
        sc.labels = used
        for p, x in zip(used, P):
            ax.text(*x, " " + p.replace("GAMMA", "Γ"), fontsize=9)
        if k0 is not None:
            ax.scatter(*k0, s=90, marker="*", c="#d4a017", edgecolors="k")
        r = np.max(np.abs(verts)) * 1.05
        for f in (ax.set_xlim, ax.set_ylim, ax.set_zlim):
            f(-r, r)
        ax.set_box_aspect((1, 1, 1))
        ax.set_xlabel("k_x [Å⁻¹]")
        ax.set_ylabel("k_y [Å⁻¹]")
        ax.set_zlabel("k_z [Å⁻¹]")
        ax.set_title(f"Reticolo {self.std['bravais_extended']}: punti e percorso HPKOT", fontsize=9)
        return sc

    def fill_card(self):
        c = self.card
        t = self.card_txt
        t.config(state="normal")
        t.delete("1.0", "end")
        t.insert("end", f"{c['name']}  ", "h")
        t.insert("end", f"{c['formula']} · {c['origin']}\n", "m")
        db = c["database"]
        tag = {"presente": "ok", "composizione_presente": "warn", "assente": "no"}[db["status"]]
        icon = {"presente": "✔", "composizione_presente": "⚠", "assente": "○"}[db["status"]]
        t.insert("end", f" {icon} {db['text']} ", tag)
        t.insert("end", "\n")
        if c["verified"] is False:
            t.insert("end", " ⚠ Costante reticolare da verificare: non controllata su una fonte. ", "warn")
            t.insert("end", "\n")
        for w in c["warnings"]:
            t.insert("end", f" ⚠ {w} ", "warn")
            t.insert("end", "\n")
        conv, prim = c["conventional"], c["primitive"]
        t.insert("end", "Simmetria  ", "b")
        t.insert("end", f"{c['spacegroup']} (n. {c['sg_number']}), gruppo puntuale {c['pointgroup']}, "
                        f"sistema {c['crystal_system']}, reticolo {c['bravais']}, "
                        f"inversione: {'sì' if c['has_inversion'] else 'no'}\n")
        t.insert("end", "Cella convenzionale  ", "b")
        t.insert("end", f"a = {conv['a']:.4f}  b = {conv['b']:.4f}  c = {conv['c']:.4f} Å   "
                        f"α = {conv['alpha']:.2f}°  β = {conv['beta']:.2f}°  γ = {conv['gamma']:.2f}°   "
                        f"V = {conv['volume']:.2f} Å³, {conv['n_atoms']} atomi\n")
        t.insert("end", "Cella primitiva  ", "b")
        basis = ", ".join(f"{s} ({x[0]:g}, {x[1]:g}, {x[2]:g})" for s, x in prim["basis"][:8])
        more = " …" if len(prim["basis"]) > 8 else ""
        t.insert("end", f"Ω = {prim['volume']:.3f} Å³, {prim['n_atoms']} atomi: {basis}{more}\n")
        tr = np.array(c["transformation"])
        if not np.allclose(tr, np.eye(3)):
            t.insert("end", "Trasformazione seekpath (conv. std → primitiva)  ", "b")
            t.insert("end", "  ".join("(" + ", ".join(f"{x:g}" for x in row) + ")" for row in tr) + "\n", "m")
        t.insert("end", "Elettroni di valenza  ", "b")
        if c["n_valence_primitive"] is None:
            t.insert("end", "non univoci per i metalli di transizione: inseriscili nel pseudopotenziale (Z)\n")
        else:
            t.insert("end", f"{c['n_valence_primitive']} per cella primitiva ("
                     + ", ".join(f"{k}: {v}" for k, v in c["valence"].items()) + ")\n")
        t.insert("end", "Tipo elettronico  ", "b")
        t.insert("end", {"metal": "metallo", "semiconductor": "semiconduttore", "insulator": "isolante",
                         "semimetal": "semimetallo"}.get(c["electronic_type"], "non noto") + "\n")
        t.insert("end", "Solutori  ", "b")
        for key in ("kane", "epm", "tb", "nfe", "free"):
            sv = c["solvers"][key]
            name = {"kane": "Kane 8×8", "epm": "Pseudopot.", "tb": "Tight-binding", "nfe": "Quasi libero",
                    "free": "Libero"}[key]
            tg = "ok" if sv["ok"] and sv["level"] == "A" else ("warn" if sv["ok"] and sv["level"] == "B" else
                                                                 ("no" if sv["ok"] else "err"))
            t.insert("end", f" {name} {sv['level'] if sv['ok'] else '✖'} ", tg)
            t.insert("end", " ")
        t.insert("end", "\n")
        t.insert("end", "Predefinito: " + SOLVER_NAMES.get(c["default_solver"], "Kane 8×8 (passo 4)")
                 + ". Passa il mouse sui solutori al passo 2 per i dettagli.", "m")
        t.config(state="disabled")

    # ================================================================== passo 2
    def _build_step2(self):
        side = self.sides[1].inner
        s = Section(side, "Solutore", tooltip="Solo i solutori applicabili al cristallo sono attivi.")
        s.pack(fill="x")
        self.solver = tk.StringVar(value="epm")
        self.solver_btns = {}
        for key in ("epm", "tb", "nfe", "free"):
            b = ttk.Radiobutton(s.body, text=SOLVER_NAMES[key], value=key, variable=self.solver)
            b.pack(anchor="w")
            self.solver_btns[key] = (b, tip(b, ""))
        self.solver_why = ttk.Label(s.body, style="Muted.TLabel", wraplength=290, justify="left")
        self.solver_why.pack(anchor="w", pady=(4, 0))
        self.solver.trace_add("write", lambda *a: self._solver_changed())

        s = Section(side, "Onde piane e convergenza", tooltip="Solo per pseudopotenziale ed elettrone (quasi) libero.")
        s.pack(fill="x")
        self.s_ecut = SliderEntry(s.body, "E_cut [eV]", 20, 400, 140, "{:.0f}", None,
                                  "Energia cinetica massima ħ²|k+G|²/2m0 delle onde piane. Più alta = più preciso e più lento.")
        self.s_ecut.pack(fill="x", pady=2)
        self.s_nb = SliderEntry(s.body, "Numero di bande", 4, 40, 12, "{:.0f}", None, "Quante bande disegnare.")
        self.s_nb.pack(fill="x", pady=2)
        self.s_V0 = SliderEntry(s.body, "V0 quasi libero [eV]", -5, 5, -1.0, "{:.2f}", None,
                                "Ampiezza di V(G) sulla prima stella di G (moltiplicata per il fattore di struttura).")
        self.s_V0.pack(fill="x", pady=2)
        r = ttk.Frame(s.body)
        r.pack(fill="x", pady=2)
        tip(ttk.Button(r, text="Verifica convergenza", command=self.check_convergence),
            "Ricalcola in Γ e nei punti del percorso con E_cut × 1.5 e riporta la variazione massima.").pack(side="left")
        self.conv_lbl = ttk.Label(s.body, style="Muted.TLabel", wraplength=290, justify="left")
        self.conv_lbl.pack(anchor="w")

        s = Section(side, "Confronto", opened=False, tooltip="Sovrappone un secondo solutore (tratteggio).")
        s.pack(fill="x")
        self.compare = tk.StringVar(value="nessuno")
        self.cb_compare = ttk.Combobox(s.body, textvariable=self.compare, state="readonly",
                                       values=["nessuno", "epm", "tb", "nfe", "free"])
        self.cb_compare.pack(fill="x")
        tip(self.cb_compare, "Solutore da sovrapporre. Stile di linea fisso per solutore.")

        s = Section(side, "Calcolo ed esportazione")
        s.pack(fill="x")
        tip(ttk.Button(s.body, text="Calcola le bande", command=self.compute_bands),
            "Calcolo in background: la finestra resta utilizzabile.").pack(fill="x", pady=2)
        r = ttk.Frame(s.body)
        r.pack(fill="x")
        for txt, fmt in (("PNG", "png"), ("SVG", "svg")):
            tip(ttk.Button(r, text=txt, command=lambda f=fmt: self.export_fig(self.fig_bands, f)),
                f"Salva il grafico in {txt}.").pack(side="left", padx=(0, 4))
        tip(ttk.Button(r, text="CSV", command=self.export_csv),
            "Salva le bande: coordinata lungo il percorso, k cartesiano (1/Å), energie (eV).").pack(side="left")

        main = self.mains[1]
        self.bands_info = ttk.Label(main, justify="left", wraplength=980)
        self.bands_info.pack(side="bottom", fill="x", pady=(4, 0))
        self.fig_bands, self.cv_bands = self._figure(main, (9, 5.6))
        self.cv_bands.mpl_connect("button_press_event", self._bands_click)

    def _update_solver_choices(self):
        sv = self.card["solvers"]
        for key, (b, ttip) in self.solver_btns.items():
            ok = sv[key]["ok"] or key == "tb"         # TB di livello B: attivo se si compilano ε_s, ε_p
            b.state(["!disabled"] if ok else ["disabled"])
            lvl = sv[key]["level"]
            b.configure(text=f"{SOLVER_NAMES[key]}  [{lvl}]")
            ttip.text = sv[key]["why"]
        default = self.card["default_solver"]
        self.solver.set(default if default in self.solver_btns else "epm")
        self._solver_changed()

    def _solver_changed(self):
        if not self.card:
            return
        key = self.solver.get()
        sv = self.card["solvers"][key]
        self.solver_why.config(text=f"Livello {sv['level']}: {sv['why']}")
        self.set_level(sv["level"])
        if key == "epm" and sv["level"] == "A":
            a = (4 * self.std["primitive"].volume)**(1 / 3)
            self.s_ecut.set(round(21 * epm.C0A * (2 * np.pi / a)**2))
        n_val = self.card.get("n_valence_primitive")
        self.s_nb.set(max(8, (n_val or 8) // 2 + 6))

    def _gather(self):
        """Legge i parametri dai widget (nel thread della GUI, prima di avviare un calcolo)."""
        ec, tbv = {}, {}
        for i in self.ec_table.get_children():
            el, z, rc = self.ec_table.item(i, "values")
            ec[el] = (str(z).strip(), str(rc).strip())
        for i in self.tb_table.get_children():
            el, es, ep = self.tb_table.item(i, "values")
            tbv[el] = (str(es).strip(), str(ep).strip())
        return dict(ecut=self.s_ecut.get(), V0=self.s_V0.get(), nb=int(self.s_nb.get()), ec=ec, tb=tbv)

    def _build_model(self, key, prim, par):
        card = self.card
        sv = card["solvers"][key]
        if key == "epm":
            if sv["level"] == "A":
                m = card["database"]["material"]
                return epm.model_for(prim, "epm", card, data_epm=CB_DATA["materials"][m["data"]["epm"]],
                                     ecut=par["ecut"])
            params = {}
            for el, (z, rc) in par["ec"].items():
                if z == "" or rc == "":
                    raise ValueError(f"Empty-core: mancano Z o r_c per {el} (passo 1, Parametri elettronici).")
                params[el] = (float(z), float(rc))
            nel = sum(params[s][0] for s in prim.species)
            return epm.PlaneWaves(prim, epm.EmptyCore(params), par["ecut"], int(round(nel)))
        if key == "tb":
            m = card["database"]["material"]
            nel = card.get("n_valence_primitive")
            if sv["level"] == "A":
                return TB.vogl_model(prim, VOGL_DATA["materials"][m["data"]["tb"]], m["species"].get("A"), nel or 8)
            tv = {}
            for el, (es, ep) in par["tb"].items():
                if es == "" or ep == "":
                    raise ValueError(f"Tight-binding: mancano ε_s o ε_p per {el} (passo 1, Parametri elettronici).")
                tv[el] = (float(es), float(ep))
            return TB.harrison_model(prim, tv, nel)
        pot = epm.NearlyFree(par["V0"]) if key == "nfe" else epm.Free()
        return epm.PlaneWaves(prim, pot, par["ecut"], card.get("n_valence_primitive"))

    def compute_bands(self):
        if not self.card:
            return
        key = self.solver.get()
        cmp_key = self.compare.get()
        par = self._gather()
        nb = par["nb"]
        cr = self.crystal

        def job(progress):
            ks, xs, ticks, labels, std = C.kpath(cr)
            prim = std["primitive"]
            out = {}
            for i, k in enumerate([key] + ([cmp_key] if cmp_key not in ("nessuno", key) else [])):
                model = self._build_model(k, prim, par)
                E = np.empty((len(ks), nb))
                for j, kk in enumerate(ks):
                    E[j] = np.linalg.eigvalsh(model.hamiltonian(kk))[:nb]
                    if j % 10 == 0:
                        progress((i + j / len(ks)) / (2 if cmp_key not in ("nessuno", key) else 1))
                out[k] = (E, model)
            return dict(ks=ks, x=xs, ticks=ticks, labels=labels, std=std, res=out, main=key)

        def done(res, dt):
            self.bands = res
            E, model = res["res"][key]
            self.bands["edges"] = model.band_edges(E)
            if key in ("epm", "nfe", "free"):
                self.pw = model
            elif self.card["solvers"]["epm"]["level"] == "A":
                self.pw = None                   # il k.p generale usera' il pseudopotenziale
            self.unlock(2, True)
            self.draw_bands()

        self.worker.run(job, done, lambda e: self.error("Calcolo delle bande", e), "bande")

    def draw_bands(self):
        b = self.bands
        fig = self.fig_bands
        fig.clear()
        ax = fig.add_subplot(111)
        key = b["main"]
        E, model = b["res"][key]
        edges = b["edges"]
        ref = edges["vbm"] if edges else 0.0
        nv = edges["n_valence_bands"] if edges else None
        for k, (Ek, _) in b["res"].items():
            for i in range(Ek.shape[1]):
                ax.plot(b["x"], Ek[:, i] - ref, MODEL_STYLE[k], color=band_color(i, nv),
                        lw=1.7 if k == key else 1.2, alpha=1 if k == key else 0.8)
        if edges and edges["gap"] > 0.02:
            ax.axhspan(0, edges["gap"], color="#e24b4a", alpha=0.08)
            kv, kc = b["x"][E[:, nv - 1].argmax()], b["x"][E[:, nv].argmin()]
            ax.annotate("", xy=(kc, edges["gap"]), xytext=(kv, 0),
                        arrowprops=dict(arrowstyle="->", color="#a32d2d", lw=1.2))
        for t in b["ticks"]:
            ax.axvline(t, color="0.75", lw=0.7)
        ax.axhline(0, color="0.6", lw=0.7, ls=":")
        ax.set_xticks(b["ticks"])
        ax.set_xticklabels(b["labels"])
        ax.set_xlim(b["x"][0], b["x"][-1])
        lo = (E[:, 0].min() - ref) - 0.5
        hi = (E[:, -1].max() - ref) + 0.5
        ax.set_ylim(lo, hi)
        ax.set_xlabel("Percorso nella zona di Brillouin (HPKOT)  [Å⁻¹]")
        ax.set_ylabel("Energia [eV]" + ("  (0 = cima della valenza)" if edges else ""))
        lvl = self.card["solvers"][key]["level"]
        ax.set_title(f"{self.card['name']} — {MODEL_LABEL[key]} (livello {lvl})", fontsize=11)
        from matplotlib.lines import Line2D
        h = [Line2D([], [], color="0.3", ls=MODEL_STYLE[k], label=MODEL_LABEL[k]) for k in b["res"]]
        if nv:
            h += [Line2D([], [], color=band_color(nv - 1, nv), lw=2, label="valenza"),
                  Line2D([], [], color=band_color(nv, nv), lw=2, label="conduzione")]
        ax.legend(handles=h, fontsize=8.5, loc="upper right", framealpha=0.9)
        self._mpl_theme(fig)
        fig.tight_layout()
        self.cv_bands.draw_idle()
        txt = []
        if edges:
            kind = "diretta" if edges["k_vbm"] == edges["k_cbm"] or abs(b["x"][edges["k_vbm"]] - b["x"][edges["k_cbm"]]) < 1e-9 else "indiretta"
            lab = lambda i: self._near_label(b["x"][i])
            txt.append(f"Gap {edges['gap']:.3f} eV ({kind}): cima della valenza {lab(edges['k_vbm'])}, "
                       f"fondo della conduzione {lab(edges['k_cbm'])}." if edges["gap"] > 0.02 else
                       "Nessuna gap tra la banda di valenza e quella di conduzione (metallo o semimetallo in questo modello).")
        if hasattr(model, "n_pw"):
            txt.append(f"{model.n_pw} onde piane (E_cut = {model.ecut:.0f} eV).")
        if key == "epm" and self.card["solvers"]["epm"]["level"] == "A":
            txt.append("Senza spin-orbita. Confronto con Cohen-Bergstresser 1966 verificato nei test (scarto ≤ 0.15 eV).")
        if key == "tb" and self.card["solvers"]["tb"]["level"] == "A":
            txt.append("Vogl 1983: alcuni livelli profondi in X differiscono dalla loro Tabella 2 (il modello non li riproduce tutti).")
        if key == "tb" and self.card["solvers"]["tb"]["level"] == "B":
            txt.append("Harrison + NIST LDA, base sp3 minima: solo qualitativo (es. nel Si il minimo della conduzione "
                       "cade in L invece che vicino a X; serve l'orbitale s* di Vogl).")
        txt.append("Clic sul grafico: sceglie k0 per il passo 3.")
        self.bands_info.config(text="  ".join(txt))

    def _near_label(self, x):
        b = self.bands
        i = int(np.argmin(np.abs(np.array(b["ticks"]) - x)))
        if abs(b["ticks"][i] - x) < 1e-6:
            return f"in {b['labels'][i]}"
        j = int(np.searchsorted(b["ticks"], x))
        return f"tra {b['labels'][j-1]} e {b['labels'][j]}"

    def _bands_click(self, event):
        if event.inaxes is None or event.button != 1 or not self.bands or self.cv_bands.toolbar.mode:
            return
        i = int(np.argmin(np.abs(self.bands["x"] - event.xdata)))
        self.k0_custom = self.bands["ks"][i]
        self.k0_var.set("dal grafico delle bande")
        self.status(f"k0 = ({', '.join(f'{x:.3f}' for x in self.k0_custom)}) Å⁻¹ scelto dal grafico: vai al passo 3.")

    def check_convergence(self):
        if not self.card:
            return
        key = self.solver.get()
        if key == "tb":
            self.conv_lbl.config(text="Il tight-binding non ha cutoff: niente da verificare.")
            return
        cr = self.crystal
        par = self._gather()

        def job(progress):
            std = cr.standard()
            prim = std["primitive"]
            model = self._build_model(key, prim, par)
            B = prim.reciprocal()
            pts = np.array([np.array(c) @ B for c in std["point_coords"].values()])[:6]
            dE, n2 = model.convergence(pts, par["nb"])
            return model.n_pw, n2, dE

        def done(res, dt):
            n1, n2, dE = res
            ok = "convergenza buona" if dE < 0.05 else ("accettabile" if dE < 0.1 else "aumenta E_cut")
            self.conv_lbl.config(text=f"{n1} → {n2} onde piane: variazione massima {1000*dE:.0f} meV ({ok}).")

        self.worker.run(job, done, lambda e: self.error("Convergenza", e), "convergenza")

    def export_fig(self, fig, fmt):
        path = filedialog.asksaveasfilename(defaultextension="." + fmt, filetypes=[(fmt.upper(), "*." + fmt)])
        if path:
            fig.savefig(path, dpi=200 if fmt == "png" else None, facecolor=fig.get_facecolor())
            self.status(f"Grafico salvato: {os.path.basename(path)}")

    def export_csv(self):
        if not self.bands:
            self.status("Prima calcola le bande.")
            return
        path = filedialog.asksaveasfilename(defaultextension=".csv", filetypes=[("CSV", "*.csv")])
        if not path:
            return
        b = self.bands
        with open(path, "w", newline="") as f:
            w = csv.writer(f)
            for key, (E, _) in b["res"].items():
                w.writerow([f"# {MODEL_LABEL[key]} — {self.card['name']} — energie in eV (assolute)"])
                w.writerow(["x_1/A", "kx_1/A", "ky_1/A", "kz_1/A"] + [f"E{i+1}" for i in range(E.shape[1])])
                for x, k, e in zip(b["x"], b["ks"], E):
                    w.writerow([f"{x:.6f}"] + [f"{v:.6f}" for v in k] + [f"{v:.6f}" for v in e])
        self.status(f"Bande salvate: {os.path.basename(path)}")

    # ================================================================== passo 3
    def _build_step3(self):
        side = self.sides[2].inner
        s = Section(side, "Punto k0", tooltip="Il punto attorno a cui si sviluppa il k·p.")
        s.pack(fill="x")
        self.k0_var = tk.StringVar(value="GAMMA")
        self.k0_custom = None
        self.cb_k0 = ttk.Combobox(s.body, textvariable=self.k0_var, state="readonly")
        self.cb_k0.pack(fill="x")
        self.cb_k0.bind("<<ComboboxSelected>>", lambda e: self._k0_changed())
        tip(self.cb_k0, "Punto ad alta simmetria; si può anche cliccare un punto nella zona di Brillouin "
                        "o sul grafico delle bande (passo 2).")
        self.k0_lbl = ttk.Label(s.body, style="Muted.TLabel", wraplength=290)
        self.k0_lbl.pack(anchor="w")

        s = Section(side, "Blocco di bande", tooltip="Bande trattate esattamente (Löwdin); le altre entrano al 2° ordine.")
        s.pack(fill="x")
        self.lb_bands = tk.Listbox(s.body, selectmode="extended", height=10, exportselection=False,
                                   font=("TkFixedFont", 9))
        self.lb_bands.pack(fill="x")
        tip(self.lb_bands, "Seleziona una banda non degenere per il tensore di massa al 2° ordine (slide p. 48), "
                           "oppure più bande (es. la tripletta p + lo stato s in Γ) per la partizione di Löwdin.")
        self.remote = tk.BooleanVar(value=True)
        tip(ttk.Checkbutton(s.body, text="bande remote al 2° ordine", variable=self.remote, command=self.update_kp),
            "Senza: solo il blocco (come il Kane 'puro' delle slide).").pack(anchor="w")
        tip(ttk.Button(s.body, text="Aggiorna", command=self.update_kp), "Ricalcola il confronto.").pack(fill="x", pady=2)

        s = Section(side, "Direzione e soglia")
        s.pack(fill="x")
        self.dir_var = tk.StringVar()
        self.cb_dir = ttk.Combobox(s.body, textvariable=self.dir_var, state="readonly")
        self.cb_dir.pack(fill="x")
        self.cb_dir.bind("<<ComboboxSelected>>", lambda e: self.update_kp())
        tip(self.cb_dir, "Direzione di q = k − k0: verso un punto ad alta simmetria o lungo un asse cartesiano.")
        self.s_qmax = SliderEntry(s.body, "|q| max [Å⁻¹]", 0.02, 1.0, 0.3, "{:.2f}", self.update_kp,
                                  "Estensione del confronto attorno a k0.")
        self.s_qmax.pack(fill="x", pady=2)
        self.s_thr = SliderEntry(s.body, "Soglia di errore [meV]", 1, 100, 10, "{:.0f}", self.update_kp,
                                 "Oltre questa differenza fra k·p e bande complete l'approssimazione 'si stacca'.")
        self.s_thr.pack(fill="x", pady=2)

        s = Section(side, "Modelli delle slide", tooltip="Solo diamante/zincoblenda.")
        s.pack(fill="x")
        self.kane_lbl = ttk.Label(s.body, wraplength=290, justify="left")
        self.kane_lbl.pack(anchor="w")
        self.btn_init_kane = tip(ttk.Button(s.body, text="Usa E_G ed E_P del pseudopotenziale", command=self.init_kane_from_epm),
                                 "Copia E_G ed E_P calcolati in Γ nei parametri del Kane (passo 1) e aggiorna il passo 4. "
                                 "Δ resta quello inserito (0 se vuoto): il pseudopotenziale non ha spin-orbita.")
        self.btn_init_kane.pack(fill="x", pady=2)

        main = self.mains[2]
        top = ttk.Frame(main)
        top.pack(fill="both", expand=True)
        left = ttk.Frame(top, width=360)
        left.pack(side="left", fill="y")
        ttk.Label(left, text="Zona di Brillouin (clic su un punto = k0)", font=("TkDefaultFont", 10, "bold")).pack(anchor="w")
        self.fig_bz3, self.cv_bz3 = self._figure(left, (3.8, 3.8), toolbar=False)
        self.cv_bz3.mpl_connect("pick_event", self._bz_pick)
        right = ttk.Frame(top)
        right.pack(side="left", fill="both", expand=True)
        self.fig_kp, self.cv_kp = self._figure(right, (6, 4.4))
        self.kp_txt = tk.Text(main, height=9, wrap="word", relief="flat", padx=8, pady=6, font=("TkFixedFont", 9))
        self.kp_txt.pack(fill="x", pady=(6, 0))

    def _pw_model(self):
        """Modello a onde piane per il k.p generale (quello del passo 2 se lo e', altrimenti il pseudopotenziale)."""
        if self.pw is not None:
            return self.pw
        prim = self.std["primitive"]
        self.pw = self._build_model("epm", prim, self._gather())
        return self.pw

    def prepare_kp(self):
        if not self.bands:
            return
        pc = self.std["point_coords"]
        names = [p.replace("GAMMA", "Γ") for p in pc]
        if self.k0_custom is not None:
            names.append("dal grafico delle bande")
        self.cb_k0.configure(values=names)
        if self.k0_var.get() not in names:
            self.k0_var.set("Γ")
        dirs = [f"verso {p.replace('GAMMA', 'Γ')}" for p in pc] + ["[100]", "[110]", "[111]"]
        self.cb_dir.configure(values=dirs)
        tetra = C.is_tetrahedral_fcc(self.crystal)
        self.btn_init_kane.state(["!disabled"] if tetra else ["disabled"])
        self._k0_changed()

    def _k0(self):
        name = self.k0_var.get()
        if name == "dal grafico delle bande" and self.k0_custom is not None:
            return np.array(self.k0_custom), name
        key = "GAMMA" if name == "Γ" else name
        B = self.std["primitive"].reciprocal()
        return np.array(self.std["point_coords"][key]) @ B, name

    def _k0_changed(self):
        try:
            model = self._pw_model()
        except Exception as e:
            self.error("k·p generale", e)
            return
        k0, name = self._k0()
        E, P = KP.momentum_matrix(model, k0)
        self._kp_EP = (E, P, k0)
        nv = (model.n_electrons or 0) // 2
        ref = E[nv - 1] if nv else 0.0
        self.lb_bands.delete(0, "end")
        nshow = min(len(E), max(12, nv + 6))
        i = 0
        groups = []
        while i < nshow:
            g = KP.degenerate_set(E, i, 1e-4)
            groups.append(g)
            for j in g:
                tag = "v" if nv and j < nv else "c"
                self.lb_bands.insert("end", f"{j+1:>3} {tag}  {E[j]-ref:+8.3f} eV  ×{len(g)}")
            i = max(g) + 1
        # selezione predefinita: gruppo in cima alla valenza + gruppo in fondo alla conduzione
        self.lb_bands.selection_clear(0, "end")
        if nv:
            for g in groups:
                if nv - 1 in g or nv in g:
                    for j in g:
                        self.lb_bands.selection_set(j)
        else:
            self.lb_bands.selection_set(0)
        self.k0_lbl.config(text=f"k0 = ({', '.join(f'{x:.3f}' for x in k0)}) Å⁻¹")
        if not self.dir_var.get():
            self.dir_var.set(self.cb_dir.cget("values")[1] if len(self.cb_dir.cget("values")) > 1 else "[100]")
        self.update_kp()
        fig = self.fig_bz3
        fig.clear()
        ax = fig.add_subplot(111, projection="3d")
        self._draw_bz(ax, pick=True, k0=k0)
        self._mpl_theme(fig)
        self.cv_bz3.draw_idle()
        if C.is_tetrahedral_fcc(self.crystal) and nv:
            try:
                kp = KP.gamma_kane_params(model, nv)
                self._kane_from_epm = kp
                self.kane_lbl.config(text=f"In Γ dal pseudopotenziale: E_G = {kp['Eg']:.3f} eV, E_P = {kp['Ep']:.2f} eV"
                                          + ("" if kp["s_is_lowest"] else " (lo stato s non è il fondo della conduzione)"))
            except ValueError as e:
                self.kane_lbl.config(text=str(e))
        else:
            self.kane_lbl.config(text="Il Kane 8×8 vale solo per diamante/zincoblenda.")

    def _bz_pick(self, event):
        labels = getattr(event.artist, "labels", None)
        if not labels:
            return
        p = labels[event.ind[0]]
        self.k0_var.set(p.replace("GAMMA", "Γ"))
        self._k0_changed()

    def _direction(self, k0):
        d = self.dir_var.get()
        if d.startswith("verso "):
            p = d[6:].replace("Γ", "GAMMA")
            target = np.array(self.std["point_coords"][p]) @ self.std["primitive"].reciprocal()
            v = target - k0
            if np.linalg.norm(v) < 1e-8:
                return None, d
            return v / np.linalg.norm(v), d
        v = np.array({"[100]": (1, 0, 0), "[110]": (1, 1, 0), "[111]": (1, 1, 1)}.get(d, (1, 0, 0)), float)
        return v / np.linalg.norm(v), d

    def update_kp(self, *_):
        if not hasattr(self, "_kp_EP"):
            return
        E, P, k0 = self._kp_EP
        model = self._pw_model()
        sel = [int(self.lb_bands.get(i).split()[0]) - 1 for i in self.lb_bands.curselection()]
        d, dname = self._direction(k0)
        t = self.kp_txt
        t.config(state="normal")
        t.delete("1.0", "end")
        if not sel:
            t.insert("end", "Seleziona almeno una banda.")
            t.config(state="disabled")
            return
        if d is None:
            t.insert("end", "La direzione scelta coincide con k0: scegline un'altra.")
            t.config(state="disabled")
            return
        nv = (model.n_electrons or 0) // 2
        ref = E[nv - 1] if nv else 0.0
        single = len(sel) == 1 and len(KP.degenerate_set(E, sel[0])) == 1
        qmax = self.s_qmax.get()
        thr = self.s_thr.get() / 1000
        if single:
            r = KP.compare_along(model, k0, d, qmax, band=sel[0], threshold=thr)
        else:
            blk = sorted(sel)
            r = KP.compare_along(model, k0, d, qmax, block=blk, threshold=thr)
            if not self.remote.get():
                qs = r["t"][:, None] * d[None, :]
                r["kp"] = KP.lowdin(E, P, blk, qs, remote=False)
                r["err"] = np.max(np.abs(r["kp"] - r["exact"]), axis=1)
                bad = np.abs(r["t"])[r["err"] > thr]
                r["q_break"] = float(bad.min()) if len(bad) else None
        fig = self.fig_kp
        fig.clear()
        ax = fig.add_subplot(111)
        idx = [sel[0]] if single else sorted(sel)
        for j, b in enumerate(idx):
            col = band_color(b, nv if nv else None)
            ax.plot(r["t"], r["exact"][:, j] - ref, "-", color=col, lw=2)
            ax.plot(r["t"], r["kp"][:, j] - ref, "--", color=col, lw=1.6)
        if r["q_break"] is not None:
            for sgn in (-1, 1):
                ax.axvspan(sgn * r["q_break"], sgn * qmax, color="#e24b4a", alpha=0.10, lw=0)
        ax.axvline(0, color="0.6", lw=0.8)
        ax.set_xlabel(f"q lungo {dname}  [Å⁻¹]   (k = k0 + q)")
        ax.set_ylabel("Energia [eV]" + ("  (0 = cima della valenza)" if nv else ""))
        ax.set_title(f"k0 = {self.k0_var.get()}:  k·p (tratteggio) e bande complete (continuo);"
                     f"  in rosso errore > {self.s_thr.get():.0f} meV", fontsize=9)
        ax.set_xlim(-qmax, qmax)
        self._mpl_theme(fig)
        fig.tight_layout()
        self.cv_kp.draw_idle()

        if single:
            n = sel[0]
            masses, vecs, inv = KP.effective_masses(E, P, n)
            t.insert("end", f"Banda {n+1} in k0: E = {E[n]-ref:+.4f} eV, non degenere → tensore di massa al 2° ordine\n")
            t.insert("end", "(m0/m*)_ij = δ_ij + (2/m0) Σ_m Re(p^i_nm p^j_mn)/(E_n − E_m)   [slide 05d p. 48]\n")
            t.insert("end", "Tensore m0/m*:  " + "  ".join("[" + " ".join(f"{x:+8.3f}" for x in row) + "]" for row in inv) + "\n")
            for m_, v in zip(masses, vecs.T):
                t.insert("end", f"  massa principale {m_:+.4f} m0 lungo ({', '.join(f'{x:+.2f}' for x in v)})\n")
            contrib = []
            for m_ in range(len(E)):
                if m_ == n or abs(E[n] - E[m_]) < 1e-6:
                    continue
                c = 4 * epm.C0A * np.sum(np.abs(P[:, n, m_])**2) / (E[n] - E[m_]) / 3
                contrib.append((abs(c), c, m_))
            contrib.sort(reverse=True)
            t.insert("end", "Bande che pesano di più (media sulle direzioni): " + ", ".join(
                f"banda {m_+1} ({c:+.2f})" for _, c, m_ in contrib[:4]) + "\n")
        else:
            t.insert("end", f"Partizione di Löwdin sul blocco {', '.join(str(i+1) for i in sorted(sel))} "
                            f"({'con' if self.remote.get() else 'senza'} bande remote al 2° ordine).\n")
        t.insert("end", (f"Il k·p si stacca dalle bande complete (errore > {self.s_thr.get():.0f} meV) a |q| = {r['q_break']:.3f} Å⁻¹.\n"
                         if r["q_break"] is not None else f"Il k·p resta entro {self.s_thr.get():.0f} meV su tutto l'intervallo.\n"))
        t.insert("end", f"Modello: {model.pot.name} (livello {model.pot.level}), {model.n_pw} onde piane, senza spin-orbita.")
        t.config(state="disabled")

    def init_kane_from_epm(self):
        kp = getattr(self, "_kane_from_epm", None)
        if not kp:
            self.status("Scegli k0 = Γ per calcolare E_G ed E_P dal pseudopotenziale.")
            return
        self.kane_vars["Eg0"].set(f"{kp['Eg']:.4f}")
        self.kane_vars["Ep"].set(f"{kp['Ep']:.3f}")
        if not self.kane_vars["Delta"].get().strip():
            self.kane_vars["Delta"].set("0")
        self.kane_source = "E_G ed E_P dal pseudopotenziale (passo 3)"
        self.apply_kane()
        self.status("E_G ed E_P del pseudopotenziale copiati nei parametri del Kane: vai al passo 4.")

    # ================================================================== file
    def save_config(self):
        if not self.crystal:
            return
        path = filedialog.asksaveasfilename(defaultextension=".json", filetypes=[("Configurazione", "*.json")])
        if not path:
            return
        settings = dict(kane={k: v.get() for k, v in self.kane_vars.items()}, solver=self.solver.get(),
                        ecut=self.s_ecut.get(), nbands=self.s_nb.get(), V0=self.s_V0.get(),
                        emptycore=[self.ec_table.item(i, "values") for i in self.ec_table.get_children()],
                        tb=[self.tb_table.item(i, "values") for i in self.tb_table.get_children()])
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
        self._pending_settings = st
        self.set_crystal(cr)
        self.after(600, self._apply_settings)

    def _apply_settings(self):
        st = getattr(self, "_pending_settings", None)
        if not st or not self.card:
            return
        for k, v in st.get("kane", {}).items():
            if k in self.kane_vars:
                self.kane_vars[k].set(v)
        for tree, rows in ((self.ec_table, st.get("emptycore", [])), (self.tb_table, st.get("tb", []))):
            tree.delete(*tree.get_children())
            for r in rows:
                tree.insert("", "end", values=list(r))
        self.s_ecut.set(st.get("ecut", self.s_ecut.get()))
        self.s_nb.set(st.get("nbands", self.s_nb.get()))
        self.s_V0.set(st.get("V0", self.s_V0.get()))
        if st.get("solver") in self.solver_btns:
            self.solver.set(st["solver"])
        self.apply_kane(quiet=True)
        self._pending_settings = None

    def show_help(self):
        win = tk.Toplevel(self)
        win.title("Guida")
        txt = tk.Text(win, wrap="word", width=84, height=44, padx=12, pady=10)
        txt.insert("1.0", HELP)
        txt.config(state="disabled")
        txt.pack(fill="both", expand=True)


if __name__ == "__main__":
    App().mainloop()
