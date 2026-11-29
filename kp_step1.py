"""
kp_step1.py - Passo 1 "Cristallo": scelta o costruzione del cristallo, cella,
zona di Brillouin e scheda del materiale. Qui si fissa solo la geometria:
i parametri dei modelli elettronici stanno ai passi 2 e 4.
"""

from __future__ import annotations

import os
import tkinter as tk
from fractions import Fraction
from tkinter import filedialog, ttk

import numpy as np
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

import crystal as C
from ui_widgets import (solver_chip_spec, LEVEL_CHIP, PAL, Banner, Card, RowEditor, Section, Tile, chip, clean_number, fresh, themed,
                        tip, to_float)

ELEMENT_COLORS = ["#4f7cc9", "#e08a2e", "#3aa76d", "#c4508a", "#8b6fd6", "#c9b33a", "#3a9fb8", "#a65a3a"]
SOLVER_SHORT = {"kane": "Kane 8×8", "epm": "Pseudopotenziale", "tb": "Tight-binding", "nfe": "Quasi libero",
                "free": "Libero"}
MODES = (("preset", "Materiale dal database",
          "34 materiali: struttura da prototipi AFLOW, parametri elettronici da fonti pubblicate dove esistono."),
         ("manual", "Reticolo + base",
          "Scegli il reticolo di Bravais e scrivi gli atomi della cella convenzionale."),
         ("sg", "Gruppo spaziale + Wyckoff",
          "Scrivi solo gli atomi non equivalenti: le operazioni di simmetria generano gli altri."),
         ("cif", "File CIF", "Importa un file CIF, per esempio dal Crystallography Open Database."))
BUILDER_TEXT = {
    "manual": ("Scrivi gli atomi della cella convenzionale, uno per ogni traslazione di centratura: un reticolo F, I "
               "o C aggiunge da solo le copie traslate. Non viene applicata nessun'altra simmetria.\n"
               "Esempio: NaCl in cF con Na (0 0 0) e Cl (½ ½ ½) → 8 atomi."),
    "sg": ("Scrivi un atomo per ogni posizione di Wyckoff: le operazioni del gruppo spaziale generano tutti gli "
           "atomi equivalenti. Comodo quando copi i dati da un articolo o dalle International Tables.\n"
           "Esempio: rutilo, gruppo 136, con Ti (0 0 0) e O (x x 0) → 2 Ti + 4 O."),
}
EXAMPLES = {"manual": "Cloruro di sodio", "sg": "Rutilo"}
DB_CHIP = {"presente": ("✔ presente nel database", "#2e7d32"),
           "composizione_presente": ("⚠ composizione nel database, struttura diversa", "#b26a00"),
           "volume_diverso": ("⚠ struttura nel database, volume diverso", "#b26a00"),
           "assente": ("○ non presente nel database", "#5f6b7a")}
EL_TYPE = {"metal": "metallo", "semiconductor": "semiconduttore", "insulator": "isolante",
           "semimetal": "semimetallo"}


def nice(p):
    """Etichetta leggibile di un punto ad alta simmetria (GAMMA -> Γ, X_1 -> X₁)."""
    return p.replace("GAMMA", "Γ").replace("_0", "₀").replace("_1", "₁").replace("_2", "₂")


def _frac(s):
    s = clean_number(s)
    if not s:
        raise ValueError("Coordinata mancante.")
    try:
        x = float(Fraction(s)) if "/" in s else float(s)
    except (ValueError, ZeroDivisionError):
        raise ValueError(f"Coordinata non valida: '{s}'. Usa un numero (0.25) o una frazione (1/4).")
    return f"{x:.6f}".rstrip("0").rstrip(".") or "0"


def _element(s):
    s = s.strip()
    s = s[:1].upper() + s[1:].lower()
    if s not in C.Z_OF:
        raise ValueError(f"Elemento sconosciuto: '{s}'. Usa il simbolo chimico (es. Ga, As, O).")
    return s


def _coord_text(x):
    """Coordinata frazionaria per l'editor: frazione esatta se lo e' (1/3, 3/8, ...), altrimenti 6 decimali.
    Con 4 decimali 1/3 diventava 0.3333 (errore 3e-5) e la cella esagonale perdeva la simmetria."""
    x = float(x) % 1.0
    if abs(x - 1) < 1e-6:
        x = 0.0
    for n in (1, 2, 3, 4, 6, 8, 12, 16, 24):
        k = round(x * n)
        if abs(x - k / n) < 2e-6:
            return "0" if k == 0 else (f"{k}/{n}" if n > 1 else str(k))
    return f"{x:.6f}".rstrip("0").rstrip(".")


class Step1Mixin:
    # ================================================================== costruzione
    def _build_step1(self):
        side = self.sides[0].inner
        self.sec_mode = Section(side, "Come vuoi costruire il cristallo?")
        self.sec_mode.pack(fill="x")
        self.mode = tk.StringVar(value="preset")
        for val, txt, hint in MODES:
            ttk.Radiobutton(self.sec_mode.body, text=txt, value=val, variable=self.mode,
                            command=self._mode_changed).pack(anchor="w", pady=(5, 0))
            ttk.Label(self.sec_mode.body, text=hint, style="Hint.TLabel", wraplength=280,
                      justify="left").pack(anchor="w", padx=(26, 0))

        # --- database
        self.sec_preset = Section(side, "Materiale")
        mats = C.materials()
        self.preset_names = [m["name"] for m in mats]
        disp = [f"{m['name']} — {m['formula']} ({C.prototypes()[m['prototype']]['strukturbericht']})"
                + ("" if m["params_verified"] else "  ⚠") for m in mats]
        self.preset_cb = ttk.Combobox(self.sec_preset.body, values=disp, state="readonly", height=20)
        self.preset_cb.pack(fill="x", pady=(2, 2))
        self.preset_cb.bind("<<ComboboxSelected>>", lambda e: self.load_preset(self.preset_cb.current()))
        ttk.Label(self.sec_preset.body, text="⚠ = costante reticolare da verificare (non controllata su una fonte).",
                  style="Hint.TLabel", wraplength=280, justify="left").pack(anchor="w")
        ttk.Label(self.sec_preset.body, text="Per modificare un materiale (es. cambiare un atomo) passa a "
                                             "«Reticolo + base» o «Gruppo spaziale»: l'editor è già compilato.",
                  style="Hint.TLabel", wraplength=280, justify="left").pack(anchor="w", pady=(4, 0))

        # --- costruttori manuale / gruppo spaziale
        self.sec_build = Section(side, "Costruttore")
        b = self.sec_build.body
        self.build_expl = ttk.Label(b, style="Hint.TLabel", wraplength=280, justify="left")
        self.build_expl.pack(anchor="w")
        tip(ttk.Button(b, text="Carica l'esempio", command=self._example),
            "Compila l'editor con l'esempio descritto sopra (dati dal database) e costruisce il cristallo.").pack(
            anchor="w", pady=(4, 6))
        self.brav_row = ttk.Frame(b)
        ttk.Label(self.brav_row, text="Reticolo di Bravais").pack(side="left")
        self.bravais = tk.StringVar(value="cF")
        self.cb_bravais = ttk.Combobox(self.brav_row, textvariable=self.bravais, values=list(C.BRAVAIS), width=6,
                                       state="readonly")
        self.cb_bravais.pack(side="right")
        self.cb_bravais.bind("<<ComboboxSelected>>", lambda e: self._lock_params())
        tip(self.cb_bravais, "Simbolo di Pearson: c/t/o/h/m/a = cubico, tetragonale, ortorombico, esagonale, "
                             "monoclino, triclino; P/I/F/C/R = centratura.")
        self.sg_row = ttk.Frame(b)
        ttk.Label(self.sg_row, text="Gruppo spaziale").pack(side="left")
        self.sg_var = tk.StringVar(value="216")
        self.sg_var.trace_add("write", lambda *a: self._lock_params())
        tip(ttk.Entry(self.sg_row, textvariable=self.sg_var, width=12),
            "Numero (1-230) o simbolo Hermann-Mauguin, es. 'F -4 3 m'.").pack(side="right")
        self.cell_grid = ttk.Frame(b)
        self.cell_grid.pack(fill="x", pady=(4, 2))
        self.cell_vars = {}
        for i, (k, lab) in enumerate((("a", "a [Å]"), ("b", "b [Å]"), ("c", "c [Å]"),
                                      ("alpha", "α [°]"), ("beta", "β [°]"), ("gamma", "γ [°]"))):
            v = tk.StringVar(value={"alpha": "90", "beta": "90", "gamma": "90"}.get(k, "5.64"))
            ttk.Label(self.cell_grid, text=lab).grid(row=i // 3 * 2, column=i % 3, sticky="w", padx=2)
            e = ttk.Entry(self.cell_grid, textvariable=v, width=8)
            e.grid(row=i // 3 * 2 + 1, column=i % 3, padx=2, pady=(0, 4))
            tip(e, "Grigio = fissato dalla simmetria del reticolo.")
            self.cell_vars[k] = (v, e)
        self.basis_title = ttk.Label(b, style="H3.TLabel", wraplength=280, justify="left")
        self.basis_title.pack(anchor="w", pady=(6, 2))
        self.basis = RowEditor(b, [("el", "Elem."), ("x", "x"), ("y", "y"), ("z", "z")], [56, 66, 66, 66],
                               ["Ga", "0", "0", "0"], height=6,
                               validators={0: _element, 1: _frac, 2: _frac, 3: _frac},
                               on_error=lambda m: self.status("⚠ " + m))
        self.basis.pack(fill="x")
        ttk.Label(b, text="Clic su una riga → i valori vanno nei campi; modificali e premi «Aggiorna riga». "
                          "Canc elimina le righe selezionate. Si possono scrivere frazioni (1/4).",
                  style="Hint.TLabel", wraplength=280, justify="left").pack(anchor="w", pady=(4, 0))
        tip(ttk.Button(b, text="Costruisci e verifica", style="Accent.TButton", command=self.apply_manual),
            "Costruisce il cristallo e ne verifica la simmetria con spglib.").pack(fill="x", pady=(8, 2))
        self.build_result = ttk.Label(b, style="Hint.TLabel", wraplength=280, justify="left")
        self.build_result.pack(anchor="w")

        # --- CIF
        self.sec_cif = Section(side, "File CIF")
        tip(ttk.Button(self.sec_cif.body, text="Apri file CIF…", style="Accent.TButton", command=self.open_cif),
            "Legge cella, gruppo spaziale e posizioni con gemmi.").pack(fill="x", pady=(2, 2))
        self.cif_lbl = ttk.Label(self.sec_cif.body, text="Nessun file caricato.", style="Hint.TLabel",
                                 wraplength=280)
        self.cif_lbl.pack(anchor="w")
        self._mode_changed()

        # --- area principale
        main = self.mains[0]
        self.banner1 = Banner(main, "Passo 1 — Scegli o costruisci il cristallo dal pannello a sinistra. Qui vedi la "
                                    "cella, la zona di Brillouin e la scheda del materiale. Reticolo e base fissano "
                                    "simmetria e zona di Brillouin, non le energie: per le bande serve un modello (passo 2).")
        self.banner1.pack(fill="x", pady=(0, 6))
        bottom = ttk.Frame(main)
        bottom.pack(side="bottom", fill="x")
        self.card_host = ttk.Frame(bottom)
        self.card_host.pack(fill="x")
        nav = ttk.Frame(bottom)
        nav.pack(fill="x", pady=(6, 0))
        self.btn_go2 = tip(ttk.Button(nav, text="Calcola le bande  →", style="Accent.TButton",
                                      command=lambda: (self.show_step(1), self.compute_bands())),
                           "Passa al passo 2 e calcola con il modello predefinito.")
        self.btn_go2.pack(side="right")
        top = ttk.Frame(main)
        top.pack(fill="both", expand=True)
        left = ttk.Frame(top)
        left.pack(side="left", fill="both", expand=True, padx=(0, 6))
        right = ttk.Frame(top)
        right.pack(side="left", fill="both", expand=True)
        self.show_prim = tk.BooleanVar(value=True)
        r = ttk.Frame(left)
        r.pack(fill="x")
        ttk.Label(r, text="Cella convenzionale", style="H3.TLabel").pack(side="left")
        tip(ttk.Checkbutton(r, text="mostra la cella primitiva", variable=self.show_prim, command=self.draw_structure),
            "Cella primitiva standardizzata (tratteggio): è quella usata per i calcoli.").pack(side="right")
        self.fig_cell, self.cv_cell = self._figure(left, (4.4, 3.0))
        self.cell_hint = ttk.Label(left, style="Hint.TLabel", wraplength=480, justify="left")
        self.cell_hint.pack(anchor="w")
        ttk.Label(right, text="Zona di Brillouin e percorso per le bande", style="H3.TLabel").pack(anchor="w")
        self.fig_bz, self.cv_bz = self._figure(right, (4.4, 3.0), toolbar=False)
        self.bz_caption = ttk.Label(right, style="Hint.TLabel", wraplength=480, justify="left")
        self.bz_caption.pack(anchor="w")

    # ================================================================== modi di ingresso
    def _mode_changed(self):
        for s in (self.sec_preset, self.sec_build, self.sec_cif):
            s.pack_forget()
        m = self.mode.get()
        sec = {"preset": self.sec_preset, "manual": self.sec_build, "sg": self.sec_build, "cif": self.sec_cif}[m]
        sec.pack(fill="x", after=self.sec_mode)
        if m in ("manual", "sg"):
            self.sec_build.head.configure(text="▾  " + ("Reticolo + base" if m == "manual" else
                                                         "Gruppo spaziale + posizioni di Wyckoff"))
            self.sec_build._t = "Reticolo + base" if m == "manual" else "Gruppo spaziale + posizioni di Wyckoff"
            self.build_expl.configure(text=BUILDER_TEXT[m])
            self.brav_row.pack_forget()
            self.sg_row.pack_forget()
            (self.brav_row if m == "manual" else self.sg_row).pack(fill="x", pady=(2, 2), before=self.cell_grid)
            self.basis_title.configure(text="Atomi della cella convenzionale (coordinate frazionarie)" if m == "manual"
                                       else "Atomi non equivalenti (coordinate frazionarie)")
            rows = getattr(self, "_rows_" + m, None)
            if rows:
                self.basis.set_rows(rows)
            self.build_result.configure(text="")
        self._lock_params()

    def _lock_params(self):
        if not hasattr(self, "cell_vars"):
            return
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

    def _example(self):
        name = EXAMPLES[self.mode.get()]
        m = C.materials()[self.preset_names.index(name)]
        mode = self.mode.get()
        self._after_crystal = lambda: self.build_result.configure(text=self._count_text(mode))
        self.set_crystal(C.build_material(m))

    def _count_text(self, mode=None):
        mode = mode or self.mode.get()
        n_in = len(self.basis.rows())
        n = len(self.crystal.species) if self.crystal else 0
        what = "generati dalla centratura" if mode == "manual" else "generati dalle operazioni di simmetria"
        return f"✔ Hai inserito {n_in} atomi → la cella convenzionale ne contiene {n} ({what})."

    def _cell_params(self):
        p = {}
        for k, (v, e) in self.cell_vars.items():
            if e.instate(["!disabled"]):
                try:
                    p[k] = to_float(v.get())
                except ValueError:
                    raise C.CrystalError(f"Parametro {k} non valido: '{v.get()}'.")
                if k in "abc" and p[k] <= 0:
                    raise C.CrystalError(f"Il parametro {k} deve essere positivo.")
        return p

    def _basis_list(self):
        num = lambda v: float(Fraction(clean_number(v))) if "/" in str(v) else float(clean_number(v))
        return [(el, [num(x), num(y), num(z)]) for el, x, y, z in self.basis.rows()]

    def apply_manual(self):
        try:
            p = self._cell_params()
            if self.mode.get() == "sg":
                s = self.sg_var.get().strip()
                cr = C.from_spacegroup(int(s) if s.isdigit() else s, p, self._basis_list())
            else:
                cr = C.from_manual(self.bravais.get(), p, self._basis_list())
        except Exception as e:
            self.build_result.configure(text="✖ " + str(e))
            self.error("Cristallo non valido", e)
            return
        mode = self.mode.get()
        self._after_crystal = lambda: self.build_result.configure(text=self._count_text(mode))
        self.set_crystal(cr, keep_editor=True)

    def open_cif(self):
        path = filedialog.askopenfilename(title="Apri file CIF", filetypes=[("CIF", "*.cif"), ("Tutti i file", "*")])
        if not path:
            return
        try:
            cr = C.from_cif(path)
        except Exception as e:
            self.error("CIF non valido", e)
            return
        self.cif_lbl.config(text=f"✔ {os.path.basename(path)}")
        self.set_crystal(cr)

    def load_preset(self, idx):
        m = C.materials()[idx]
        self.preset_cb.current(idx)
        self.set_crystal(C.build_material(m))

    def _fill_editor_from(self, cr, set_current=True):
        """Copia il cristallo in entrambi gli editor: tutti gli atomi a meno della centratura per
        'Reticolo + base', solo gli atomi non equivalenti per 'Gruppo spaziale'."""
        a, b, c, al, be, ga = C.cell_params(cr.lattice)
        for k, v in zip(("a", "b", "c", "alpha", "beta", "gamma"), (a, b, c, al, be, ga)):
            self.cell_vars[k][0].set(f"{v:.4f}".rstrip("0").rstrip("."))
        sym = cr.symmetry()
        fmt = lambda f: [_coord_text(x) for x in np.mod(f, 1.0)]
        seen, asym = set(), []
        for s, f, eq in zip(cr.species, cr.frac, sym["equivalent"]):
            if eq not in seen:
                seen.add(eq)
                asym.append([s] + fmt(f))
        pearson = {"cubico": "c", "tetragonale": "t", "ortorombico": "o", "esagonale": "h", "trigonale": "h",
                   "monoclino": "m", "triclino": "a"}[sym["crystal_system"]]
        cen = sym["international"][0]
        brav = pearson + cen if pearson + cen in C.BRAVAIS else pearson + "P"
        tr = C.CENTERING[C.BRAVAIS[brav][1]]
        full = []
        for s, f in zip(cr.species, cr.frac):
            dup = any(s == s2 and np.allclose((np.asarray(f) - f2 - t + 0.5) % 1.0 - 0.5, 0, atol=1e-3)
                      for s2, f2 in full for t in tr)
            if not dup:
                full.append((s, np.asarray(f)))
        self._rows_manual = [[s] + fmt(f) for s, f in full]
        self._rows_sg = asym
        self.sg_var.set(str(sym["number"]))
        self.bravais.set(brav)
        if set_current and self.mode.get() in ("manual", "sg"):
            self.basis.set_rows(getattr(self, "_rows_" + self.mode.get()))

    # ================================================================== disegni
    def draw_structure(self):
        if not self.crystal:
            return
        cr = self.crystal
        fig = fresh(self.fig_cell)
        ax = fig.add_subplot(111, projection="3d")
        self._clean3d(ax)
        L = cr.lattice
        corners = np.array([[i, j, k] for i in (0, 1) for j in (0, 1) for k in (0, 1)])

        def edges(lat, style, color, lw):
            for a in corners:
                for b in corners:
                    if np.sum(np.abs(a - b)) == 1 and tuple(a) < tuple(b):
                        p, q = a @ lat, b @ lat
                        ax.plot(*zip(p, q), style, color=color, lw=lw)
        edges(L, "-", PAL["muted"], 1.0)
        if self.show_prim.get():
            import spglib
            try:
                prim = spglib.standardize_cell(cr.spg_cell, to_primitive=True, no_idealize=True, symprec=1e-3)
            except Exception:
                prim = None
            if prim is not None:                       # stesso orientamento della cella disegnata
                edges(np.array(prim[0]), "--", PAL["path"], 1.0)
        els = sorted(set(cr.species), key=lambda s: C.Z_OF[s])
        pts, cols = [], []
        for s, f in zip(cr.species, cr.frac):
            imgs = [np.asarray(f)]
            for d in range(3):                       # atomi sulle facce/spigoli: aggiungo le immagini
                imgs += [g + np.eye(3)[d] for g in imgs if abs(g[d]) < 1e-6]
            for g in imgs:
                pts.append(g @ L)
                cols.append(ELEMENT_COLORS[els.index(s) % len(ELEMENT_COLORS)])
        pts = np.array(pts)
        ax.scatter(*pts.T, s=95, c=cols, edgecolors=PAL["fg"], linewidths=0.5, depthshade=True)
        for s in els:
            ax.scatter([], [], [], s=60, c=ELEMENT_COLORS[els.index(s) % len(ELEMENT_COLORS)],
                       edgecolors=PAL["fg"], label=s)
        ax.legend(loc="upper left", fontsize=9)
        ext = np.ptp(np.vstack([pts, corners @ L]), axis=0)
        ax.set_box_aspect(tuple(np.maximum(ext, 1e-3)))
        ax.set_xlabel("x [Å]", labelpad=-2)
        ax.set_ylabel("y [Å]", labelpad=-2)
        ax.set_zlabel("z [Å]", labelpad=-2)
        ax.tick_params(labelsize=8, pad=0)
        self.cell_hint.configure(text=f"{self.card['name']}: {len(cr.species)} atomi nella cella convenzionale"
                                 + (", tratteggio rosso = cella primitiva" if self.show_prim.get() else "")
                                 + ". Trascina per ruotare, rotella per lo zoom (con la lente).")
        fig.subplots_adjust(0, 0, 1, 1)
        self.cv_cell.draw_idle()

        fig = fresh(self.fig_bz)
        ax = fig.add_subplot(111, projection="3d")
        self._draw_bz(ax)
        fig.subplots_adjust(0, 0, 1, 1)
        self.cv_bz.draw_idle()
        path = " → ".join(nice(p1) if i == 0 else nice(p2) for i, (p1, p2) in enumerate(self.std["path"][:1]))
        seq = []
        for p1, p2 in self.std["path"]:
            if seq and seq[-1] != nice(p1):
                seq[-1] += "|" + nice(p1)
            elif not seq:
                seq.append(nice(p1))
            seq.append(nice(p2))
        self.bz_caption.configure(text=(
            f"Prima zona di Brillouin ({self.std['bravais_extended']}). Linea rossa = percorso delle bande al passo 2: "
            f"{'–'.join(seq)} (HPKOT, «|» = salto). Punto blu = Γ. Trascina per ruotare."))

    def _clean3d(self, ax):
        for a in (ax.xaxis, ax.yaxis, ax.zaxis):
            a.set_pane_color((0, 0, 0, 0))
            try:                                    # API interna di mplot3d: se cambia, resta il default
                a._axinfo["grid"]["color"] = PAL["grid"]
                a.line.set_color(PAL["muted"])
            except (AttributeError, KeyError):
                pass

    def _draw_bz(self, ax, pick=False, k0=None):
        prim = self.std["primitive"]
        B = prim.reciprocal()
        verts, faces = C.brillouin_zone(B)
        ax.add_collection3d(Poly3DCollection([verts[f] for f in faces], facecolor=PAL["bz_face"], alpha=0.16,
                                             edgecolor=PAL["bz_edge"], lw=0.8))
        pc = self.std["point_coords"]
        used = sorted({p for seg in self.std["path"] for p in seg}, key=lambda p: (p != "GAMMA", p))
        for p1, p2 in self.std["path"]:
            a, b = np.array(pc[p1]) @ B, np.array(pc[p2]) @ B
            ax.plot(*zip(a, b), color=PAL["path"], lw=2.2)
        r = np.max(np.abs(verts)) * 1.05
        for i, lab in enumerate(("k_x", "k_y", "k_z")):
            v = np.eye(3)[i] * r * 0.95
            ax.plot(*zip(np.zeros(3), v), color=PAL["muted"], lw=0.7, ls=(0, (2, 2)))
            ax.text(*(v * 1.06), lab, color=PAL["muted"], fontsize=8)
        P = np.array([np.array(pc[p]) @ B for p in used])
        gam = np.array([p == "GAMMA" for p in used])
        sc = ax.scatter(*P.T, s=np.where(gam, 70, 30), c=[PAL["accent"] if g else PAL["path"] for g in gam],
                        edgecolors=PAL["fg"], linewidths=0.5, picker=pick, pickradius=7, depthshade=False)
        sc.labels = used
        for p, x in zip(used, P):
            off = x / (np.linalg.norm(x) + 1e-9) * r * 0.08 if np.linalg.norm(x) > 1e-9 else np.array([0, 0, r * 0.08])
            ax.text(*(x + off), nice(p), fontsize=10, fontweight="bold", color=PAL["fg"], zorder=10,
                    bbox=dict(boxstyle="round,pad=0.15", fc=PAL["card"], ec=PAL["border"], alpha=0.85))
        if k0 is not None:
            ax.scatter(*k0, s=180, marker="*", c=PAL["star"], edgecolors=PAL["fg"], zorder=11, depthshade=False)
        for f in (ax.set_xlim, ax.set_ylim, ax.set_zlim):
            f(-r, r)
        try:
            ax.set_box_aspect((1, 1, 1), zoom=1.3)
        except TypeError:                       # matplotlib < 3.6
            ax.set_box_aspect((1, 1, 1))
        ax.set_axis_off()
        return sc

    # ================================================================== scheda
    def fill_card(self):
        c = self.card
        for w in self.card_host.winfo_children():
            w.destroy()
        card = Card(self.card_host, padding=10)
        card.pack(fill="x")
        head = themed(tk.Frame(card), "card_plain")
        head.pack(fill="x")
        themed(tk.Label(head, text=c["name"], font=("TkDefaultFont", 15, "bold")), "card_value").pack(side="left")
        themed(tk.Label(head, text=f"  {c['formula']} · {c['origin']}", font=("TkDefaultFont", 10)),
               "card_label").pack(side="left")
        db = c["database"]
        txt, col = DB_CHIP[db["status"]]
        chip(head, txt, col, db["text"]).pack(side="right")
        if c["verified"] is False:
            chip(head, "⚠ costante reticolare da verificare", "#b26a00",
                 "Valore non controllato su una fonte: i risultati numerici vanno presi con cautela.").pack(
                side="right", padx=6)
        for w in c["warnings"]:
            Banner(card, w, kind="warn").pack(fill="x", pady=(6, 0))
        grid = themed(tk.Frame(card), "card_plain")
        grid.pack(fill="x", pady=(8, 0))
        conv, prim = c["conventional"], c["primitive"]
        cubic = c["crystal_system"] == "cubico"
        abc = f"{conv['a']:.4f}" if cubic else f"{conv['a']:.3f} · {conv['b']:.3f} · {conv['c']:.3f}"
        ang = f"{conv['alpha']:.1f} · {conv['beta']:.1f} · {conv['gamma']:.1f}"
        nval = c["n_valence_primitive"]
        tiles = [
            ("Gruppo spaziale", c["spacegroup"], f"n. {c['sg_number']}", "Simbolo Hermann–Mauguin trovato da spglib."),
            ("Gruppo puntuale", c["pointgroup"], "", "Simmetria delle direzioni: decide le degenerazioni delle bande."),
            ("Sistema", c["crystal_system"], f"reticolo {c['bravais']}", None),
            ("Inversione", "sì" if c["has_inversion"] else "no",
             "E(k) = E(−k) comunque (Kramers)" if not c["has_inversion"] else "",
             "Senza inversione (es. zincoblenda) lo spin-orbita separa gli spin per k ≠ 0."),
            ("Lato a [Å]" if cubic else "Lati a · b · c [Å]", abc, "cella convenzionale", None),
            ("Angoli α · β · γ [°]", ang, "", None),
            ("Volume primitiva Ω", f"{prim['volume']:.2f} Å³", "", "Volume della cella primitiva usata nei calcoli."),
            ("Atomi", f"{prim['n_atoms']} nella primitiva", f"{conv['n_atoms']} nella convenzionale", None),
            ("Elettroni di valenza", "—" if nval is None else f"{nval} per cella",
             ("non univoca per " + ", ".join(C.valence_missing(c["valence"])) + " (elementi di transizione)")
             if nval is None else ", ".join(f"{k}: {v}" for k, v in c["valence"].items()),
             C.VALENCE_MISSING_WHY if nval is None else
             "Decidono quante bande sono piene: cima della valenza e gap."),
            ("Tipo elettronico", EL_TYPE.get(c["electronic_type"], "non noto"), "dal database" if
             c["electronic_type"] in EL_TYPE else "", None),
        ]
        for i, (lab, val, hint, tt) in enumerate(tiles):
            t = Tile(grid, lab, val, hint, width=190, tooltip=tt, size=12)
            t.grid(row=i // 5, column=i % 5, sticky="nsew", padx=3, pady=3)
        for j in range(5):
            grid.columnconfigure(j, weight=1, uniform="t")
        row = themed(tk.Frame(card), "card_plain")
        row.pack(fill="x", pady=(8, 0))
        themed(tk.Label(row, text="Modelli applicabili:", font=("TkDefaultFont", 10, "bold")), "card_value").pack(
            side="left", padx=(0, 6))
        for key in ("epm", "tb", "nfe", "free", "kane"):
            sv = c["solvers"][key]
            lab, colr = solver_chip_spec(sv)
            t = f"{SOLVER_SHORT[key]} ✖" if not sv["ok"] else f"{SOLVER_SHORT[key]} · {lab}"
            chip(row, t, colr, sv["why"]).pack(side="left", padx=2)
        themed(tk.Label(card, text="Livello A = quantitativo, B = qualitativo, C = didattico (spiegati al passo 2). "
                                   "Passa il mouse su un modello per sapere perché ha quel livello o perché non si "
                                   "applica.", font=("TkDefaultFont", 9), anchor="w", justify="left"),
               "card_label").pack(fill="x", pady=(2, 0))
        # dettagli tecnici richiudibili
        det = themed(tk.Label(card, text="▸ Dettagli tecnici", cursor="hand2", font=("TkDefaultFont", 9, "bold")),
                     "card_label")
        det.pack(anchor="w", pady=(6, 0))
        basis = ", ".join(f"{s} ({x[0]:g}, {x[1]:g}, {x[2]:g})" for s, x in prim["basis"][:10])
        more = " …" if len(prim["basis"]) > 10 else ""
        tr = np.array(c["transformation"])
        lines = [f"Base della cella primitiva (coordinate frazionarie dei vettori primitivi): {basis}{more}"]
        if not np.allclose(tr, np.eye(3)):
            lines.append("Trasformazione seekpath (convenzionale standard → primitiva): "
                         + "  ".join("(" + ", ".join(f"{x:g}" for x in r) + ")" for r in tr))
        if c.get("params_source"):
            lines.append(f"Fonte della struttura: {c['params_source']}")
        body = themed(tk.Label(card, text="\n".join(lines), justify="left", anchor="w", wraplength=1100,
                               font=("TkDefaultFont", 9)), "card_label")

        def toggle(_=None):
            if body.winfo_ismapped():
                body.pack_forget()
                det.configure(text="▸ Dettagli tecnici")
            else:
                body.pack(fill="x")
                det.configure(text="▾ Dettagli tecnici")
        det.bind("<Button-1>", toggle)
