"""
k·p Explorer - app desktop per esplorare il metodo k·p
(Fisica dello Stato Solido, Lecture 05d pp. 33-48).

Avvio:  python kp_app.py
Requisiti: Python 3.9+ con Tkinter (incluso negli installer di python.org),
           numpy, matplotlib  ->  pip install numpy matplotlib
"""

import tkinter as tk
from tkinter import ttk

import numpy as np
import matplotlib
matplotlib.use("TkAgg")
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
import matplotlib.colors

import kp_core as K

BAND_COLORS = {"e": "#1f6fd1", "hh": "#e07b00", "lh": "#2a9d3a", "so": "#8e44ad"}
MODEL_STYLE = {"slide": "--", "kane": ":", "remote": "-"}
MODEL_LABEL = {"slide": "Slide (2° ordine)", "kane": "Kane 8×8 esatto",
               "remote": "Kane 8×8 + bande remote"}

HELP_TEXT = """\
COSA MOSTRA L'APP

Struttura a bande vicino a Γ di un semiconduttore a gap diretta
(GaAs, InAs, ...), calcolata con il metodo k·p a tre livelli:

1) SLIDE (tratteggio) - le formule della Lecture 05d p. 41:
   teoria delle perturbazioni al 2° ordine con le sole bande in Γ.
   Bande paraboliche e isotrope.

2) KANE 8×8 ESATTO (puntini) - stessa fisica (banda s di conduzione,
   3 bande p di valenza, spin-orbita), ma la matrice 8×8 viene
   diagonalizzata esattamente. Per k piccoli coincide con le slide;
   per k grandi mostra la NON-PARABOLICITÀ.

3) KANE 8×8 + BANDE REMOTE (linea continua) - aggiunge l'effetto delle
   bande lontane tramite i parametri di Luttinger γ1, γ2, γ3 e F
   (Vurgaftman et al., J. Appl. Phys. 89, 5815, 2001).
   Corregge la heavy hole (che nei modelli 1-2 ha la massa
   dell'elettrone libero) e introduce l'anisotropia: le masse delle
   lacune dipendono dalla direzione ([100] ≠ [111], 'warping').

NOTA SUL SEGNO DELLA HEAVY HOLE
Le slide scrivono E_hh = −ħ²k²/2m0. Dal termine ħ²k²/2m0 di H'_k
(slide p. 40), che è lo stesso per tutte le bande, si ottiene invece
+ħ²k²/2m0: curvatura sbagliata (massa −1 nella tabella).
In entrambi i casi la heavy hole risulta sbagliata: servono le
bande remote.

MASSA EFFICACE
Calcolata in Γ dalla curvatura della banda lungo la direzione di
destra. Per le lacune è indicata la massa della lacuna (positiva
se la banda curva verso il basso).

RINORMALIZZAZIONE DI E_P (Foreman 1997)
Con i parametri originali, l'8×8 può dare soluzioni spurie a k
grandi. Spuntando l'opzione si ricalcola E_P per mantenere la massa
sperimentale dell'elettrone ed eliminare il problema.

TEMPERATURA
La gap segue la legge di Varshni: Eg(T) = Eg0 − αT²/(T+β).
Gli altri parametri restano quelli a 0 K, ma le masse cambiano
perché dipendono dalla gap (es. GaAs: m_e scende da ~0.067 a ~0.063).

CURSORE (scheda "Struttura a bande")
Clicca o trascina sul grafico: per ogni banda vedi, nel punto scelto
(modello più completo tra quelli visibili):
 - energia e velocità di gruppo v_g = (1/ħ) dE/dk;
 - massa di curvatura m_curv = ħ²/(d²E/dk²), la definizione delle
   dispense (5.6.6);
 - massa di velocità m_vel = ħk/v_g, quella che conta nel trasporto
   per bande non paraboliche.
Con le slide le due coincidono e sono costanti. Con l'8×8 crescono
con k (non-parabolicità); m_curv può anche cambiare segno dove la
banda ha un flesso (light hole), m_vel no.

SUPERFICI ISOENERGETICHE E DOS
A sinistra la superficie E = costante in 3D (modello 8×8 + remote):
per la heavy hole non è una sfera ma un cubo 'gonfio' (warping),
per l'elettrone è quasi sferica. A destra la densità degli stati,
confrontata con quella parabolica g ∝ √E con la stessa massa in Γ.
La massa di densità degli stati è quella che entra in n, p e nel
livello di Fermi intrinseco (cap. 7 delle dispense).

PARAMETRI LIBERI
Gli slider E_G, Δ, E_P sono i parametri di fit delle slide. Il
contributo delle bande remote (γ1', γ2', γ3', 1+2F) è proprio del
materiale e resta fisso: rappresenta bande lontane, che non
dipendono dalla gap. Così, cambiando E_G, si vede come cambiano
le masse anche nel modello completo.
"""


class Slider(ttk.Frame):
    """Etichetta + scala + valore numerico."""

    def __init__(self, master, label, frm, to, init, fmt, command, resolution=None):
        super().__init__(master)
        self.fmt = fmt
        self.var = tk.DoubleVar(value=init)
        ttk.Label(self, text=label).grid(row=0, column=0, sticky="w")
        self.val_lbl = ttk.Label(self, width=9, anchor="e")
        self.val_lbl.grid(row=0, column=1, sticky="e")
        self.scale = ttk.Scale(self, from_=frm, to=to, variable=self.var,
                               command=lambda _=None: self._changed(command))
        self.scale.grid(row=1, column=0, columnspan=2, sticky="ew")
        self.columnconfigure(0, weight=1)
        self._update_label()

    def _update_label(self):
        self.val_lbl.config(text=self.fmt.format(self.var.get()))

    def _changed(self, command):
        self._update_label()
        command()

    def get(self):
        return self.var.get()

    def set(self, v):
        self.var.set(v)
        self._update_label()


class KPApp(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title("k·p Explorer — bande vicino a Γ")
        self.geometry("1280x820")
        self.minsize(1050, 700)
        self._pending = None
        self._loading = False
        self.base_name = "GaAs"

        self._build_controls()
        self._build_tabs()
        self.load_material("GaAs")

    # ------------------------------------------------------------------ UI
    def _build_controls(self):
        panel = ttk.Frame(self, padding=10)
        panel.pack(side="left", fill="y")

        ttk.Label(panel, text="Materiale", font=("", 11, "bold")).pack(anchor="w")
        self.mat_var = tk.StringVar(value="GaAs")
        cb = ttk.Combobox(panel, textvariable=self.mat_var, state="readonly",
                          values=list(K.MATERIALS) + ["Personalizzato"])
        cb.pack(fill="x", pady=(0, 8))
        cb.bind("<<ComboboxSelected>>", lambda e: self.load_material(self.mat_var.get()))

        ttk.Label(panel, text="Parametri di fit (slide p. 41)",
                  font=("", 11, "bold")).pack(anchor="w", pady=(4, 0))
        self.s_Eg = Slider(panel, "E_G a 0 K [eV]", 0.05, 3.0, 1.5, "{:.3f}", self.on_param)
        self.s_D = Slider(panel, "Δ spin-orbita [eV]", 0.0, 1.0, 0.34, "{:.3f}", self.on_param)
        self.s_Ep = Slider(panel, "E_P = 2m0P²/ħ² [eV]", 0.0, 35.0, 28.8, "{:.1f}", self.on_param)
        for s in (self.s_Eg, self.s_D, self.s_Ep):
            s.pack(fill="x", pady=2)

        self.remote_lbl = ttk.Label(panel, justify="left", foreground="#555")
        self.remote_lbl.pack(anchor="w", pady=(6, 0))

        ttk.Label(panel, text="Condizioni e grafico",
                  font=("", 11, "bold")).pack(anchor="w", pady=(8, 0))
        self.s_T = Slider(panel, "Temperatura [K]", 0, 400, 0, "{:.0f}", self.redraw_soon)
        self.s_k = Slider(panel, "k max [2π/a]", 0.02, 0.30, 0.10, "{:.3f}", self.redraw_soon)
        self.s_T.pack(fill="x", pady=2)
        self.s_k.pack(fill="x", pady=2)

        dirs = ttk.Frame(panel)
        dirs.pack(fill="x", pady=4)
        ttk.Label(dirs, text="Sinistra").grid(row=0, column=0, sticky="w")
        ttk.Label(dirs, text="Destra").grid(row=0, column=1, sticky="w")
        self.dirL = tk.StringVar(value="[111]")
        self.dirR = tk.StringVar(value="[100]")
        for c, v in ((0, self.dirL), (1, self.dirR)):
            w = ttk.Combobox(dirs, textvariable=v, state="readonly", width=8,
                             values=list(K.DIRECTIONS))
            w.grid(row=1, column=c, padx=(0, 6))
            w.bind("<<ComboboxSelected>>", lambda e: self.redraw_soon())

        ttk.Label(panel, text="Modelli", font=("", 11, "bold")).pack(anchor="w", pady=(8, 0))
        self.show = {}
        for m, default in (("slide", True), ("kane", False), ("remote", True)):
            v = tk.BooleanVar(value=default)
            ttk.Checkbutton(panel, text=MODEL_LABEL[m], variable=v,
                            command=self.redraw_soon).pack(anchor="w")
            self.show[m] = v
        self.renorm = tk.BooleanVar(value=True)
        ttk.Checkbutton(panel, text="Rinormalizza E_P (no soluzioni spurie)",
                        variable=self.renorm, command=self.redraw_soon).pack(anchor="w", pady=(4, 0))

        ttk.Button(panel, text="Ripristina materiale",
                   command=lambda: self.load_material(self.mat_var.get())).pack(fill="x", pady=(10, 2))
        ttk.Button(panel, text="Guida", command=self.show_help).pack(fill="x")

    def _build_tabs(self):
        nb = ttk.Notebook(self)
        nb.pack(side="right", fill="both", expand=True, padx=(0, 8), pady=8)

        # --- tab 1: bande + tabella masse
        t1 = ttk.Frame(nb)
        nb.add(t1, text="Struttura a bande")
        self.fig = Figure(figsize=(8, 5.2), dpi=100)
        self.ax = self.fig.add_subplot(111)
        bottom = ttk.Frame(t1)
        bottom.pack(side="bottom", fill="x")
        self.canvas = FigureCanvasTkAgg(self.fig, master=t1)
        NavigationToolbar2Tk(self.canvas, t1).update()
        self.canvas.get_tk_widget().pack(fill="both", expand=True)

        self.cursor_lbl = ttk.Label(bottom, anchor="w", padding=(6, 4), wraplength=950,
                                    justify="left", font="TkFixedFont")
        self.cursor_lbl.pack(fill="x")
        self.info = ttk.Label(bottom, anchor="w", padding=(6, 2), wraplength=950)
        self.info.pack(fill="x")
        self.cursor_x = 0.05          # posizione del cursore in unità 2π/a (segno = lato)
        self._dragging = False
        self.canvas.mpl_connect("button_press_event", self.on_press)
        self.canvas.mpl_connect("motion_notify_event", self.on_motion)
        self.canvas.mpl_connect("button_release_event", lambda e: setattr(self, "_dragging", False))
        cols = ("banda", "slide", "kane", "remote", "exp")
        self.table = ttk.Treeview(bottom, columns=cols, show="headings", height=4)
        heads = {"banda": "Banda", "slide": "Slide (2° ord.)", "kane": "Kane 8×8",
                 "remote": "8×8 + remote", "exp": "Sperimentale (0 K)"}
        for c in cols:
            self.table.heading(c, text=heads[c])
            self.table.column(c, width=150 if c == "banda" else 120, anchor="center")
        self.table.pack(fill="x", padx=6, pady=(0, 6))

        # --- tab 2: massa vs gap
        t2 = ttk.Frame(nb)
        nb.add(t2, text="Massa efficace vs gap")
        self.fig2 = Figure(figsize=(8, 5.2), dpi=100)
        self.ax2 = self.fig2.add_subplot(111)
        self.canvas2 = FigureCanvasTkAgg(self.fig2, master=t2)
        NavigationToolbar2Tk(self.canvas2, t2).update()
        self.canvas2.get_tk_widget().pack(fill="both", expand=True)
        ttk.Label(t2, padding=6, wraplength=900, justify="left", text=(
            "La curva è la formula delle slide, m0/m* = 1 + (E_P/3)[2/E_G + 1/(E_G+Δ)], "
            "con E_P e Δ correnti. I punti sono le masse misurate dei materiali. "
            "Più la gap è piccola, più l'elettrone è leggero: è la 'PHYSICS' di p. 48, "
            "cioè le bande vicine determinano la massa efficace.")).pack(fill="x")

        # --- tab 3: superfici isoenergetiche + DOS
        t3 = ttk.Frame(nb)
        nb.add(t3, text="Superfici isoenergetiche e DOS")
        bar = ttk.Frame(t3, padding=(6, 6))
        bar.pack(fill="x")
        ttk.Label(bar, text="Banda").pack(side="left")
        self.iso_band = tk.StringVar(value="hh")
        cbb = ttk.Combobox(bar, textvariable=self.iso_band, state="readonly", width=16,
                           values=["hh", "lh", "so", "e"])
        cbb.pack(side="left", padx=(4, 14))
        cbb.bind("<<ComboboxSelected>>", lambda e: self.update_iso(recompute=True))
        self.s_eps = Slider(bar, "Energia dal bordo di banda [meV]", 1, 300, 30, "{:.0f}",
                            lambda: self.update_iso(recompute=False))
        self.s_eps.pack(side="left", fill="x", expand=True)
        self.iso_lbl = ttk.Label(t3, padding=(6, 2), wraplength=1000, justify="left")
        self.iso_lbl.pack(side="bottom", fill="x")
        self.fig3 = Figure(figsize=(9, 5), dpi=100)
        self.ax3d = self.fig3.add_subplot(121, projection="3d")
        self.ax_dos = self.fig3.add_subplot(122)
        self.canvas3 = FigureCanvasTkAgg(self.fig3, master=t3)
        NavigationToolbar2Tk(self.canvas3, t3).update()
        self.canvas3.get_tk_widget().pack(fill="both", expand=True)
        self._ray = None
        self._ray_key = None
        self.nb = nb
        nb.bind("<<NotebookTabChanged>>", lambda e: self.update_iso(recompute=False))

    # ------------------------------------------------------------ logica
    def load_material(self, name):
        if name not in K.MATERIALS:
            return
        m = K.MATERIALS[name]
        self._loading = True
        self.base_name = name
        for s, key in ((self.s_Eg, "Eg0"), (self.s_D, "Delta"), (self.s_Ep, "Ep")):
            s.set(m[key])
        self._loading = False
        self.mat_var.set(name)
        self.redraw_soon()

    def on_param(self):
        if not self._loading:
            self.mat_var.set("Personalizzato")
        self.redraw_soon()

    def current(self):
        base = K.MATERIALS[self.base_name]
        mat = dict(base)
        mat.update(Eg0=self.s_Eg.get(), Delta=self.s_D.get(), Ep=self.s_Ep.get())
        mat["Eg"] = K.varshni(mat["Eg0"], base["alpha"], base["beta"], self.s_T.get())
        return mat, base

    def redraw_soon(self, *_):
        if self._pending:
            self.after_cancel(self._pending)
        self._pending = self.after(40, self.redraw)

    def redraw(self):
        self._pending = None
        mat, base = self.current()
        Eg, D, Ep = mat["Eg"], mat["Delta"], mat["Ep"]
        params = {
            "kane": K.kane_params(Eg, D, Ep),
            "remote": K.remote_params_at(base, Eg, D, Ep, self.renorm.get()),
        }
        r = params["remote"]
        self.remote_lbl.config(text=(
            f"Bande remote di {self.base_name} (fisse):\n"
            f"γ1' = {r['g1p']:.2f}   γ2' = {r['g2p']:.2f}   γ3' = {r['g3p']:.2f}\n"
            f"1+2F = {r['Ac']:.2f}   E_P usato = {r['Ep']:.1f} eV"))
        kunit = 2 * np.pi / mat["a"]
        kmax = self.s_k.get() * kunit
        n = 160
        kk = np.linspace(0, kmax, n)
        dL, dR = self.dirL.get(), self.dirR.get()

        ax = self.ax
        ax.clear()
        allE = []
        for model in ("slide", "kane", "remote"):
            if not self.show[model].get():
                continue
            for side, dname in ((-1, dL), (1, dR)):
                if model == "slide":
                    E = K.bands_slide(kk, Eg, D, Ep)
                else:
                    kv = kk[:, None] * K.DIRECTIONS[dname][None]
                    E = K.bands_by_name(K.bands_8x8(kv, params[model]))
                x = side * kk / kunit
                for b in K.BANDS:
                    ax.plot(x, E[b], MODEL_STYLE[model], color=BAND_COLORS[b], lw=1.8)
                    allE.append(E[b])

        # finestra in energia: zona interessante intorno alla gap
        lo = -D - 0.6 * max(Eg, 0.3) - 0.2
        hi = Eg + 0.8 * max(Eg, 0.3) + 0.2
        ax.set_ylim(lo, hi)
        ax.set_xlim(-self.s_k.get(), self.s_k.get())
        ax.axvline(0, color="0.6", lw=0.8)
        ax.axhline(0, color="0.85", lw=0.6)
        ax.axhline(Eg, color="0.85", lw=0.6)
        ax.set_xticks([-self.s_k.get(), 0, self.s_k.get()])
        ax.set_xticklabels([f"{self.s_k.get():.2f}\n→ {K.DIRECTION_POINT[dL]} {dL}", "Γ",
                            f"{self.s_k.get():.2f}\n{dR} → {K.DIRECTION_POINT[dR]}"])
        ax.set_xlabel("k  [2π/a]")
        ax.set_ylabel("Energia [eV]  (0 = cima della valenza)")
        title = self.mat_var.get()
        ax.set_title(f"{title}   E_G = {Eg:.3f} eV   Δ = {D:.3f} eV   T = {self.s_T.get():.0f} K")

        # legenda: colori = bande, stili = modelli
        from matplotlib.lines import Line2D
        h = [Line2D([], [], color=BAND_COLORS[b], lw=2.5, label=K.BAND_NAMES[b]) for b in K.BANDS]
        h += [Line2D([], [], color="0.3", ls=MODEL_STYLE[m], lw=1.8, label=MODEL_LABEL[m])
              for m in ("slide", "kane", "remote") if self.show[m].get()]
        ax.legend(handles=h, loc="upper right", fontsize=8.5, framealpha=0.9)
        self._state = dict(params=params, Eg=Eg, D=D, Ep=Ep, kunit=kunit, dL=dL, dR=dR,
                           mat=mat, base=base)
        self.draw_cursor()
        self.fig.tight_layout()
        self.canvas.draw_idle()

        # tabella masse (direzione di destra)
        ms = K.masses_slide(Eg, D, Ep)
        mk = K.masses_8x8(params["kane"], dR)
        mr = K.masses_8x8(params["remote"], dR)
        me = K.masses_experimental(base, dR) if self.mat_var.get() in K.MATERIALS else None
        self.table.delete(*self.table.get_children())
        for b in K.BANDS:
            row = [K.BAND_NAMES[b], f"{ms[b]:.4f}", f"{mk[b]:.4f}", f"{mr[b]:.4f}",
                   f"{me[b]:.4f}" if me else "—"]
            self.table.insert("", "end", values=row)
        self.info.config(text=(
            f"Masse efficaci in Γ lungo {dR}, in unità di m0 (lacune: massa della lacuna; "
            f"valore negativo = curvatura sbagliata). Colonna sperimentale: letteratura, 0 K."))

        self.redraw_mass_tab(mat)
        self.update_iso(recompute=False)

    def redraw_mass_tab(self, mat):
        ax = self.ax2
        ax.clear()
        g = np.linspace(0.05, 3.0, 300)
        ax.plot(g, K.me_vs_gap(g, mat["Delta"], mat["Ep"]), color=BAND_COLORS["e"],
                label=f"Formula slide (E_P = {mat['Ep']:.1f} eV, Δ = {mat['Delta']:.2f} eV)")
        for name, m in K.MATERIALS.items():
            ax.plot(m["Eg0"], m["me"], "o", color="k")
            ax.annotate(name, (m["Eg0"], m["me"]), textcoords="offset points",
                        xytext=(6, -10), fontsize=9)
        ax.plot(mat["Eg"], K.me_vs_gap(mat["Eg"], mat["Delta"], mat["Ep"]), "*",
                ms=14, color="#d62728", label="Parametri correnti")
        ax.set_xlabel("E_G [eV]")
        ax.set_ylabel("m*_e / m0")
        ax.set_xlim(0, 3.0)
        ax.set_ylim(0, 0.2)
        ax.grid(alpha=0.3)
        ax.legend(loc="upper left", fontsize=9)
        ax.set_title("Massa efficace dell'elettrone in funzione della gap")
        self.fig2.tight_layout()
        self.canvas2.draw_idle()

    # ------------------------------------------------ cursore sul grafico
    def primary_model(self):
        for m in ("remote", "kane", "slide"):
            if self.show[m].get():
                return m
        return "remote"

    def energies_at(self, model, kmag, dname):
        st = self._state
        if model == "slide":
            E = K.bands_slide(np.array([kmag]), st["Eg"], st["D"], st["Ep"])
        else:
            kv = (kmag * K.DIRECTIONS[dname])[None]
            E = K.bands_by_name(K.bands_8x8(kv, st["params"][model]))
        return {b: float(E[b][0]) for b in K.BANDS}

    def on_press(self, event):
        if event.inaxes is self.ax and event.button == 1 and self.canvas.toolbar.mode == "":
            self._dragging = True
            self.move_cursor(event.xdata)

    def on_motion(self, event):
        if self._dragging and event.inaxes is self.ax and event.xdata is not None:
            self.move_cursor(event.xdata)

    def move_cursor(self, x):
        self.cursor_x = float(np.clip(x, -self.s_k.get(), self.s_k.get()))
        self.redraw_soon()

    def draw_cursor(self):
        st = self._state
        x = float(np.clip(self.cursor_x, -self.s_k.get(), self.s_k.get()))
        dname = st["dL"] if x < 0 else st["dR"]
        kmag = abs(x) * st["kunit"]
        model = self.primary_model()
        E = self.energies_at(model, kmag, dname)
        self.ax.axvline(x, color="#d4a017", lw=1.3)
        for b in K.BANDS:
            self.ax.plot([x], [E[b]], "o", color=BAND_COLORS[b], mec="k", ms=7, zorder=5)
        lines = [f"Cursore: k = {abs(x):.3f} (2π/a) = {kmag:.3f} nm⁻¹ lungo {dname}   "
                 f"[modello: {MODEL_LABEL[model]}]  —  clicca o trascina sul grafico"]
        for b in K.BANDS:
            f = lambda kk, b=b: self.energies_at(model, abs(kk), dname)[b]
            v, m, mv = K.local_props(f, kmag)
            if b != "e":
                m, mv = -m, -mv
            mstr = f"{m:+8.4f}" if np.isfinite(m) else "     ∞  "
            lines.append(f"  {K.BAND_NAMES[b]:<15} E = {E[b]:+.4f} eV   v_g = {abs(v):.2e} m/s   "
                         f"m_curv = {mstr} m0   m_vel = {mv:+8.4f} m0")
        self.cursor_lbl.config(text="\n".join(lines))

    # ------------------------------------------- superfici isoenergetiche
    def update_iso(self, recompute=False):
        if not hasattr(self, "_state") or self.nb.index("current") != 2:
            return
        st = self._state
        band = self.iso_band.get()
        p = st["params"]["remote"]
        kmax = 0.25 * st["kunit"]
        key = (band, tuple(sorted(p.items())), round(kmax, 6))
        if self._ray is None or key != self._ray_key:
            self.config(cursor="watch"); self.update_idletasks()
            self._ray = K.RayTable(p, band, kmax)
            self._ray_key = key
            self.config(cursor="")
        R = self._ray
        emax = min(0.3, 0.98 * R.eps_max)
        eps = min(self.s_eps.get() / 1000, emax)

        # superficie 3D
        kk = R.k_at(eps)
        X, Y, Z = (kk[..., None] * R.dirs).transpose(2, 0, 1) / st["kunit"]
        ax = self.ax3d
        ax.clear()
        rel = kk / np.nanmean(kk)
        import matplotlib.cm as cm
        norm = matplotlib.colors.Normalize(vmin=np.nanmin(rel), vmax=max(np.nanmax(rel), np.nanmin(rel) + 1e-3))
        ax.plot_surface(X, Y, Z, facecolors=cm.viridis(norm(rel)), rstride=1, cstride=1,
                        linewidth=0, antialiased=False, shade=False)
        lim = np.nanmax(np.abs([X, Y, Z]))
        for a_ in (ax.set_xlim, ax.set_ylim, ax.set_zlim):
            a_(-lim, lim)
        ax.set_box_aspect((1, 1, 1))
        ax.set_xlabel("k_x [2π/a]"); ax.set_ylabel("k_y [2π/a]"); ax.set_zlabel("k_z [2π/a]")
        ax.set_title(f"{K.BAND_NAMES[band]}: E costante, {eps*1000:.0f} meV dal bordo\n"
                     f"colore = |k| / media  (giallo = più lontano)", fontsize=9.5)

        # DOS
        eg = np.linspace(emax / 60, emax, 60)
        N, g = R.dos(eg)
        Npar = N[0] * (eg / eg[0])**1.5
        gpar = np.gradient(Npar, eg)
        ax2 = self.ax_dos
        ax2.clear()
        ax2.plot(eg * 1000, g * 1e21 / 1e20, color=BAND_COLORS[band], lw=2,
                 label="8×8 + bande remote")
        ax2.plot(eg * 1000, gpar * 1e21 / 1e20, "--", color="0.35",
                 label="parabolica (stessa massa in Γ)")
        ax2.axvline(eps * 1000, color="#d4a017", lw=1.2)
        ax2.set_xlabel("Energia dal bordo di banda [meV]")
        ax2.set_ylabel("g(E)  [10²⁰ cm⁻³ eV⁻¹]")
        ax2.set_title("Densità degli stati (spin incluso)", fontsize=10)
        ax2.grid(alpha=0.3); ax2.legend(fontsize=8.5, loc="upper left")
        self.fig3.tight_layout()
        self.canvas3.draw_idle()

        Ne, _ = R.dos(np.array([eps, eps * 1.0001]))
        m_edge, m_eps = K.dos_mass(N[0], eg[0]), K.dos_mass(Ne[0], eps)
        anis = np.nanmax(kk) / np.nanmin(kk)
        self.iso_lbl.config(text=(
            f"Massa di densità degli stati: {m_edge:.4f} m0 al bordo di banda, {m_eps:.4f} m0 a "
            f"{eps*1000:.0f} meV.   Anisotropia: |k|max/|k|min = {anis:.2f} (1 = sfera).   "
            f"Modello: 8×8 + bande remote. "
            + ("Energia limitata a " + f"{emax*1000:.0f} meV dal dominio di calcolo."
               if self.s_eps.get() / 1000 > emax else "")))

    def show_help(self):
        win = tk.Toplevel(self)
        win.title("Guida")
        txt = tk.Text(win, wrap="word", width=78, height=40, padx=10, pady=10)
        txt.insert("1.0", HELP_TEXT)
        txt.config(state="disabled")
        txt.pack(fill="both", expand=True)


if __name__ == "__main__":
    KPApp().mainloop()
