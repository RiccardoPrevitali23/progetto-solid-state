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

        self.info = ttk.Label(bottom, anchor="w", padding=(6, 2), wraplength=950)
        self.info.pack(fill="x")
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

    def show_help(self):
        win = tk.Toplevel(self)
        win.title("Guida")
        txt = tk.Text(win, wrap="word", width=78, height=40, padx=10, pady=10)
        txt.insert("1.0", HELP_TEXT)
        txt.config(state="disabled")
        txt.pack(fill="both", expand=True)


if __name__ == "__main__":
    KPApp().mainloop()
