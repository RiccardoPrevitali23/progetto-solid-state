"""
kp_step4.py - Passo 4 "Masse e DOS": le funzioni della prima versione dell'app
(modelli delle slide, Kane 8x8, 8x8 + bande remote; cursore; massa vs gap;
superfici isoenergetiche e DOS), ora alimentate dai parametri del passo 1.
Valido solo per diamante/zincoblenda vicino a Gamma.
"""

from __future__ import annotations

import tkinter as tk
from tkinter import ttk

import numpy as np
import matplotlib.cm as cm
import matplotlib.colors as mcolors
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk

import kp_core as K
from ui_widgets import (BAND_COLORS, MODEL_LABEL, MODEL_STYLE, Section, SliderEntry, tip)


class Step4:
    """Contesto: dict(name, Eg0, Delta, Ep, a_nm, alpha, beta, remote) dove remote e'
    il dict dei parametri di Luttinger/F/me (o None se non disponibili)."""

    def __init__(self, app):
        self.app = app
        self.ctx = None
        self._pending = None
        self._ray = None
        self._ray_key = None
        self.cursor_x = 0.05
        self._dragging = False

    # ------------------------------------------------------------ pannello
    def build_side(self, parent):
        s = Section(parent, "Condizioni", tooltip="Temperatura e intervallo di k del grafico.")
        s.pack(fill="x")
        self.s_T = SliderEntry(s.body, "Temperatura [K]", 0, 400, 0, "{:.0f}", self.redraw_soon,
                               "La gap segue la legge di Varshni Eg(T) = Eg0 − αT²/(T+β). "
                               "Disponibile solo se α e β sono noti.")
        self.s_T.pack(fill="x", pady=2)
        self.s_k = SliderEntry(s.body, "k max [2π/a]", 0.02, 0.30, 0.10, "{:.3f}", self.redraw_soon,
                               "Estensione del grafico da Γ, in unità di 2π/a.")
        self.s_k.pack(fill="x", pady=2)
        row = ttk.Frame(s.body)
        row.pack(fill="x", pady=2)
        ttk.Label(row, text="Sinistra").grid(row=0, column=0, sticky="w")
        ttk.Label(row, text="Destra").grid(row=0, column=1, sticky="w")
        self.dirL, self.dirR = tk.StringVar(value="[111]"), tk.StringVar(value="[100]")
        for c, v in ((0, self.dirL), (1, self.dirR)):
            w = ttk.Combobox(row, textvariable=v, state="readonly", width=8, values=list(K.DIRECTIONS))
            w.grid(row=1, column=c, padx=(0, 6))
            w.bind("<<ComboboxSelected>>", lambda e: self.redraw_soon())
            tip(w, "Direzione cristallografica del ramo del grafico. Le masse in tabella sono lungo la direzione di destra.")

        s = Section(parent, "Modelli delle slide", tooltip="Quali modelli k·p mostrare (stile di linea fisso per modello).")
        s.pack(fill="x")
        self.show = {}
        for m, default, t in (("slide", True, "Formule della slide 05d p. 41: perturbazioni al 2° ordine, bande paraboliche."),
                              ("kane", False, "Stessa fisica, matrice 8×8 diagonalizzata esattamente: mostra la non-parabolicità."),
                              ("remote", True, "Aggiunge le bande lontane con i parametri di Luttinger γ1, γ2, γ3 e F.")):
            v = tk.BooleanVar(value=default)
            tip(ttk.Checkbutton(s.body, text=MODEL_LABEL[m], variable=v, command=self.redraw_soon), t).pack(anchor="w")
            self.show[m] = v
        self.renorm = tk.BooleanVar(value=True)
        tip(ttk.Checkbutton(s.body, text="Rinormalizza E_P (no soluzioni spurie)", variable=self.renorm,
                            command=self.redraw_soon),
            "Foreman (1997): impone 1+2F = 0 e ricalcola E_P per mantenere la massa sperimentale "
            "dell'elettrone; elimina le soluzioni spurie a k grandi.").pack(anchor="w", pady=(4, 0))
        self.remote_lbl = ttk.Label(s.body, justify="left", style="Muted.TLabel")
        self.remote_lbl.pack(anchor="w", pady=(6, 0))

        s = Section(parent, "Superfici e DOS", tooltip="Scheda 'Superfici isoenergetiche e DOS'.")
        s.pack(fill="x")
        row = ttk.Frame(s.body)
        row.pack(fill="x")
        ttk.Label(row, text="Banda").pack(side="left")
        self.iso_band = tk.StringVar(value="hh")
        cb = ttk.Combobox(row, textvariable=self.iso_band, state="readonly", width=8, values=["hh", "lh", "so", "e"])
        cb.pack(side="left", padx=6)
        cb.bind("<<ComboboxSelected>>", lambda e: self.update_iso())
        tip(cb, "hh = heavy hole, lh = light hole, so = split-off, e = conduzione.")
        self.s_eps = SliderEntry(s.body, "Energia dal bordo [meV]", 1, 300, 30, "{:.0f}",
                                 lambda: self.update_iso(), "Energia della superficie, misurata dal bordo della banda.")
        self.s_eps.pack(fill="x", pady=2)

    # ------------------------------------------------------------ area grafici
    def build_main(self, parent):
        self.msg = ttk.Label(parent, style="Warn.TLabel", wraplength=900, justify="left")
        nb = ttk.Notebook(parent)
        nb.pack(fill="both", expand=True)
        self.nb = nb
        t1 = ttk.Frame(nb)
        nb.add(t1, text="Bande, cursore e masse")
        self.fig = Figure(figsize=(8, 4.6), dpi=100)
        self.ax = self.fig.add_subplot(111)
        bottom = ttk.Frame(t1)
        bottom.pack(side="bottom", fill="x")
        self.canvas = FigureCanvasTkAgg(self.fig, master=t1)
        NavigationToolbar2Tk(self.canvas, t1).update()
        self.canvas.get_tk_widget().pack(fill="both", expand=True)
        self.cursor_lbl = ttk.Label(bottom, anchor="w", padding=(6, 4), justify="left", font="TkFixedFont")
        self.cursor_lbl.pack(fill="x")
        cols = ("banda", "slide", "kane", "remote", "exp")
        self.table = ttk.Treeview(bottom, columns=cols, show="headings", height=4)
        heads = {"banda": "Banda", "slide": "Slide (2° ord.)", "kane": "Kane 8×8",
                 "remote": "8×8 + remote", "exp": "Letteratura (0 K)"}
        for c in cols:
            self.table.heading(c, text=heads[c])
            self.table.column(c, width=150 if c == "banda" else 120, anchor="center")
        self.table.pack(fill="x", padx=6, pady=(0, 6))
        self.info = ttk.Label(bottom, anchor="w", padding=(6, 2), wraplength=950, style="Muted.TLabel")
        self.info.pack(fill="x")
        self.canvas.mpl_connect("button_press_event", self.on_press)
        self.canvas.mpl_connect("motion_notify_event", self.on_motion)
        self.canvas.mpl_connect("button_release_event", lambda e: setattr(self, "_dragging", False))

        t2 = ttk.Frame(nb)
        nb.add(t2, text="Massa efficace vs gap")
        self.fig2 = Figure(figsize=(8, 4.6), dpi=100)
        self.ax2 = self.fig2.add_subplot(111)
        self.canvas2 = FigureCanvasTkAgg(self.fig2, master=t2)
        NavigationToolbar2Tk(self.canvas2, t2).update()
        self.canvas2.get_tk_widget().pack(fill="both", expand=True)
        ttk.Label(t2, padding=6, wraplength=900, justify="left", style="Muted.TLabel", text=(
            "Curva: formula delle slide m0/m* = 1 + (E_P/3)[2/E_G + 1/(E_G+Δ)] con E_P e Δ correnti. "
            "Punti: masse di letteratura (Vurgaftman 2001). Gap piccola → elettrone leggero: le bande "
            "vicine determinano la massa efficace (slide p. 48).")).pack(fill="x")

        t3 = ttk.Frame(nb)
        nb.add(t3, text="Superfici isoenergetiche e DOS")
        self.iso_lbl = ttk.Label(t3, padding=(6, 2), wraplength=1000, justify="left")
        self.iso_lbl.pack(side="bottom", fill="x")
        self.fig3 = Figure(figsize=(9, 4.6), dpi=100)
        self.ax3d = self.fig3.add_subplot(121, projection="3d")
        self.ax_dos = self.fig3.add_subplot(122)
        self.canvas3 = FigureCanvasTkAgg(self.fig3, master=t3)
        NavigationToolbar2Tk(self.canvas3, t3).update()
        self.canvas3.get_tk_widget().pack(fill="both", expand=True)
        nb.bind("<<NotebookTabChanged>>", lambda e: self.update_iso())

    # ------------------------------------------------------------ contesto
    def set_context(self, ctx):
        self.ctx = ctx
        has_T = ctx.get("alpha") is not None
        self.s_T.enable(has_T)
        if not has_T:
            self.s_T.set(0)
        self.show["remote"].set(bool(ctx.get("remote")) and self.show["remote"].get())
        self._ray = None
        self.redraw_soon()

    def redraw_soon(self, *_):
        if self._pending:
            self.app.after_cancel(self._pending)
        self._pending = self.app.after(40, self.redraw)

    def current(self):
        c = self.ctx
        Eg = c["Eg0"]
        if c.get("alpha") is not None:
            Eg = K.varshni(c["Eg0"], c["alpha"], c["beta"], self.s_T.get())
        return Eg, c["Delta"], c["Ep"]

    def params(self):
        Eg, D, Ep = self.current()
        out = {"kane": K.kane_params(Eg, D, Ep)}
        if self.ctx.get("remote"):
            out["remote"] = K.remote_params_at(self.ctx["remote"], Eg, D, Ep, self.renorm.get())
        return out

    def redraw(self):
        self._pending = None
        if not self.ctx:
            return
        Eg, D, Ep = self.current()
        params = self.params()
        if "remote" in params:
            r = params["remote"]
            self.remote_lbl.config(text=(f"Bande remote ({self.ctx['remote_source']}):\n"
                                         f"γ1' = {r['g1p']:.2f}  γ2' = {r['g2p']:.2f}  γ3' = {r['g3p']:.2f}\n"
                                         f"1+2F = {r['Ac']:.2f}  E_P usato = {r['Ep']:.1f} eV"))
        else:
            self.remote_lbl.config(text="Bande remote: parametri di Luttinger non disponibili\n"
                                        "per questo materiale (modello 8×8 + remote disattivato).")
        kunit = 2 * np.pi / self.ctx["a_nm"]
        kmax = self.s_k.get() * kunit
        kk = np.linspace(0, kmax, 160)
        dL, dR = self.dirL.get(), self.dirR.get()
        ax = self.ax
        ax.clear()
        models = [m for m in ("slide", "kane", "remote") if self.show[m].get() and (m != "remote" or "remote" in params)]
        for model in models:
            for side, dname in ((-1, dL), (1, dR)):
                if model == "slide":
                    E = K.bands_slide(kk, Eg, D, Ep)
                else:
                    E = K.bands_by_name(K.bands_8x8(kk[:, None] * K.DIRECTIONS[dname][None], params[model]))
                for b in K.BANDS:
                    ax.plot(side * kk / kunit, E[b], MODEL_STYLE[model], color=BAND_COLORS[b], lw=1.8)
        lo = -D - 0.6 * max(Eg, 0.3) - 0.2
        hi = Eg + 0.8 * max(Eg, 0.3) + 0.2
        ax.set_ylim(lo, hi)
        km = self.s_k.get()
        ax.set_xlim(-km, km)
        ax.axvline(0, color="0.6", lw=0.8)
        for y in (0, Eg):
            ax.axhline(y, color="0.85", lw=0.6)
        ax.set_xticks([-km, 0, km])
        ax.set_xticklabels([f"{km:.2f}\n→ {K.DIRECTION_POINT[dL]} {dL}", "Γ", f"{km:.2f}\n{dR} → {K.DIRECTION_POINT[dR]}"])
        ax.set_xlabel("k  [2π/a]")
        ax.set_ylabel("Energia [eV]  (0 = cima della valenza)")
        ax.set_title(f"{self.ctx['name']}   E_G = {Eg:.3f} eV   Δ = {D:.3f} eV   E_P = {Ep:.1f} eV   T = {self.s_T.get():.0f} K",
                     fontsize=10)
        h = [Line2D([], [], color=BAND_COLORS[b], lw=2.5, label=K.BAND_NAMES[b]) for b in K.BANDS]
        h += [Line2D([], [], color="0.3", ls=MODEL_STYLE[m], lw=1.8, label=MODEL_LABEL[m]) for m in models]
        ax.legend(handles=h, loc="upper right", fontsize=8.5, framealpha=0.9)
        self._state = dict(params=params, Eg=Eg, D=D, Ep=Ep, kunit=kunit, dL=dL, dR=dR, models=models)
        if models:
            self.draw_cursor()
        self.app._mpl_theme(self.fig)
        self.fig.tight_layout()
        self.canvas.draw_idle()

        ms = K.masses_slide(Eg, D, Ep)
        mk = K.masses_8x8(params["kane"], dR)
        mr = K.masses_8x8(params["remote"], dR) if "remote" in params else None
        me = K.masses_experimental(self.ctx["remote"], dR) if self.ctx.get("remote") else None
        self.table.delete(*self.table.get_children())
        for b in K.BANDS:
            self.table.insert("", "end", values=[K.BAND_NAMES[b], f"{ms[b]:.4f}", f"{mk[b]:.4f}",
                                                 f"{mr[b]:.4f}" if mr else "—", f"{me[b]:.4f}" if me else "—"])
        self.info.config(text=(f"Masse efficaci in Γ lungo {dR} [m0]; lacune: massa della lacuna, "
                               "negativo = curvatura sbagliata. Parametri: " + self.ctx["source"]))
        self.redraw_mass_tab(Eg, D, Ep)
        self.update_iso()

    def redraw_mass_tab(self, Eg, D, Ep):
        ax = self.ax2
        ax.clear()
        g = np.linspace(0.05, 3.0, 300)
        ax.plot(g, K.me_vs_gap(g, D, Ep), color=BAND_COLORS["e"],
                label=f"Formula slide (E_P = {Ep:.1f} eV, Δ = {D:.2f} eV)")
        for name, m in K.MATERIALS.items():
            ax.plot(m["Eg0"], m["me"], "o", color="k")
            ax.annotate(name, (m["Eg0"], m["me"]), textcoords="offset points", xytext=(6, -10), fontsize=9)
        ax.plot(Eg, K.me_vs_gap(Eg, D, Ep), "*", ms=14, color="#d62728", label=f"{self.ctx['name']} (parametri correnti)")
        ax.set_xlabel("E_G [eV]")
        ax.set_ylabel("m*_e / m0")
        ax.set_xlim(0, 3.0)
        ax.set_ylim(0, 0.2)
        ax.grid(alpha=0.3)
        ax.legend(loc="upper left", fontsize=9)
        ax.set_title("Massa efficace dell'elettrone in funzione della gap")
        self.app._mpl_theme(self.fig2)
        self.fig2.tight_layout()
        self.canvas2.draw_idle()

    # ------------------------------------------------------------ cursore
    def primary_model(self):
        for m in ("remote", "kane", "slide"):
            if m in self._state["models"]:
                return m
        return "kane"

    def energies_at(self, model, kmag, dname):
        st = self._state
        if model == "slide":
            E = K.bands_slide(np.array([kmag]), st["Eg"], st["D"], st["Ep"])
        else:
            E = K.bands_by_name(K.bands_8x8((kmag * K.DIRECTIONS[dname])[None], st["params"][model]))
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
        lines = [f"Cursore: k = {abs(x):.3f} (2π/a) = {kmag:.3f} nm⁻¹ lungo {dname}  "
                 f"[{MODEL_LABEL[model]}]  — clicca o trascina sul grafico"]
        for b in K.BANDS:
            f = lambda kk, b=b: self.energies_at(model, abs(kk), dname)[b]
            v, m, mv = K.local_props(f, kmag)
            if b != "e":
                m, mv = -m, -mv
            mstr = f"{m:+8.4f}" if np.isfinite(m) else "     ∞  "
            lines.append(f"  {K.BAND_NAMES[b]:<15} E = {E[b]:+.4f} eV   v_g = {abs(v):.2e} m/s   "
                         f"m_curv = {mstr} m0   m_vel = {mv:+8.4f} m0")
        self.cursor_lbl.config(text="\n".join(lines))

    # ------------------------------------------------------------ superfici e DOS
    def update_iso(self):
        if not self.ctx or not hasattr(self, "_state") or self.nb.index("current") != 2:
            return
        p = self.params().get("remote") or self.params()["kane"]
        model_name = "8×8 + bande remote" if "remote" in self.params() else "Kane 8×8 (senza bande remote)"
        band = self.iso_band.get()
        kunit = self._state["kunit"]
        kmax = 0.25 * kunit
        key = (band, tuple(sorted(p.items())), round(kmax, 6))
        if self._ray is None or key != self._ray_key:
            self._ray = K.RayTable(p, band, kmax)
            self._ray_key = key
        R = self._ray
        emax = min(0.3, 0.98 * R.eps_max)
        if emax <= 0:
            self.iso_lbl.config(text="Questa banda non ha energie disponibili nel dominio di calcolo.")
            return
        eps = min(self.s_eps.get() / 1000, emax)
        kk = R.k_at(eps)
        X, Y, Z = (kk[..., None] * R.dirs).transpose(2, 0, 1) / kunit
        ax = self.ax3d
        ax.clear()
        rel = kk / np.nanmean(kk)
        norm = mcolors.Normalize(vmin=np.nanmin(rel), vmax=max(np.nanmax(rel), np.nanmin(rel) + 1e-3))
        ax.plot_surface(X, Y, Z, facecolors=cm.viridis(norm(rel)), rstride=1, cstride=1,
                        linewidth=0, antialiased=False, shade=False)
        lim = np.nanmax(np.abs([X, Y, Z]))
        for f in (ax.set_xlim, ax.set_ylim, ax.set_zlim):
            f(-lim, lim)
        ax.set_box_aspect((1, 1, 1))
        ax.set_xlabel("k_x [2π/a]")
        ax.set_ylabel("k_y [2π/a]")
        ax.set_zlabel("k_z [2π/a]")
        ax.set_title(f"{K.BAND_NAMES[band]}: E costante, {eps*1000:.0f} meV dal bordo\n"
                     "colore = |k| / media (giallo = più lontano)", fontsize=9.5)
        eg = np.linspace(emax / 60, emax, 60)
        N, g = R.dos(eg)
        Npar = N[0] * (eg / eg[0])**1.5
        ax2 = self.ax_dos
        ax2.clear()
        ax2.plot(eg * 1000, g * 10, color=BAND_COLORS[band], lw=2, label=model_name)
        ax2.plot(eg * 1000, np.gradient(Npar, eg) * 10, "--", color="0.35", label="parabolica (stessa massa in Γ)")
        ax2.axvline(eps * 1000, color="#d4a017", lw=1.2)
        ax2.set_xlabel("Energia dal bordo di banda [meV]")
        ax2.set_ylabel("g(E)  [10²⁰ cm⁻³ eV⁻¹]")
        ax2.set_title("Densità degli stati (spin incluso)", fontsize=10)
        ax2.grid(alpha=0.3)
        ax2.legend(fontsize=8.5, loc="upper left")
        self.app._mpl_theme(self.fig3)
        self.fig3.tight_layout()
        self.canvas3.draw_idle()
        Ne, _ = R.dos(np.array([eps, eps * 1.0001]))
        anis = np.nanmax(kk) / np.nanmin(kk)
        self.iso_lbl.config(text=(
            f"Massa di densità degli stati: {K.dos_mass(N[0], eg[0]):.4f} m0 al bordo, "
            f"{K.dos_mass(Ne[0], eps):.4f} m0 a {eps*1000:.0f} meV.   Anisotropia |k|max/|k|min = {anis:.2f}.   "
            f"Modello: {model_name}."))
