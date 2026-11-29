"""
kp_step4.py - Passo 4 "Masse e DOS": i modelli delle slide (formule di p. 41,
Kane 8x8, 8x8 + bande remote) con cursore, massa vs gap, superfici
isoenergetiche e densita' degli stati. Valido per diamante/zincoblenda vicino a Gamma.
"""

from __future__ import annotations

import tkinter as tk
from tkinter import ttk

import numpy as np
import matplotlib.cm as cm
import matplotlib.colors as mcolors
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg

import kp_core as K
from ui_widgets import (BAND_COLORS, MODEL_LABEL, MODEL_STYLE, PAL, Banner, Section, SliderEntry, Tile, ToolTip, fresh,
                        make_toolbar, tip)


class Step4:
    """Contesto: dict(name, Eg0, Delta, Ep, a_nm, alpha, beta, remote, source, remote_source);
    remote = parametri di Luttinger/F/me di riferimento, oppure None."""
    RENORM_TIP = ("Foreman (1997): impone 1+2F = 0 e ricalcola E_P per mantenere la massa sperimentale "
                  "dell'elettrone; elimina le soluzioni spurie a k grandi.")
    RENORM_OFF = ("Disattivata: la rinormalizzazione di Foreman sposta l'E_P di letteratura di Vurgaftman. Con E_P "
                  "dal pseudopotenziale o scritta a mano quello scarto non ha senso, quindi l'8×8 + remote usa "
                  "direttamente l'E_P corrente e Ac = 1 + 2F.")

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
        s = Section(parent, "Che cosa mostrare", tooltip="Quali modelli k·p disegnare (stile di linea fisso per modello).")
        s.pack(fill="x")
        self.show = {}
        for m, default, t in (("slide", True, "Le formule della slide 05d p. 41: perturbazioni al 2° ordine, bande paraboliche."),
                              ("kane", False, "Stessa fisica, ma la matrice 8×8 è diagonalizzata esattamente: "
                                              "si vede la non-parabolicità."),
                              ("remote", True, "Aggiunge le bande lontane (parametri di Luttinger γ1, γ2, γ3 e F): "
                                               "corregge la heavy hole e introduce l'anisotropia.")):
            v = tk.BooleanVar(value=default)
            f = ttk.Frame(s.body)
            f.pack(fill="x", pady=1)
            ttk.Checkbutton(f, text=f"{MODEL_LABEL[m]}   {'- - -' if MODEL_STYLE[m] == '--' else ('· · ·' if MODEL_STYLE[m] == ':' else '———')}",
                            variable=v, command=self.redraw_soon).pack(anchor="w")
            ttk.Label(f, text=t, style="Hint.TLabel", wraplength=280, justify="left").pack(anchor="w", padx=(26, 0))
            self.show[m] = v
        self.renorm = tk.BooleanVar(value=True)
        self.cb_renorm = ttk.Checkbutton(s.body, text="Rinormalizza E_P (evita soluzioni spurie)",
                                         variable=self.renorm, command=self.redraw_soon)
        self.cb_renorm.pack(anchor="w", pady=(6, 0))
        self.renorm_tip = ToolTip(self.cb_renorm, self.RENORM_TIP)
        self.renorm_hint = ttk.Label(s.body, style="Hint.TLabel", wraplength=280, justify="left")

        s = Section(parent, "Grafico", tooltip="Temperatura e intervallo di k.")
        s.pack(fill="x")
        self.s_T = SliderEntry(s.body, "Temperatura [K]", 0, 400, 0, "{:.0f}", self.redraw_soon,
                               "La gap segue la legge di Varshni Eg(T) = Eg0 − αT²/(T+β). "
                               "Disponibile solo se α e β sono noti.")
        self.s_T.pack(fill="x", pady=2)
        self.s_k = SliderEntry(s.body, "k massimo [2π/a]", 0.02, 0.30, 0.10, "{:.3f}", self.redraw_soon,
                               "Fino a che distanza da Γ disegnare, in unità di 2π/a.")
        self.s_k.pack(fill="x", pady=2)
        row = ttk.Frame(s.body)
        row.pack(fill="x", pady=2)
        ttk.Label(row, text="Ramo sinistro").grid(row=0, column=0, sticky="w")
        ttk.Label(row, text="Ramo destro").grid(row=0, column=1, sticky="w")
        self.dirL, self.dirR = tk.StringVar(value="[111]"), tk.StringVar(value="[100]")
        for c, v in ((0, self.dirL), (1, self.dirR)):
            w = ttk.Combobox(row, textvariable=v, state="readonly", width=8, values=list(K.DIRECTIONS))
            w.grid(row=1, column=c, padx=(0, 8))
            w.bind("<<ComboboxSelected>>", lambda e: self.redraw_soon())
            tip(w, "Direzione cristallografica. Le masse in tabella sono lungo il ramo destro.")

        s = Section(parent, "Superfici e DOS", opened=False, tooltip="Impostazioni della scheda 'Superfici e DOS'.")
        s.pack(fill="x")
        row = ttk.Frame(s.body)
        row.pack(fill="x")
        ttk.Label(row, text="Banda").pack(side="left")
        self.iso_band = tk.StringVar(value="hh")
        cb = ttk.Combobox(row, textvariable=self.iso_band, state="readonly", width=16,
                          values=["hh", "lh", "so", "e"])
        cb.pack(side="left", padx=6)
        cb.bind("<<ComboboxSelected>>", lambda e: self.update_iso())
        tip(cb, "hh = lacune pesanti, lh = lacune leggere, so = split-off, e = conduzione.")
        self.s_eps = SliderEntry(s.body, "Energia dal bordo [meV]", 1, 300, 30, "{:.0f}",
                                 lambda: self.update_iso(), "Energia della superficie, misurata dal bordo della banda.")
        self.s_eps.pack(fill="x", pady=2)

    # ------------------------------------------------------------ area grafici
    def build_main(self, parent):
        self.banner = Banner(parent, "Qui ci sono i modelli delle slide (05d pp. 33–48). "
                                     "Clicca o trascina sul grafico per leggere energie e masse in un punto.")
        self.banner.pack(fill="x", pady=(0, 6))
        self.placeholder = ttk.Frame(parent)
        self.ph_lbl = ttk.Label(self.placeholder, style="Big.TLabel", wraplength=700, justify="center")
        self.ph_lbl.pack(pady=(80, 12))
        self.ph_btn = ttk.Button(self.placeholder, text="Prendi E_G ed E_P dal pseudopotenziale",
                                 style="Accent.TButton", command=lambda: self.app.kane_from_epm(go=True))
        self.ph_btn.pack()
        nb = ttk.Notebook(parent)
        self.nb = nb
        t1 = ttk.Frame(nb)
        nb.add(t1, text="  Bande e masse  ")
        bottom = ttk.Frame(t1)
        bottom.pack(side="bottom", fill="x")
        self.fig = Figure(figsize=(8, 4.2), dpi=100)
        self.canvas = FigureCanvasTkAgg(self.fig, master=t1)
        make_toolbar(self.canvas, t1)
        self.canvas.get_tk_widget().pack(fill="both", expand=True)
        tables = ttk.Frame(bottom)
        tables.pack(fill="x", pady=(4, 0))
        left = ttk.Frame(tables)
        left.pack(side="left", fill="both", expand=True, padx=(0, 6))
        self.cur_title = ttk.Label(left, style="H3.TLabel")
        self.cur_title.pack(anchor="w")
        cols = ("banda", "E", "vg", "mc", "mv")
        self.cur_table = ttk.Treeview(left, columns=cols, show="headings", height=4)
        for c, t, w in (("banda", "Banda", 110), ("E", "E [eV]", 80), ("vg", "v_g [m/s]", 90),
                        ("mc", "m curvatura [m0]", 115), ("mv", "m velocità [m0]", 110)):
            self.cur_table.heading(c, text=t)
            self.cur_table.column(c, width=w, anchor="center")
        self.cur_table.pack(fill="x")
        tip(self.cur_table, "Nel punto del cursore. Massa di curvatura ħ²/(d²E/dk²) (definizione delle dispense) e "
                            "massa di velocità ħk/v_g (quella del trasporto). Con le formule delle slide coincidono; "
                            "nell'8×8 crescono con k (non-parabolicità).")
        right = ttk.Frame(tables)
        right.pack(side="left", fill="both", expand=True)
        self.hybrid_lbl = ttk.Label(right, style="Warn.TLabel", wraplength=420, justify="left")
        right.bind("<Configure>", lambda e: self.hybrid_lbl.configure(wraplength=max(200, e.width - 12)), add="+")
        self.mass_title = ttk.Label(right, style="H3.TLabel")
        self.mass_title.pack(anchor="w")
        cols = ("banda", "slide", "kane", "remote", "exp")
        self.table = ttk.Treeview(right, columns=cols, show="headings", height=4)
        for c, t, w in (("banda", "Banda", 110), ("slide", "Slide", 70), ("kane", "Kane 8×8", 75),
                        ("remote", "8×8 + remote", 90), ("exp", "Letteratura", 85)):
            self.table.heading(c, text=t)
            self.table.column(c, width=w, anchor="center")
        self.table.pack(fill="x")
        tip(self.table, "Masse efficaci in Γ in unità di m0. Per le lacune è la massa della lacuna: un valore "
                        "negativo vuol dire curvatura sbagliata. La heavy hole ha massa −1 sia nelle formule al 2° "
                        "ordine sia nel Kane 8×8 puro: senza bande remote sente solo il termine libero +ħ²k²/2m0 "
                        "(convenzione degli elettroni, energia libera +ħ²k²/2m0 per tutte le bande). Sono le bande "
                        "remote (γ1, γ2, γ3, colonna «8×8 + remote») a darle la curvatura giusta.")
        self.canvas.mpl_connect("button_press_event", self.on_press)
        self.canvas.mpl_connect("motion_notify_event", self.on_motion)
        self.canvas.mpl_connect("button_release_event", lambda e: setattr(self, "_dragging", False))

        t2 = ttk.Frame(nb)
        nb.add(t2, text="  Massa efficace vs gap  ")
        ttk.Label(t2, padding=6, wraplength=900, justify="left", style="Hint.TLabel", text=(
            "Curva: formula delle slide m0/m* = 1 + (E_P/3)[2/E_G + 1/(E_G+Δ)] con E_P e Δ correnti. "
            "Punti: masse di letteratura (Vurgaftman 2001). Gap piccola → elettrone leggero (slide p. 48).")).pack(
            side="bottom", fill="x")
        self.fig2 = Figure(figsize=(8, 4.6), dpi=100)
        self.canvas2 = FigureCanvasTkAgg(self.fig2, master=t2)
        make_toolbar(self.canvas2, t2)
        self.canvas2.get_tk_widget().pack(fill="both", expand=True)

        t3 = ttk.Frame(nb)
        nb.add(t3, text="  Superfici e DOS  ")
        tiles = ttk.Frame(t3)
        tiles.pack(side="bottom", fill="x", pady=(6, 0))
        self.t_mdos0 = Tile(tiles, "Massa di densità degli stati al bordo")
        self.t_mdos = Tile(tiles, "… all'energia scelta")
        self.t_anis = Tile(tiles, "Anisotropia |k|max / |k|min", hint="1 = sfera")
        self.t_iso_model = Tile(tiles, "Modello")
        for t in (self.t_mdos0, self.t_mdos, self.t_anis, self.t_iso_model):
            t.pack(side="left", fill="x", expand=True, padx=3)
        self.fig3 = Figure(figsize=(9, 4.4), dpi=100)
        self.canvas3 = FigureCanvasTkAgg(self.fig3, master=t3)
        make_toolbar(self.canvas3, t3)
        self.canvas3.get_tk_widget().pack(fill="both", expand=True)
        nb.bind("<<NotebookTabChanged>>", lambda e: self.update_iso())
        self._show_placeholder("Il passo 4 usa il modello di Kane: servono E_G, Δ ed E_P.")

    def _show_placeholder(self, text, button=True):
        self.nb.pack_forget()
        self.ph_lbl.configure(text=text)
        if button:
            self.ph_btn.pack()
        else:
            self.ph_btn.pack_forget()
        self.placeholder.pack(fill="both", expand=True)

    def _show_plots(self):
        if not self.nb.winfo_ismapped():
            self.placeholder.pack_forget()
            self.nb.pack(fill="both", expand=True)

    # ------------------------------------------------------------ contesto
    def set_context(self, ctx, missing_text=None, can_fetch=True):
        self.ctx = ctx
        if ctx is None:
            self._show_placeholder(missing_text or "Servono E_G, Δ ed E_P.", can_fetch)
            self.banner.set("Nessun parametro di Kane in uso: compila E_G, Δ ed E_P nel pannello a sinistra"
                            + (" oppure ricavali dal pseudopotenziale." if can_fetch else "."))
            return
        self._show_plots()
        has_T = ctx.get("alpha") is not None
        self.s_T.enable(has_T)
        if not has_T:
            self.s_T.set(0)
        if not ctx.get("remote"):
            self.show["remote"].set(False)
        lit = ctx.get("remote_literature", True)
        self.cb_renorm.state(["!disabled"] if lit else ["disabled"])
        self.renorm_tip.text = self.RENORM_TIP if lit else self.RENORM_OFF
        if lit:
            self.renorm_hint.pack_forget()
        else:
            self.renorm_hint.configure(text="Rinormalizzazione non applicata: la fonte di E_P non è Vurgaftman "
                                            "(si usano E_P corrente e Ac = 1 + 2F).")
            self.renorm_hint.pack(anchor="w", padx=(26, 0), after=self.cb_renorm)
        note = ctx.get("hybrid_note")
        if note:
            self.hybrid_lbl.configure(text="⚠ " + note)
            self.hybrid_lbl.pack(anchor="w", before=self.mass_title, pady=(0, 2))
        else:
            self.hybrid_lbl.pack_forget()
        self.table.heading("remote", text="8×8 + remote (B)" if note else "8×8 + remote")
        self._ray = None
        self.banner.set(f"Valori in uso: E_G = {ctx['Eg0']:.3f} eV, Δ = {ctx['Delta']:.3f} eV, "
                        f"E_P = {ctx['Ep']:.1f} eV — fonte: {ctx['source']}. "
                        "Clicca o trascina sul grafico per leggere energie e masse.")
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
            out["remote"] = K.remote_params_at(self.ctx["remote"], Eg, D, Ep, self.renorm.get(),
                                               literature=self.ctx.get("remote_literature", True))
        return out

    def redraw(self):
        self._pending = None
        if not self.ctx:
            return
        Eg, D, Ep = self.current()
        if Eg <= 0:
            self.banner.set(f"Con questi parametri a T = {self.s_T.get():.0f} K la legge di Varshni dà E_G = {Eg:.3f} eV ≤ 0: "
                            "il modello di Kane non si applica. Abbassa la temperatura.")
            return
        params = self.params()
        kunit = 2 * np.pi / self.ctx["a_nm"]
        kmax = self.s_k.get() * kunit
        kk = np.linspace(0, kmax, 160)
        dL, dR = self.dirL.get(), self.dirR.get()
        fresh(self.fig)
        ax = self.ax = self.fig.add_subplot(111)
        models = [m for m in ("slide", "kane", "remote") if self.show[m].get() and (m != "remote" or "remote" in params)]
        for model in models:
            for side, dname in ((-1, dL), (1, dR)):
                if model == "slide":
                    E = K.bands_slide(kk, Eg, D, Ep)
                else:
                    E = K.bands_by_name(K.bands_8x8(kk[:, None] * K.DIRECTIONS[dname][None], params[model]))
                for b in K.BANDS:
                    ax.plot(side * kk / kunit, E[b], MODEL_STYLE[model], color=BAND_COLORS[b], lw=1.8)
        ax.set_ylim(-D - 0.6 * max(Eg, 0.3) - 0.2, Eg + 0.8 * max(Eg, 0.3) + 0.2)
        km = self.s_k.get()
        ax.set_xlim(-km, km)
        ax.axvline(0, color=PAL["grid"], lw=0.9)
        for y in (0, Eg):
            ax.axhline(y, color=PAL["grid"], lw=0.7)
        ax.set_xticks([-km, 0, km])
        ax.set_xticklabels([f"{km:.2f}\n→ {K.DIRECTION_POINT[dL]} {dL}", "Γ", f"{km:.2f}\n{dR} → {K.DIRECTION_POINT[dR]}"])
        ax.set_xlabel("k  [2π/a]")
        ax.set_ylabel("Energia [eV]  (0 = cima della valenza)")
        ax.set_title(f"{self.ctx['name']}  ·  E_G = {Eg:.3f} eV  ·  Δ = {D:.3f} eV  ·  E_P = {Ep:.1f} eV  ·  T = {self.s_T.get():.0f} K")
        h = [Line2D([], [], color=BAND_COLORS[b], lw=2.5, label=K.BAND_NAMES[b]) for b in K.BANDS]
        h += [Line2D([], [], color=PAL["muted"], ls=MODEL_STYLE[m], lw=1.8, label=MODEL_LABEL[m]) for m in models]
        ax.legend(handles=h, loc="upper right", fontsize=8.5)
        self._state = dict(params=params, Eg=Eg, D=D, Ep=Ep, kunit=kunit, dL=dL, dR=dR, models=models)
        if models:
            self.draw_cursor()
        self.fig.tight_layout()
        self.canvas.draw_idle()

        ms = K.masses_slide(Eg, D, Ep)
        mk = K.masses_8x8(params["kane"], dR)
        mr = K.masses_8x8(params["remote"], dR) if "remote" in params else None
        me = K.masses_experimental(self.ctx["remote"], dR) if self.ctx.get("remote") else None
        self.mass_title.configure(text=f"Masse efficaci in Γ lungo {dR}")
        self.table.delete(*self.table.get_children())
        for b in K.BANDS:
            self.table.insert("", "end", values=[K.BAND_NAMES[b], f"{ms[b]:.4f}", f"{mk[b]:.4f}",
                                                 f"{mr[b]:.4f}" if mr else "—", f"{me[b]:.4f}" if me else "—"])
        self.redraw_mass_tab(Eg, D, Ep)
        self.update_iso()

    def redraw_mass_tab(self, Eg, D, Ep):
        fresh(self.fig2)
        ax = self.fig2.add_subplot(111)
        g = np.linspace(0.05, 3.0, 300)
        ax.plot(g, K.me_vs_gap(g, D, Ep), color=BAND_COLORS["e"],
                label=f"Formula delle slide (E_P = {Ep:.1f} eV, Δ = {D:.2f} eV)")
        for name, m in K.MATERIALS.items():
            ax.plot(m["Eg0"], m["me"], "o", color=PAL["fg"], ms=6)
            ax.annotate(name, (m["Eg0"], m["me"]), textcoords="offset points", xytext=(7, -11), fontsize=9,
                        color=PAL["fg"])
        ax.plot(Eg, K.me_vs_gap(Eg, D, Ep), "*", ms=15, color=PAL["star"], mec=PAL["fg"],
                label=f"{self.ctx['name']} (parametri in uso)")
        ax.set_xlabel("E_G [eV]")
        ax.set_ylabel("m*_e / m0")
        ax.set_xlim(0, 3.0)
        ax.set_ylim(0, 0.2)
        ax.grid(True, alpha=0.6)
        ax.legend(loc="upper left", fontsize=9)
        ax.set_title("Massa efficace dell'elettrone in funzione della gap")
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
        self.ax.axvline(x, color=PAL["star"], lw=1.4)
        for b in K.BANDS:
            self.ax.plot([x], [E[b]], "o", color=BAND_COLORS[b], mec=PAL["fg"], ms=7, zorder=5)
        self.cur_title.configure(text=f"Nel cursore: k = {abs(x):.3f} (2π/a) lungo {dname}  ·  {MODEL_LABEL[model]}")
        self.cur_table.delete(*self.cur_table.get_children())
        for b in K.BANDS:
            f = lambda kk, b=b: self.energies_at(model, abs(kk), dname)[b]
            v, m, mv = K.local_props(f, kmag)
            if b != "e":
                m, mv = -m, -mv
            self.cur_table.insert("", "end", values=[K.BAND_NAMES[b], f"{E[b]:+.4f}", f"{abs(v):.2e}",
                                                     f"{m:+.4f}" if np.isfinite(m) else "∞", f"{mv:+.4f}"])

    # ------------------------------------------------------------ superfici e DOS
    def update_iso(self):
        if not self.ctx or not hasattr(self, "_state") or self.nb.index("current") != 2:
            return
        p = self.params().get("remote") or self.params()["kane"]
        model_name = "8×8 + bande remote" if "remote" in self.params() else "Kane 8×8"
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
            fresh(self.fig3)                 # niente grafici del materiale o della banda precedente
            self.fig3.text(0.5, 0.5, f"{K.BAND_NAMES[band]}: nessuna energia disponibile nel dominio di calcolo "
                                     f"con il modello «{model_name}».\nScegli un'altra banda o attiva le bande remote.",
                           ha="center", va="center", color=PAL["muted"], fontsize=10)
            self.canvas3.draw_idle()
            for t in (self.t_mdos0, self.t_mdos, self.t_anis):
                t.set("—", "")
            self.t_iso_model.set(model_name)
            return
        eps = min(self.s_eps.get() / 1000, emax)
        kk = R.k_at(eps)
        X, Y, Z = (kk[..., None] * R.dirs).transpose(2, 0, 1) / kunit
        fresh(self.fig3)
        ax = self.fig3.add_subplot(121, projection="3d")
        ax.set_facecolor(PAL["window"])
        for a in (ax.xaxis, ax.yaxis, ax.zaxis):
            a.set_pane_color((0, 0, 0, 0))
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
        ax.set_title(f"{K.BAND_NAMES[band]} a {eps*1000:.0f} meV dal bordo\ncolore: |k| rispetto alla media (giallo = più lontano)",
                     fontsize=9.5)
        eg = np.linspace(emax / 60, emax, 60)
        N, g = R.dos(eg)
        Npar = N[0] * (eg / eg[0])**1.5
        ax2 = self.fig3.add_subplot(122)
        ax2.plot(eg * 1000, g * 10, color=BAND_COLORS[band], lw=2, label=model_name)
        ax2.plot(eg * 1000, np.gradient(Npar, eg) * 10, "--", color=PAL["muted"], label="parabolica (stessa massa in Γ)")
        ax2.axvline(eps * 1000, color=PAL["star"], lw=1.3)
        ax2.set_xlabel("Energia dal bordo di banda [meV]")
        ax2.set_ylabel("g(E)  [10²⁰ cm⁻³ eV⁻¹]")
        ax2.set_title("Densità degli stati (spin incluso)")
        ax2.grid(True, alpha=0.6)
        ax2.legend(fontsize=8.5, loc="upper left")
        self.fig3.tight_layout()
        self.canvas3.draw_idle()
        Ne, _ = R.dos(np.array([eps, eps * 1.0001]))
        self.t_mdos0.set(f"{K.dos_mass(N[0], eg[0]):.4f} m0")
        self.t_mdos.set(f"{K.dos_mass(Ne[0], eps):.4f} m0", f"a {eps*1000:.0f} meV")
        self.t_anis.set(f"{np.nanmax(kk) / np.nanmin(kk):.2f}")
        self.t_iso_model.set(model_name)
