"""
kp_step3.py - Passo 3 "k·p": sviluppo k·p generale in un punto k0 qualsiasi con le
autofunzioni del pseudopotenziale (slide 05d pp. 33-40, 48). Massa efficace di una
banda non degenere al 2° ordine, oppure partizione di Löwdin su un gruppo di bande.
"""

from __future__ import annotations

import tkinter as tk
from tkinter import ttk

import numpy as np
from matplotlib.lines import Line2D

import crystal as C
import epm
import kp_general as KP
from kp_step1 import nice
from ui_widgets import PAL, Banner, Card, Section, SliderEntry, Tile, ToolTip, band_color, fresh, themed, tip

PRESETS = (("top_v", "Cima della valenza",
            "Le bande degeneri in cima alla valenza (in Γ: lacune pesanti e leggere)."),
           ("vc", "Valenza + conduzione (come il Kane)",
            "Cima della valenza e fondo della conduzione insieme: con lo stato s e la tripletta p in Γ "
            "è il Kane 8×8 senza spin-orbita."),
           ("custom", "Scelgo io le bande", "Seleziona le bande nella lista (Ctrl/⌘ per più bande)."))


class Step3Mixin:
    # ================================================================== costruzione
    def _build_step3(self):
        side = self.sides[2].inner
        self.k0_name = "Γ"
        self.k0_custom = None
        s = Section(side, "1 · Dove sviluppare: il punto k0")
        s.pack(fill="x")
        ttk.Label(s.body, text="Il k·p descrive le bande vicino a un punto k0 a partire dagli stati in k0. "
                               "Scegli un punto ad alta simmetria (o clicca nella zona di Brillouin; dal passo 2 "
                               "puoi cliccare sul grafico delle bande).", style="Hint.TLabel", wraplength=280,
                  justify="left").pack(anchor="w")
        self.k0_btns = ttk.Frame(s.body)
        self.k0_btns.pack(fill="x", pady=(6, 2))
        self.k0_lbl = ttk.Label(s.body, style="Hint.TLabel", wraplength=280)
        self.k0_lbl.pack(anchor="w")

        s = Section(side, "2 · Cosa vuoi calcolare?")
        s.pack(fill="x")
        self.kp_mode = tk.StringVar(value="single")
        ttk.Radiobutton(s.body, text="La massa efficace di una banda", value="single", variable=self.kp_mode,
                        command=self._kp_mode_changed).pack(anchor="w")
        ttk.Label(s.body, text="Formula al 2° ordine (slide 05d p. 48). Vale solo se la banda non è degenere in k0.",
                  style="Hint.TLabel", wraplength=260, justify="left").pack(anchor="w", padx=(26, 0))
        self.single_frame = ttk.Frame(s.body)
        self.band_var = tk.StringVar()
        self.cb_band = ttk.Combobox(self.single_frame, textvariable=self.band_var, state="readonly")
        self.cb_band.pack(fill="x")
        self.cb_band.bind("<<ComboboxSelected>>", lambda e: self.update_kp())
        self.single_hint = ttk.Label(self.single_frame, style="Warn.TLabel", wraplength=260, justify="left")
        self.rb_block = ttk.Radiobutton(s.body, text="Un gruppo di bande accoppiate (Löwdin)", value="block",
                                        variable=self.kp_mode, command=self._kp_mode_changed)
        self.rb_block.pack(anchor="w", pady=(8, 0))
        self.block_hint = ttk.Label(s.body, text="Per bande degeneri la formula al 2° ordine diverge: le bande del "
                                                 "gruppo si trattano esattamente, le altre come correzione "
                                                 "(slide 05d pp. 38–40).", style="Hint.TLabel", wraplength=260,
                                    justify="left")
        self.block_hint.pack(anchor="w", padx=(26, 0))
        self.block_frame = ttk.Frame(s.body)
        self.block_preset = tk.StringVar(value="vc")
        self._preset_rb = {}
        for val, txt, hint in PRESETS:
            rb = ttk.Radiobutton(self.block_frame, text=txt, value=val, variable=self.block_preset,
                                 command=self._kp_mode_changed)
            rb.pack(anchor="w", padx=(20, 0))
            self._preset_rb[val] = (rb, ToolTip(rb, hint), hint)
        self.lb_bands = tk.Listbox(self.block_frame, selectmode="extended", height=8, exportselection=False,
                                   font=("TkFixedFont", 9), relief="flat", highlightthickness=1)
        themed(self.lb_bands, "listbox")
        self.lb_bands.bind("<<ListboxSelect>>", lambda e: self.update_kp_soon())
        self.remote = tk.BooleanVar(value=True)
        self.cb_remote = tip(ttk.Checkbutton(self.block_frame, text="aggiungi le altre bande al 2° ordine",
                                             variable=self.remote, command=self.update_kp),
            "Senza: solo il gruppo, come il Kane 'puro' delle slide. Con: le bande lontane correggono le masse "
            "(come i parametri di Luttinger).")
        self.cb_remote.pack(anchor="w", padx=(20, 0), pady=(4, 0))

        s = Section(side, "3 · Confronto con le bande complete")
        s.pack(fill="x")
        ttk.Label(s.body, text="Lungo una direzione da k0 si confronta il k·p (tratteggio) con la diagonalizzazione "
                               "completa (continuo): dove la differenza supera la soglia il k·p non vale più.",
                  style="Hint.TLabel", wraplength=280, justify="left").pack(anchor="w")
        self.dir_var = tk.StringVar()
        self.cb_dir = ttk.Combobox(s.body, textvariable=self.dir_var, state="readonly")
        self.cb_dir.pack(fill="x", pady=(4, 0))
        self.cb_dir.bind("<<ComboboxSelected>>", lambda e: self.update_kp())
        tip(self.cb_dir, "Direzione di q = k − k0: verso un punto ad alta simmetria o lungo un asse cartesiano.")
        self.s_qmax = SliderEntry(s.body, "|q| massimo [Å⁻¹]", 0.02, 1.0, 0.3, "{:.2f}", self.update_kp_soon,
                                  "Estensione del confronto attorno a k0.")
        self.s_qmax.pack(fill="x", pady=2)
        self.s_thr = SliderEntry(s.body, "Soglia di errore [meV]", 1, 100, 10, "{:.0f}", self.update_kp_soon,
                                 "Oltre questa differenza fra k·p e bande complete l'approssimazione 'si stacca'.")
        self.s_thr.pack(fill="x", pady=2)

        main = self.mains[2]
        Banner(main, "Passo 3 — Lo sviluppo k·p delle slide, applicato in un punto k0 qualsiasi con gli stati del "
                     "pseudopotenziale: p_nm = Σ_G c*_nG c_mG ħ(k0+G). Scegli k0 e cosa calcolare a sinistra; "
                     "sotto trovi masse, validità e (per diamante/zincoblenda) i parametri di Kane.").pack(
            fill="x", pady=(0, 6))
        self.kp_intro = main.winfo_children()[-1]
        self.kp_level_banner = Banner(main, "", kind="warn")   # mostrato solo con modelli di livello B o C
        self.kp_level_text = None
        self.kp_res = ttk.Frame(main)
        self.kp_res.pack(side="bottom", fill="x", pady=(6, 0))
        top = ttk.Frame(main)
        top.pack(fill="both", expand=True)
        left = ttk.Frame(top, width=340)
        left.pack(side="left", fill="y")
        ttk.Label(left, text="Zona di Brillouin (clic su un punto = k0)", style="H3.TLabel").pack(anchor="w")
        self.kp_left = ttk.Frame(left)
        self.kp_left.pack(side="bottom", fill="x", pady=(6, 0))
        self.fig_bz3, self.cv_bz3 = self._figure(left, (3.4, 3.0), toolbar=False)
        self.cv_bz3.mpl_connect("pick_event", self._bz_pick)
        ttk.Label(left, text="★ = k0 scelto", style="Hint.TLabel").pack(anchor="w")
        right = ttk.Frame(top)
        right.pack(side="left", fill="both", expand=True)
        self.fig_kp, self.cv_kp = self._figure(right, (6, 3.8))
        self._kp_pending = None

    # ================================================================== k0
    def _pw_model(self):
        """Modello a onde piane per il k.p generale (quello del passo 2 se lo e', altrimenti il pseudopotenziale)."""
        if self.pw is None:
            self.pw = self._build_model("epm", self.std["primitive"], self._gather())
        return self.pw

    def prepare_kp(self):
        if not self.bands:
            return
        for w in self.k0_btns.winfo_children():
            w.destroy()
        pc = self.std["point_coords"]
        names = sorted(pc, key=lambda p: (p != "GAMMA", p))
        if self.k0_custom is not None:
            names.append("dal grafico")
        self._k0_buttons = {}
        for i, p in enumerate(names):
            label = nice(p) if p != "dal grafico" else "dal grafico"
            b = ttk.Button(self.k0_btns, text=label, width=10 if p == "dal grafico" else 4,
                           command=lambda p=p: self._set_k0(p))
            b.grid(row=i // 5, column=i % 5, padx=2, pady=2, sticky="ew")
            tip(b, f"k0 = {label}")
            self._k0_buttons[label] = b
        names_nice = [nice(p) for p in pc] + (["dal grafico"] if self.k0_custom is not None else [])
        if self.k0_name not in names_nice:
            self.k0_name = "Γ"
        dirs = [f"verso {nice(p)}" for p in names if p in pc] + ["[100]", "[110]", "[111]"]
        self.cb_dir.configure(values=dirs)
        if self.dir_var.get() not in dirs:
            self.dir_var.set(dirs[1] if len(dirs) > 1 else "[100]")
        if self._k0_changed():
            self._kp_visited = True
        self._refresh_stepper()

    def _set_k0(self, p):
        self.k0_name = nice(p) if p != "dal grafico" else p
        self._k0_changed()

    def _k0(self):
        name = self.k0_name
        if name == "dal grafico" and self.k0_custom is not None:
            return np.array(self.k0_custom)
        for p, c in self.std["point_coords"].items():
            if nice(p) == name:
                return np.array(c) @ self.std["primitive"].reciprocal()
        return np.zeros(3)

    def _kp_unavailable(self, text):
        """Il passo 3 non si puo' fare con il modello attuale: spiegazione al posto dei risultati."""
        self._kp_EP = None
        self.kp_level_banner.pack_forget()
        fig = fresh(self.fig_kp)
        fig.text(0.5, 0.55, "k·p non disponibile con il modello attuale", ha="center", fontsize=13, color=PAL["fg"],
                 weight="bold")
        fig.text(0.5, 0.47, "Il motivo e cosa fare sono scritti qui sotto.", ha="center", fontsize=10,
                 color=PAL["muted"])
        self.cv_kp.draw_idle()
        for w in self.kp_res.winfo_children():
            w.destroy()
        ttk.Label(self.kp_res, text="⚠ " + text, style="Warn.TLabel", wraplength=1000,
                  justify="left").pack(anchor="w")
        self.status("⚠ Passo 3: " + text)

    def _k0_changed(self):
        try:
            model = self._pw_model()
        except Exception as e:
            lvl = self.card["solvers"]["epm"]["level"]
            self._kp_unavailable(
                "Il passo 3 calcola p_nm = Σ_G c*_nG c_mG ħ(k0+G) dalle autofunzioni a onde piane, quindi serve il "
                "pseudopotenziale. " + (f"Per questo cristallo i form factor di livello A non ci sono e il modello "
                                        f"empty-core (livello B) è incompleto. {e} Poi torna qui."
                                        if lvl != "A" else f"Errore nel costruirlo: {e}"))
            return False
        for lab, b in self._k0_buttons.items():
            b.configure(style="Accent.TButton" if lab == self.k0_name else "TButton")
        k0 = self._k0()
        E, P = KP.momentum_matrix(model, k0)
        nel = model.n_electrons or 0
        self._kp_nel = nel
        nv = 0 if nel % 2 else nel // 2       # numero dispari (metallo): nessuna «cima della valenza»
        if nv and len(E) <= nv:
            self._kp_unavailable(
                f"Il modello ha solo {len(E)} onde piane (E_cut = {model.ecut:.0f} eV), meno delle {nv} bande di "
                "valenza più una di conduzione che servono: alza E_cut al passo 2 e ricalcola le bande.")
            return False
        self._kp_EP = (E, P, k0)
        self._kp_nv = nv
        self._show_level_note(model, E, nv)
        self._update_presets(model, E, nel)
        ref = E[nv - 1] if nv else 0.0
        nshow = min(len(E), max(12, nv + 6))
        self._groups = []
        i = 0
        while i < nshow:
            g = KP.degenerate_set(E, i, 1e-4)
            self._groups.append(g)
            i = max(g) + 1
        kind = lambda j: KP.band_kind(j, nel)
        self.lb_bands.delete(0, "end")
        for j in range(nshow):
            g = next(g for g in self._groups if j in g)
            self.lb_bands.insert("end", f"{j+1:>3}  {kind(j):<10} {E[j]-ref:+8.3f} eV" + (f"  ×{len(g)}" if len(g) > 1 else ""))
        nondeg = [g[0] for g in self._groups if len(g) == 1]
        self._band_opts = {f"banda {j+1} — {kind(j)}, {E[j]-ref:+.3f} eV": j for j in nondeg}
        self.cb_band.configure(values=list(self._band_opts))
        prev = self._band_opts.get(self.band_var.get())
        if prev is None and nondeg:
            pick = nv if nv in nondeg else (nv - 1 if nv - 1 in nondeg else nondeg[0])
            self.band_var.set(next(k for k, v in self._band_opts.items() if v == pick))
        if not nondeg:
            self.band_var.set("")
            self.single_hint.configure(text="In questo k0 tutte le bande mostrate sono degeneri: usa un gruppo di "
                                            "bande (Löwdin).")
        else:
            self.single_hint.configure(text="Le bande degeneri non compaiono qui: per quelle usa un gruppo di bande.")
        if not getattr(self, "_kp_mode_set", False):      # scelta iniziale sensata, poi la decide l'utente
            self.kp_mode.set("single" if nv in nondeg else "block")
            self._kp_mode_set = True
        self.k0_lbl.config(text=f"k0 = {self.k0_name} = ({', '.join(f'{x:.3f}' for x in k0)}) Å⁻¹")
        fig = fresh(self.fig_bz3)
        ax = fig.add_subplot(111, projection="3d")
        self._draw_bz(ax, pick=True, k0=k0)
        fig.subplots_adjust(0, 0, 1, 1)
        self.cv_bz3.draw_idle()
        self._kane_epm = None
        if C.is_tetrahedral_fcc(self.crystal) and nv:
            try:
                self._kane_epm = KP.gamma_kane_params(model, nv)
                self._kane_epm["model"] = f"{model.pot.name} (livello {model.pot.level})"
                self._kane_epm["level"] = model.pot.level
                self._kane_epm["level_A"] = model.pot.level == "A"
            except ValueError as e:
                self._kane_epm = {"error": str(e)}
        self._kp_mode_changed()
        return True

    def _show_level_note(self, model, E, nv):
        """Avviso permanente se le autofunzioni vengono da un modello di livello B o C (es. diamante, grafite)."""
        b = self.bands or {}
        if b.get("edges") and b.get("main") in ("epm", "nfe", "free") and self.pw is b["res"][b["main"]][1]:
            gap, where = b["edges"]["gap"], "lungo il percorso del passo 2"
        elif nv and len(E) > nv:
            gap, where = float(E[nv] - E[nv - 1]), f"in k0 = {self.k0_name}"
        else:
            gap, where = None, ""
        text = KP.model_reliability_note(model.pot.level, model.pot.name, self.card.get("electronic_type"),
                                         gap, where)
        self.kp_level_text = text
        if text:
            self.kp_level_banner.set(text)
            self.kp_level_banner.pack(fill="x", pady=(0, 6), after=self.kp_intro)
        else:
            self.kp_level_banner.pack_forget()

    def _update_presets(self, model, E, nel):
        """Con un modello metallico le scelte rapide «Cima della valenza» e «Valenza + conduzione» non hanno senso:
        si disattivano con il motivo nel tooltip; resta «Scelgo io le bande»."""
        b = self.bands or {}
        if b.get("edges") is not None and b.get("main") in ("epm", "nfe", "free") and \
                self.pw is b["res"][b["main"]][1]:
            edges = b["edges"]
        elif nel and not nel % 2 and len(E) > nel // 2:
            edges = {"gap": float(E[nel // 2] - E[nel // 2 - 1])}     # solo in k0: altro modello
        else:
            edges = None
        self._kp_status = epm.edge_status(nel, edges)
        avail = KP.preset_availability(self._kp_status)
        for key, (rb, tt, hint) in self._preset_rb.items():
            ok, why = avail[key]
            rb.state(["!disabled"] if ok else ["disabled"])
            tt.text = hint if ok else why
        cur = self.block_preset.get()
        if not avail[cur][0]:
            self._preset_forced_from = cur            # scelta dell'utente, da ripristinare
            self.block_preset.set("custom")
        elif cur == "custom" and getattr(self, "_preset_forced_from", None):
            self.block_preset.set(self._preset_forced_from)
            self._preset_forced_from = None

    def _kp_mode_changed(self):
        single = self.kp_mode.get() == "single"
        self.single_frame.pack_forget()
        self.block_frame.pack_forget()
        if single:
            self.single_frame.pack(fill="x", padx=(26, 0), pady=(4, 0), before=self.rb_block)
            self.single_hint.pack(anchor="w", pady=(2, 0))
        else:
            self.block_frame.pack(fill="x", pady=(4, 0))
        if not single and hasattr(self, "_groups"):
            custom = self.block_preset.get() == "custom"
            if custom:
                self.lb_bands.pack(fill="x", padx=(20, 0), pady=(4, 0), before=self.cb_remote)
            else:
                self.lb_bands.pack_forget()
                self.lb_bands.selection_clear(0, "end")
                for j in self._preset_block():
                    self.lb_bands.selection_set(j)
        self.update_kp()

    def _preset_block(self):
        nv = self._kp_nv
        if not nv:
            return self._groups[0]
        top = next(g for g in self._groups if nv - 1 in g)
        if self.block_preset.get() == "top_v":
            return list(top)
        bot = next((g for g in self._groups if nv in g), [])
        return sorted(set(top) | set(bot))

    def _bz_pick(self, event):
        labels = getattr(event.artist, "labels", None)
        if labels:
            self._set_k0(labels[event.ind[0]])

    def _direction(self, k0):
        d = self.dir_var.get()
        if d.startswith("verso "):
            name = d[6:]
            p = next(p for p in self.std["point_coords"] if nice(p) == name)
            target = np.array(self.std["point_coords"][p]) @ self.std["primitive"].reciprocal()
            v = target - k0
            if np.linalg.norm(v) < 1e-8:
                return None, d
            return v / np.linalg.norm(v), d
        v = np.array({"[100]": (1, 0, 0), "[110]": (1, 1, 0), "[111]": (1, 1, 1)}.get(d, (1, 0, 0)), float)
        return v / np.linalg.norm(v), d

    # ================================================================== calcolo e risultati
    def update_kp_soon(self, *_):
        if self._kp_pending:
            self.after_cancel(self._kp_pending)
        self._kp_pending = self.after(80, self.update_kp)

    def _clear_results(self, msg=None):
        for w in self.kp_res.winfo_children() + self.kp_left.winfo_children():
            w.destroy()
        if msg:
            Banner(self.kp_res, msg, kind="warn").pack(fill="x")

    def update_kp(self, *_):
        self._kp_pending = None
        if getattr(self, "_kp_EP", None) is None:
            return
        E, P, k0 = self._kp_EP
        model = self._pw_model()
        nv = self._kp_nv
        ref = E[nv - 1] if nv else 0.0
        single = self.kp_mode.get() == "single"
        if single:
            n = self._band_opts.get(self.band_var.get())
            sel = [] if n is None else [n]
        else:
            sel = sorted(int(self.lb_bands.get(i).split()[0]) - 1 for i in self.lb_bands.curselection())
        d, dname = self._direction(k0)
        if not sel:
            self._clear_results("Scegli una banda (o un gruppo di bande) a sinistra.")
            return
        if d is None:
            self._clear_results("La direzione scelta parte da k0 e arriva in k0: scegline un'altra.")
            return
        qmax = self.s_qmax.get()
        thr = self.s_thr.get() / 1000
        if single:
            r = KP.compare_along(model, k0, d, qmax, band=sel[0], threshold=thr)
        else:
            r = KP.compare_along(model, k0, d, qmax, block=sel, threshold=thr)
            if not self.remote.get():
                qs = r["t"][:, None] * d[None, :]
                r["kp"] = KP.lowdin(E, P, sel, qs, remote=False)
                r["err"] = np.max(np.abs(r["kp"] - r["exact"]), axis=1)
                bad = np.abs(r["t"])[r["err"] > thr]
                r["q_break"] = float(bad.min()) if len(bad) else None
        fig = fresh(self.fig_kp)
        ax = fig.add_subplot(111)
        for j, b in enumerate(sel):
            col = band_color(b, nv if nv else None)
            ax.plot(r["t"], r["exact"][:, j] - ref, "-", color=col, lw=2.2)
            ax.plot(r["t"], r["kp"][:, j] - ref, "--", color=col, lw=1.6)
        if r["q_break"] is not None:
            for sgn in (-1, 1):
                ax.axvspan(sgn * r["q_break"], sgn * qmax, color=PAL["path"], alpha=0.10, lw=0)
        ax.axvline(0, color=PAL["muted"], lw=0.8)
        ax.set_xlabel(f"q lungo {dname}  [Å⁻¹]      (k = k0 + q)")
        ax.set_ylabel("Energia [eV]" + ("   (0 = cima della valenza)" if nv else ""))
        ax.set_title(f"k0 = {self.k0_name}: k·p contro bande complete")
        h = [Line2D([], [], color=PAL["fg"], lw=2.2, label="bande complete"),
             Line2D([], [], color=PAL["fg"], lw=1.6, ls="--", label="k·p")]
        if r["q_break"] is not None:
            from matplotlib.patches import Patch
            h.append(Patch(color=PAL["path"], alpha=0.25, label=f"errore > {self.s_thr.get():.0f} meV"))
        ax.legend(handles=h, fontsize=8.5, loc="best")
        ax.set_xlim(-qmax, qmax)
        fig.tight_layout()
        self.cv_kp.draw_idle()
        self._show_results(E, P, sel, single, r, d, dname, ref, nv, model)

    def _validity(self, r):
        thr = self.s_thr.get()
        if r["q_break"] is None:
            return f"entro {thr:.0f} meV", f"su tutto |q| ≤ {self.s_qmax.get():.2f} Å⁻¹"
        return f"fino a |q| = {r['q_break']:.3f} Å⁻¹", f"poi l'errore supera {thr:.0f} meV (zona rossa)"

    def _show_results(self, E, P, sel, single, r, d, dname, ref, nv, model):
        self._clear_results()
        row = ttk.Frame(self.kp_res)
        row.pack(fill="x")
        kind = lambda j: KP.band_kind(j, getattr(self, "_kp_nel", 0))
        card = Card(row, padding=8)
        card.pack(side="left", fill="both", expand=True, padx=(0, 6))
        tiles = themed(tk.Frame(card), "card_plain")
        tiles.pack(fill="x")
        if single:
            n = sel[0]
            masses, vecs, inv = KP.effective_masses(E, P, n)
            mdir = 1.0 / float(d @ inv @ d)
            card.label(f"Massa efficace della banda {n+1} ({kind(n)}) in k0 = {self.k0_name}:  "
                       f"E = {E[n]-ref:+.4f} eV, non degenere",
                       font=("TkDefaultFont", 11, "bold")).pack(anchor="w", before=tiles)
            t = [(f"Massa lungo {dname}", f"{mdir:+.4f} m0",
                  "negativa = banda curvata verso il basso" if mdir < 0 else "",
                  "Dal tensore: 1/m = d·(m0/m*)·d lungo la direzione del grafico."),
                 ("Masse principali", f"{masses[0]:+.4f} m0" if np.ptp(masses) < 1e-3 else
                  "  ".join(f"{m:+.3f}" for m in masses) + " m0",
                  "isotropa: uguale in ogni direzione" if np.ptp(masses) < 1e-3 else "autovalori del tensore di massa",
                  "Direzioni principali: " + "; ".join("(" + ", ".join(f"{x:+.2f}" for x in v) + ")" for v in vecs.T)),
                 ("Validità del k·p", *self._validity(r), None)]
            for i, (a, b, c, tt) in enumerate(t):
                Tile(tiles, a, b, c, width=200, tooltip=tt, size=12).grid(row=0, column=i, sticky="nsew", padx=3)
                tiles.columnconfigure(i, weight=1, uniform="k")
            card.label("(m0/m*)_ij = δ_ij + (2/m0) Σ_m Re(p^i_nm p^j_mn)/(E_n − E_m)   — slide 05d p. 48",
                       role="card_label", font=("TkDefaultFont", 9)).pack(anchor="w", pady=(6, 0))
            contrib = []
            for m_ in range(len(E)):
                if m_ == n or abs(E[n] - E[m_]) < 1e-6:
                    continue
                c = 4 * epm.C0A * np.sum(np.abs(P[:, n, m_])**2) / (E[n] - E[m_]) / 3
                contrib.append((abs(c), c, m_))
            contrib.sort(reverse=True)
            tab = Card(row, padding=8)
            tab.pack(side="left", fill="y")
            tab.label("Bande che pesano di più", font=("TkDefaultFont", 10, "bold")).pack(anchor="w")
            tv = ttk.Treeview(tab, columns=("b", "dE", "c"), show="headings", height=4)
            for c_, t_, w_ in (("b", "Banda", 105), ("dE", "E_m − E_n [eV]", 95), ("c", "peso su m0/m*", 95)):
                tv.heading(c_, text=t_)
                tv.column(c_, width=w_, anchor="center")
            for _, c, m_ in contrib[:4]:
                tv.insert("", "end", values=[f"{m_+1} ({kind(m_)})", f"{E[m_]-E[n]:+.3f}", f"{c:+.3f}"])
            tv.pack()
            tip(tv, "Termini della somma al 2° ordine, mediati sulle direzioni. Le bande vicine in energia e con "
                    "elemento di matrice grande dominano (per l'elettrone in Γ: la tripletta p di valenza).")
        else:
            names = ", ".join(str(i + 1) for i in sel)
            card.label(f"Gruppo di bande {names} in k0 = {self.k0_name} (partizione di Löwdin, "
                       f"{'con' if self.remote.get() else 'senza'} le altre bande al 2° ordine)",
                       font=("TkDefaultFont", 11, "bold")).pack(anchor="w", before=tiles)
            m_along = []
            small = np.abs(r["t"]) <= max(0.12 * self.s_qmax.get(), 0.01)
            for j in range(len(sel)):
                a2 = np.polyfit(r["t"][small], r["kp"][small, j], 2)[0]
                m_along.append(epm.C0A / a2 if abs(a2) > 1e-6 else np.inf)
            t = [("Bande nel gruppo", str(len(sel)), names, None),
                 ("Validità del k·p", *self._validity(r), None)]
            for i, (a, b, c, tt) in enumerate(t):
                Tile(tiles, a, b, c, width=200, tooltip=tt, size=12).grid(row=0, column=i, sticky="nsew", padx=3)
                tiles.columnconfigure(i, weight=1, uniform="k")
            tv = ttk.Treeview(tiles, columns=("b", "E", "m"), show="headings", height=min(len(sel), 5))
            for c_, t_, w_ in (("b", "Banda", 120), ("E", "E in k0 [eV]", 100), ("m", f"massa lungo {dname} [m0]", 170)):
                tv.heading(c_, text=t_)
                tv.column(c_, width=w_, anchor="center")
            for j, b in enumerate(sel):
                tv.insert("", "end", values=[f"{b+1} ({kind(b)})", f"{round(E[b]-ref, 4) + 0.0:+.4f}",
                                             "∞" if not np.isfinite(m_along[j]) else f"{m_along[j]:+.4f}"])
            tv.grid(row=0, column=2, sticky="nsew", padx=3)
            tiles.columnconfigure(2, weight=2)
            tip(tv, "Massa dalla curvatura delle bande k·p in k0 lungo la direzione del grafico: E ≈ E0 + ħ²q²/2m. "
                    "Per bande degeneri dipende dalla direzione (anisotropia, slide p. 46).")
        card.label(f"Modello: {model.pot.name} (livello {model.pot.level}), {model.n_pw} onde piane, "
                   "senza spin-orbita.", role="card_label", font=("TkDefaultFont", 9)).pack(anchor="w")
        self._kane_card(self.kp_left)

    def _kane_card(self, parent):
        k = self._kane_epm
        if k is None:
            return
        card = Card(parent, padding=8)
        card.pack(fill="x")
        card.label("Parametri di Kane dal pseudopotenziale (in Γ)", font=("TkDefaultFont", 10, "bold")).pack(anchor="w")
        if "error" in k:
            card.label(k["error"], role="card_label", font=("TkDefaultFont", 9)).pack(anchor="w")
            return
        g = themed(tk.Frame(card), "card_plain")
        g.pack(fill="x", pady=(4, 0))
        Tile(g, "E_G", f"{k['Eg']:.3f} eV", "s − cima p", size=12).pack(side="left", padx=(0, 4))
        Tile(g, "E_P", f"{k['Ep']:.2f} eV", "4C Σ|p^x_sv|²", size=12,
             tooltip="E_P = 2|⟨S|p_x|X⟩|²/m0 dalle autofunzioni a onde piane (slide 05d p. 41).").pack(side="left")
        cur = self.step4.ctx
        now = (f"Ora il passo 4 usa E_G = {cur['Eg0']:.3f} eV, E_P = {cur['Ep']:.1f} eV ({cur['source']})."
               if cur else "Il passo 4 non ha ancora parametri.")
        lab = card.label(now + " Senza spin-orbita: Δ resta quello del passo 4 (0 se vuoto).", role="card_label",
                         font=("TkDefaultFont", 9))
        lab.configure(wraplength=300)
        lab.pack(anchor="w", pady=(4, 4))
        if not k.get("level_A", True):
            card.label("⚠ Modello di livello " + k.get("level", "B") + ": E_G ed E_P solo qualitativi e didattici; "
                       "al passo 4 daranno masse indicative, non confrontabili con l'esperimento.",
                       role="card_label", font=("TkDefaultFont", 9)).pack(anchor="w")
            card.winfo_children()[-1].configure(wraplength=300, justify="left")
        if not k["s_is_lowest"]:
            card.label("⚠ lo stato s non è il fondo della conduzione in questo modello", role="card_label",
                       font=("TkDefaultFont", 9)).pack(anchor="w")
        tip(ttk.Button(card, text="Usa questi valori al passo 4  →", style="Accent.TButton",
                       command=self.use_kane_from_epm),
            "Sostituisce E_G ed E_P nei parametri del passo 4 e lo apre. Puoi tornare ai valori di letteratura con "
            "«Ripristina» al passo 4.").pack(anchor="w")

    def use_kane_from_epm(self):
        k = self._kane_epm
        if not k or "error" in k:
            return
        self.set_kane_values(Eg=k["Eg"], Ep=k["Ep"], source="epm", level=k.get("level"))
        self.show_step(3)
