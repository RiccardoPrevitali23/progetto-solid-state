"""
kp_step2.py - Passo 2 "Bande": scelta del modello (con il suo livello di
affidabilita'), parametri del modello, confronto fra due modelli, esportazione.
"""

from __future__ import annotations

import csv
import os
import tkinter as tk
from tkinter import filedialog, ttk

import numpy as np
from matplotlib.lines import Line2D

import crystal as C
import epm
import tb as TB
from kp_step1 import nice
from ui_widgets import (solver_chip_spec, LEVEL_CHIP, LEVEL_TEXT, MODEL_LABEL, MODEL_STYLE, PAL, Banner, RowEditor, Section,
                        SliderEntry, Tile, band_color, chip, clean_number, fresh, level_chip, tip, to_float)

CB_DATA = C.load_json("epm_cohen_bergstresser_1966.json")
VOGL_DATA = C.load_json("tb_vogl_1983.json")

SOLVERS = ("epm", "tb", "nfe", "free")
SOLVER_NAMES = {"epm": "Pseudopotenziale (onde piane)", "tb": "Tight-binding", "nfe": "Elettrone quasi libero",
                "free": "Elettrone libero"}
SOLVER_DESC = {
    "epm": "H = ħ²|k+G|²/2m + V(G) su onde piane. Livello A con i form factor di Cohen–Bergstresser (1966), "
           "B con il potenziale empty-core per atomo.",
    "tb": "Orbitali atomici s, p (e s*) con integrali di salto di Slater–Koster. Livello A con Vogl (1983), "
          "B con i coefficienti universali di Harrison e le energie atomiche del NIST.",
    "nfe": "Un solo coefficiente V0 sulla prima stella di G (per il fattore di struttura): "
           "mostra come si aprono le gap ai bordi della zona.",
    "free": "E = ħ²|k+G|²/2m ripiegato nella zona di Brillouin (reticolo vuoto): solo la geometria.",
}
LEVEL_LONG = {
    "A": "parametri fittati su dati sperimentali per quel materiale: gap e masse confrontabili con gli esperimenti.",
    "B": "modello generico per atomo, senza fit sul materiale: forma delle bande plausibile, numeri indicativi.",
    "C": "elettrone libero o quasi libero: serve a capire ripiegamento e gap ai bordi di zona, non per i numeri.",
}
NONE_CMP = "Nessuno"


def _num(s):
    s = clean_number(s)
    if s == "":
        return ""
    try:
        return f"{float(s):g}"
    except ValueError:
        raise ValueError(f"Valore non numerico: '{s}'. Usa cifre, il punto o la virgola e il segno meno.")


def compare_text(label, ec, edges):
    """Riquadro «Confronto» del passo 2: mai una gap negativa (con gap <= 0 si scrive «nessuna (metallo)»)."""
    if not ec:
        return label, "gap non definita"
    if ec["gap"] <= epm.GAP_MIN:
        return "nessuna (metallo)", label
    if edges and edges["gap"] > epm.GAP_MIN:
        return f"gap {ec['gap']:.3f} eV", f"{label} ({ec['gap'] - edges['gap']:+.3f} eV)"
    return f"gap {ec['gap']:.3f} eV", label


class Step2Mixin:
    # ================================================================== costruzione
    def _build_step2(self):
        side = self.sides[1].inner
        s = Section(side, "Livelli di affidabilità",
                    tooltip="Il livello dice quanto ci si può fidare dei numeri, non quanto è complicato il modello.")
        s.pack(fill="x")
        for lv in "ABC":
            r = ttk.Frame(s.body)
            r.pack(fill="x", pady=2)
            level_chip(r, lv).pack(side="left", anchor="n", pady=2)
            ttk.Label(r, text=f"{LEVEL_TEXT[lv].split(':')[0]}: {LEVEL_LONG[lv]}", wraplength=245,
                      justify="left").pack(side="left", padx=(8, 0))

        s = Section(side, "Modello per le bande")
        s.pack(fill="x")
        self.solver = tk.StringVar(value="epm")
        self.solver_rows = {}
        for key in SOLVERS:
            f = ttk.Frame(s.body)
            f.pack(fill="x", pady=(4, 2))
            top = ttk.Frame(f)
            top.pack(fill="x")
            rb = ttk.Radiobutton(top, text=SOLVER_NAMES[key], value=key, variable=self.solver)
            rb.pack(side="left")
            ch = chip(top, "–", LEVEL_CHIP["C"])
            ch.pack(side="left", padx=6)
            ttk.Label(f, text=SOLVER_DESC[key], style="Hint.TLabel", wraplength=270,
                      justify="left").pack(anchor="w", padx=(26, 0))
            why = ttk.Label(f, style="Warn.TLabel", wraplength=270, justify="left")
            self.solver_rows[key] = (rb, ch, why)
        self.solver.trace_add("write", lambda *a: self._solver_changed())
        tip(ttk.Button(s.body, text="Calcola le bande", style="Accent.TButton", command=self.compute_bands),
            "Calcolo in background: la finestra resta utilizzabile.").pack(fill="x", pady=(8, 2))

        self.sec_par = Section(side, "Parametri del modello")
        self.sec_par.pack(fill="x")
        b = self.sec_par.body
        self.par_title = ttk.Label(b, style="H3.TLabel", wraplength=280)
        self.par_title.pack(anchor="w")
        self.pf = {}
        f = self.pf["epmA"] = ttk.Frame(b)
        self.epm_info = ttk.Label(f, wraplength=280, justify="left")
        self.epm_info.pack(anchor="w")
        f = self.pf["epmB"] = ttk.Frame(b)
        ttk.Label(f, text="Potenziale empty-core di Ashcroft per ogni elemento: Z = elettroni di valenza, "
                          "r_c = raggio del core. r_c va preso da una fonte (tabelle di Ashcroft o Harrison): "
                          "l'app non lo inventa.", style="Hint.TLabel", wraplength=280, justify="left").pack(anchor="w")
        self.ec_table = RowEditor(f, [("el", "Elem."), ("Z", "valenza Z"), ("rc", "r_c [Å]")], [60, 90, 90],
                                  ["", "", ""], height=3, validators={1: _num, 2: _num}, fixed_rows=True,
                                  on_error=lambda m: self.status("⚠ " + m))
        self.ec_table.pack(fill="x", pady=(4, 0))
        f = self.pf["tbA"] = ttk.Frame(b)
        self.tb_info = ttk.Label(f, wraplength=280, justify="left")
        self.tb_info.pack(anchor="w")
        f = self.pf["tbB"] = ttk.Frame(b)
        ttk.Label(f, text="Energie atomiche ε_s, ε_p (autovalori LDA del NIST, SRD 141), usate con i coefficienti "
                          "universali di Harrison (1989). Celle vuote = orbitale non occupato nell'atomo: "
                          "vanno inserite a mano da una fonte.", style="Hint.TLabel", wraplength=280,
                  justify="left").pack(anchor="w")
        self.tb_table = RowEditor(f, [("el", "Elem."), ("es", "ε_s [eV]"), ("ep", "ε_p [eV]")], [60, 90, 90],
                                  ["", "", ""], height=3, validators={1: _num, 2: _num}, fixed_rows=True,
                                  on_error=lambda m: self.status("⚠ " + m))
        self.tb_table.pack(fill="x", pady=(4, 0))
        f = self.pf["nfe"] = ttk.Frame(b)
        self.s_V0 = SliderEntry(f, "V0 [eV]", -5, 5, -1.0, "{:.2f}", None,
                                "Ampiezza di V(G) sulla prima stella di G (moltiplicata per il fattore di struttura). "
                                "Con V0 = 0 ritrovi l'elettrone libero; la gap ai bordi di zona vale circa 2|V0|.")
        self.s_V0.pack(fill="x", pady=2)
        f = self.pf["pw"] = ttk.Frame(b)
        self.s_ecut = SliderEntry(f, "E_cut onde piane [eV]", 20, 400, 140, "{:.0f}", None,
                                  "Energia cinetica massima ħ²|k+G|²/2m0 delle onde piane. Più alta = più preciso "
                                  "e più lento.")
        self.s_ecut.pack(fill="x", pady=2)
        r = ttk.Frame(f)
        r.pack(fill="x", pady=2)
        tip(ttk.Button(r, text="Verifica la convergenza", command=self.check_convergence),
            "Ricalcola nei punti del percorso con E_cut × 1.5 e riporta la variazione massima.").pack(side="left")
        self.conv_lbl = ttk.Label(f, style="Hint.TLabel", wraplength=280, justify="left")
        self.conv_lbl.pack(anchor="w")
        f = self.pf["nb"] = ttk.Frame(b)
        self.s_nb = SliderEntry(f, "Numero di bande", 4, 40, 12, "{:.0f}", None, "Quante bande disegnare.")
        self.s_nb.pack(fill="x", pady=2)

        s = Section(side, "Confronta con un altro modello")
        s.pack(fill="x")
        ttk.Label(s.body, text="Sovrappone un secondo modello sullo stesso cristallo (linee tratteggiate). Dove le "
                               "curve coincidono i due modelli sono d'accordo; dove si separano almeno uno dei due è "
                               "fuori dal suo campo di validità. Ogni modello ha lo zero sulla propria cima della "
                               "valenza.", style="Hint.TLabel", wraplength=280, justify="left").pack(anchor="w")
        self.compare = tk.StringVar(value=NONE_CMP)
        self.cb_compare = ttk.Combobox(s.body, textvariable=self.compare, state="readonly")
        self.cb_compare.pack(fill="x", pady=(4, 0))
        self.cb_compare.bind("<<ComboboxSelected>>", lambda e: self.compute_bands() if self.bands else None)

        s = Section(side, "Esporta", opened=False)
        s.pack(fill="x")
        r = ttk.Frame(s.body)
        r.pack(fill="x")
        for txt, fmt in (("PNG", "png"), ("SVG", "svg")):
            tip(ttk.Button(r, text=txt, command=lambda f=fmt: self.export_fig(self.fig_bands, f)),
                f"Salva il grafico in {txt}.").pack(side="left", padx=(0, 4))
        tip(ttk.Button(r, text="CSV", command=self.export_csv),
            "Salva le bande: coordinata lungo il percorso, k cartesiano (1/Å), energie (eV).").pack(side="left")

        main = self.mains[1]
        Banner(main, "Passo 2 — Scegli un modello e calcola le bande lungo il percorso della zona di Brillouin. "
                     "Il riquadro colorato accanto al modello è il suo livello di affidabilità. "
                     "Clic sul grafico = scegli il punto k0 per lo sviluppo k·p del passo 3.").pack(fill="x", pady=(0, 6))
        tiles = ttk.Frame(main)
        tiles.pack(fill="x")
        self.t_gap = Tile(tiles, "Gap", tooltip="Fondo della conduzione − cima della valenza.")
        self.t_kind = Tile(tiles, "Tipo di gap", tooltip="Diretta se cima e fondo sono nello stesso punto k.")
        self.t_vbm = Tile(tiles, "Cima della valenza")
        self.t_cbm = Tile(tiles, "Fondo della conduzione")
        self.t_model = Tile(tiles, "Modello")
        self.t_cmp = Tile(tiles, "Confronto", "—", "nessun secondo modello")
        for t in (self.t_gap, self.t_kind, self.t_vbm, self.t_cbm, self.t_model, self.t_cmp):
            t.pack(side="left", fill="both", expand=True, padx=3)
        bottom = ttk.Frame(main)
        bottom.pack(side="bottom", fill="x")
        self.btn_go3 = tip(ttk.Button(bottom, text="Sviluppo k·p in un punto  →", style="Accent.TButton",
                                      command=lambda: self.show_step(2)),
                           "Passo 3: masse efficaci e confronto k·p / bande complete attorno a un punto k0.")
        self.btn_go3.pack(side="right", pady=(6, 0))
        self.bands_info = ttk.Label(bottom, style="Hint.TLabel", justify="left", wraplength=780)
        self.bands_info.pack(side="left", fill="x", expand=True, pady=(4, 0))
        self.fig_bands, self.cv_bands = self._figure(main, (9, 5.0))
        self.cv_bands.mpl_connect("button_press_event", self._bands_click)

    # ================================================================== parametri
    def _reset_solver_params(self):
        m = self.material
        data = (m or {}).get("data", {})
        if "epm" in data:
            ff = CB_DATA["materials"][data["epm"]]
            self.epm_info.config(text=(
                f"Form factor di Cohen–Bergstresser (1966) per {data['epm']}, verificati sulla tabella originale:\n"
                f"V_S(G²=3, 8, 11) = {ff['VS']['3']:+.2f}, {ff['VS']['8']:+.2f}, {ff['VS']['11']:+.2f} Ry\n"
                f"V_A(G²=3, 4, 11) = {ff['VA']['3']:+.2f}, {ff['VA']['4']:+.2f}, {ff['VA']['11']:+.2f} Ry"
                + (f"\n{ff['note']}" if "note" in ff else "") + "\nNiente da compilare."))
        self.ec_table.set_rows([[el, "" if C.valence_electrons(el) is None else C.valence_electrons(el), ""]
                                for el in self._elements()])
        if "tb" in data:
            self.tb_info.config(text=f"Parametri sp3s* di Vogl, Hjalmarson e Dow (1983) per {data['tb']}, "
                                     "verificati sulle tabelle originali. Niente da compilare.")
        nist = C.nist_levels()
        rows = []
        for el in self._elements():
            n = nist.get(el, {})
            es, ep = n.get("eps_s_eV"), n.get("eps_p_eV")
            rows.append([el, "" if es is None else f"{es:.3f}", "" if ep is None else f"{ep:.3f}"])
        self.tb_table.set_rows(rows)

    def _elements(self):
        if not self.crystal:
            return []
        return sorted(set(self.crystal.species), key=lambda s: C.Z_OF[s])

    def _update_solver_choices(self):
        sv = self.card["solvers"]
        for key, (rb, ch, why) in self.solver_rows.items():
            ok = sv[key]["ok"] or key == "tb"         # TB di livello B: attivo, i valori mancanti si inseriscono
            rb.state(["!disabled"] if ok else ["disabled"])
            if sv[key]["ok"]:
                lab, colr = solver_chip_spec(sv[key])        # verde A, oppure arancione «A · da verificare»
            else:
                lab, colr = sv[key]["level"], LEVEL_CHIP.get(sv[key]["level"], LEVEL_CHIP["C"])
            ch.configure(text=f"livello {lab}", bg=colr)
            ch.tooltip.text = sv[key]["why"]
            if not sv[key]["ok"] or sv[key].get("unverified"):
                why.configure(text=sv[key]["why"] if "⚠" in sv[key]["why"] else "⚠ " + sv[key]["why"])
                why.pack(anchor="w", padx=(26, 0))
            else:
                why.pack_forget()
        default = self.card["default_solver"]
        self.compare.set(NONE_CMP)
        self.solver.set(default if default in self.solver_rows else "epm")
        self._solver_changed()

    def _solver_changed(self):
        if not self.card:
            return
        key = self.solver.get()
        sv = self.card["solvers"][key]
        lvl = sv["level"]
        self.set_level(lvl)
        for f in self.pf.values():
            f.pack_forget()
        show = {"epm": ["epmA" if lvl == "A" else "epmB", "pw"], "tb": ["tbA" if lvl == "A" else "tbB"],
                "nfe": ["nfe", "pw"], "free": ["pw"]}[key] + ["nb"]
        for k in show:
            self.pf[k].pack(fill="x", pady=(4, 0))
        self.par_title.configure(text=f"{SOLVER_NAMES[key]} — livello {lvl}")
        if key == "epm" and lvl == "A":
            a = (4 * self.std["primitive"].volume)**(1 / 3)
            self.s_ecut.set(round(21 * epm.C0A * (2 * np.pi / a)**2))
        elif key in ("epm", "nfe", "free"):
            # celle grandi (CIF con decine di atomi): E_cut predefinito tale da avere ~400 onde piane
            self.s_ecut.set(round(min(140.0, epm.ecut_for_npw(self.std["primitive"], 400))))
        n_val = self.card.get("n_valence_primitive")
        self.s_nb.set(max(8, (n_val or 8) // 2 + 6))
        self.conv_lbl.configure(text="")
        opts = [NONE_CMP] + [f"{SOLVER_NAMES[k]} (livello {self.card['solvers'][k]['level']})" for k in SOLVERS
                             if k != key and self.card["solvers"][k]["ok"]]
        self.cb_compare.configure(values=opts)
        if self.compare.get() not in opts:
            self.compare.set(NONE_CMP)

    def _compare_key(self):
        v = self.compare.get()
        for k, n in SOLVER_NAMES.items():
            if v.startswith(n):
                return k
        return None

    def _gather(self):
        """Legge i parametri dai widget (nel thread della GUI, prima di avviare un calcolo)."""
        ec = {r[0]: (str(r[1]).strip(), str(r[2]).strip()) for r in self.ec_table.rows()}
        tbv = {r[0]: (str(r[1]).strip(), str(r[2]).strip()) for r in self.tb_table.rows()}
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
                    raise ValueError(f"Pseudopotenziale empty-core: mancano Z o r_c per {el}. Compilali al passo 2, "
                                     "«Parametri del modello» (scegli il pseudopotenziale).")
                params[el] = (to_float(z), to_float(rc))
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
                    raise ValueError(f"Tight-binding: mancano ε_s o ε_p per {el}. Compilali al passo 2, "
                                     "«Parametri del modello» (scegli il tight-binding).")
                tv[el] = (to_float(es), to_float(ep))
            return TB.harrison_model(prim, tv, nel)
        pot = epm.NearlyFree(par["V0"]) if key == "nfe" else epm.Free()
        return epm.PlaneWaves(prim, pot, par["ecut"], card.get("n_valence_primitive"))

    # ================================================================== calcolo
    def compute_bands(self):
        if not self.card:
            return
        key = self.solver.get()
        cmp_key = self._compare_key()
        if cmp_key == key:
            cmp_key = None
        par = self._gather()
        nb = par["nb"]
        cr = self.crystal
        keys = [key] + ([cmp_key] if cmp_key else [])

        def job(progress):
            ks, xs, ticks, labels, std = C.kpath(cr)
            prim = std["primitive"]
            out = {}
            for i, k in enumerate(keys):
                model = self._build_model(k, prim, par)
                E = np.empty((len(ks), nb))
                for j, kk in enumerate(ks):
                    ev = np.linalg.eigvalsh(model.hamiltonian(kk))
                    n = min(nb, len(ev))
                    E[j, :n] = ev[:n]
                    E[j, n:] = np.nan
                    if j % 10 == 0:
                        progress((i + j / len(ks)) / len(keys))
                E = E[:, ~np.all(np.isnan(E), axis=0)]
                out[k] = (E, model, model.band_edges(E))
            return dict(ks=ks, x=xs, ticks=ticks, labels=labels, std=std, res=out, main=key)

        def done(res, dt):
            self.bands = res
            E, model, edges = res["res"][key]
            self.bands["edges"] = edges
            self.pw = model if key in ("epm", "nfe", "free") else None
            self.unlock(2, True)
            self.draw_bands()
            self.step5.on_bands()
            self.status(f"Bande calcolate con {SOLVER_NAMES[key]}.")

        self.worker.run(job, done, lambda e: self.error("Calcolo delle bande", e), "bande")

    def draw_bands(self):
        b = self.bands
        fig = fresh(self.fig_bands)
        ax = fig.add_subplot(111)
        key = b["main"]
        E, model, edges = b["res"][key]
        lo, hi = np.inf, -np.inf
        for k, (Ek, mk, ek) in b["res"].items():
            ref = ek["vbm"] if ek else 0.0               # ogni modello sulla propria cima della valenza
            nv = ek["n_valence_bands"] if ek else None
            main = k == key
            for i in range(Ek.shape[1]):
                ax.plot(b["x"], Ek[:, i] - ref, "-" if main else "--", color=band_color(i, nv),
                        lw=1.8 if main else 1.3, alpha=1 if main else 0.75, zorder=3 if main else 2)
            if main:
                lo, hi = np.nanmin(Ek[:, 0]) - ref, np.nanmax(Ek[:, -1]) - ref
        if edges and edges["gap"] > 0.02:
            ax.axhspan(0, edges["gap"], color=PAL["path"], alpha=0.07, lw=0)
            kv, kc = b["x"][edges["k_vbm"]], b["x"][edges["k_cbm"]]
            ax.annotate("", xy=(kc, edges["gap"]), xytext=(kv, 0),
                        arrowprops=dict(arrowstyle="->", color=PAL["path"], lw=1.4))
            ax.text(max(kc, kv), edges["gap"] / 2, f"  E_G = {edges['gap']:.2f} eV", color=PAL["path"],
                    fontsize=9, va="center")
        for t in b["ticks"]:
            ax.axvline(t, color=PAL["grid"], lw=0.8)
        ax.axhline(0, color=PAL["muted"], lw=0.7, ls=":")
        ax.set_xticks(b["ticks"])
        ax.set_xticklabels([nice(l) for l in b["labels"]])
        ax.set_xlim(b["x"][0], b["x"][-1])
        ax.set_ylim(lo - 0.5, hi + 0.5)
        ax.set_xlabel("Percorso nella zona di Brillouin")
        ax.set_ylabel("Energia [eV]" + ("   (0 = cima della valenza)" if edges else ""))
        lvl = self.card["solvers"][key]["level"]
        ax.set_title(f"{self.card['name']} — {MODEL_LABEL[key]} (livello {lvl})")
        h = [Line2D([], [], color=PAL["fg"], ls="-", lw=1.8, label=f"{MODEL_LABEL[key]}")]
        h += [Line2D([], [], color=PAL["fg"], ls="--", lw=1.3, label=f"{MODEL_LABEL[k]} (confronto)")
              for k in b["res"] if k != key]
        nv = edges["n_valence_bands"] if edges else None
        if nv:
            h += [Line2D([], [], color=band_color(nv - 1, nv), lw=2.5, label="valenza"),
                  Line2D([], [], color=band_color(nv, nv), lw=2.5, label="conduzione")]
        ax.legend(handles=h, fontsize=8.5, loc="upper right")
        fig.tight_layout()
        self.cv_bands.draw_idle()
        self._fill_band_tiles()

    def _fill_band_tiles(self):
        b = self.bands
        key = b["main"]
        E, model, edges = b["res"][key]
        lvl = self.card["solvers"][key]["level"]
        status = epm.edge_status(getattr(model, "n_electrons", None), edges)
        reason = epm.EDGE_REASON[status]
        if status == "gap":
            same = np.linalg.norm(b["ks"][edges["k_vbm"]] - b["ks"][edges["k_cbm"]]) < 1e-6
            self.t_gap.set(f"{edges['gap']:.3f} eV", "")
            self.t_kind.set("diretta" if same else "indiretta",
                            "cima e fondo nello stesso k" if same else "cima e fondo in k diversi")
            self.t_vbm.set(self._near_label(b["x"][edges["k_vbm"]]), f"banda {edges['n_valence_bands']}")
            self.t_cbm.set(self._near_label(b["x"][edges["k_cbm"]]), f"banda {edges['n_valence_bands'] + 1}")
        elif epm.is_metallic(status):
            self.t_gap.set("nessuna", reason)
            self.t_kind.set("metallo" if status == "odd" else "metallo / semimetallo", "in questo modello")
            for t in (self.t_vbm, self.t_cbm):
                t.set("—", "non definito in un metallo: c'è una banda parzialmente occupata (livello di Fermi)")
        else:
            for t in (self.t_gap, self.t_kind, self.t_vbm, self.t_cbm):
                t.set("—", reason)
        basis = f"{model.n_pw} onde piane, E_cut {model.ecut:.0f} eV" if hasattr(model, "n_pw") else \
            f"base di {model.hamiltonian(np.zeros(3)).shape[0]} orbitali"
        self.t_model.set(f"{MODEL_LABEL[key]} · {lvl}", basis)
        cmp = [k for k in b["res"] if k != key]
        if cmp:
            Ec, mc, ec = b["res"][cmp[0]]
            self.t_cmp.set(*compare_text(MODEL_LABEL[cmp[0]], ec, edges))
        else:
            self.t_cmp.set("—", "nessun secondo modello")
        notes = []
        if key == "epm" and lvl == "A":
            notes.append("Senza spin-orbita. Confronto con le tabelle di Cohen–Bergstresser (1966) verificato nei "
                         "test: scarto ≤ 0.15 eV.")
        if key == "tb" and lvl == "A":
            notes.append("Vogl 1983: alcuni livelli profondi in X differiscono dalla loro Tabella 2; tratto quasi piatto "
                         "lungo X–W per il modello a primi vicini.")
        if key == "tb" and lvl == "B":
            notes.append("Harrison + NIST LDA, base sp3 minima: solo qualitativo (es. nel Si il minimo della "
                         "conduzione cade in L invece che vicino a X: serve l'orbitale s* di Vogl).")
        if key in ("nfe", "free"):
            notes.append("Modello didattico: le energie assolute non sono confrontabili con un materiale reale.")
        notes.append("Clic sul grafico: sceglie k0 per il passo 3.")
        self.bands_info.config(text="  ".join(notes))

    def _near_label(self, x):
        b = self.bands
        ticks = np.array(b["ticks"])
        i = int(np.argmin(np.abs(ticks - x)))
        if abs(ticks[i] - x) < 1e-6:
            return f"in {nice(b['labels'][i])}"
        j = int(np.searchsorted(ticks, x))
        return f"tra {nice(b['labels'][j-1]).split('|')[-1]} e {nice(b['labels'][j]).split('|')[0]}"

    def _bands_click(self, event):
        if event.inaxes is None or event.button != 1 or not self.bands or self.cv_bands.toolbar.mode:
            return
        i = int(np.argmin(np.abs(self.bands["x"] - event.xdata)))
        self.k0_custom = self.bands["ks"][i]
        self.k0_name = "dal grafico"
        self.status(f"k0 = ({', '.join(f'{x:.3f}' for x in self.k0_custom)}) Å⁻¹ scelto dal grafico "
                    f"({self._near_label(self.bands['x'][i])}): vai al passo 3.")

    def check_convergence(self):
        if not self.card:
            return
        key = self.solver.get()
        if key == "tb":
            self.conv_lbl.configure(text="La convergenza in E_cut riguarda solo i modelli a onde piane: il "
                                         "tight-binding ha una base fissa di orbitali.")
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
            ok = "✔ convergenza buona" if dE < 0.05 else ("accettabile" if dE < 0.1 else "⚠ aumenta E_cut")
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
            for key, (E, _, ed) in b["res"].items():
                ref = f"cima della valenza a {ed['vbm']:.6f} eV" if ed else "zero del modello"
                w.writerow([f"# {MODEL_LABEL[key]} — {self.card['name']} — energie in eV assolute ({ref})"])
                w.writerow(["x_1/A", "kx_1/A", "ky_1/A", "kz_1/A"] + [f"E{i+1}" for i in range(E.shape[1])])
                for x, k, e in zip(b["x"], b["ks"], E):
                    w.writerow([f"{x:.6f}"] + [f"{v:.6f}" for v in k] + [f"{v:.6f}" for v in e])
        self.status(f"Bande salvate: {os.path.basename(path)}")
