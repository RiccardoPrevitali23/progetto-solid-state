"""
ui_widgets.py - Componenti Tkinter riutilizzabili per k.p Explorer:
tema chiaro/scuro (widget e grafici), riquadri, banner, editor di tabelle,
tooltip, slider con campo numerico, sezioni richiudibili, pannello scorrevole,
esecuzione di calcoli in un thread separato.
"""

from __future__ import annotations

import queue
import threading
import time
import tkinter as tk
from tkinter import ttk

# ---------------------------------------------------------------------------
# Colori e stili fissi in tutta l'app
# ---------------------------------------------------------------------------
BAND_COLORS = {"e": "#1f6fd1", "hh": "#e07b00", "lh": "#2a9d3a", "so": "#8e44ad"}
# bande numerate (pseudopotenziale, tight-binding): valenza in toni freddi, conduzione caldi
VALENCE_COLORS = ["#1f4e9c", "#2a7ab8", "#2f9c8f", "#3c8a3c", "#5b5ea6", "#6b7a8f", "#255c7a", "#3f6f4f"]
CONDUCTION_COLORS = ["#c0392b", "#d35400", "#b9770e", "#a93279", "#8e3a1e", "#c0582b", "#9c5f12", "#a04060"]
MODEL_STYLE = {"slide": "--", "kane": ":", "remote": "-",
               "epm": "-", "tb": "--", "nfe": ":", "free": "-.", "kp": "--"}
MODEL_LABEL = {"slide": "Slide (2° ordine)", "kane": "Kane 8×8 esatto", "remote": "Kane 8×8 + bande remote",
               "epm": "Pseudopotenziale", "tb": "Tight-binding", "nfe": "Elettrone quasi libero",
               "free": "Elettrone libero", "kp": "k·p"}
LEVEL_COLORS = {"A": ("#1e7d32", "#e3f2e5"), "B": ("#9a6a00", "#fff4d6"), "C": ("#5a5a5a", "#ececec"),
                "-": ("#8a1c1c", "#fbe3e3")}


def band_color(i, n_valence):
    """Colore fisso per la banda i (0 = la piu' bassa)."""
    if n_valence is None:
        return VALENCE_COLORS[i % len(VALENCE_COLORS)]
    if i < n_valence:
        return VALENCE_COLORS[(n_valence - 1 - i) % len(VALENCE_COLORS)]
    return CONDUCTION_COLORS[(i - n_valence) % len(CONDUCTION_COLORS)]


# ---------------------------------------------------------------------------
# Tema: palette per i widget Tk e stile unico per tutti i grafici matplotlib
# ---------------------------------------------------------------------------
PALETTES = {
    "light": dict(window="#fafafa", card="#ffffff", border="#dfe3e8", fg="#1f2328", muted="#6b7280",
                  grid="#e3e7ec", accent="#2563eb", accent_bg="#e8f0fe", warn_bg="#fff6e0", warn_fg="#8a5a00",
                  path="#d1495b", bz_face="#a9c8f5", bz_edge="#4f6f9f", point="#d1495b", star="#f5b301"),
    "dark": dict(window="#1c1c1c", card="#262626", border="#3a3a3a", fg="#e6e6e6", muted="#a0a7b1",
                 grid="#3b4047", accent="#6ea8fe", accent_bg="#1f2a3d", warn_bg="#3a2f17", warn_fg="#f2c46b",
                 path="#ff7b89", bz_face="#4d77b8", bz_edge="#9dbdf2", point="#ff7b89", star="#ffd24a"),
}
PAL = dict(PALETTES["light"])
LEVEL_CHIP = {"A": "#2e7d32", "B": "#b26a00", "C": "#5f6b7a", "-": "#b42318"}
LEVEL_TEXT = {"A": "Quantitativo: parametri sperimentali pubblicati",
              "B": "Qualitativo: modello generico per atomo",
              "C": "Didattico: elettrone libero o quasi libero",
              "-": "Non applicabile a questo cristallo"}
_THEMED = []        # (widget, ruolo) da ricolorare al cambio di tema
_TOOLBARS = []      # barre di matplotlib: le icone si ricolorano con lo sfondo


def mpl_style(theme):
    """Stile unico dei grafici, coerente col tema (tutti i colori dal rcParams)."""
    import matplotlib as mpl
    p = PALETTES[theme]
    mpl.rcParams.update({
        "figure.facecolor": p["window"], "savefig.facecolor": p["window"],
        "axes.facecolor": p["window"], "axes.edgecolor": p["muted"], "axes.labelcolor": p["fg"],
        "axes.titlecolor": p["fg"], "text.color": p["fg"], "xtick.color": p["muted"], "ytick.color": p["muted"],
        "xtick.labelcolor": p["fg"], "ytick.labelcolor": p["fg"], "grid.color": p["grid"],
        "legend.facecolor": p["card"], "legend.edgecolor": p["border"], "legend.labelcolor": p["fg"],
        "legend.framealpha": 0.95, "axes.spines.top": False, "axes.spines.right": False,
        "font.size": 10, "axes.titlesize": 11, "axes.labelsize": 10, "axes.titlepad": 8,
        "lines.linewidth": 1.8, "axes.grid": False,
    })


def set_theme(theme):
    PAL.clear()
    PAL.update(PALETTES[theme])
    mpl_style(theme)
    for w, role in list(_THEMED):
        try:
            _apply_role(w, role)
        except tk.TclError:          # widget distrutto
            _THEMED.remove((w, role))
    for tb in _TOOLBARS:
        _theme_toolbar(tb)
    restore_chips()


def make_toolbar(canvas, parent):
    """Barra di navigazione di matplotlib con colori e icone coerenti col tema."""
    from matplotlib.backends.backend_tkagg import NavigationToolbar2Tk
    tb = NavigationToolbar2Tk(canvas, parent)
    tb.update()
    _TOOLBARS.append(tb)
    _theme_toolbar(tb)
    return tb


def _theme_toolbar(tb):
    p = PAL
    try:
        tb.configure(background=p["window"])
        for w in tb.winfo_children():
            for opts in (dict(background=p["window"], foreground=p["fg"], activebackground=p["card"],
                              activeforeground=p["fg"], highlightbackground=p["window"]),
                         dict(background=p["window"])):
                try:
                    w.configure(**opts)
                    break
                except tk.TclError:
                    continue
        for b in getattr(tb, "_buttons", {}).values():   # API interna: matplotlib sceglie l'icona chiara o scura
            tb._set_image_for_button(b)
    except Exception:
        pass


def _apply_role(w, role):
    p = PAL
    if role == "card":
        w.configure(bg=p["card"], highlightbackground=p["border"], highlightcolor=p["border"])
    elif role == "card_label":
        w.configure(bg=p["card"], fg=p["muted"])
    elif role == "card_value":
        w.configure(bg=p["card"], fg=p["fg"])
    elif role == "banner":
        w.configure(bg=p["accent_bg"])
    elif role == "banner_text":
        w.configure(bg=p["accent_bg"], fg=p["fg"])
    elif role == "warn":
        w.configure(bg=p["warn_bg"])
    elif role == "warn_text":
        w.configure(bg=p["warn_bg"], fg=p["warn_fg"])
    elif role == "text":
        w.configure(bg=p["window"], fg=p["fg"])
    elif role == "muted":
        w.configure(bg=p["window"], fg=p["muted"])
    elif role == "card_plain":
        w.configure(bg=p["card"])
    elif role == "listbox":
        w.configure(bg=p["card"], fg=p["fg"], selectbackground=p["accent"], highlightbackground=p["border"])


def themed(w, role):
    if len(_THEMED) > 400 and len(_THEMED) % 200 == 0:
        _prune_themed()
    _THEMED.append((w, role))
    _apply_role(w, role)
    return w


def _prune_themed():
    """Toglie dalla lista i widget distrutti (riquadri ricreati a ogni cambio di materiale):
    senza questo la lista cresce di continuo durante l'uso."""
    alive = []
    for w, role in _THEMED:
        try:
            if w.winfo_exists():
                alive.append((w, role))
        except tk.TclError:
            pass
    _THEMED[:] = alive


_MINUS = str.maketrans({"\u2212": "-", "\u2013": "-", "\u2014": "-", "\u2012": "-", "\u00a0": None,
                        " ": None, ",": "."})


def clean_number(s):
    """Testo numerico normalizzato: virgola decimale, meno tipografici (−, –, —) e spazi."""
    return str(s).strip().translate(_MINUS)


def to_float(s):
    """float() tollerante: accetta '−3,38' copiato da un documento."""
    return float(clean_number(s))


def fresh(fig):
    """Svuota la figura e ne riallinea lo sfondo al tema (gli assi nuovi prendono lo stile dal rcParams)."""
    fig.clear()
    fig.set_facecolor(PAL["window"])
    return fig


_CHIPS = []   # etichette colorate: sul Mac tk_setPalette (chiamato da sv-ttk) ne cancella il colore


class Chip(tk.Label):
    """tk.Label che ricorda il proprio colore di sfondo, per poterlo riapplicare dopo il cambio tema."""

    def configure(self, cnf=None, **kw):
        for k in ("bg", "background"):
            if k in kw:
                self._chip_bg = kw[k]
        return super().configure(cnf, **kw)

    config = configure


def chip(parent, text, color, tooltip=None):
    """Etichetta colorata (livello di affidabilita', stato del database)."""
    lab = Chip(parent, text=text, bg=color, fg="white", padx=7, pady=1, font=("TkDefaultFont", 9, "bold"))
    lab._chip_bg = color
    lab.tooltip = ToolTip(lab, tooltip or "")
    _CHIPS.append(lab)
    return lab


def restore_chips():
    """Rimette il colore a tutte le etichette ancora esistenti (e toglie dalla lista quelle distrutte)."""
    alive = []
    for c in _CHIPS:
        try:
            if c.winfo_exists():
                tk.Label.configure(c, bg=c._chip_bg, fg="white")
                alive.append(c)
        except tk.TclError:
            pass
    _CHIPS[:] = alive


UNVERIFIED_COLOR = "#b26a00"      # arancione: parametri pubblicati ma non ricontrollati


def solver_chip_spec(sv):
    """Testo e colore dell'etichetta di un modello (passi 1 e 2). Un modello con parametri da
    verificare ha l'etichetta arancione «A · da verificare», non quella verde del livello A."""
    if not sv["ok"]:
        return "✖", "#9aa1ab"
    if sv.get("unverified"):
        return f"{sv['level']} · da verificare", UNVERIFIED_COLOR
    return sv["level"], LEVEL_CHIP.get(sv["level"], LEVEL_CHIP["C"])


def level_chip(parent, level, prefix=""):
    return chip(parent, f"{prefix}{level}", LEVEL_CHIP.get(level, LEVEL_CHIP["C"]), LEVEL_TEXT.get(level))


class Card(tk.Frame):
    """Riquadro con bordo sottile (sfondo leggermente diverso dalla finestra)."""

    def __init__(self, master, padding=10, **kw):
        super().__init__(master, highlightthickness=1, bd=0, padx=padding, pady=padding, **kw)
        themed(self, "card")

    def label(self, text, role="card_value", font=None, **grid):
        lab = tk.Label(self, text=text, anchor="w", justify="left", font=font or ("TkDefaultFont", 10))
        themed(lab, role)
        return lab


class Tile(tk.Frame):
    """Riquadro 'etichetta piccola / valore grande / nota'."""

    def __init__(self, master, label, value="—", hint="", width=None, tooltip=None, size=13):
        super().__init__(master, highlightthickness=1, bd=0, padx=10, pady=7)
        themed(self, "card")
        self.l = themed(tk.Label(self, text=label, anchor="w", font=("TkDefaultFont", 9)), "card_label")
        self.v = themed(tk.Label(self, text=value, anchor="w", justify="left", font=("TkDefaultFont", size, "bold"),
                                 wraplength=width or 220), "card_value")
        self.h = themed(tk.Label(self, text=hint, anchor="w", justify="left", font=("TkDefaultFont", 9),
                                 wraplength=width or 200), "card_label")
        self.l.pack(fill="x")
        self.v.pack(fill="x")
        if hint:
            self.h.pack(fill="x")
        if tooltip:
            for w in (self, self.l, self.v):
                ToolTip(w, tooltip)

    def set(self, value, hint=None):
        self.v.configure(text=value)
        if hint is not None:
            self.h.configure(text=hint)
            if hint and not self.h.winfo_ismapped():
                self.h.pack(fill="x")
            elif not hint and self.h.winfo_ismapped():
                self.h.pack_forget()


class Banner(tk.Frame):
    """Striscia di guida in cima a un passo: cosa si fa qui e cosa fare dopo."""

    def __init__(self, master, text="", kind="banner"):
        super().__init__(master, padx=10, pady=6)
        self.kind = kind
        themed(self, kind)
        self.icon = themed(tk.Label(self, text="ⓘ" if kind == "banner" else "⚠", font=("TkDefaultFont", 13)),
                           kind + "_text")
        self.icon.pack(side="left", padx=(0, 8))
        self.txt = themed(tk.Label(self, text=text, anchor="w", justify="left", font=("TkDefaultFont", 10),
                                   wraplength=900), kind + "_text")
        self.txt.pack(side="left", fill="x", expand=True)
        close = themed(tk.Label(self, text="✕", cursor="hand2", font=("TkDefaultFont", 10)), kind + "_text")
        close.pack(side="right")
        close.bind("<Button-1>", lambda e: self.pack_forget())

    def set(self, text):
        self.txt.configure(text=text)


class RowEditor(ttk.Frame):
    """Tabella modificabile con comandi espliciti: seleziona una riga per caricarla nei campi,
    'Aggiungi' / 'Aggiorna riga' / 'Elimina' / 'Svuota'; tasto Canc per eliminare."""

    def __init__(self, master, columns, widths, defaults, height=5, on_change=None, validators=None,
                 fixed_rows=False, on_error=None):
        super().__init__(master)
        self.columns = columns
        self.on_change = on_change
        self.validators = validators or {}
        self.fixed_rows = fixed_rows
        self.on_error = on_error
        self.tree = ttk.Treeview(self, columns=[c for c, _ in columns], show="headings", height=height,
                                 selectmode="extended")
        for (c, title), w in zip(columns, widths):
            self.tree.heading(c, text=title)
            self.tree.column(c, width=w, anchor="center")
        self.tree.pack(fill="x")
        row = ttk.Frame(self)
        row.pack(fill="x", pady=(4, 0))
        self.vars = []
        for (c, title), w, d in zip(columns, widths, defaults):
            v = tk.StringVar(value=d)
            e = ttk.Entry(row, textvariable=v, width=max(4, w // 12), justify="center")
            e.pack(side="left", padx=1, fill="x", expand=True)
            e.bind("<Return>", lambda ev: self.update_row() if self.fixed_rows else self.add())
            if fixed_rows and not self.vars:
                e.state(["readonly"])          # l'elemento di una riga fissa non si cambia
            self.vars.append(v)
        btns = ttk.Frame(self)
        btns.pack(fill="x", pady=(4, 0))
        if not fixed_rows:
            tip(ttk.Button(btns, text="＋ Aggiungi", command=self.add),
                "Aggiunge una riga con i valori dei campi (anche con Invio).").pack(side="left")
        self.b_upd = tip(ttk.Button(btns, text="✎ Aggiorna riga", command=self.update_row),
                         "Sostituisce la riga selezionata con i valori dei campi.")
        self.b_upd.pack(side="left", padx=3)
        if not fixed_rows:
            tip(ttk.Button(btns, text="🗑 Elimina", command=self.delete),
                "Elimina le righe selezionate (anche con il tasto Canc).").pack(side="left")
            tip(ttk.Button(btns, text="Svuota", command=self.clear), "Elimina tutte le righe.").pack(side="right")
        self.msg = ttk.Label(self, style="Warn.TLabel", wraplength=280, justify="left")
        self.tree.bind("<<TreeviewSelect>>", self._load_selected)
        if not fixed_rows:
            self.tree.bind("<Delete>", lambda e: self.delete())
            self.tree.bind("<BackSpace>", lambda e: self.delete())

    def _values(self):
        vals = [v.get().strip() for v in self.vars]
        for i, f in self.validators.items():
            vals[i] = f(vals[i])           # solleva ValueError con messaggio chiaro
        return vals

    def _show_msg(self, text):
        self.msg.configure(text=text)
        if text:
            self.msg.pack(fill="x", pady=(4, 0))
        else:
            self.msg.pack_forget()

    def _safe_values(self):
        try:
            vals = self._values()
        except ValueError as e:
            self._show_msg("⚠ " + str(e))
            if self.on_error:
                self.on_error(str(e))
            return None
        self._show_msg("")
        return vals

    def _changed(self):
        if self.on_change:
            self.on_change()

    def add(self):
        vals = self._safe_values()
        if vals is not None:
            self.tree.insert("", "end", values=vals)
            self._changed()

    def update_row(self):
        sel = self.tree.selection()
        if not sel:
            self._show_msg("⚠ Seleziona prima la riga da aggiornare (clic sulla riga nella tabella).")
            return
        vals = self._safe_values()
        if vals is not None:
            self.tree.item(sel[0], values=vals)
            self._changed()

    def delete(self):
        for i in self.tree.selection():
            self.tree.delete(i)
        self._changed()

    def clear(self):
        self.tree.delete(*self.tree.get_children())
        self._changed()

    def _load_selected(self, _=None):
        sel = self.tree.selection()
        if sel:
            for v, x in zip(self.vars, self.tree.item(sel[0], "values")):
                v.set(x)

    def rows(self):
        return [list(self.tree.item(i, "values")) for i in self.tree.get_children()]

    def set_rows(self, rows):
        self.tree.delete(*self.tree.get_children())
        for r in rows:
            self.tree.insert("", "end", values=list(r))


# ---------------------------------------------------------------------------
# Tooltip
# ---------------------------------------------------------------------------
class ToolTip:
    """Spiegazione che compare passando il mouse. Non resta mai orfana:
    - un solo timer per volta (un nuovo <Enter> annulla quello vecchio);
    - prima di comparire controlla che il mouse sia ancora sul widget e che il widget sia visibile;
    - mentre e' aperta controlla ogni 200 ms che il mouse non se ne sia andato (al cambio di passo o
      di scheda il widget sparisce senza ricevere <Leave>);
    - ToolTip.hide_all() chiude tutte quelle aperte (usata al cambio di passo e di scheda)."""

    _open = set()

    def __init__(self, widget, text, delay=450):
        self.widget, self.text, self.delay = widget, text, delay
        self.tip = None
        self._after = None
        self._poll = None
        widget.bind("<Enter>", self._schedule, add="+")
        widget.bind("<Leave>", self._hide, add="+")
        widget.bind("<ButtonPress>", self._hide, add="+")
        widget.bind("<Unmap>", self._hide, add="+")
        widget.bind("<Destroy>", self._hide, add="+")

    def _schedule(self, _=None):
        self._cancel()
        self._after = self.widget.after(self.delay, self._show)

    def _cancel(self):
        for attr in ("_after", "_poll"):
            aid = getattr(self, attr)
            if aid:
                try:
                    self.widget.after_cancel(aid)
                except tk.TclError:
                    pass
                setattr(self, attr, None)

    def _pointer_inside(self):
        try:
            if not self.widget.winfo_viewable():
                return False
            px, py = self.widget.winfo_pointerxy()
            x0, y0 = self.widget.winfo_rootx(), self.widget.winfo_rooty()
            return x0 <= px < x0 + self.widget.winfo_width() and y0 <= py < y0 + self.widget.winfo_height()
        except tk.TclError:
            return False

    def _show(self):
        self._after = None
        if self.tip or not self.text or not self._pointer_inside():
            return
        ToolTip.hide_all()                       # al massimo una spiegazione aperta
        x = self.widget.winfo_rootx() + 16
        y = self.widget.winfo_rooty() + self.widget.winfo_height() + 4
        self.tip = tw = tk.Toplevel(self.widget)
        tw.wm_overrideredirect(True)
        tw.wm_geometry(f"+{x}+{y}")
        tk.Label(tw, text=self.text, justify="left", background="#fffbe6", foreground="#222",
                 relief="solid", borderwidth=1, wraplength=380, padx=6, pady=4,
                 font=("TkDefaultFont", 9)).pack()
        ToolTip._open.add(self)
        self._poll = self.widget.after(200, self._check)

    def _check(self):
        self._poll = None
        if not self.tip:
            return
        if self._pointer_inside():
            self._poll = self.widget.after(200, self._check)
        else:
            self._hide()

    def _hide(self, _=None):
        self._cancel()
        if self.tip:
            try:
                self.tip.destroy()
            except tk.TclError:
                pass
            self.tip = None
        ToolTip._open.discard(self)

    @classmethod
    def hide_all(cls):
        for t in list(cls._open):
            t._hide()


def tip(widget, text):
    ToolTip(widget, text)
    return widget


# ---------------------------------------------------------------------------
# Slider + campo numerico modificabile
# ---------------------------------------------------------------------------
class SliderEntry(ttk.Frame):
    def __init__(self, master, label, frm, to, init, fmt="{:.3f}", command=None, tooltip=None):
        super().__init__(master)
        self.fmt, self.frm, self.to, self.command = fmt, frm, to, command
        self.var = tk.DoubleVar(value=init)
        self.txt = tk.StringVar(value=fmt.format(init))
        lab = ttk.Label(self, text=label)
        lab.grid(row=0, column=0, sticky="w")
        self.entry = ttk.Entry(self, textvariable=self.txt, width=9, justify="right")
        self.entry.grid(row=0, column=1, sticky="e")
        self.scale = ttk.Scale(self, from_=frm, to=to, variable=self.var, command=self._from_scale)
        self.scale.grid(row=1, column=0, columnspan=2, sticky="ew", pady=(1, 0))
        self.columnconfigure(0, weight=1)
        self.entry.bind("<Return>", self._from_entry)
        self.entry.bind("<FocusOut>", self._from_entry)
        if tooltip:
            for w in (lab, self.entry, self.scale):
                ToolTip(w, tooltip)

    def _from_scale(self, _=None):
        self.txt.set(self.fmt.format(self.var.get()))
        if self.command:
            self.command()

    def _from_entry(self, _=None):
        try:
            v = to_float(self.txt.get())
        except ValueError:
            self.txt.set(self.fmt.format(self.var.get()))
            return
        if v < self.frm or v > self.to:              # allarga l'intervallo invece di rifiutare
            self.frm, self.to = min(self.frm, v), max(self.to, v)
            self.scale.configure(from_=self.frm, to=self.to)
        self.var.set(v)
        self.txt.set(self.fmt.format(v))
        if self.command:
            self.command()

    def get(self):
        return self.var.get()

    def set(self, v, quiet=True):
        if v < self.frm or v > self.to:
            self.frm, self.to = min(self.frm, v), max(self.to, v)
            self.scale.configure(from_=self.frm, to=self.to)
        self.var.set(v)
        self.txt.set(self.fmt.format(v))
        if not quiet and self.command:
            self.command()

    def enable(self, on=True):
        st = "normal" if on else "disabled"
        self.entry.configure(state=st)
        self.scale.state(["!disabled"] if on else ["disabled"])


# ---------------------------------------------------------------------------
# Sezione richiudibile
# ---------------------------------------------------------------------------
class Section(ttk.Frame):
    def __init__(self, master, title, opened=True, tooltip=None):
        super().__init__(master, padding=(0, 2))
        self.opened = opened
        self.head = ttk.Button(self, text=self._title(title), style="Section.TButton", command=self.toggle)
        self.head.pack(fill="x")
        self._t = title
        self.body = ttk.Frame(self, padding=(6, 4, 4, 6))
        if opened:
            self.body.pack(fill="x")
        if tooltip:
            ToolTip(self.head, tooltip)

    def _title(self, t):
        return ("▾  " if self.opened else "▸  ") + t

    def toggle(self):
        self.opened = not self.opened
        if self.opened:
            self.body.pack(fill="x")
        else:
            self.body.pack_forget()
        self.head.configure(text=self._title(self._t))


# ---------------------------------------------------------------------------
# Pannello verticale scorrevole
# ---------------------------------------------------------------------------
class ScrollFrame(ttk.Frame):
    def __init__(self, master, width=300):
        super().__init__(master)
        self.canvas = tk.Canvas(self, width=width, highlightthickness=0, borderwidth=0)
        self.sb = ttk.Scrollbar(self, orient="vertical", command=self.canvas.yview)
        self.inner = ttk.Frame(self.canvas, padding=(6, 4))
        self.inner.bind("<Configure>", lambda e: self.canvas.configure(scrollregion=self.canvas.bbox("all")))
        self._win = self.canvas.create_window((0, 0), window=self.inner, anchor="nw")
        self.canvas.bind("<Configure>", lambda e: self.canvas.itemconfigure(self._win, width=e.width))
        self.canvas.configure(yscrollcommand=self.sb.set)
        self.canvas.pack(side="left", fill="both", expand=True)
        self.sb.pack(side="right", fill="y")
        for w in (self.canvas, self.inner):
            w.bind("<Enter>", lambda e: self._bind_wheel(True))
            w.bind("<Leave>", lambda e: self._bind_wheel(False))

    def _bind_wheel(self, on):
        if on:
            self.canvas.bind_all("<MouseWheel>", self._wheel)
            self.canvas.bind_all("<Button-4>", lambda e: self.canvas.yview_scroll(-2, "units"))
            self.canvas.bind_all("<Button-5>", lambda e: self.canvas.yview_scroll(2, "units"))
        else:
            self.canvas.unbind_all("<MouseWheel>")
            self.canvas.unbind_all("<Button-4>")
            self.canvas.unbind_all("<Button-5>")

    def _wheel(self, e):
        d = e.delta
        step = -1 if d > 0 else 1
        if abs(d) >= 120:
            step *= abs(d) // 120
        self.canvas.yview_scroll(int(step), "units")


# ---------------------------------------------------------------------------
# Calcoli in background
# ---------------------------------------------------------------------------
class Worker:
    """Esegue una funzione in un thread e consegna il risultato nel thread della GUI.
    Solo un calcolo alla volta: uno nuovo annulla la consegna del precedente."""

    def __init__(self, root, on_busy=None, on_progress=None):
        self.root = root
        self.on_busy = on_busy
        self.on_progress = on_progress
        self.q = queue.Queue()
        self.job = 0
        root.after(50, self._poll)

    def run(self, fn, done, error=None, label=""):
        self.job += 1
        job = self.job
        if self.on_busy:
            self.on_busy(True, label)
        t0 = time.time()

        def progress(f):
            self.q.put(("progress", job, f, None, None))

        def target():
            try:
                res = fn(progress)
                self.q.put(("done", job, res, time.time() - t0, None))
            except Exception as e:      # l'errore va mostrato all'utente, non perso nel thread
                self.q.put(("error", job, e, time.time() - t0, None))

        self._cb = (done, error)
        threading.Thread(target=target, daemon=True).start()

    def _poll(self):
        try:
            while True:
                kind, job, payload, dt, _ = self.q.get_nowait()
                if job != self.job:
                    continue
                done, error = self._cb
                if kind == "progress":
                    if self.on_progress:
                        self.on_progress(payload)
                    continue
                if self.on_busy:
                    self.on_busy(False, f"{dt:.2f} s")
                try:
                    if kind == "done":
                        done(payload, dt)
                    elif error:
                        error(payload)
                except Exception as e:      # un errore nel disegno non deve fermare il ciclo
                    import traceback
                    traceback.print_exc()
                    if error:
                        error(e)
        except queue.Empty:
            pass
        finally:
            self.root.after(50, self._poll)
