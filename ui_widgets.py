"""
ui_widgets.py - Componenti Tkinter riutilizzabili per k.p Explorer:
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
# Tooltip
# ---------------------------------------------------------------------------
class ToolTip:
    def __init__(self, widget, text, delay=450):
        self.widget, self.text, self.delay = widget, text, delay
        self.tip = None
        self._after = None
        widget.bind("<Enter>", self._schedule, add="+")
        widget.bind("<Leave>", self._hide, add="+")
        widget.bind("<ButtonPress>", self._hide, add="+")

    def _schedule(self, _):
        self._after = self.widget.after(self.delay, self._show)

    def _show(self):
        if self.tip or not self.text:
            return
        x = self.widget.winfo_rootx() + 16
        y = self.widget.winfo_rooty() + self.widget.winfo_height() + 4
        self.tip = tw = tk.Toplevel(self.widget)
        tw.wm_overrideredirect(True)
        tw.wm_geometry(f"+{x}+{y}")
        tk.Label(tw, text=self.text, justify="left", background="#fffbe6", foreground="#222",
                 relief="solid", borderwidth=1, wraplength=380, padx=6, pady=4,
                 font=("TkDefaultFont", 9)).pack()

    def _hide(self, _=None):
        if self._after:
            self.widget.after_cancel(self._after)
            self._after = None
        if self.tip:
            self.tip.destroy()
            self.tip = None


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
            v = float(self.txt.get().replace(",", "."))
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
