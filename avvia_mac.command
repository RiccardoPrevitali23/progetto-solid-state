#!/bin/bash
# Avvio di k·p Explorer su macOS
cd "$(dirname "$0")"

if [ -x ".venv/bin/python" ]; then
  PY=".venv/bin/python"
else
  PY=""
  for p in python3.13 python3.12 python3.11 python3; do
    if command -v "$p" >/dev/null 2>&1 && "$p" -c "import tkinter; assert tkinter.TkVersion >= 8.6" >/dev/null 2>&1; then
      PY="$p"; break
    fi
  done
  if [ -z "$PY" ]; then
    echo "Serve Python con Tkinter 8.6. Con Homebrew: brew install python@3.13 python-tk@3.13"
    read -p "Premi Invio per chiudere..."; exit 1
  fi
  echo "Creo l'ambiente virtuale .venv con $PY ..."
  "$PY" -m venv .venv || { read -p "Creazione fallita. Premi Invio..."; exit 1; }
  PY=".venv/bin/python"
fi

if ! "$PY" -c "import numpy, matplotlib, spglib, seekpath, gemmi" >/dev/null 2>&1; then
  echo "Installo i requisiti..."
  "$PY" -m pip install -r requirements.txt || { read -p "Installazione fallita. Premi Invio..."; exit 1; }
fi

"$PY" kp_app.py || read -p "L'app si e' chiusa con un errore (vedi sopra). Premi Invio per chiudere..."
