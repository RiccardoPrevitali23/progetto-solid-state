#!/bin/bash
# Avvio di k·p Explorer su macOS
cd "$(dirname "$0")"

if ! command -v python3 >/dev/null 2>&1; then
  echo "Python 3 non trovato. Installalo da https://www.python.org/downloads/"
  read -p "Premi Invio per chiudere..."; exit 1
fi

if ! python3 -c "import tkinter" >/dev/null 2>&1; then
  echo "Questo Python non ha Tkinter (succede con il Python di Homebrew o di Xcode)."
  echo "Installa Python da https://www.python.org/downloads/ oppure: brew install python-tk"
  read -p "Premi Invio per chiudere..."; exit 1
fi

if ! python3 -c "import numpy, matplotlib" >/dev/null 2>&1; then
  echo "Installo numpy e matplotlib..."
  python3 -m pip install --user numpy matplotlib || {
    read -p "Installazione fallita. Premi Invio per chiudere..."; exit 1; }
fi

python3 kp_app.py || read -p "L'app si e' chiusa con un errore (vedi sopra). Premi Invio per chiudere..."
