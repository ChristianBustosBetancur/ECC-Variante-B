#!/usr/bin/env bash
set -euo pipefail
# Ubuntu/Debian. Se ejecuta desde la raiz del repositorio.
cd "$(dirname "$0")"
if ! command -v gp >/dev/null 2>&1; then
  if command -v sudo >/dev/null 2>&1; then
    sudo apt-get update -qq
    sudo apt-get install -y pari-gp python3-venv
  else
    apt-get update -qq
    apt-get install -y pari-gp python3-venv
  fi
fi
python3 -m venv .venv
.venv/bin/python -m pip install --upgrade pip
.venv/bin/python -m pip install -r requirements.txt
printf '\nInstalacion completa. Ejemplo:\n'
printf './.venv/bin/python src/ecc_variante_b.py --bits 24 --repeticiones 1\n'
