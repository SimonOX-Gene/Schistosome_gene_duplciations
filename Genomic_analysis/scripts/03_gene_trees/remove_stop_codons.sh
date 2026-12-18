#!/usr/bin/env bash
# ==========================================================================
# Author  : Andrés Iriarte / Laboratorio de Biología Computacional
# Purpose : Remove terminal stop symbols (*) from protein FASTAs (*.faa)
#           before alignment.
# Usage   : ./remove_stop_codons.sh [WORKDIR]
# Input   : *.faa files in WORKDIR (default: current directory), in place
# Output  : same files with trailing '*' removed
# Deps    : bash, sed
# ==========================================================================
WORKDIR="${1:-.}"
cd "$WORKDIR" || exit 1
shopt -s nullglob
for f in *.faa; do
  sed 's/\*$//g' "$f" > "${f}.tmpx" && mv "${f}.tmpx" "$f"
done
