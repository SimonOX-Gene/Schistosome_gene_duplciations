#!/usr/bin/env bash
# ==========================================================================
# Author  : Andrés Iriarte / Laboratorio de Biología Computacional
# Purpose : Align every *.faa in a directory with Clustal Omega.
# Usage   : ./align_clustalo.sh [WORKDIR] [THREADS]
# Input   : *.faa files in WORKDIR (default: current directory)
# Output  : <file>.faa.clualn per input file
# Deps    : clustalo
# Notes   : the original run used GNU parallel (1 thread per alignment);
#           this loop is equivalent, run several instances in parallel
#           if desired.
# ==========================================================================
WORKDIR="${1:-.}"
THREADS="${2:-1}"
cd "$WORKDIR" || exit 1
shopt -s nullglob
for f in *.faa; do
  clustalo --threads="$THREADS" -i "$f" -o "${f}.clualn"
done
