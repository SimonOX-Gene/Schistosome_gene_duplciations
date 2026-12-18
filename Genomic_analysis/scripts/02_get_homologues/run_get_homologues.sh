#!/usr/bin/env bash
# ==========================================================================
# Author  : Andrés Iriarte / Laboratorio de Biología Computacional
# Purpose : Run Get_Homologues (OrthoMCL algorithm) on the recoded
#           protein FASTAs prepared in 01_prepare_wormbase.
# Usage   : ./run_get_homologues.sh INPUT_DIR [OUTPUT_DIR]
# Inputs  : INPUT_DIR   directory with one <code>.sec FASTA per species
#           OUTPUT_DIR  run directory (default: sspi_f0_0taxa_algOMCL_e0_S40_INPARALOGS)
#           GET_HOMOLOGUES_PL  path to get_homologues.pl
#                              (default: ./get_homologues.pl or $GET_HOMOLOGUES_PL)
# Outputs : homologous-cluster FASTA files (*.faa) in OUTPUT_DIR
# Deps    : Get_Homologues (external tool, not vendored in this repo),
#           OrthoMCL/MCL and BLAST+/DIAMOND as required by Get_Homologues
# Notes   : Analysis parameters used in the original run:
#             -s   only clusters present in a single species are kept separate
#             -t 0 minimum number of taxa? (see Get_Homologues manual)
#             -m local, -n 30, -S 40 (40% identity), -M 1
#           The original run was launched with nohup in the background.
# ==========================================================================
if [[ $# -lt 1 ]]; then
  echo "Usage: $0 INPUT_DIR [OUTPUT_DIR]" >&2
  exit 1
fi

INPUT_DIR="$1"
OUTPUT_DIR="${2:-sspi_f0_0taxa_algOMCL_e0_S40_INPARALOGS}"
GET_HOMOLOGUES_PL="${GET_HOMOLOGUES_PL:-./get_homologues.pl}"

if [[ ! -x "$GET_HOMOLOGUES_PL" ]]; then
  echo "get_homologues.pl not found/executable at: $GET_HOMOLOGUES_PL" >&2
  echo "Set GET_HOMOLOGUES_PL to its path or place it in the working directory." >&2
  exit 1
fi

mkdir -p "$OUTPUT_DIR"
cd "$OUTPUT_DIR" || exit 1
nohup "$GET_HOMOLOGUES_PL" -d "$INPUT_DIR" -s -t 0 -m local -n 30 -S 40 -M 1 > get_homologues.log 2>&1 &
echo "Launched in background (log: ${OUTPUT_DIR}/get_homologues.log). Output dir: $OUTPUT_DIR"
