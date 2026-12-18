#!/usr/bin/env bash
# ==========================================================================
# Author  : Andrés Iriarte / Laboratorio de Biología Computacional
# Purpose : Infer the species tree from the concatenated ortholog
#           supermatrix: trimAl -nogaps -> snp-sites (variable sites
#           only) -> RAxML-NG (parse, ML search, 1000 bootstraps,
#           support mapping).
# Usage   : ./run_raxml_species_tree.sh [WORKDIR]
# Input   : concatenados.fas in WORKDIR (default: current directory),
#           produced by Concatenador.scp
# Outputs : concatenados_nogaps.fas
#           concatenados_nogaps_variablesites.fas
#           concatenados_nogaps_variablesites*.raxml.* (RAxML-NG)
#           concatenados_nogaps_variablesites_tree_FinalTree.raxml.support
# Deps    : trimal, snp-sites, raxml-ng
# Notes   : parameters as used in the original run. Long-running steps
#           were launched with nohup in the background.
# ==========================================================================
WORKDIR="${1:-.}"
cd "$WORKDIR" || exit 1

trimal -in concatenados.fas -out concatenados_nogaps.fas -nogaps
snp-sites -o concatenados_nogaps_variablesites.fas concatenados_nogaps.fas

# Check alignment / compress patterns for the big alignment
raxml-ng --parse --msa concatenados_nogaps_variablesites.fas \
  --model LG+G+ASC_LEWIS --prefix concatenados_nogaps_variablesites

# ML tree without support values
raxml-ng --search --msa concatenados_nogaps_variablesites.raxml.rba \
  --model LG+G+F --prefix concatenados_nogaps_variablesites_tree

# Bootstrap (1000 replicates)
raxml-ng --bootstrap --msa concatenados_nogaps_variablesites.raxml.rba \
  --model LG+G+F --prefix BS_run --bs-trees 1000 \
  --opt-branches off --opt-model off

# Map support onto the ML tree
raxml-ng --support \
  --tree concatenados_nogaps_variablesites_tree.raxml.bestTree \
  --bs-trees BS_run.raxml.bootstraps \
  --prefix concatenados_nogaps_variablesites_tree_FinalTree
