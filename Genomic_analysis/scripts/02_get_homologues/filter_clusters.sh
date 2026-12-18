#!/usr/bin/env bash
# ==========================================================================
# Author  : Andrés Iriarte / Laboratorio de Biología Computacional
# Purpose : Partition Get_Homologues cluster files (*.faa) by content:
#             1. Singletons/                  clusters with a single sequence
#             2. No_sman_clusters/            clusters without <CODE> genes
#             3. NonDuplicated_sman_clusters/ clusters with exactly one <CODE>
#             4. UniqueDupl_Sman/             clusters with >=2 <CODE> and no
#                                             other species (all seqs are <CODE>)
#             5. Duplicated_sman/             remaining clusters (>=2 <CODE>
#                                             plus other species)
# Usage   : ./filter_clusters.sh RESULTS_DIR [CODE]
# Inputs  : RESULTS_DIR  Get_Homologues output dir (*.faa at top level)
#           CODE         focal species code (default: sman)
# Deps    : bash, find, egrep, xargs, sed, awk, paste
# WARNING : moves (*.faa) files into the subdirectories above.
# ==========================================================================
if [[ $# -lt 1 ]]; then
  echo "Usage: $0 RESULTS_DIR [CODE]" >&2
  exit 1
fi

CODE="${2:-sman}"
cd "$1" || exit 1
shopt -s nullglob

# 1) Singletons
mkdir -p Singletons
find . -maxdepth 1 -name '*.faa' -print0 | xargs -0 egrep -c ">" | egrep ':1$' \
  | sed 's/:.//g' | sed 's/^..//g' > singletons.list
[[ -s singletons.list ]] && xargs -a singletons.list mv -t ./Singletons/

# 2) Clusters without focal-species genes
mkdir -p No_sman_clusters
egrep -c "$CODE" -- *.faa 2>/dev/null | egrep ':0$' | sed 's/:.*//' > no_sman.list
[[ -s no_sman.list ]] && xargs -a no_sman.list mv -t ./No_sman_clusters/

# 3) Clusters with exactly one focal-species gene
mkdir -p NonDuplicated_sman_clusters
egrep -c "$CODE" -- *.faa 2>/dev/null | egrep ':1$' | awk -F':' '{print $1}' > nondupl_sman.list
[[ -s nondupl_sman.list ]] && xargs -a nondupl_sman.list mv -t ./NonDuplicated_sman_clusters/

# 4) Duplicated only in the focal species (every sequence is <CODE>)
mkdir -p UniqueDupl_Sman
egrep -c "$CODE" -- *.faa > smanN.tmp
egrep -c ">" -- *.faa > totN.tmp
paste smanN.tmp totN.tmp | sed 's/:/\t/g' | awk '$2==$4' | awk '{print $1}' > UniqueDupl_Sman.list
[[ -s UniqueDupl_Sman.list ]] && xargs -a UniqueDupl_Sman.list mv -t ./UniqueDupl_Sman
rm -f smanN.tmp totN.tmp

# 5) Remaining clusters: duplicated in <CODE> plus other species
mkdir -p Duplicated_sman
for f in *.faa; do
  [[ -e "$f" ]] && mv "$f" Duplicated_sman/
done

echo "Done. Lists kept in: singletons.list no_sman.list nondupl_sman.list UniqueDupl_Sman.list"
