#!/usr/bin/env bash
# ==========================================================================
# Author  : Andrés Iriarte / Laboratorio de Biología Computacional
# Purpose : Download CDS transcripts and GFF3 annotations (WormBase
#           ParaSite WBPS19) for the genomes listed in Supplementary
#           Table 1 of the paper.
# Usage   : ./download_wbps19.sh OUTPUT_DIR [TABLES1_TSV]
# Inputs  : OUTPUT_DIR   directory for downloads (default: WBPS19)
#           TABLES1_TSV  optional Supplementary Table 1 (TSV) with the
#                        species name in column 3 and BioProject ID in
#                        column 6. If omitted, the embedded species list
#                        (same 18 genomes) is used.
# Outputs : <species>.<project>.WBPS19.CDS_transcripts.fa
#           <species>.<project>.WBPS19.annotations.gff3   (gunzipped)
# Deps    : wget
# ==========================================================================
set -euo pipefail

OUTDIR="${1:-WBPS19}"
TABLE="${2:-}"
BASE_URL="https://ftp.ebi.ac.uk/pub/databases/wormbase/parasite/releases/WBPS19/species"

mkdir -p "$OUTDIR"

# Embedded fallback list: <species_dir>:<BioProject> from Supplementary Table 1.
SPECIES=(
  schmidtea_mediterranea:PRJNA885486
  hymenolepis_microstoma:PRJEB124
  echinococcus_granulosus:PRJNA754835
  echinococcus_multilocularis:PRJEB122
  clonorchis_sinensis:PRJNA386618
  fasciola_hepatica:PRJEB58756
  heterobilharzia_americana:PRJEB44434
  schistosoma_bovis:PRJEB44434
  schistosoma_haematobium:PRJEB44434
  schistosoma_intercalatum:PRJEB44434
  schistosoma_japonicum:PRJNA724792
  schistosoma_mansoni:PRJEA36577
  schistosoma_margrebowiei:PRJEB44434
  schistosoma_mattheei:PRJEB44434
  schistosoma_rodhaini:PRJEB44434
  schistosoma_spindale:PRJEB44434
  schistosoma_turkestanicum:PRJEB44434
  trichobilharzia_regenti:PRJEB44434
)

if [[ -n "$TABLE" ]]; then
  SPECIES=()
  while IFS=$'\t' read -r _c1 _c2 species _c4 _c5 project _rest; do
    [[ -z "${species:-}" || "$species" == "Species Name" || -z "${project:-}" ]] && continue
    dir=$(printf '%s' "$species" | tr '[:upper:]' '[:lower:]' | tr ' ' '_')
    SPECIES+=("${dir}:${project}")
  done < "$TABLE"
fi

for entry in "${SPECIES[@]}"; do
  dir="${entry%%:*}"
  project="${entry##*:}"
  echo "Downloading ${dir} (${project}) ..."
  wget -c -P "$OUTDIR" \
    "${BASE_URL}/${dir}/${project}/${dir}.${project}.WBPS19.CDS_transcripts.fa.gz" \
    "${BASE_URL}/${dir}/${project}/${dir}.${project}.WBPS19.annotations.gff3.gz"
done

gunzip -f "$OUTDIR"/*.gz
echo "Done. Files in ${OUTDIR}/"
