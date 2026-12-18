# Methods — reproducible workflow

Step-by-step description of the analysis, in execution order. Script
names refer to files in this repository. All intermediate and
per-cluster result files are generated in local working directories
(see README, "Expected local layout") and are **not** versioned; only
the final summaries in `results_final/` are included (see
`results_final/README.md`).

Input assemblies are WormBase ParaSite release **WBPS19** (31 Oct 2025).
The 18 genomes were selected for the paper's Supplementary Table 1 by:
BUSCO annotation > 70%, N50 > 10×10⁶ bp, and non-redundant species
(one assembly per species). Species are referred to throughout by
four-letter codes (`sman` = *Schistosoma mansoni*, `srod`, `sbov`,
`shae`, `sint`, `smar`, `smat`, `sspi`, `stur`, `sjap`, `hame`, `treg`,
`fhep`, `csin`, `hmic`, `egra`, `emul`, `smed`).

## 1. Prepare genome sequences (`scripts/01_prepare_wormbase/`)

1. Download CDS transcripts and GFF3 annotations for the selected
   genomes and decompress:
   ```bash
   scripts/01_prepare_wormbase/download_wbps19.sh WBPS19 [TableS1.tsv]
   ```
2. Extract per-gene annotation summaries (gene ID, #mRNAs, locus,
   strand, description) from every GFF3:
   ```bash
   scripts/01_prepare_wormbase/SacaGeneAnnotation.scp gff3.list
   # -> <species>.annotation.table
   ```
3. Keep only the longest transcript per gene:
   ```bash
   scripts/01_prepare_wormbase/SeleccionaTranscriptosMasLargoPorGen.scp cds.list
   # -> <species>_transcriptos_mas_largos.{tab,fas}
   ```
4. Recode FASTA headers to short species codes (`sman.1`, `sman.2`, …)
   with `PROCESADOR.pl`, keeping the code↔original-header correspondence:
   ```bash
   scripts/01_prepare_wormbase/AnotadorProcesador.scp longest.list sman
   # -> sman.sec, sman.match_table   (repeat per species code)
   ```

## 2. Homologous clusters (`scripts/02_get_homologues/`)

```bash
scripts/02_get_homologues/run_get_homologues.sh wormbase-05112025
# get_homologues.pl -d wormbase-05112025 -s -t 0 -m local -n 30 -S 40 -M 1
scripts/02_get_homologues/filter_clusters.sh sspi_f0_0taxa_algOMCL_e0_S40_INPARALOGS sman
```

`filter_clusters.sh` partitions the cluster `*.faa` files into:
`Singletons/` (1 sequence), `No_sman_clusters/` (no `sman`),
`NonDuplicated_sman_clusters/` (exactly one `sman`),
`UniqueDupl_Sman/` (≥2 `sman` and nothing else — *sman*-specific
duplications, divergent enough to form separate OrthoMCL clusters;
original run: 52 clusters / 131 genes), and `Duplicated_sman/`
(remaining clusters with ≥2 `sman`; original run: 351 cluster files /
865 *sman* genes). The three counting lists are kept as
`singletons.list`, `no_sman.list`, `nondupl_sman.list`,
`UniqueDupl_Sman.list`.

## 3. Gene trees for duplicated clusters (`scripts/03_gene_trees/`)

Run inside the duplicated-cluster working directory:

```bash
scripts/03_gene_trees/remove_stop_codons.sh .
scripts/03_gene_trees/align_clustalo.sh .
scripts/03_gene_trees/trimal.scp .
ls *.???aln > alignment.list
scripts/03_gene_trees/iqtree_parallel.scp alignment.list
```

- Stop symbols (`*`) are stripped from protein sequences.
- Clustal Omega alignments (`*.faa.clualn`), then trimAl
  (`-gt 0.5 -st 0.001`; untrimmed originals go to
  `Original-noTrimmed-alignments/`).
- IQ-TREE 2 per alignment: `iqtree2-omp -s <aln> -bb 1000 -nt 1 -m TEST`
  (GNU parallel over the list).

Two tree subsets are separated before ETE reconciliation (step 5),
with `scripts/05_ete_duplications/filtra_sman_srod.scp` (trees with
only `sman`/`srod` tips, i.e. no usable outgroup) and
`filtra_man_indo_haem_clade.scp` (trees containing only
mansoni/indo-haem-clade species, ≥6 of them, for inspection).

## 4. Species tree (`scripts/04_species_tree/`)

1. Candidate orthologs = clusters with exactly one sequence from each
   of the 18 species, from the non-duplicated-in-*sman* set:
   ```bash
   cd NonDuplicated_sman_clusters
   ../../scripts/04_species_tree/Identify_Orthologs.scp 18
   # -> Orthologs_dir/  (original run: 286 groups)
   ```
2. Align/trim those groups (steps of §3), then concatenate:
   ```bash
   scripts/04_species_tree/Concatenador.scp Orthologs_dir
   # -> concatenados.fas
   ```
3. RAxML-NG species tree (`run_raxml_species_tree.sh`):
   trimAl `-nogaps` → snp-sites (variable sites only) → RAxML-NG
   `--parse` with `LG+G+ASC_LEWIS` → ML search `LG+G+F` → 1000
   bootstraps (`--opt-branches off --opt-model off`) → support mapping.
4. The cladogram fed to ETE (`species_inpar.tre`, shipped in this
   folder as configuration) was derived manually from the RAxML-NG
   best tree by removing branch lengths and node supports and rooting
   on `smed` (*Schmidtea mediterranea*).

## 5. Duplications by ETE reconciliation (`scripts/05_ete_duplications/`)

Gene trees are reconciled against the species cladogram with the ETE
toolkit (both tree-reconciliation, TR, and species-overlapping, SO,
calls). The script used in the original run is
**`phyl-analysis-ete-iteration_fourgroups_AI3.py`** (the name recorded
in the lab logbook wrapper; the older disk wrapper called
`iteration.py`). It roots each gene tree on an outgroup chosen by a
priority list built from the species tree
(`smed, hmic, egra, emul, fhep, csin, hame, treg, sjap, stur, sint,
smar, smat, sbov, shae, sspi`; if the priority species has several
leaves, the most distant one is chosen), then reconciles and appends
duplication events to four files: `dup_sman_only.txt`,
`dup_sman_srod.txt`, `dup_SchistosomaGenus_set.txt`,
`dup_SchistosomatidaeFamily_set.txt`.

```bash
conda activate ete_analysis_inparalogs
scripts/05_ete_duplications/RunETEscriptPython_v05112025.scp treefiles.list species_inpar.tre
# per tree: <tree>.outete ; events accumulate in dup_*.txt (cleared first)
```

**Manual QC (not automated):** ETE outputs were filtered and visually
checked; trees containing only *sman*/*srod* tips (no proper outgroup)
and the mansoni-clade-specific trees were inspected separately.
Annotation joining for the retained calls uses
`SacaAnnotGFF3.scp`, `PrepareFailForJoint.scp` and `JointAllData.scp`
(recoded code → `Smp_` gene ID via `*.match_table` → GFF3 annotation).

## 6. Evolutionary rates with PAML (`scripts/06_paml/`)

All three sub-analyses share a per-cluster preparation (done by
`PARCODEML_vOxford112025.scp` in `site_models/`): recover the CDS of
the genes in the cluster tree (`all.sec`), remove stop codons,
translate/re-align codon-wise (EMBOSS `transeq`/`tranalign`/`seqret`,
Clustal Omega), shorten species codes to two letters for PHYLIP, and
write `SEQUENCES.phy` + `stewart.trees`.

### 6a. YN00 pairwise dN/dS (`yn00/`)

`RunYN00_auto.scp` runs YN00 for every *sman* pair within each cluster
table (input tables: cluster → comma-separated *sman* genes;
`sman.sec` in the working folder). Output per table:
`<table>.output` with columns
`Cluster GenA GenB S N t kappa omega dN dNSE dS dSSE`.

### 6b. Pairwise cophenetic dN/dS (`pairwise_cophenetic/`)

For each prepared cluster the wrapper copies `codeml.ctl_ontree`
(`model = 1`, `NSsites = 0`), runs `codeml`, then
`CalculatePairwiseW_fromtree_v3.R RESULTS.out Cophenetic_dNdS 0.01`
parses the dN and dS branch trees and builds branch-wise dN/dS and
tip-to-tip cophenetic tables (`Cophenetic_dNdS_*`).

### 6c. Site models and positive selection (`site_models/`)

`RunCODEML_auto.scp` + `PARCODEML_vOxford112025.scp` run CODEML with
the shipped `codeml.ctl`: `model = 0`, `NSsites = 0 1 2 3 7 8`
(M0, **M1a**, **M2a**, M3, M7, M8) per cluster, in parallel, producing
`<HG>_dir/RESULTS.out`.

Parsing (`parse_codeml_site_models.py`, or the legacy
`ParsingCODEMLresults.scp`):

- per-model `np`/`lnL`/`omega` per cluster;
- LRT **M1a vs M2a** — `2 × (lnL_M2a − lnL_M1a)` — (and M7 vs M8);
  M1a is the nearly-neutral null (site classes ω<1 and ω=1), M2a adds
  a class with ω>1;
- positively selected sites under **NEB** and **BEB**
  (`Pr(w>1)`, `*` P>95%, `**` P>99%) for M2a/M8.

## Out of scope

- Single-cell expression analysis (collaborator's workflow).
- Supplementary Table 1 (hosted with the paper). Per-cluster result
  files (individual `RESULTS.out`, alignments, gene trees and
  pairwise-cophenetic lists) are not versioned; the final summaries
  are in `results_final/`.
