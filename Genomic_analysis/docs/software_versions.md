# Software versions

Exact versions were not pinned in the original run, except where noted.
Before public release, record the version actually used for any re-run
(`program --version`, and export the conda environments, e.g.
`conda env export -n ete_analysis_inparalogs > environment-ete.yml`).

| Tool | Used in step | Version in original run | Notes |
|---|---|---|---|
| WormBase ParaSite | 1 | Release **WBPS19** (31 Oct 2025) | CDS transcripts + GFF3 annotations |
| Get_Homologues (`get_homologues.pl`) | 2 | External tool, not vendored | OrthoMCL algorithm (`-m local`), MCL/BLAST+ or DIAMOND as required upstream |
| OrthoMCL / MCL | 2 | not recorded | via Get_Homologues |
| Perl | 1 (`PROCESADOR.pl`) | not recorded | header recoding only |
| Clustal Omega (`clustalo`) | 3, 6 | not recorded | |
| trimAl (`trimal`) | 3, 4 | not recorded | `-gt 0.5 -st 0.001`; `-nogaps` for supermatrix |
| IQ-TREE 2 (`iqtree2-omp`) | 3 | not recorded | `-m TEST -bb 1000` |
| RAxML-NG | 4 | not recorded | LG+G models (see methods) |
| snp-sites | 4 | not recorded | variable sites only |
| Python 3 + ETE 3 (`ete3`) | 5 | conda env `ete_analysis_inparalogs` | script: `phyl-analysis-ete-iteration_fourgroups_AI3.py` |
| PAML — `yn00`, `codeml` | 6 | **4.9** (per lab logbook) | site/pairwise/cophenetic analyses |
| EMBOSS (`transeq`, `tranalign`, `seqret`) | 6 | not recorded | codon alignment preparation |
| R + `ape` package | 6 (`CalculatePairwiseW_fromtree_v3.R`) | script v1.2.0 | cophenetic dN/dS |
| GNU parallel | 3, 5, 6 | not recorded | |

Reproducibility is primarily determined by the input release (WBPS19),
the explicit parameters in `docs/methods.md`, and the control files in
`scripts/06_paml/` (`yn00.ctl`, `codeml.ctl`, `codeml.ctl_ontree`).
