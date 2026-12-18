#!/usr/bin/env python3
# Author: Andrés Iriarte / Laboratorio de Biología Computacional
"""
Parse CODEML site-model results (RESULTS.out) from PAML.

For every input file it extracts:
  * per-model np / lnL / omega (models 0, 1=M1a, 2=M2a, 3, 7, 8)
  * likelihood-ratio tests M1a vs M2a and M7 vs M8
  * positively selected sites reported under NEB (Naive Empirical
    Bayes) and BEB (Bayes Empirical Bayes)

Usage:
    parse_codeml_site_models.py RESULTS.out [RESULTS.out ...]
    parse_codeml_site_models.py --out-prefix myrun path/to/results_dir

Arguments that are directories are searched recursively for
RESULTS.out files. Outputs (written to the current directory):
    <out-prefix>_models.tsv     cluster, file, model, np, lnL, omega
    <out-prefix>_LRT.tsv        cluster, lnL of M1a/M2a/M7/M8, LRTs
    <out-prefix>_neb_sites.tsv  positively selected sites (NEB)
    <out-prefix>_beb_sites.tsv  positively selected sites (BEB)

Cluster name = parent directory of RESULTS.out with a trailing
"_dir" removed (falls back to the file stem).

Dependencies: Python 3 standard library only.
"""
import argparse
import csv
import re
import sys
from pathlib import Path

MODEL_RE = re.compile(r"^Model\s+(\d+):")
LNL_RE = re.compile(r"lnL\(ntime:\s*\d+\s+np:\s*(\d+)\):\s*(-?\d+\.\d+)")
OMEGA_RE = re.compile(r"omega \(dN/dS\)\s*=\s*([0-9.]+)")
SITE_RE = re.compile(r"^\s*(\d+)\s+([A-Z])\s+([0-9]*\.?[0-9]+)(\*{0,2})\s+([0-9]*\.?[0-9]+)")
REF_RE = re.compile(r"amino acids refer to 1st sequence:\s*(\S+)\)")


def collect_files(paths):
    files = []
    for p in paths:
        path = Path(p)
        if path.is_dir():
            files.extend(sorted(path.rglob("RESULTS.out")))
        elif path.is_file():
            files.append(path)
        else:
            print(f"warning: not found, skipped: {path}", file=sys.stderr)
    return files


def parse_file(path):
    cluster = path.parent.name
    if cluster.endswith("_dir"):
        cluster = cluster[: -len("_dir")]
    if not cluster or cluster == ".":
        cluster = path.stem

    models = {}          # model -> dict(np, lnL, omega)
    sites = {"NEB": [], "BEB": []}
    current_model = None
    method = None        # "NEB" / "BEB" while inside such a section
    in_sites = False
    ref_seq = ""

    for line in path.read_text(errors="replace").splitlines():
        m = MODEL_RE.match(line)
        if m:
            current_model = int(m.group(1))
            models.setdefault(current_model, {"np": "", "lnL": "", "omega": ""})
            method = None
            in_sites = False
            continue
        m = LNL_RE.search(line)
        if m and current_model is not None:
            models[current_model]["np"] = m.group(1)
            models[current_model]["lnL"] = m.group(2)
            continue
        m = OMEGA_RE.search(line)
        if m and current_model is not None:
            models[current_model]["omega"] = m.group(1)
            continue
        if line.startswith("Naive Empirical Bayes (NEB)"):
            method, in_sites = "NEB", False
            continue
        if line.startswith("Bayes Empirical Bayes (BEB)"):
            method, in_sites = "BEB", False
            continue
        if method and REF_RE.search(line):
            ref_seq = REF_RE.search(line).group(1)
            continue
        if method and line.startswith("Positively selected sites"):
            in_sites = True
            continue
        if in_sites:
            if line.startswith("The grid") or line.startswith("Time used"):
                in_sites = False
                method = None
                continue
            m = SITE_RE.match(line)
            if m:
                site, aa, prob, stars, w = m.groups()
                sites[method].append({
                    "cluster": cluster,
                    "model": current_model,
                    "method": method,
                    "ref_seq": ref_seq,
                    "site": site,
                    "aa": aa,
                    "Pr(w>1)": prob,
                    "stars": stars,
                    "post_mean_w": w,
                })
    return cluster, models, sites


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    ap.add_argument("inputs", nargs="+", help="RESULTS.out files or directories")
    ap.add_argument("--out-prefix", default="codeml_site_results",
                    help="output filename prefix (default: codeml_site_results)")
    args = ap.parse_args(argv)

    files = collect_files(args.inputs)
    if not files:
        print("error: no RESULTS.out files found", file=sys.stderr)
        return 1

    prefix = Path(args.out_prefix)
    models_rows, lrt_rows = [], []
    neb_rows, beb_rows = [], []

    for f in files:
        cluster, models, sites = parse_file(f)
        for model in sorted(models):
            r = models[model]
            models_rows.append([cluster, str(f), model, r["np"], r["lnL"], r["omega"]])

        def lnL(model):
            v = models.get(model, {}).get("lnL", "")
            return float(v) if v not in ("", None) else None

        def lrt(a, b):
            la, lb = lnL(a), lnL(b)
            return f"{2 * (lb - la):.6f}" if la is not None and lb is not None else ""

        fmt = lambda v: f"{v:.6f}" if v is not None else ""
        lrt_rows.append([cluster, fmt(lnL(1)), fmt(lnL(2)), lrt(1, 2),
                         fmt(lnL(7)), fmt(lnL(8)), lrt(7, 8)])
        neb_rows.extend(sites["NEB"])
        beb_rows.extend(sites["BEB"])

    def write_tsv(path, header, rows):
        with open(path, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(header)
            w.writerows(rows)

    write_tsv(f"{prefix}_models.tsv",
              ["cluster", "file", "model", "np", "lnL", "omega"], models_rows)
    write_tsv(f"{prefix}_LRT.tsv",
              ["cluster", "lnL_M1a", "lnL_M2a", "LRT_M1a_M2a",
               "lnL_M7", "lnL_M8", "LRT_M7_M8"], lrt_rows)

    site_header = ["cluster", "model", "method", "ref_seq", "site", "aa",
                   "Pr(w>1)", "stars", "post_mean_w"]
    for rows, suffix in ((neb_rows, "neb_sites"), (beb_rows, "beb_sites")):
        write_tsv(f"{prefix}_{suffix}.tsv", site_header,
                  [[r["cluster"], r["model"], r["method"], r["ref_seq"], r["site"],
                    r["aa"], r["Pr(w>1)"], r["stars"], r["post_mean_w"]] for r in rows])

    print(f"Parsed {len(files)} file(s): {len(models_rows)} model rows, "
          f"{len(neb_rows)} NEB sites, {len(beb_rows)} BEB sites.")
    print(f"Wrote {prefix}_models.tsv, {prefix}_LRT.tsv, "
          f"{prefix}_neb_sites.tsv, {prefix}_beb_sites.tsv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
