#!/usr/bin/env python3
"""Revision 1 (R1 point 3, R2 point 6): do the reads that NUMT masking rescues look like chrM?

Masking only ever adds reads to chrM (Results 3.2), so per donor and position the
rescued set is B - A. If rescued reads were diverged NUMT copies forced onto chrM,
their non-reference fraction would exceed that of the reads both arms already share.
Compared at DNA-reference positions (donor's callset records no variant, depth >=
min_depth in both arms), pooled over donors, split by whether masking moved depth.

Output: per-position table (rescued vs shared alt fraction) and a summary line per cohort.
"""
import argparse, sys
from pathlib import Path
import numpy as np
import pandas as pd


def rescued_split(a, b):
    """a, b: frames indexed by (run,pos) with depth, alt_count. Returns rescued/shared counts."""
    j = a.join(b, lsuffix="_A", rsuffix="_B", how="inner")
    j["res_depth"] = (j.depth_B - j.depth_A).clip(lower=0)
    j["res_alt"] = (j.alt_count_B - j.alt_count_A).clip(lower=0)
    return j


def selftest():
    a = pd.DataFrame({"depth": [100, 100], "alt_count": [1, 1]}, index=[0, 1])
    b = pd.DataFrame({"depth": [100, 300], "alt_count": [1, 21]}, index=[0, 1])
    j = rescued_split(a, b)
    assert j.res_depth.tolist() == [0, 200] and j.res_alt.tolist() == [0, 20]
    print("selftest ok")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--alleles"); ap.add_argument("--samples", default="config/samples.tsv")
    ap.add_argument("--truth"); ap.add_argument("--out", default="results/tables")
    ap.add_argument("--min-depth", type=int, default=100)
    ap.add_argument("--delta", type=float, default=0.05)
    ap.add_argument("--selftest", action="store_true")
    o = ap.parse_args()
    if o.selftest:
        return selftest()
    sys.path.insert(0, str(Path(__file__).parent))
    d16 = __import__("16_donor_breakdown")
    truth = d16.truth_pairs(o.truth)
    sm = pd.read_csv(o.samples, sep="\t")[["run_accession", "sample_title", "bioproject"]]
    al = pd.concat([pd.read_parquet(p) for p in sorted(Path(o.alleles).glob("*_alleles.parquet"))])
    al = al[al.usable].merge(sm, on="run_accession")
    rows = []
    for bp, g in al.groupby("bioproject"):
        A = g[g.arm == "A"].set_index(["run_accession", "pos"])
        B = g[g.arm == "B"].set_index(["run_accession", "pos"])
        j = rescued_split(A[["depth", "alt_count", "sample_title"]].drop(columns="sample_title"),
                          B[["depth", "alt_count"]])
        j = j.join(A[["sample_title"]])
        j = j[(j.depth_A >= o.min_depth) & (j.depth_B >= o.min_depth)].reset_index()
        if bp == "PRJEB3366":   # DNA truth exists only for the 1000 Genomes donors
            j = j[~pd.MultiIndex.from_arrays([j.sample_title, j.pos]).isin(truth)]
        j["moved"] = (j.depth_B - j.depth_A) / j.depth_B >= o.delta
        p = j.groupby(["pos", "moved"]).agg(res_depth=("res_depth", "sum"), res_alt=("res_alt", "sum"),
            dA=("depth_A", "sum"), aA=("alt_count_A", "sum"), dB=("depth_B", "sum"), aB=("alt_count_B", "sum")).reset_index()
        p["bioproject"] = bp
        rows.append(p)
    p = pd.concat(rows)
    p["eps_shared"] = p.aA / p.dA
    p["eps_rescued"] = p.res_alt / p.res_depth.replace(0, np.nan)
    p["eps_B"] = p.aB / p.dB
    out = Path(o.out); out.mkdir(parents=True, exist_ok=True)
    p.to_csv(out / "rescued_reads_per_position.tsv", sep="\t", index=False)
    for (bp, moved), g in p.groupby(["bioproject", "moved"]):
        g = g[g.res_depth > 0]
        if not len(g):
            continue
        pooled_r = g.res_alt.sum() / g.res_depth.sum(); pooled_s = g.aA.sum() / g.dA.sum()
        print(f"{bp} moved={moved!s:5} n_pos={len(g):6d} rescued_reads={g.res_depth.sum():.3g} "
              f"pooled alt: rescued={pooled_r:.2e} shared(A)={pooled_s:.2e} ratio={pooled_r/pooled_s:.2f}")


if __name__ == "__main__":
    main()
