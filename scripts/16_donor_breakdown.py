#!/usr/bin/env python3
"""Revision 1 (reviewer 1, point 2): are the high-error positions systematic or donor-specific?

The 1000 Genomes callset records near-fixed variants only, and an LCL can carry
true heteroplasmy. A position that is "high error" because one donor is
heteroplasmic is a different thing from one that is high in every donor
(RT misincorporation, homopolymer error). Per position, over the primary cohort's
usable donors at the error-estimation depth, this splits the pooled alt load by donor.

Classes (thresholds in params below, reported, not tuned):
  systematic    elevated in most donors: >= SYS_FRAC of donors above SYS_AF
  donor_driven  one donor carries >= TOP_SHARE of all alt reads AND is >= RATIO x the
                median of the other donors
  mixed         neither
Also reports the pooled floor with the single most extreme donor removed
(epsilon_loo), i.e. how much of each position's floor a single donor can explain.
"""
import argparse, sys
from pathlib import Path
import numpy as np
import pandas as pd

HIGH_EPS = 5e-3      # "high-error": pooled floor at or above this (matches the 0.5% sensitivity line)
SYS_AF, SYS_FRAC = 2e-3, 0.5
TOP_SHARE, RATIO = 0.5, 5.0
MIN_DEPTH = 100


def truth_pairs(vcf):
    pairs, names = set(), []
    for line in open(vcf):
        if line.startswith("##"):
            continue
        p = line.rstrip("\n").split("\t")
        if line.startswith("#CHROM"):
            names = p[9:]
            continue
        for s, g in zip(names, p[9:]):
            if any(x not in ("0", ".") for x in g.split(":")[0].replace("|", "/").split("/")):
                pairs.add((s, int(p[1])))
    return pairs


def classify(g):
    """g: one position's per-donor frame with alt, depth. Returns a Series."""
    alt, dep = g.alt.values, g.depth.values
    frac = alt / dep
    tot = alt.sum()
    i = int(np.argmax(alt))
    others = np.delete(frac, i)
    med_o = float(np.median(others)) if len(others) else np.nan
    top_share = alt[i] / tot if tot else 0.0
    sys_frac = float((frac >= SYS_AF).mean())
    donor_driven = (top_share >= TOP_SHARE and len(others) > 0
                    and frac[i] >= RATIO * max(med_o, 1e-5))
    cls = ("systematic" if sys_frac >= SYS_FRAC else
           "donor_driven" if donor_driven else "mixed")
    keep = np.ones(len(alt), bool); keep[i] = False
    return pd.Series(dict(
        n_donors=len(alt), eps=tot / dep.sum(),
        eps_loo=alt[keep].sum() / dep[keep].sum() if keep.any() else np.nan,
        top_donor=g.sample_title.values[i], top_donor_af=frac[i], top_share=top_share,
        median_other_af=med_o, frac_donors_above=sys_frac, cls=cls))


def selftest():
    sys_pos = pd.DataFrame(dict(sample_title=list("abcdef"), alt=[5] * 6, depth=[1000] * 6))
    het_pos = pd.DataFrame(dict(sample_title=list("abcdef"), alt=[300, 0, 1, 0, 0, 1], depth=[1000] * 6))
    assert classify(sys_pos).cls == "systematic"
    r = classify(het_pos)
    assert r.cls == "donor_driven" and r.top_donor == "a", r.to_dict()
    assert r.eps_loo < r.eps / 10
    print("selftest ok")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--alleles", help="dir of *_alleles.parquet")
    ap.add_argument("--samples", default="config/samples.tsv")
    ap.add_argument("--truth")
    ap.add_argument("--cohort", default="PRJEB3366")
    ap.add_argument("--out", default="results/tables")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        return selftest()
    sm = pd.read_csv(a.samples, sep="\t")[["run_accession", "sample_title", "bioproject"]]
    sm = sm[sm.bioproject == a.cohort]
    al = pd.concat([pd.read_parquet(p) for p in sorted(Path(a.alleles).glob("*_alleles.parquet"))])
    al = al[(al.arm == "A") & al.usable & (al.depth >= MIN_DEPTH)].merge(sm, on="run_accession")
    tr = truth_pairs(a.truth)
    al = al[~pd.MultiIndex.from_arrays([al.sample_title, al.pos]).isin(tr)]
    al = al.rename(columns={"alt_count": "alt"})[["pos", "sample_title", "alt", "depth"]]
    # Same estimator as 07: positions where the donor's DNA is reference, pooled over donors.
    per = al.groupby("pos").apply(classify, include_groups=False).reset_index()
    high = per[per.eps >= HIGH_EPS].sort_values("eps", ascending=False)
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    per.to_csv(out / "donor_breakdown_per_position.tsv", sep="\t", index=False)
    summ = pd.concat([
        per.assign(set="all_positions").groupby(["set", "cls"]).size(),
        high.assign(set=f"eps>={HIGH_EPS}").groupby(["set", "cls"]).size()]).rename("n")
    summ.to_csv(out / "donor_breakdown_summary.tsv", sep="\t")
    print(summ.to_string())
    print(f"\nhigh-error positions: {len(high)}; median eps {high.eps.median():.2e}, "
          f"median eps_loo {high.eps_loo.median():.2e}")
    print(high.head(15)[["pos", "eps", "eps_loo", "top_donor", "top_donor_af", "top_share", "cls"]].to_string(index=False))


if __name__ == "__main__":
    main()
