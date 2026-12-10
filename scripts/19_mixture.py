#!/usr/bin/env python3
"""Revision 1 (R1 point 1): test the detection limits against a known truth.

In-silico heteroplasmy: two donors of different haplotype are mixed at a known
fraction f. At every position where their major alleles differ, the minor allele's
true fraction is f. Mixing is done on the per-position allele counts, which is
exactly equivalent to mixing reads for a per-position test: each donor's counts
are binomially thinned, X to (1-f)*D and Y to f*D, where D is the cohort median
depth at the position, and added. Real RNA error is therefore carried along; only
the fraction is synthetic.

A site is "called" when the reads that are not X's major allele reach the same
one-sided binomial threshold the map uses (alpha / n_tests, floor eps). eps is the
map's pooled floor recomputed with both mixed donors LEFT OUT, so no donor is
tested against its own error. The map claims power >= 0.8 once f >= its limit;
recall is therefore reported by f / limit. At sites where X and Y agree, any call
is a false positive (or a real heteroplasmy in a donor), reported per site tested.
"""
import argparse, sys
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from mitofeasible import lod, min_alt_reads  # noqa: E402

FRACS = [0.005, 0.01, 0.02, 0.05, 0.1, 0.2]
RATIO_BINS = [0, 0.5, 1, 2, 4, np.inf]


def thin_mix(cx, cy, dx, dy, f, D, rng):
    """cx, cy: (n,4) counts of donors X and Y at n sites; returns the mixed (n,4) counts."""
    px = np.clip((1 - f) * D / np.maximum(dx, 1), 0, 1)[:, None]
    py = np.clip(f * D / np.maximum(dy, 1), 0, 1)[:, None]
    return rng.binomial(cx, np.broadcast_to(px, cx.shape)) + rng.binomial(cy, np.broadcast_to(py, cy.shape))


def selftest():
    rng = np.random.default_rng(1)
    n = 5000
    cx = np.tile([1000, 0, 0, 0], (n, 1)); cy = np.tile([0, 1000, 0, 0], (n, 1))
    m = thin_mix(cx, cy, cx.sum(1), cy.sum(1), 0.1, np.full(n, 500), rng)
    frac = m[:, 1].sum() / m.sum()
    assert abs(frac - 0.1) < 0.01, frac
    assert abs(m.sum(1).mean() - 500) < 5
    print("selftest ok")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--alleles"); ap.add_argument("--samples", default="config/samples.tsv")
    ap.add_argument("--truth"); ap.add_argument("--cohort", default="PRJEB3366")
    ap.add_argument("--pairs", type=int, default=60); ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--out", default="results/tables"); ap.add_argument("--selftest", action="store_true")
    o = ap.parse_args()
    if o.selftest:
        return selftest()
    d16 = __import__("16_donor_breakdown")
    truth = d16.truth_pairs(o.truth)
    sm = pd.read_csv(o.samples, sep="\t")[["run_accession", "sample_title", "bioproject"]]
    sm = sm[sm.bioproject == o.cohort].reset_index(drop=True)
    L = 16569
    C, D, ALT, DEP = [], [], [], []
    for r, t in zip(sm.run_accession, sm.sample_title):
        a = pd.read_parquet(Path(o.alleles) / f"{r}_alleles.parquet")
        a = a[a.arm == "A"].sort_values("pos")
        assert len(a) == L
        cnt = a[list("ACGT")].values.astype(np.int64)
        ok = a.usable.values & (a.depth.values >= 100)
        ok &= ~np.isin(a.pos.values, [p for s, p in truth if s == t])
        C.append(cnt); D.append(a.depth.values.astype(np.int64))
        ALT.append(np.where(ok, a.alt_count.values, 0)); DEP.append(np.where(ok, a.depth.values, 0))
    C, D, ALT, DEP = map(np.array, (C, D, ALT, DEP))
    med = np.median(D, axis=0).astype(int)
    major = C.argmax(2)
    fixed = (C.max(2) / np.maximum(D, 1) >= 0.9) & (D >= 200)
    alpha = 0.01 / L
    rng = np.random.default_rng(o.seed)
    pairs = list(combinations(range(len(sm)), 2))
    pairs = [pairs[i] for i in rng.choice(len(pairs), size=min(o.pairs, len(pairs)), replace=False)]
    rows = []
    for x, y in pairs:
        dl = DEP.sum(0) - DEP[x] - DEP[y]
        eps = (ALT.sum(0) - ALT[x] - ALT[y]) / np.maximum(dl, 1)
        # Positions with no estimate (the map flags them as imputed) are not tested.
        both = fixed[x] & fixed[y] & (med >= 100) & (dl > 0)
        diff = both & (major[x] != major[y]); same = both & (major[x] == major[y])
        for f in FRACS:
            for kind, m in (("minor", diff), ("null", same)):
                idx = np.where(m)[0]
                if not len(idx):
                    continue
                mix = thin_mix(C[x][idx], C[y][idx], D[x][idx], D[y][idx], f, med[idx], rng)
                dep = mix.sum(1)
                non_major = dep - mix[np.arange(len(idx)), major[x][idx]]
                kmin = min_alt_reads(dep, eps[idx], alpha)
                kmin = np.asarray(kmin[0] if isinstance(kmin, tuple) else kmin)
                called = non_major >= kmin
                # Reads from either donor alone, unmixed, already crossing the threshold:
                # the call is that donor's own variation, not the method's error.
                own = np.zeros(len(idx), bool)
                for z in (x, y):
                    nm = D[z][idx] - C[z][idx][np.arange(len(idx)), major[x][idx]]
                    kz = np.asarray(min_alt_reads(D[z][idx], eps[idx], alpha))
                    own |= nm >= (kz[0] if kz.ndim > 1 else kz)
                lim = lod(med[idx], eps[idx], alpha, 0.8)
                rows.append(pd.DataFrame(dict(pair=f"{x}-{y}", f=f, kind=kind, pos=idx + 1,
                                              depth=dep, eps=eps[idx], limit=lim, called=called, own=called & own)))
    r = pd.concat(rows)
    out = Path(o.out); out.mkdir(parents=True, exist_ok=True)
    m = r[r.kind == "minor"].copy()
    m["ratio"] = pd.cut(m.f / m.limit, RATIO_BINS, right=False)
    tab = m.groupby("ratio", observed=True).called.agg(["mean", "size"]).rename(columns={"mean": "recall", "size": "n"})
    tab.to_csv(out / "mixture_recall_by_ratio.tsv", sep="\t")
    byf = m.groupby("f").called.agg(["mean", "size"]).rename(columns={"mean": "recall", "size": "n"})
    byf.to_csv(out / "mixture_recall_by_fraction.tsv", sep="\t")
    nl = r[r.kind == "null"]
    fpr = nl.groupby("f").agg(calls=("called", "sum"), explained_by_donor=("own", "sum"), sites=("called", "size"))
    fpr["unexplained"] = fpr.calls - fpr.explained_by_donor
    fpr["rate_unexplained"] = fpr.unexplained / fpr.sites
    fpr.to_csv(out / "mixture_false_positives.tsv", sep="\t")
    nl[nl.called & (nl.f == 0.05)].groupby("pos").agg(pairs_called=("pair", "nunique"), eps=("eps", "median"),
        depth=("depth", "median")).reset_index().sort_values("pairs_called", ascending=False).to_csv(
        out / "mixture_false_positive_positions.tsv", sep="\t", index=False)
    print(f"{len(pairs)} donor pairs; mean differing sites per pair {m.groupby('pair').pos.nunique().mean():.1f}")
    print("recall by f/limit (map promises >= 0.8 from ratio 1):\n", tab.to_string())
    print("\nrecall by true fraction:\n", byf.to_string())
    print("\nfalse positives at non-differing sites:\n", fpr.to_string())


if __name__ == "__main__":
    main()
