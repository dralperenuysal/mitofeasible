#!/usr/bin/env python3
"""Revision 1 (R2 point 2): do the error floor and the NUMT effect depend on the aligner?

Primary cohort (30 LCL), three alignments of each sample against both references:
  published  STAR, outFilterMultimapNmax 20 / MismatchNoverLmax 0.04 / SJDBoverhangMin 1
  stardef    STAR with its true defaults (10 / 0.3 / 3)
  hisat2     HISAT2 with its defaults
All counted by the same pileup (07a), so the comparison is like for like:
  epsilon   07's DNA-anchored estimator on arm A, compared with the published one
  limit     detection limit at the cohort median depth of each alignment
  NUMT      positions whose per-million depth moves >= 5% between A and B in at
            least half the donors (05's rule), the share that move UP, and the
            Jaccard overlap with the published alignment's set
"""
import argparse, importlib.util, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import _config  # noqa: E402
from mitofeasible import lod  # noqa: E402


def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, HERE / fname)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


def numt_set(depthA, depthB, sizeA, sizeB, t=0.05, min_frac=0.5):
    """depth*: (donors, L) raw depth; size*: (donors,) library size. Returns (affected, share_up)."""
    a = depthA / sizeA[:, None] * 1e6
    b = depthB / sizeB[:, None] * 1e6
    with np.errstate(divide="ignore", invalid="ignore"):
        rel = np.where(a > 0, (b - a) / a, np.nan)
    affected = (np.abs(rel) >= t).mean(0) >= min_frac
    up = (np.nanmedian(rel[:, affected], 0) > 0).mean() if affected.any() else np.nan
    return affected, up


def selftest():
    A = np.array([[100, 100, 100], [100, 100, 100]], float)
    B = np.array([[100, 120, 100], [100, 130, 101]], float)
    aff, up = numt_set(A, B, np.array([1e6, 1e6]), np.array([1e6, 1e6]))
    assert aff.tolist() == [False, True, False] and up == 1.0, (aff, up)
    print("selftest ok")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="config/params.yaml")
    ap.add_argument("--sens"); ap.add_argument("--stats"); ap.add_argument("--truth")
    ap.add_argument("--out", default="results/tables"); ap.add_argument("--selftest", action="store_true")
    o = ap.parse_args()
    if o.selftest:
        return selftest()
    c = _config.load(o.config); f = c["feasibility"]
    alpha, power = f["alpha"] / f["n_tests"], f["power"]
    m07 = _load("m07", "07_feasibility_map.py")
    sm = pd.read_csv("config/samples.tsv", sep="\t")
    sm = sm[sm.bioproject == f["epsilon_source_cohort"]]
    runs = sm.run_accession.tolist()
    truth, _ = m07.truth_nonref(o.truth)
    counts = Path(f["counts_dir"])

    def size(run, tag, d):
        t = pd.read_csv(Path(d) / f"{run}_{tag}.counts", sep="\t", header=None)
        return float(t[t[2] == "total"][3].iloc[0])

    tabs = {}
    for cfg in ("published", "stardef", "hisat2"):
        fr = {}
        for g in "AB":
            if cfg == "published":
                al = pd.concat([pd.read_parquet(counts / f"{r}_alleles.parquet").query("arm == @g") for r in runs])
                sz = np.array([size(r, g, o.stats) for r in runs])
            else:
                al = pd.concat([pd.read_parquet(Path(o.sens) / f"{r}_{cfg}_{g}.parquet") for r in runs])
                sz = np.array([size(r, f"{cfg}_{g}", o.sens) for r in runs])
            al = al.assign(arm=g)
            fr[g] = (al, sz)
        tabs[cfg] = fr

    rows, eps = [], {}
    for cfg, fr in tabs.items():
        alA = fr["A"][0]
        e = m07.estimate_epsilon(alA, sm, truth, f)
        med = alA.groupby("pos").depth.median()
        e = e.merge(med.rename("median_depth").reset_index(), on="pos")
        e["limit"] = lod(np.floor(e.median_depth.values), e.epsilon.values, alpha, power)
        eps[cfg] = e
        D = {g: fr[g][0].pivot(index="run_accession", columns="pos", values="depth").loc[runs].values.astype(float)
             for g in "AB"}
        aff, up = numt_set(D["A"], D["B"], fr["A"][1], fr["B"][1])
        rows.append(dict(alignment=cfg, chrM_share_A=np.median([
                            alA[alA.run_accession == r].depth.sum() for r in runs]) / 1,
                         median_depth=float(med.median()), median_epsilon=float(e.epsilon.median()),
                         median_limit=float(np.nanmedian(e.limit)), numt_affected=int(aff.sum()),
                         numt_share_up=up, _aff=aff))
    base = rows[0]["_aff"]
    for r in rows:
        a = r.pop("_aff")
        r["numt_jaccard_vs_published"] = (a & base).sum() / max((a | base).sum(), 1)
        r.pop("chrM_share_A")
    res = pd.DataFrame(rows)
    for cfg in ("stardef", "hisat2"):
        j = eps["published"].merge(eps[cfg], on="pos", suffixes=("_p", "_x"))
        pos = (j.epsilon_p > 0) & (j.epsilon_x > 0)
        ratio = j.limit_x / j.limit_p
        res.loc[res.alignment == cfg, "epsilon_spearman_vs_published"] = spearmanr(j.epsilon_p, j.epsilon_x)[0]
        res.loc[res.alignment == cfg, "epsilon_pearson_log_vs_published"] = np.corrcoef(
            np.log10(j.epsilon_p[pos]), np.log10(j.epsilon_x[pos]))[0, 1]
        res.loc[res.alignment == cfg, "limit_median_ratio"] = float(np.nanmedian(ratio))
        res.loc[res.alignment == cfg, "limit_changed_2x"] = int(((ratio >= 2) | (ratio <= .5)).sum())
        j.to_csv(Path(o.out) / f"aligner_sensitivity_{cfg}_per_position.tsv", sep="\t", index=False)
    out = Path(o.out); out.mkdir(parents=True, exist_ok=True)
    res.to_csv(out / "aligner_sensitivity.tsv", sep="\t", index=False)

    # Reference bias: at variants the donor's DNA confirms and the published
    # alignment sees as homoplasmic (>= 0.9), what fraction does each aligner keep?
    rows = []
    title = dict(zip(sm.run_accession, sm.sample_title))
    base = tabs["published"]["A"][0].set_index(["run_accession", "pos"])
    for cfg in ("stardef", "hisat2"):
        x = tabs[cfg]["A"][0].set_index(["run_accession", "pos"])
        for (r, p_), b in base[base.alt_frac >= 0.9].iterrows():
            if (title[r], p_) in truth and b.depth >= 100:
                rows.append(dict(alignment=cfg, donor=title[r], pos=p_, af_published=b.alt_frac,
                                 af=x.loc[(r, p_), "alt_frac"], depth_ratio=x.loc[(r, p_), "depth"] / b.depth))
    v = pd.DataFrame(rows)
    v.to_csv(out / "aligner_variant_retention.tsv", sep="\t", index=False)
    vs = v.groupby("alignment").agg(variants=("pos", "size"), below_0_9=("af", lambda a: int((a < .9).sum())),
                                    below_0_5=("af", lambda a: int((a < .5).sum())),
                                    median_depth_ratio=("depth_ratio", "median"))
    vs.to_csv(out / "aligner_variant_retention_summary.tsv", sep="\t")
    print(vs.to_string())
    pd.set_option("display.width", 250)
    print(res.to_string(index=False))


if __name__ == "__main__":
    main()
