#!/usr/bin/env python3
"""Revision 1 (R2 point 3): does the mtDNA contamination Haplocheck flags move the floors?

Reads 21_contamination.slurm's haplocheck.txt, then recomputes every floor with
the flagged libraries removed, using the published estimators unchanged:
  primary cohort   07's DNA-anchored epsilon (pooled over DNA-reference donors)
  chemistry cohort 12's pooled DNA-free floor and detection limit, per chemistry
A flagged block is dropped from both chemistries so the paired design is kept.
"""
import argparse, importlib.util, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import _config  # noqa: E402


def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, HERE / fname)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


def read_haplocheck(path):
    h = pd.read_csv(path, sep="\t")
    h.columns = ["sample", "status", "level", "distance", "coverage"]
    h["run_accession"] = h["sample"].str.replace("_A_chrM.bam", "", regex=False)
    return h


def compare(a, b, key, col):
    j = a[[key, col]].merge(b[[key, col]], on=key, suffixes=("_all", "_clean")).dropna()
    j = j[(j[f"{col}_all"] > 0) & (j[f"{col}_clean"] > 0)]
    r = j[f"{col}_clean"] / j[f"{col}_all"]
    return dict(n=len(j), spearman=spearmanr(j[f"{col}_all"], j[f"{col}_clean"])[0],
                median_ratio=float(r.median()), n_changed_2x=int(((r >= 2) | (r <= .5)).sum()))


def selftest():
    import tempfile
    t = tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False)
    t.write('"Sample"\t"Contamination Status"\t"Contamination Level"\t"Distance"\t"Sample Coverage"\n'
            '"R1_A_chrM.bam"\t"YES"\t"0.1"\t"2"\t"100"\n')
    t.close()
    h = read_haplocheck(t.name)
    assert h.run_accession.tolist() == ["R1"] and h.status.tolist() == ["YES"]
    print("selftest ok")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="config/params.yaml")
    ap.add_argument("--haplocheck"); ap.add_argument("--truth")
    ap.add_argument("--out", default="results/tables"); ap.add_argument("--selftest", action="store_true")
    o = ap.parse_args()
    if o.selftest:
        return selftest()
    c = _config.load(o.config)
    f, r = c["feasibility"], c["replication"]
    alpha, power = f["alpha"] / f["n_tests"], f["power"]
    h = read_haplocheck(o.haplocheck)
    bad = set(h.run_accession[h.status == "YES"])
    counts = Path(f["counts_dir"])
    out = Path(o.out); out.mkdir(parents=True, exist_ok=True)
    h.to_csv(out / "haplocheck_contamination.tsv", sep="\t", index=False)
    rows = []

    # Primary cohort: DNA-anchored epsilon with and without flagged donors.
    m07 = _load("m07", "07_feasibility_map.py")
    sm = pd.read_csv("config/samples.tsv", sep="\t")
    al = pd.concat([pd.read_parquet(counts / f"{x}_alleles.parquet") for x in sm.run_accession])
    truth, _ = m07.truth_nonref(o.truth)
    e_all = m07.estimate_epsilon(al, sm, truth, f)
    e_cln = m07.estimate_epsilon(al[~al.run_accession.isin(bad)], sm, truth, f)
    nflag = len(bad & set(sm.run_accession[sm.bioproject == f["epsilon_source_cohort"]]))
    rows.append(dict(cohort="primary (LCL)", flagged=nflag, quantity="epsilon",
                     **compare(e_all, e_cln, "pos", "epsilon")))

    # Chemistry cohort: drop every block with a flagged library, from both arms.
    m12 = _load("m12", "12_chemistry.py")
    cs = pd.read_csv("config/samples_chem.tsv", sep="\t")
    ca = pd.concat([pd.read_parquet(counts / f"{x}_alleles.parquet") for x in cs.run_accession])
    bad_blocks = set(cs.block[cs.run_accession.isin(bad)])
    cs_cln = cs[~cs.block.isin(bad_blocks)]
    l_all = m12.limits(ca, cs, r, alpha, power, "pooled")
    l_cln = m12.limits(ca[ca.run_accession.isin(cs_cln.run_accession)], cs_cln, r, alpha, power, "pooled")
    summ = []
    for chem in sorted(cs.chemistry.unique()):
        A, B = l_all[l_all.chemistry == chem], l_cln[l_cln.chemistry == chem]
        for q in ("surrogate", "min_detectable_af"):
            rows.append(dict(cohort=f"chemistry: {chem}", flagged=len(bad_blocks), quantity=q,
                             **compare(A, B, "pos", q)))
        summ.append(dict(chemistry=chem, blocks_all=cs[cs.chemistry == chem].block.nunique(),
                         blocks_clean=cs_cln[cs_cln.chemistry == chem].block.nunique(),
                         median_floor_all=A.surrogate.median(), median_floor_clean=B.surrogate.median(),
                         median_lod_all=A.min_detectable_af.median(), median_lod_clean=B.min_detectable_af.median()))
    s = pd.DataFrame(summ).set_index("chemistry")
    ratio = lambda col: s.loc["rrna_depleted", col] / s.loc["polya", col]
    res = pd.DataFrame(rows)
    res.to_csv(out / "contamination_impact.tsv", sep="\t", index=False)
    s.to_csv(out / "contamination_impact_chemistry.tsv", sep="\t")
    print(f"flagged libraries: {len(bad)}; flagged chemistry blocks dropped: {sorted(bad_blocks)}")
    print(res.to_string(index=False))
    print(s.to_string())
    print(f"rRNA/polyA median LOD ratio: all {ratio('median_lod_all'):.2f}  clean {ratio('median_lod_clean'):.2f}")


if __name__ == "__main__":
    main()
