#!/usr/bin/env python3
"""Revision 1 (R2 point 4): pool 18_spectrum.py output by cohort and chemistry.

Rates are mismatches over aligned bases of the same reference base (bq >= 20,
fixed differences excluded), on the rCRS forward strand. Two summaries:
  spectrum_by_class.tsv   rate of each of the 12 substitutions, per group
  spectrum_by_cycle.tsv   rate of the deamination-type (C>T, G>A), editing-type
                          (A>G, T>C) and all other substitutions by 10-cycle bin;
                          damage concentrates at read ends, sequencing error does not.
"""
import argparse
from pathlib import Path
import pandas as pd

DEAM = {("C", "T"), ("G", "A")}
EDIT = {("A", "G"), ("T", "C")}


def group_of(run, main, chem):
    if run in chem:
        return f"brain {chem[run]}"
    return {"PRJEB3366": "LCL", "PRJNA1051137": "muscle"}.get(main.get(run), "?")


def rates(d, keys):
    den = d[d.kind == "den"].groupby(keys + ["ref"]).n.sum().rename("den")
    mm = d[d.kind == "mm"].groupby(keys + ["ref", "alt"]).n.sum().rename("mm").reset_index()
    r = mm.merge(den.reset_index(), on=keys + ["ref"])
    r["rate"] = r.mm / r.den
    return r


def selftest():
    d = pd.DataFrame(dict(group="g", kind=["den", "mm", "den", "mm"], ref=["C", "C", "A", "A"],
                          alt=["", "T", "", "G"], bin=0, n=[1000, 5, 2000, 2]))
    r = rates(d, ["group"]).set_index(["ref", "alt"]).rate
    assert abs(r["C", "T"] - 0.005) < 1e-12 and abs(r["A", "G"] - 0.001) < 1e-12
    print("selftest ok")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--spectrum"); ap.add_argument("--out", default="results/tables")
    ap.add_argument("--selftest", action="store_true")
    o = ap.parse_args()
    if o.selftest:
        return selftest()
    main_ = pd.read_csv("config/samples.tsv", sep="\t").set_index("run_accession").bioproject.to_dict()
    chem = pd.read_csv("config/samples_chem.tsv", sep="\t").set_index("run_accession").chemistry.to_dict()
    fr = []
    for p in sorted(Path(o.spectrum).glob("*.tsv")):
        d = pd.read_csv(p, sep="\t", keep_default_na=False)
        d["run"] = p.stem; d["group"] = group_of(p.stem, main_, chem)
        fr.append(d)
    d = pd.concat(fr)
    out = Path(o.out); out.mkdir(parents=True, exist_ok=True)

    cl = rates(d, ["group"])
    cl["class"] = cl.ref + ">" + cl.alt
    wide = cl.pivot(index="class", columns="group", values="rate")
    wide.to_csv(out / "spectrum_by_class.tsv", sep="\t")

    # By cycle bin: denominators are all aligned bases of the relevant ref base.
    bins = rates(d, ["group", "bin"])
    pair = list(zip(bins.ref, bins.alt))
    bins["type"] = ["deamination C>T/G>A" if p in DEAM else "editing A>G/T>C" if p in EDIT else "other"
                    for p in pair]
    by = bins.groupby(["group", "bin", "type"]).agg(mm=("mm", "sum")).reset_index()
    den = d[d.kind == "den"].copy()
    den["type_ref"] = den.ref
    tot = {}
    for t, refs in (("deamination C>T/G>A", "CG"), ("editing A>G/T>C", "AT"), ("other", "ACGT")):
        x = den[den.ref.isin(list(refs))].groupby(["group", "bin"]).n.sum()
        # "other" spans all four bases, each with two non-deamination, non-editing targets
        tot[t] = x * (2 if t == "other" else 1)
    by["den"] = [tot[t].get((g, b), float("nan")) for g, b, t in zip(by.group, by.bin, by.type)]
    by["rate"] = by.mm / by.den
    cyc = by.pivot_table(index=["type", "bin"], columns="group", values="rate")
    cyc.to_csv(out / "spectrum_by_cycle.tsv", sep="\t")

    pd.set_option("display.width", 200)
    print("rate per substitution class (x1e-4):")
    print((wide * 1e4).round(2).to_string())
    print("\nread-end enrichment (bin 0 rate / median of bins 2-7), by type:")
    for t, g in by.groupby("type"):
        p = g.pivot(index="bin", columns="group", values="rate")
        print(t, (p.loc[0] / p.loc[2:7].median()).round(2).to_dict())
    print("\nlast full bin (cycles 70-79 / 90-99) vs middle:")
    for t, g in by.groupby("type"):
        p = g.pivot(index="bin", columns="group", values="rate")
        print(t, {c: round(p.loc[7 if c == "LCL" else 9, c] / p.loc[2:6, c].median(), 2) for c in p.columns})


if __name__ == "__main__":
    main()
