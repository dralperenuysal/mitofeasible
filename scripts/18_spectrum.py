#!/usr/bin/env python3
"""Revision 1 (R2 point 4): substitution spectrum and read-position profile.

Post-mortem degradation, deamination and RNA editing leave signatures that sequencing
error does not: C>T / G>A excess, A>G (editing), and enrichment at read ends. This
counts, for one sample's arm-A chrM BAM, every mismatch against rCRS (from the MD tag)
and the aligned bases at risk, keyed by
    ref base, read base, cycle bin (10 cycles), read strand, mate.
The pileup the error floor uses is not reused: the pileup has no read-cycle.
Positions where the sample carries a fixed difference (alt fraction >= 0.1 in its
allele table) are excluded, so haplogroup variants do not masquerade as substitutions.
One sample per call; 19_spectrum_aggregate.py pools them.
"""
import argparse, re
from pathlib import Path
import numpy as np
import pandas as pd

BASES = "ACGT"
MD_RE = re.compile(r"(\d+)|(\^[A-Z]+)|([A-Z])")
NB = 11     # cycle bins 0-9 ... 100+


def aligned_pairs(cigar, rstart):
    """(qpos, rpos) arrays of M/=/X bases from a pysam cigartuples list."""
    q = r = 0
    qs, rs = [], []
    for op, n in cigar:
        if op in (0, 7, 8):
            qs.append(np.arange(q, q + n)); rs.append(np.arange(rstart + r, rstart + r + n))
            q += n; r += n
        elif op in (1, 4):
            q += n
        elif op in (2, 3):
            r += n
    if not qs:
        return np.empty(0, int), np.empty(0, int)
    return np.concatenate(qs), np.concatenate(rs)


def md_mismatch_idx(md):
    """Indices (into the M-base sequence) of mismatches, and the ref letters there."""
    k, idx, letters = 0, [], []
    for num, dele, mm in MD_RE.findall(md):
        if num:
            k += int(num)
        elif mm:
            idx.append(k); letters.append(mm); k += 1
    return np.array(idx, int), letters


def selftest():
    q, r = aligned_pairs([(4, 2), (0, 3), (1, 1), (0, 2), (2, 2), (0, 1)], 100)
    assert q.tolist() == [2, 3, 4, 6, 7, 8] and r.tolist() == [100, 101, 102, 103, 104, 107], (q, r)
    i, l = md_mismatch_idx("1A3^CC0T2")
    assert i.tolist() == [1, 5] and l == ["A", "T"], (i, l)
    print("selftest ok")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bam"); ap.add_argument("--ref"); ap.add_argument("--alleles")
    ap.add_argument("--out"); ap.add_argument("--min-bq", type=int, default=20)
    ap.add_argument("--selftest", action="store_true")
    o = ap.parse_args()
    if o.selftest:
        return selftest()
    import pysam
    ref = "".join(l.strip() for l in open(o.ref) if not l.startswith(">")).upper()
    ref_idx = np.array([BASES.find(b) for b in ref])
    al = pd.read_parquet(o.alleles)
    al = al[al.arm == "A"]
    bad = np.zeros(len(ref), bool)
    bad[al.pos[(al.alt_frac >= 0.1) | ~al.usable].values - 1] = True
    bad |= ref_idx < 0                                   # N placeholder at 3107
    den = np.zeros((4, NB, 2, 2), np.int64)              # ref, bin, rev, mate
    mm = np.zeros((4, 4, NB, 2, 2), np.int64)            # ref, alt, bin, rev, mate
    nread = 0
    with pysam.AlignmentFile(o.bam, "rb") as b:
        for rd in b.fetch("chrM"):
            if rd.is_unmapped or rd.is_secondary or rd.is_supplementary or not rd.has_tag("MD"):
                continue
            nread += 1
            q, r = aligned_pairs(rd.cigartuples, rd.reference_start)
            ok = (r < len(ref)) & ~bad[np.minimum(r, len(ref) - 1)]
            qual = np.asarray(rd.query_qualities)
            ok &= qual[q] >= o.min_bq
            L = rd.query_length
            rev, mate = int(rd.is_reverse), int(rd.is_read2)
            cyc = np.minimum((L - 1 - q if rev else q) // 10, NB - 1)
            np.add.at(den, (ref_idx[r[ok]], cyc[ok], rev, mate), 1)
            mi, _ = md_mismatch_idx(rd.get_tag("MD"))
            if len(mi):
                mi = mi[mi < len(q)]
                sel = mi[ok[mi]]
                if len(sel):
                    seq = rd.query_sequence
                    alt = np.array([BASES.find(seq[x]) for x in q[sel]])
                    keep = alt >= 0
                    sel, alt = sel[keep], alt[keep]
                    np.add.at(mm, (ref_idx[r[sel]], alt, cyc[sel], rev, mate), 1)
    rows = []
    for ri in range(4):
        for bi in range(NB):
            for rv in range(2):
                for mt in range(2):
                    n = den[ri, bi, rv, mt]
                    if n:
                        rows.append(("den", BASES[ri], "", bi, rv, mt, int(n)))
                    for ai in range(4):
                        c = mm[ri, ai, bi, rv, mt]
                        if c and ai != ri:
                            rows.append(("mm", BASES[ri], BASES[ai], bi, rv, mt, int(c)))
    df = pd.DataFrame(rows, columns=["kind", "ref", "alt", "bin", "rev", "mate", "n"])
    Path(o.out).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(o.out, sep="\t", index=False)
    print(f"{o.bam}: {nread} reads, {df[df.kind=='mm'].n.sum()} mismatches / {df[df.kind=='den'].n.sum()} bases")


if __name__ == "__main__":
    main()
