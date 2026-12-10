#!/bin/bash
# Revision 1 (R2 point 5), positive control for 22_bacterial_competition.slurm.
# The five panel genomes are tiled into 100 bp reads (step 25, both strands) and
#  1. aligned with STAR to the unmasked genome (arm A) with the published
#     settings AND with STAR's true defaults: how many land on chrM at all?
#  2. put through the same HISAT2 competitive step: are they called bacterial?
#   cd "$MTCOV_ROOT"; sbatch ~/mtcovmap/scripts/24_bacterial_control.slurm
#SBATCH --job-name=mtcov_bctl
#SBATCH --partition=barbun
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=20
#SBATCH --time=02:00:00
#SBATCH --output=logs/bctl_%j.out
#SBATCH --error=logs/bctl_%j.err
set -euo pipefail
command -v apptainer >/dev/null || { echo "apptainer yok: $(hostname)" >&2; exit 1; }
: "${MTCOV_REPO:?}"
source "$MTCOV_REPO/scripts/_env.sh"
W=$ROOT/bacteria/control; mkdir -p "$W"; cd "$ROOT"
$APPT python3 - "$ROOT/ref/bacteria" "$W/tiles.fq" <<'PY'
import sys, glob
comp = str.maketrans("ACGTN", "TGCAN")
with open(sys.argv[2], "w") as o:
    for f in sorted(glob.glob(sys.argv[1] + "/GCF_*.fna")):
        sp = f.rsplit("/", 1)[1].replace(".fna", "")
        seqs, name = {}, None
        for l in open(f):
            if l.startswith(">"): name = l[1:].split()[0]; seqs[name] = []
            else: seqs[name].append(l.strip().upper())
        for n, s in seqs.items():
            s = "".join(s)
            for i in range(0, len(s) - 100, 25):
                r = s[i:i + 100]
                if "N" in r: continue
                for k, x in (("f", r), ("r", r.translate(comp)[::-1])):
                    o.write(f"@{sp}|{n}|{i}|{k}\n{x}\n+\n{'I' * 100}\n")
PY
echo "tiles: $(( $(wc -l < "$W/tiles.fq") / 4 ))"
for cfg in published stardef; do
    extra=""
    [ $cfg = published ] && extra="--outFilterMultimapNmax 20 --outFilterMismatchNoverLmax 0.04 --alignSJDBoverhangMin 1"
    $APPT STAR --genomeDir "$ROOT/index/genome_A" --runThreadN 20 --readFilesIn "$W/tiles.fq" \
        --outFileNamePrefix "$W/${cfg}_" --outSAMtype BAM Unsorted --outSAMattributes NH HI AS nM NM MD $extra
    $APPT samtools view -F 0x904 "$W/${cfg}_Aligned.out.bam" chrM 2>/dev/null || true
    n=$($APPT samtools view -c -F 0x904 "$W/${cfg}_Aligned.out.bam")
    m=$($APPT samtools view -F 0x904 "$W/${cfg}_Aligned.out.bam" | awk '$3=="chrM"' | wc -l)
    echo -e "$cfg\taligned_primary\t$n\tprimary_on_chrM\t$m" | tee -a "$W/summary.tsv"
    $APPT samtools view -F 0x904 "$W/${cfg}_Aligned.out.bam" | awk '$3=="chrM"{print $1,$4,$5,$6}' > "$W/${cfg}_chrM_hits.txt"
done
$APPT hisat2 -p 20 --no-spliced-alignment --no-unal -x "$ROOT/ref/bacteria/idx/panel" -U "$W/tiles.fq" 2> "$W/hisat2.log" \
  | $APPT samtools view -F 0x904 - | awk '{n[$3=="chrM"?"chrM":"bacteria"]++} END{printf "competitive\tbacteria\t%d\tchrM\t%d\n", n["bacteria"], n["chrM"]}' \
  | tee -a "$W/summary.tsv"
rm -f "$W"/*_Aligned.out.bam
echo done
