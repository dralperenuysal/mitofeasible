#!/bin/bash
# Revision 1 (R2 point 2): is the error floor or the NUMT effect an artefact of
# the aligner or of the STAR settings? Each primary-cohort sample is realigned
#   stardef  STAR 2.7.11b with its true defaults (the published run set
#            outFilterMultimapNmax 20, outFilterMismatchNoverLmax 0.04,
#            alignSJDBoverhangMin 1; here all three are left to STAR)
#   hisat2   HISAT2 with its defaults
# against both references (A, B). chrM is extracted and duplicate-marked exactly
# as in 03_align.sh, then counted exactly as in 07a, so only the aligner differs.
#
#   cd "$MTCOV_ROOT"; sbatch --array=1-30 ~/mtcovmap/scripts/20_aligner_sensitivity.slurm
#SBATCH --job-name=mtcov_sens
#SBATCH --partition=barbun
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=20
#SBATCH --time=12:00:00
#SBATCH --output=logs/sens_%A_%a.out
#SBATCH --error=logs/sens_%A_%a.err
set -euo pipefail
ulimit -n "$(ulimit -Hn)" 2>/dev/null || true
command -v apptainer >/dev/null || { echo "apptainer yok: $(hostname)" >&2; exit 1; }
: "${MTCOV_REPO:?}"
source "$MTCOV_REPO/scripts/_env.sh"
ROW=${SLURM_ARRAY_TASK_ID:?}
T=20
RUN=$($APPT python3 -c "import pandas as pd; print(pd.read_csv('$REPO/config/samples.tsv', sep='\t', dtype=str).iloc[$ROW-1]['run_accession'])")
FQ=$ROOT/fastq/$RUN
W=$ROOT/sens/$RUN; OUT=$ROOT/alleles_sens
mkdir -p "$W" "$OUT"
cd "$REPO"

for cfg in stardef hisat2; do
  for g in A B; do
    tag=${cfg}_$g
    [ -f "$OUT/${RUN}_${tag}.parquet" ] && { echo "have $RUN $tag"; continue; }
    bam=$W/${tag}.bam
    if [ "$cfg" = stardef ]; then
        $APPT STAR --genomeDir "$ROOT/index/genome_$g" --runThreadN $T \
            --outBAMsortingThreadN 8 --limitBAMsortRAM 48000000000 \
            --readFilesIn "$FQ/${RUN}_1.fastq.gz" "$FQ/${RUN}_2.fastq.gz" --readFilesCommand zcat \
            --outFileNamePrefix "$W/${tag}_" --outSAMtype BAM SortedByCoordinate \
            --outSAMattributes NH HI AS nM NM MD
        mv "$W/${tag}_Aligned.sortedByCoord.out.bam" "$bam"
    else
        $APPT hisat2 -p $T -x "$ROOT/index/hisat2_$g/genome" \
            -1 "$FQ/${RUN}_1.fastq.gz" -2 "$FQ/${RUN}_2.fastq.gz" 2> "$W/${tag}.log" \
          | $APPT samtools sort -@ 8 -m 2G -o "$bam" -
    fi
    $APPT samtools index -@ $T "$bam"
    mt=$W/${tag}_chrM.bam
    $APPT samtools view -b -@ $T "$bam" chrM \
        | $APPT samtools collate -u -O -@ $T - \
        | $APPT samtools fixmate -m -u -@ $T - - \
        | $APPT samtools sort -u -@ $T - \
        | $APPT samtools markdup -@ $T - "$mt"
    $APPT samtools index "$mt"
    printf '%s\t%s\ttotal\t%s\n%s\t%s\tchrM\t%s\n' "$RUN" "$tag" "$($APPT samtools view -c -@ $T "$bam")" \
        "$RUN" "$tag" "$($APPT samtools view -c -@ $T "$mt")" > "$OUT/${RUN}_${tag}.counts"
    $APPT python3 - "$mt" "$ROOT/ref/chrM_rCRS.fa" "$RUN" "$tag" "$OUT/${RUN}_${tag}.parquet" <<'PY'
import sys
sys.path.insert(0, "scripts")
a = __import__("07a_allele_counts")
bam, ref, run, tag, out = sys.argv[1:]
r = a.read_reference(ref)
a.to_frame(a.count_alleles(bam, r, 20), r, run, tag, [3107]).to_parquet(out, index=False)
PY
    rm -f "$bam" "$bam.bai"
  done
done
echo "done $RUN"
