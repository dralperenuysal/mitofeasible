#!/bin/bash
# Revision 1 (R2 point 2): HISAT2 indexes of the same two references STAR used
# (A: as distributed, B: NUMT-masked), so the aligner is the only difference.
#   cd "$MTCOV_ROOT"; sbatch --array=0-1 ~/mtcovmap/scripts/20_hisat2_index.slurm
#SBATCH --job-name=mtcov_h2idx
#SBATCH --partition=barbun
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=20
#SBATCH --time=12:00:00
#SBATCH --output=logs/h2idx_%A_%a.out
#SBATCH --error=logs/h2idx_%A_%a.err
set -euo pipefail
command -v apptainer >/dev/null || { echo "apptainer yok: $(hostname)" >&2; exit 1; }
: "${MTCOV_REPO:?}"
source "$MTCOV_REPO/scripts/_env.sh"
G=$([ "${SLURM_ARRAY_TASK_ID:?}" = 0 ] && echo A || echo B)
OUT=$ROOT/index/hisat2_$G
[ -f "$OUT/done" ] && { echo "have $G"; exit 0; }
mkdir -p "$OUT"
$APPT hisat2-build -p 20 "$ROOT/ref/genome_$G.fa" "$OUT/genome"
touch "$OUT/done"
