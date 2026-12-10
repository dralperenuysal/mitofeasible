#!/bin/bash
# Substitution spectrum for all 98 libraries: one node, 20 samples at a time.
#   cd "$MTCOV_ROOT"; sbatch ~/mtcovmap/scripts/18_spectrum.slurm
#SBATCH --job-name=mtcov_spec
#SBATCH --partition=barbun
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=20
#SBATCH --time=12:00:00
#SBATCH --output=logs/spec_%j.out
#SBATCH --error=logs/spec_%j.err
set -euo pipefail
command -v apptainer >/dev/null || { echo "apptainer yok: $(hostname)" >&2; exit 1; }
: "${MTCOV_REPO:?}"
source "$MTCOV_REPO/scripts/_env.sh"
mkdir -p "$ROOT/spectrum"
cd "$REPO"
export ROOT REPO APPT
ls "$ROOT"/alleles/*_alleles.parquet | sed 's#.*/##; s#_alleles.parquet##' |
xargs -P 20 -I{} bash -c '
  [ -s "$ROOT/spectrum/{}.tsv" ] && exit 0
  $APPT python3 scripts/18_spectrum.py --bam "$ROOT/bam/{}_A_chrM.bam" \
      --ref "$ROOT/ref/chrM_rCRS.fa" --alleles "$ROOT/alleles/{}_alleles.parquet" \
      --out "$ROOT/spectrum/{}.tsv"'
