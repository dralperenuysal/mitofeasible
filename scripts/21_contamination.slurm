#!/bin/bash
# Revision 1 (R2 point 3): mtDNA cross-contamination with Haplocheck 1.3.3, on
# mutserve 2.0.3 calls (level 0.01, its defaults otherwise) from every arm-A chrM
# BAM. Both jars are fetched into $ROOT/tools (no conda, no pip) and run with the
# container's Java.
#   cd "$MTCOV_ROOT"; sbatch ~/mtcovmap/scripts/21_contamination.slurm
#SBATCH --job-name=mtcov_hcheck
#SBATCH --partition=barbun
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=20
#SBATCH --time=12:00:00
#SBATCH --output=logs/hcheck_%j.out
#SBATCH --error=logs/hcheck_%j.err
set -euo pipefail
command -v apptainer >/dev/null || { echo "apptainer yok: $(hostname)" >&2; exit 1; }
: "${MTCOV_REPO:?}"
source "$MTCOV_REPO/scripts/_env.sh"
T=$ROOT/tools; O=$ROOT/contamination
mkdir -p "$O"; cd "$ROOT"
rm -rf contam_test
$APPT java -jar "$T/mutserve/mutserve.jar" call --reference "$ROOT/ref/chrM_rCRS.fa" \
    --contig-name chrM --level 0.01 --threads 20 --output "$O/all_A.vcf.gz" bam/*_A_chrM.bam
$APPT java -jar "$T/haplocheck/haplocheck.jar" --raw --out "$O/haplocheck.txt" "$O/all_A.vcf.gz"
echo done
