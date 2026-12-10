#!/bin/bash
# Revision 1 (R2 point 5): could non-human reads sit on chrM and raise the floor?
# Every read in each arm-A chrM BAM is re-aligned, unspliced, with HISAT2 against
# rCRS together with bacteria that share homology with mtDNA or are common reagent
# contaminants: Paracoccus denitrificans PD1222, E. coli K-12 MG1655, Cutibacterium
# acnes KPA171202, Bradyrhizobium diazoefficiens USDA 110, Ralstonia pickettii s8.
# A read whose best placement is bacterial is a candidate non-human read; its
# original chrM position is carried in the read name, so its effect on the floor
# can be located.
#   cd "$MTCOV_ROOT"; sbatch ~/mtcovmap/scripts/22_bacterial_competition.slurm
#SBATCH --job-name=mtcov_bact
#SBATCH --partition=barbun
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=20
#SBATCH --time=24:00:00
#SBATCH --output=logs/bact_%j.out
#SBATCH --error=logs/bact_%j.err
set -euo pipefail
command -v apptainer >/dev/null || { echo "apptainer yok: $(hostname)" >&2; exit 1; }
: "${MTCOV_REPO:?}"
source "$MTCOV_REPO/scripts/_env.sh"
B=$ROOT/ref/bacteria; O=$ROOT/bacteria; IDX=$B/idx/panel
mkdir -p "$O" "$B/idx"; cd "$ROOT"
if [ ! -f "$B/idx/done" ]; then
    cat "$ROOT/ref/chrM_rCRS.fa" "$B"/*.fna > "$B/panel.fa"
    $APPT hisat2-build -p 20 "$B/panel.fa" "$IDX"
    touch "$B/idx/done"
fi
export APPT IDX O
ls bam/*_A_chrM.bam | xargs -P 5 -I{} bash -c '
  f={}; r=$(basename $f _A_chrM.bam)
  [ -s "$O/$r.counts" ] && exit 0
  $APPT samtools view -F 0x900 "$f" \
    | awk -v OFS="\n" "{print \"@\"\$1\"|\"\$4, \$10, \"+\", \$11}" \
    | $APPT hisat2 -p 4 --no-spliced-alignment --no-unal -x "$IDX" -U - 2> "$O/$r.log" \
    | $APPT samtools view -F 0x900 - \
    | awk -v r=$r -v B="$O/$r.bact.tsv" "BEGIN{OFS=\"\t\"} {n[\$3==\"chrM\"?\"chrM\":\"bacteria\"]++} \$3!=\"chrM\"{print \$1,\$3,\$5,\$6 > B} END{print r, n[\"chrM\"]+0, n[\"bacteria\"]+0}" \
    > "$O/$r.counts.tmp" && mv "$O/$r.counts.tmp" "$O/$r.counts"'
cat "$O"/*.counts > "$O/all_counts.tsv"
echo done
