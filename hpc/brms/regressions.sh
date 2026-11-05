#!/bin/bash
#SBATCH --account=DeiC-KU-L04
#SBATCH --job-name=regressions
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=../logs/%x_%j.out
#
# regressions.sh : the genome-wide rate contrasts (16), their age interactions (16c) and the
# age slopes (16d), primary and sensitivity modes, by MCMCglmm, in the shared R container.
# Usage, from hpc/brms:  sbatch regressions.sh
set -uo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
T=/faststorage/project/DeiC-KU-L04/dduchene/tools
IMG=/faststorage/project/DeiC-KU-L04/shared_software/containers/r-ver_4.4.1.sif
cd ../../scripts
st=$(date +%s); rc=0
for job in "16_rate_contrasts:" "16_rate_contrasts:gen" "16_rate_contrasts:gc" \
           "16c_age_interactions:" "16c_age_interactions:gen" "16c_age_interactions:gc" \
           "16d_age_slopes:"; do
  s=${job%%:*}; sens=${job#*:}
  echo "==== $s ${sens:-primary}"
  apptainer exec --env R_LIBS_USER=$T/Rlib,SENS=$sens $IMG Rscript "$s.Rscript" || rc=$?
done
echo "rc $rc in $(( $(date +%s) - st )) s"; exit $rc
