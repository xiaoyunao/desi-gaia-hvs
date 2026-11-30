#!/bin/bash
#SBATCH --account=desi
#SBATCH --constraint=cpu
#SBATCH --qos=debug
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=00:25:00
#SBATCH --job-name=hvs-dr1
#SBATCH --output=logs/dr1-%j.log

set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
vac=${DESI_DR1_VAC:-/global/cfs/cdirs/desi/public/dr1/vac/dr1}
python=${HVS_PYTHON:-/global/common/software/desi/perlmutter/desiconda/20260910-3.1.0/conda/bin/python}
output="results/dr1-${SLURM_JOB_ID}"
/usr/bin/time -v "$python" -m hvs.scan \
    --mws "$vac/mws/iron/v1.0/mwsall-pix-iron.fits" \
    --specdis "$vac/mws-specdis/v2.1/iron-yr1-v2.1.fits" \
    --out "$output" "$@"
