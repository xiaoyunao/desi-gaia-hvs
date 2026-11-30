#!/bin/bash
#SBATCH --account=desi
#SBATCH --constraint=cpu
#SBATCH --qos=debug
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --time=00:20:00
#SBATCH --job-name=hvs-recovery
#SBATCH --output=logs/recovery-%j.log

set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
vac=${DESI_DR1_VAC:-/global/cfs/cdirs/desi/public/dr1/vac/dr1}
python=${HVS_PYTHON:-/global/common/software/desi/perlmutter/desiconda/20260910-3.1.0/conda/bin/python}
gaia=${GAIA_DR3_HEALPIX:-/global/cfs/cdirs/cosmo/data/gaia/dr3/healpix}
"$python" -m hvs.recovery \
    --mws "$vac/mws/iron/v1.0/mwsall-pix-iron.fits" \
    --gaia "$gaia" "$@"
