#!/bin/bash
#SBATCH --account=desi
#SBATCH --constraint=cpu
#SBATCH --qos=debug
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --time=00:15:00
#SBATCH --job-name=hvs-orbits
#SBATCH --output=logs/orbits-%j.log

set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
: "${HVS_ORBIT_PYTHON:?Set HVS_ORBIT_PYTHON to a Python with gala, astropy, and scipy}"
"$HVS_ORBIT_PYTHON" -m hvs.orbits "$@"
