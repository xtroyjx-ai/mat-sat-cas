#!/bin/bash
# SLURM job template for one SIESTA run (docs/dft_protocol.md). Adjust partition, account and
# module names to the cluster; the resource numbers are starting estimates for a 40-atom cell.
#SBATCH --job-name=msc-CELL
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=32
#SBATCH --time=24:00:00
#SBATCH --output=%x-%j.log
# #SBATCH --partition=...
# #SBATCH --account=...

set -euo pipefail
# module load siesta        # or: conda activate siesta (conda-forge has MPI builds of SIESTA 5)
CELL=CELL                   # e.g. bfo_pc_nini
cd "$SLURM_SUBMIT_DIR"
srun siesta < "${CELL}.fdf" > "${CELL}.out"

# TB2J afterwards (single-point runs only; pip install TB2J). One run gives every pair:
#   siesta2J.py --fdf_fname ${CELL}.fdf --elements Fe Ni --kmesh 7 7 7 --np 32
# Results land in TB2J_results/ (exchange.out). Send that folder back.
