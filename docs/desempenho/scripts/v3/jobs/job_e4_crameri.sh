#!/usr/bin/env bash
#SBATCH --nodes=1
#SBATCH --ntasks=40
#SBATCH --cpus-per-task=1
#SBATCH --mem=80G
#SBATCH --time 3-00:00:00
#SBATCH --job-name v3-crameri
#SBATCH --output slurm_%j.log
#SBATCH --error log_error_%j.log
#SBATCH --no-requeue
# E4: Crameri et al. (2012), case 2 (examples/Crameri2012_case2), in the two codes and with the two FSSA weights:
# corrected C++ and nominal Julia (the same term), and the old weight (C++ of ggciag main and Julia fssa_legacy).
# A benchmark of the solution: the node is shared and the times are not compared. 40 ranks.
source ./common.sh
cd $ROOT
NP=40
BIND="--bind-to none"      # 40 Slurm CPUs are 20 physical cores on a shared node: no binding
rm -rf crameri
prepare crameri/cpp $IN/crameri cpp zarr_output=True particles_perturb_factor=0.0
run crameri crameri/cpp $NP $CPP
prepare crameri/jll $IN/crameri jll zarr_output=True particles_perturb_factor=0.0
run crameri crameri/jll $NP $JLL
prepare crameri/jll_fssa_legacy $IN/crameri jll zarr_output=True particles_perturb_factor=0.0 fssa_legacy=True
run crameri crameri/jll_fssa_legacy $NP $JLL
# the old C++ (ggciag main 956af67) writes only ASCII outputs
prepare crameri/cpp_old $IN/crameri cpp particles_perturb_factor=0.0
run crameri crameri/cpp_old $NP $CPP_OLD
