#!/usr/bin/env bash
#SBATCH --nodes=1
#SBATCH --ntasks=24
#SBATCH --cpus-per-task=1
#SBATCH --time 0-04:00:00
#SBATCH --job-name v3s-valid
#SBATCH --output slurm_%j.log
#SBATCH --error log_error_%j.log
#SBATCH --no-requeue
# E5: check that the C++ and the Julia read the weak seed the same way: rft_sed_melt with the seed in 2 km (L3),
# 20 steps, outputs at 0, 10 and 20, on a shared node.
source ./common.sh
cd $ROOT
BIND="--bind-to none"
for code in cpp jll; do
    d=seed/valid/$code
    exe=$CPP; [ $code = jll ] && exe=$JLL
    rm -rf "$ROOT/seed/valid/$code"
    prepare $d $IN/rft_2km_seed $code random_initial_strain=0.3 $SAME step_max=20 step_print=10
    run seed_valid $d 24 $exe
done
