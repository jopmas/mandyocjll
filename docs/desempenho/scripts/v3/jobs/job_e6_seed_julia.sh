#!/usr/bin/env bash
#SBATCH --nodes=1
#SBATCH --ntasks=40
#SBATCH --cpus-per-task=1
#SBATCH --time 3-00:00:00
#SBATCH --output slurm_%j.log
#SBATCH --error log_error_%j.log
#SBATCH --no-requeue
# E6: the Julia-only rifts of 30 Myr (rifting_sedimentation.svg of tapIOca) again, now with the weak seed, the
# inputs and parameters of v2/bench (refine/*, fs2d/*) and the Julia of the benchmark. 40 ranks on a shared node.
#   sbatch --job-name v3s-ref job_e6_seed_julia.sh coarse refined
#   sbatch --job-name v3s-fine job_e6_seed_julia.sh fine
#   sbatch --job-name v3s-fs2d job_e6_seed_julia.sh none theunissen fastscape
source ./common.sh
cd $ROOT
BIND="--bind-to none"
for c in "$@"; do
    d=seed/rs/$c
    prepare $d $IN/rs_${c}_seed jll
    for f in x_nodes.txt z_nodes.txt vel_bc.txt velz_bc.txt; do
        [ -f $IN/rs_${c}_seed/$f ] && cp $IN/rs_${c}_seed/$f $ROOT/$d/
    done
    run seed_rs_$c $d 40 $JLL
done
