#!/usr/bin/env bash
#SBATCH --nodes=1
#SBATCH --ntasks=40
#SBATCH --cpus-per-task=1
#SBATCH --time 1-00:00:00
#SBATCH --job-name v3d-diag
#SBATCH --output slurm_%j.log
#SBATCH --error log_error_%j.log
#SBATCH --no-requeue
# E9 (7/12/2026): why the full rft_sed_melt (job 342286) took 1.9 times longer in Julia. There the Julia made 1.63
# times more nonlinear iterations (6714 x 4120, almost all of them in steps 100-400, up to 700 in one step) and each
# iteration cost 1.29 times more. Two diagnostics, on a shared node (40 Slurm CPUs, no binding):
#  a) where the time of one iteration goes: 30 steps of each code with -log_view (factorization, solve, assembly);
#  b) whether the C++ also falls into the long nonlinear episodes: its random draws of the addition/removal of
#     particles depend on the number of ranks (one sequence per rank), so 40 and 32 ranks give two other
#     trajectories of the same model. 400 steps, which cover the episode of the Julia (steps 150-260).
source ./common.sh
cd $ROOT
BIND="--bind-to none"
BASE="random_initial_strain=0.3 $SAME"
for code in cpp jll; do
    exe=$CPP; extra=""; [ $code = jll ] && { exe=$JLL; extra="-uzawa_monitor"; }
    d=diag/prof/$code
    prepare $d $IN/rft_1km $code $BASE step_max=30 step_print=1000
    run diag_prof $d 40 $exe -log_view $extra
done
for np in 40 32; do
    d=diag/traj/cpp_np$np
    prepare $d $IN/rft_1km cpp $BASE step_max=400 step_print=1000
    run diag_traj $d $np $CPP
done
