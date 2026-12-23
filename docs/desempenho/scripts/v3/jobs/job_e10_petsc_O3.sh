#!/usr/bin/env bash
#SBATCH --nodes=1
#SBATCH --ntasks=40
#SBATCH --cpus-per-task=1
#SBATCH --time 1-00:00:00
#SBATCH --job-name v3p-petsc
#SBATCH --output slurm_%j.log
#SBATCH --error log_error_%j.log
#SBATCH --no-requeue
# E10 (7/12/2026): the PETSc of the campaign (optimized-v3.24.1-openmpi: --with-debugging=0 but -g -O and the
# reference BLAS of --download-fblaslapack) against the same PETSc 3.24.1 built with -O3 -mavx2 -mfma and OpenBLAS
# (opt-O3-openblas-v3.24.1-openmpi), with the same sources of the two codes:
#   C++:   ~/opt/mandyoc_bench (-O2) and ~/opt/mandyoc_bench_O3 (the same sources and flags, the new PETSc)
#   Julia: ~/opt/mandyocjll_bench and ~/opt/mandyocjll_bench_O3 (LocalPreferences.toml of the new PETSc)
# Cases: rft_sed_melt 1 km (the full run, MUMPS) for 30 steps, 2 repetitions; model2 3D, mesh S, 5 steps, MUMPS and
# GMRES + GAMG. The old and new PETSc alternate, on a shared node (40 Slurm CPUs, no binding). -log_view in all.
source ./common.sh
cd $ROOT
BIND="--bind-to none"
export OPENBLAS_NUM_THREADS=1          # the new PETSc uses OpenBLAS: one thread per MPI rank
NP=40
CPP3=$HOME/opt/mandyoc_bench_O3/bin/mandyoc
JLL3=$HOME/opt/mandyocjll_bench_O3/bin/mandyocjll
BASE="random_initial_strain=0.3 $SAME"
exe_of() { case $1 in cpp) echo $CPP ;; cpp3) echo $CPP3 ;; jll) echo $JLL ;; jll3) echo $JLL3 ;; esac; }
code_of() { case $1 in cpp|cpp3) echo cpp ;; *) echo jll ;; esac; }
for rep in 1 2; do
    for v in cpp cpp3 jll jll3; do
        d=petsc/rft/${v}_r$rep
        prepare $d $IN/rft_1km $(code_of $v) $BASE step_max=30 step_print=1000
        run petsc_rft_r$rep $d $NP $(exe_of $v) -log_view
    done
done
denok3d() { awk -v lz=$(grep -E "^lz" $1/param.txt | sed -E 's/^lz *= *([^ #]*).*/\1/') \
    -v nz=$(grep -E "^nz" $1/param.txt | sed -E 's/^nz *= *([^ #]*).*/\1/') 'BEGIN {printf "%.3e", 1e-14 * (lz / (nz - 1))^2}'; }
M3D="nondimensionalization=False fssa_legacy=True $SAME"
src=$OLD/t8_solvers_S/gen
for solver in direct gamg; do
    kind=direct; opts=""; [ $solver = gamg ] && { kind=iterative; opts=$GAMG; }
    for v in cpp cpp3 jll jll3; do
        d=petsc/S_$solver/$v
        prepare $d $src $(code_of $v) $M3D solver=$kind denok=$(denok3d $src) step_max=5
        run petsc_S_$solver $d $NP $(exe_of $v) $SEEDS $opts -log_view
    done
done
