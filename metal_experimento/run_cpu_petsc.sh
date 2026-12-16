#!/bin/bash
# Referência da CPU do Mac: o solver de velocidade do mandyocjll (PETSc, GMRES + GAMG, rtol 1e-7) no problema sintético
# do gpu_bench, com 1 e 10 processos (os 10 núcleos de desempenho do M4 Pro).
cd "$(dirname "$0")"
export MANDYOCJLL_DIR=$(cd .. && pwd) BENCH_CSV=$PWD/resultados_cpu_petsc.csv
MPIEXEC=/opt/miniconda3/envs/tapioca/bin/mpiexec
for mesh in S M; do for c in 1 1e4; do for np in 1 10; do
  $MPIEXEC -n $np julia --project=$MANDYOCJLL_DIR bench_stokes3d_gpu.jl $mesh $c -veloc_ksp_type gmres -veloc_pc_type gamg -bench_reps 3
done; done; done
# malhas grandes: só a solução de velocidade, 10 processos
export BENCH_SKIP_UZAWA=1
for mesh in X L; do for c in 1 1e4; do
  $MPIEXEC -n 10 julia --project=$MANDYOCJLL_DIR bench_stokes3d_gpu.jl $mesh $c -veloc_ksp_type gmres -veloc_pc_type gamg -bench_reps 3
done; done
