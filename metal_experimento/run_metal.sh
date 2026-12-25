#!/bin/bash
# GPU Metal: as mesmas malhas e contrastes da referência da CPU (run_cpu_petsc.sh), mais as variações do relatório.
cd "$(dirname "$0")"
export BENCH_CSV=$PWD/resultados_metal.csv
run() { julia -t 10 --project=. metal_mg.jl "$@"; }
for mesh in S M X L; do for c in 1 1e4; do run $mesh $c; done; done
run M 1e4 backend=cpu; run S 1e4 backend=cpu                       # o mesmo algoritmo na CPU (Float64)
run M 1e4 media=geo; run M 1e4 media=harm                           # média da viscosidade nos níveis grossos
run M 1e4 cheb=2; run M 1e4 cheb=4                                  # grau do Chebyshev
run M 1e6; run M 1e6 media=geo; run L 1e6                           # contraste maior
