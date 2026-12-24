#!/bin/bash
# Uma rodada do model2 numa pasta nova: run_case.sh PASTA_DAS_RODADAS NOME PROCESSOS PASSOS [opções...]
# (a base model2_base precisa existir: run_model2.sh a cria)
EXP=$(cd "$(dirname "$0")" && pwd)
RUNS=$1; name=$2; np=$3; steps=$4; shift 4
MPIEXEC=/opt/miniconda3/envs/tapioca/bin/mpiexec
source /opt/miniconda3/etc/profile.d/conda.sh; conda activate tapioca
d=$RUNS/$name; rm -rf $d; mkdir -p $d
cp $RUNS/model2_base/*.txt $d/
sed -i '' "s/^step_max = .*/step_max = $steps/" $d/param.txt
[ -n "$PRINT" ] && sed -i '' "s/^step_print = .*/step_print = $PRINT/" $d/param.txt    # PRINT=N: saídas a cada N passos
JL=${JULIA:-julia +release}   # o ambiente foi instanciado com o Julia 1.12 (canal release do juliaup)
J="--project=$EXP $EXP/mandyocjll_metal.jl -seed 0,2 -strain_seed 0.0,1.0 -log_view"
if [ -n "$WARM" ] && [ $np -gt 1 ]; then   # WARM=1: o processo 0 com 2 threads (compila o multigrid em paralelo)
  cd $d && $MPIEXEC -n 1 $JL -t 2 $J "$@" : -n $((np-1)) $JL -t 1 $J "$@" > run.log 2>&1
else
  cd $d && $MPIEXEC -n $np $JL -t 1 $J "$@" > run.log 2>&1
fi
echo "$name: $(grep 'tempo total' run.log)"
