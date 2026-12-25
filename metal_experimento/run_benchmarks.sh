#!/bin/bash
# Crameri et al. (2012) caso 2 e van Keken et al. (1997) caso 1a, inteiros, com o solver direto (MUMPS, padrão do
# exemplo) e com o multigrid Metal (FGMRES, rtol 1e-7), cada um com NP processos (o V-ciclo roda no processo 0).
# As duas rodadas de cada benchmark rodam ao mesmo tempo.   Uso: run_benchmarks.sh PASTA_DAS_RODADAS [NP]
set -e
EXP=$(cd "$(dirname "$0")" && pwd); ROOT=$(cd $EXP/.. && pwd)
RUNS=${1:?pasta das rodadas}; NP=${2:-6}
MPIEXEC=/opt/miniconda3/envs/tapioca/bin/mpiexec
source /opt/miniconda3/etc/profile.d/conda.sh; conda activate tapioca
prepare() {   # exemplo nome
  rm -rf $RUNS/$2; mkdir -p $RUNS/$2; cp $ROOT/examples/$1/make_inputs.py $ROOT/examples/$1/*.txt $RUNS/$2/ 2>/dev/null || true
  (cd $RUNS/$2 && python make_inputs.py > /dev/null 2>&1)
}
run() {       # nome opções...
  local name=$1; shift
  (cd $RUNS/$name && $MPIEXEC -n $NP julia -t 1 --project=$EXP $EXP/mandyocjll_metal.jl -log_view "$@" > run.log 2>&1;
   echo "$name: $(grep 'tempo total' run.log)")
}
for b in vanKeken1997_case1a:vk Crameri2012_case2:crameri; do
  ex=${b%%:*}; n=${b##*:}
  prepare $ex ${n}_direto; prepare $ex ${n}_metal
  run ${n}_direto & run ${n}_metal -metal_mg -metal_mg_rtol 1e-7 & wait
done
