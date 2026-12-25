#!/bin/bash
# model2 real (continental_rift_non_dimensional/model2, malha 201 x 9 x 41, plasticidade): GAMG x multigrid Metal.
# Uso: run_model2.sh PASTA_DAS_RODADAS [PASSOS]
set -e
EXP=$(cd "$(dirname "$0")" && pwd); ROOT=$(cd $EXP/.. && pwd)
RUNS=${1:?pasta das rodadas}; STEPS=${2:-20}
MPIEXEC=/opt/miniconda3/envs/tapioca/bin/mpiexec
source /opt/miniconda3/etc/profile.d/conda.sh; conda activate tapioca
mkdir -p $RUNS/model2_base
cp $ROOT/examples/continental_rift_non_dimensional/model2/make_inputs.py $RUNS/model2_base/
(cd $RUNS/model2_base && [ -f param.txt ] || python make_inputs.py > /dev/null 2>&1)
sed -i '' "s/^step_max = .*/step_max = $STEPS/" $RUNS/model2_base/param.txt
run() {   # nome processos opções...
  local name=$1 np=$2; shift 2
  rm -rf $RUNS/model2_$name; mkdir $RUNS/model2_$name
  cp $RUNS/model2_base/*.txt $RUNS/model2_$name/
  (cd $RUNS/model2_$name && $MPIEXEC -n $np julia -t 1 --project=$EXP $EXP/mandyocjll_metal.jl -seed 0,2 -strain_seed 0.0,1.0 \
     -log_view "$@" > run.log 2>&1)
  echo "$name: $(grep 'tempo total' $RUNS/model2_$name/run.log)"
}
run gamg_np10 10 -veloc_ksp_type gmres -veloc_pc_type gamg
run metal_np10 10 -metal_mg
run metal_np1 1 -metal_mg
run gamg_np1 1 -veloc_ksp_type gmres -veloc_pc_type gamg
