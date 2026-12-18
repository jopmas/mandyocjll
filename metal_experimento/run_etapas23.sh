#!/bin/bash
# Etapas 2 e 3 no model2 (201 x 9 x 41, 20 passos): GAMG, Metal com dispersões (etapa 1), Metal com memória
# compartilhada (etapa 3), e com as partículas na GPU (etapa 2). Uso: run_etapas23.sh PASTA_DAS_RODADAS [PASSOS]
EXP=$(cd "$(dirname "$0")" && pwd); RUNS=${1:?pasta}; STEPS=${2:-20}
r() { $EXP/run_case.sh $RUNS "$@"; }
r e_gamg_np10   10 $STEPS -veloc_ksp_type gmres -veloc_pc_type gamg
r e_gather_np10 10 $STEPS -metal_mg -metal_mg_gather
r e_shm_np10    10 $STEPS -metal_mg
r e_part_np10   10 $STEPS -metal_mg -metal_particles
r e_shm_np1      1 $STEPS -metal_mg
r e_part_np1     1 $STEPS -metal_mg -metal_particles
r e_part_np4     4 $STEPS -metal_mg -metal_particles
r e_shm_np4      4 $STEPS -metal_mg
