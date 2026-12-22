#!/usr/bin/env bash
#SBATCH --nodes=1
#SBATCH --ntasks=192
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time 3-00:00:00
#SBATCH --job-name v3b-malhas
#SBATCH --output slurm_%j.log
#SBATCH --error log_error_%j.log
#SBATCH --no-requeue
# E8: Crameri et al. (2012), case 2, only in the Julia (benchmark_annulus), on three meshes, a node of their own:
# the example (281 x 169, 10 x 5.06 km), a mesh refined to 2.5 km where the plume rises and the surface lifts
# (541 x 241) and a uniform mesh of 2.5 km (1121 x 341). The same 21 Myr; the time step is limited by the CFL
# condition on the smaller elements. Cost and accuracy against I2VES, StagYY and Underworld.
source ./common.sh
cd $ROOT
B=$IN/b2
JL="particles_perturb_factor=0.0"           # Julia only: no dt_legacy (it needs a uniform mesh)
for c in crameri crameri_refined crameri_fine; do
    prepare b2/malhas/$c $B/$c jll $JL
    run b2_malhas_$c b2/malhas/$c 48 $JLLA
done
