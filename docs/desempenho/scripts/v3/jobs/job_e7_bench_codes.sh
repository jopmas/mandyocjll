#!/usr/bin/env bash
#SBATCH --nodes=1
#SBATCH --ntasks=192
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time 3-00:00:00
#SBATCH --job-name v3b-codigos
#SBATCH --output slurm_%j.log
#SBATCH --error log_error_%j.log
#SBATCH --no-requeue
# E7: C++ x Julia performance on benchmarks with a reference solution, on a node of their own (7/12/2026):
#   - Crameri et al. (2012), case 2 (2D box, 281 x 169): 3 repetitions of 200 steps, strong scaling (100 steps, 6
#     to 96 ranks) and the whole 21 Myr once in each code;
#   - Crameri case 2 in a segment of annulus (the same arc at the outer radius, radial gravity), whole run, with the
#     C++ of the annulus (ASCII outputs) and the Julia of the annulus;
#   - van Keken et al. (1997), case 1a: 2D (81 x 81), 3D with one element in y (81 x 2 x 81), whole run; 3D with a
#     perturbation in x and y (41 x 41 x 41), 1000 steps.
# Julia: benchmark_annulus (JLLA) with dt_legacy = True (the element size of the C++ time step, bug 36).
# C++: benchmark_dez2026 (CPP, zarr outputs); in the annulus, benchmark_annulus (CPPA).
source ./common.sh
cd $ROOT
B=$IN/b2
JL="dt_legacy=True particles_perturb_factor=0.0"
# Crameri in the box: 3 repetitions of 200 steps, C++ and Julia alternating
for rep in 1 2 3; do
    for code in cpp jll; do
        exe=$CPP; [ $code = jll ] && exe=$JLLA
        d=b2/crameri_200/${code}_r$rep
        prepare $d $B/crameri $code $JL step_max=200 step_print=100 initial_print_step=0
        run b2_crameri_200_r$rep $d 24 $exe
    done
done
# strong scaling: 100 steps
for np in 6 12 24 48 96; do
    for code in cpp jll; do
        exe=$CPP; [ $code = jll ] && exe=$JLLA
        d=b2/crameri_escala/np$np/$code
        prepare $d $B/crameri $code $JL step_max=100 step_print=50 initial_print_step=0
        run b2_crameri_escala_np$np $d $np $exe
    done
done
# the whole runs (21 Myr, 2100 steps, 251 outputs)
for code in cpp jll; do
    exe=$CPP; [ $code = jll ] && exe=$JLLA
    prepare b2/crameri/$code $B/crameri $code $JL
    run b2_crameri b2/crameri/$code 24 $exe
done
prepare b2/crameri_annulus/cppa $B/crameri_annulus cppa $JL
run b2_crameri_annulus b2/crameri_annulus/cppa 24 $CPPA
prepare b2/crameri_annulus/jll $B/crameri_annulus jll $JL
run b2_crameri_annulus b2/crameri_annulus/jll 24 $JLLA
# van Keken
for c in vk2d vk3d_q2d; do
    for code in cpp jll; do
        exe=$CPP; [ $code = jll ] && exe=$JLLA
        prepare b2/$c/$code $B/$c $code $JL
        run b2_$c b2/$c/$code 24 $exe
    done
done
for code in cpp jll; do
    exe=$CPP; [ $code = jll ] && exe=$JLLA
    prepare b2/vk3d/$code $B/vk3d $code $JL step_max=1000 step_print=50
    run b2_vk3d b2/vk3d/$code 48 $exe
done
