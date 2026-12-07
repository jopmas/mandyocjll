#!/usr/bin/env bash
#SBATCH --nodes=1
#SBATCH --ntasks=192
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time 3-00:00:00
#SBATCH --job-name v3-escada
#SBATCH --output slurm_%j.log
#SBATCH --error log_error_%j.log
#SBATCH --no-requeue
# E1: physics ladder of the 2D rift (rft_sed_melt), in 2 and 1 km, and strong scaling. A node of its own.
#   L1: viscoplastic, surface tracking with FSSA, no magmatism, no surface processes
#   L2: L1 + magmatism with extraction
#   L3: L2 + theunissen_sedimentation (the rft_sed_melt of the first part)
# Each case runs N steps with outputs at 0, N/2 and N: the time per step comes from the times of the outputs.
# C++ and Julia alternate, 3 repetitions. 48 ranks (as the first rft_sed_melt), MUMPS.
source ./common.sh
cd $ROOT
L1="magmatism=off magmatism_extraction=off sp_surface_processes=False"
L2="magmatism=on magmatism_extraction=on sp_surface_processes=False"
L3="magmatism=on magmatism_extraction=on sp_surface_processes=True"
BASE="random_initial_strain=0.3 $SAME"
for rep in 1 2 3; do
    for res in 2km 1km; do
        if [ $res = 2km ]; then N=100; else N=50; fi
        for lvl in L1 L2 L3; do
            for code in cpp jll; do
                d=escada/$res/$lvl/${code}_r$rep
                exe=$CPP; [ $code = jll ] && exe=$JLL
                prepare $d $IN/rft_$res $code $BASE ${!lvl} step_max=$N step_print=$((N / 2))
                run escada_${res}_${lvl}_r$rep $d 48 $exe
            done
        done
    done
done
# the C++ as the Makefile of Mandyoc builds it (no optimization): L3, once in each mesh
for res in 2km 1km; do
    if [ $res = 2km ]; then N=100; else N=50; fi
    d=escada/$res/L3/cppO0_r1
    prepare $d $IN/rft_$res cpp $BASE $L3 step_max=$N step_print=$((N / 2))
    run escada_${res}_L3_O0 $d 48 $CPP_O0
done
# strong scaling: L3 in 1 km, 30 steps, 12 to 192 ranks
for np in 12 24 48 96 192; do
    for code in cpp jll; do
        d=escala/np$np/$code
        exe=$CPP; [ $code = jll ] && exe=$JLL
        prepare $d $IN/rft_1km $code $BASE $L3 step_max=30 step_print=15
        run escala_np$np $d $np $exe
    done
done
