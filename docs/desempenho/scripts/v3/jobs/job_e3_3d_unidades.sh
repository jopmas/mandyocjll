#!/usr/bin/env bash
#SBATCH --nodes=1
#SBATCH --ntasks=192
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time 3-00:00:00
#SBATCH --job-name v3-3d
#SBATCH --output slurm_%j.log
#SBATCH --error log_error_%j.log
#SBATCH --no-requeue
# E3: model2 3D (Stokes solvers in the meshes S, M and L; RK4) and the runs with and without nondimensionalization
# (2D and 3D). 40 ranks, as the December runs. In 3D the Julia runs with fssa_legacy = True: no FSSA term, as the C++.
source ./common.sh
cd $ROOT
NP=40
# denok = 1e-14 dz^2 in SI units (section "A tolerância do Uzawa em 3D")
denok3d() { awk -v lz=$(grep -E "^lz" $1/param.txt | sed -E 's/^lz *= *([^ #]*).*/\1/') \
    -v nz=$(grep -E "^nz" $1/param.txt | sed -E 's/^nz *= *([^ #]*).*/\1/') 'BEGIN {printf "%.3e", 1e-14 * (lz / (nz - 1))^2}'; }
M3D="nondimensionalization=False fssa_legacy=True $SAME"
# solvers, mesh S: 5 steps, 3 repetitions
for rep in 1 2 3; do
    for solver in direct gamg bjacobi; do
        for code in cpp jll; do
            exe=$CPP; [ $code = jll ] && exe=$JLL
            src=$OLD/t8_solvers_S/gen; d=solvers/S/$solver/${code}_r$rep
            kind=direct; opts=""
            [ $solver = gamg ] && { kind=iterative; opts=$GAMG; }
            [ $solver = bjacobi ] && { kind=iterative; opts=$BJAC; }
            prepare $d $src $code $M3D solver=$kind denok=$(denok3d $src) step_max=5
            run solvers_S_${solver}_r$rep $d $NP $exe $SEEDS $opts
        done
    done
done
# solvers, meshes M (MUMPS and GAMG) and L (GAMG; MUMPS does not fit in memory): once
for mesh in M L; do
    for solver in direct gamg; do
        [ $mesh = L ] && [ $solver = direct ] && continue
        for code in cpp jll; do
            exe=$CPP; [ $code = jll ] && exe=$JLL
            src=$OLD/t8_solvers_$mesh/gen; d=solvers/$mesh/$solver/$code
            kind=direct; opts=""; [ $solver = gamg ] && { kind=iterative; opts=$GAMG; }
            prepare $d $src $code $M3D solver=$kind denok=$(denok3d $src) step_max=5
            run solvers_${mesh}_$solver $d $NP $exe $SEEDS $opts
        done
    done
done
# RK4, mesh S, 30 steps: MUMPS and GMRES + bjacobi (the iterative solver of the C++)
for solver in direct bjacobi; do
    for code in cpp jll; do
        exe=$CPP; [ $code = jll ] && exe=$JLL
        src=$OLD/t4b_m2_rk4_cpp; d=rk4/$solver/$code
        kind=direct; opts=""; [ $solver = bjacobi ] && { kind=iterative; opts=$BJAC; }
        prepare $d $src $code $M3D solver=$kind denok=$(denok3d $src) step_max=30 step_print=10
        run rk4_$solver $d $NP $exe $SEEDS $opts
    done
done
# units: the same tolerance in the two modes (denok_SI = denok_nd (veloc0 h0^(d-1))^2)
# 2D: continental_rift_with_magmatism, RK4, 451 steps, MUMPS (FSSA: corrected C++ = nominal Julia)
for code in cpp jll; do
    exe=$CPP; [ $code = jll ] && exe=$JLL
    for nd in False True; do
        denok=1.0e-14; [ $nd = True ] && denok=1.26e-6
        d=unidades/2d/${code}_nd$nd
        prepare $d $OLD/t4a_crwm_rk4_cpp $code nondimensionalization=$nd denok=$denok $SAME
        run unidades_2d_nd$nd $d $NP $exe $SEEDS
    done
done
# 3D: model2, RK4, 30 steps, GMRES + bjacobi (no FSSA in the two codes)
for code in cpp jll; do
    exe=$CPP; [ $code = jll ] && exe=$JLL
    for nd in False True; do
        denok=7.145e-5; [ $nd = True ] && denok=1.0e-9
        d=unidades/3d/${code}_nd$nd
        prepare $d $OLD/t4b_m2_rk4_cpp $code nondimensionalization=$nd denok=$denok fssa_legacy=True $SAME solver=iterative
        run unidades_3d_nd$nd $d $NP $exe $SEEDS $BJAC
    done
done
