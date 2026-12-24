#!/usr/bin/env bash
#SBATCH --nodes=1
#SBATCH --ntasks=192
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time 3-00:00:00
#SBATCH --job-name v3-completa
#SBATCH --output slurm_%j.log
#SBATCH --error log_error_%j.log
#SBATCH --no-requeue
# E2: the whole rft_sed_melt (1 km, 20 Myr, 48 ranks), C++ and then Julia on the same node, with the same physics
# (FSSA, initial strain and particle positions), and the memory of the processes (Rss, Pss, anonymous) every 30 s.
source ./common.sh
cd $ROOT
# TAG=seed (sbatch --export=ALL,TAG=seed): the same with the weak seed (input rft_1km_seed, folder seed/, label seed_)
S=${TAG:+_$TAG}; P=${TAG:+$TAG/}; Q=${TAG:+${TAG}_}
BASE="random_initial_strain=0.3 $SAME"
for code in cpp jll; do
    d=${P}completa/$code
    exe=$CPP; name=mandyoc
    [ $code = jll ] && { exe=$JLL; name=julia; }
    prepare $d $IN/rft_1km$S $code $BASE
    bash $V3/sample_memory.sh $name $ROOT/$d/memory.csv $ROOT/$d/FD.out &
    sampler=$!
    run ${Q}completa $d 48 $exe
    sleep 5; kill $sampler
done
