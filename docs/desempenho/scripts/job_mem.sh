#!/usr/bin/env bash
#SBATCH --ntasks=48
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --time 1-00:00:00
#SBATCH --output slurm_%j.log
#SBATCH --error log_error_%j.log
#SBATCH --no-requeue
# Memory of rft_sed_melt (48 ranks, 400 steps): CASE = jll (no hint), jll_1G, jll_300M (--heap-size-hint) or cpp.
# Run in the folder of the case: sbatch --job-name mem-$CASE --export=ALL,CASE=$CASE ../job_mem.sh
module purge
module load gcc/13.2.0-gcc-8.5.0-tnbqzki
module load openmpi/5.0.3-gcc-8.5.0-no4tqjk
export OMP_NUM_THREADS=1
ROOT=$HOME/opt/mandyocjll
JULIA=$(head -1 $ROOT/bin/mandyocjll.stamp)
case $CASE in
    jll)      cmd=("$JULIA" --startup-file=no --project=$ROOT -J $ROOT/bin/mandyocjll.so $ROOT/bin/mandyocjll); name=julia ;;
    jll_1G)   cmd=("$JULIA" --heap-size-hint=1G --startup-file=no --project=$ROOT -J $ROOT/bin/mandyocjll.so $ROOT/bin/mandyocjll); name=julia ;;
    jll_300M) cmd=("$JULIA" --heap-size-hint=300M --startup-file=no --project=$ROOT -J $ROOT/bin/mandyocjll.so $ROOT/bin/mandyocjll); name=julia ;;
    cpp)      cmd=($HOME/opt/mandyoc/bin/mandyoc); name=mandyoc ;;
esac
bash ../sample_memory.sh $name memory.csv FD.out &
sampler=$!
start=$(date +%s)
mpirun -n 48 --map-by :OVERSUBSCRIBE "${cmd[@]}" > FD.out 2>&1
echo "$CASE $(( $(date +%s) - start )) s" >> ../timing.txt
sleep 5; kill $sampler
