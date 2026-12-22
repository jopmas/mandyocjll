# Common part of the v3 jobs (6/12/2026): C++ and Julia with the same physics, on a node of their own.
#  - C++: mandyoc_jpm, branch benchmark_dez2026 = zarr_outputs (RK4 fixed, zarr outputs) + 76780fc (FSSA fixed in
#    2D, bugs 7 and 8) + return of calc_magmatic_extraction (bug 26). Built with -O2 -mavx2 -mfma (mandyoc) and as
#    the Makefile of Mandyoc builds it, with no optimization flag (mandyoc_O0).
#  - Julia: mandyocjll main fed5c6b + random_strain_legacy (the random initial strain of the C++ code).
#  - 2D: the Julia uses the nominal FSSA weight, the same as the corrected C++. 3D: the C++ has no FSSA (bug 29),
#    and the Julia runs with fssa_legacy = True (no FSSA term either).
#  - particles_perturb_factor = 0 and random_strain_legacy = True: the particles start at the same positions and
#    with the same strain in the two codes. Only the random draws of the addition/removal of particles differ.
module purge
module load gcc/13.2.0-gcc-8.5.0-tnbqzki
module load openmpi/5.0.3-gcc-8.5.0-no4tqjk
export OMP_NUM_THREADS=1
export PATH=$HOME/.juliaup/bin:$PATH
JLL=$HOME/opt/mandyocjll_bench/bin/mandyocjll
CPP=$HOME/opt/mandyoc_bench/bin/mandyoc
CPP_O0=$HOME/opt/mandyoc_bench/bin/mandyoc_O0
CPP_OLD=$HOME/opt/mandyoc/bin/mandyoc          # ggciag/mandyoc main 956af67: old FSSA weight, no optimization
# second part (7/12/2026): the annulus. C++: mandyoc_jpm spherical_shell + FSSA fix (benchmark_annulus e889c52), with
# ASCII outputs only. Julia: benchmark_dez2026 + spherical_shell + dt_legacy (benchmark_annulus 88905d4)
CPPA=$HOME/opt/mandyoc_annulus_bench/bin/mandyoc
JLLA=$HOME/opt/mandyocjll_annulus/bin/mandyocjll
V3=/scratch/jpmacedo/mandyocjll_tests/v3
OLD=/scratch/jpmacedo/mandyocjll_tests
IN=$V3/inputs
ROOT=$(pwd)
SEEDS="-seed 0,2 -strain_seed 0.0,1.0"
GAMG="-veloc_ksp_type gmres -veloc_pc_type gamg"
BJAC="-veloc_ksp_type gmres -veloc_pc_type bjacobi"

# setp <param.txt> <key> <value>: sets the key (keeps a comment after the value), or appends it
setp() {
    local p=$1 k=$2 v=$3
    if grep -qE "^$k[[:space:]]*=" "$p"; then
        sed -i -E "s/^($k[[:space:]]*=[[:space:]]*)[^#[:space:]]*/\1$v/" "$p"
    else
        echo "$k = $v" >> "$p"
    fi
}

# prepare <folder> <source folder> <code: cpp|jll> [key=value ...]: copies the input files and sets the keys.
# The keys only the Julia knows (random_strain_legacy, fssa_legacy, dt_legacy) are written only for the Julia; the
# code cppa (C++ with the annulus) has no zarr_output either.
prepare() {
    local dir=$1 src=$2 code=$3; shift 3
    mkdir -p "$ROOT/$dir"
    for f in "$src"/*.txt; do
        case $(basename "$f") in
            param.txt|interfaces.txt|input_*_0.txt|sedimentation_rate.txt|sediment_layers.txt|base_level.txt|?_nodes.txt|vel*_bc.txt) cp "$f" "$ROOT/$dir"/ ;;
        esac
    done
    local p="$ROOT/$dir/param.txt" kv
    for kv in "$@"; do
        case ${kv%%=*} in
            random_strain_legacy|fssa_legacy|dt_legacy) [ "$code" = jll ] && setp "$p" "${kv%%=*}" "${kv#*=}" ;;
            *) setp "$p" "${kv%%=*}" "${kv#*=}" ;;
        esac
    done
    [ "$code" = cppa ] && sed -i "/^zarr_output/d" "$p"
    return 0
}

# out_times <folder>: times (s, since the epoch) at which each output was written: the chunk files of the
# temperature store, one per output (k.0.0 in 2D, k.0.0.0 in 3D), in the order of k
out_times() {
    if [ -d "$1/temperature.zarr" ]; then
        find "$1/temperature.zarr/temperature" -maxdepth 1 -type f -name '[0-9]*' -printf '%f %T@\n' 2>/dev/null |
            sort -t. -k1,1n | awk '{printf "%s%s", (NR > 1 ? ";" : ""), $2}'
    else                                # ASCII outputs (the C++ with the annulus): temperature_<step>.txt
        find "$1" -maxdepth 1 -type f -name 'temperature_[0-9]*.txt' -printf '%f %T@\n' 2>/dev/null |
            sed 's/^temperature_//; s/\.txt / /' | sort -k1,1n | awk '{printf "%s%s", (NR > 1 ? ";" : ""), $2}'
    fi
}

# run <label> <folder> <ranks> <executable> [options]: runs in the folder (one rank per physical core, bound; BIND
# replaces the binding options, e.g. BIND="--bind-to none" on a shared node) and
# appends to timing.csv: label, folder, code, ranks, rc, start, end, seconds, output times
run() {
    local label=$1 dir=$2 np=$3 exe=$4; shift 4
    cd "$ROOT/$dir" || return
    local t0 t1 rc
    t0=$(date +%s.%N)
    mpirun -n "$np" ${BIND:---bind-to core --map-by core} "$exe" "$@" > FD.out 2>&1
    rc=$?
    t1=$(date +%s.%N)
    [ -f "$ROOT/timing.csv" ] || echo "label,folder,code,ranks,rc,start,end,seconds,outputs" > "$ROOT/timing.csv"
    echo "$label,$dir,$(basename "$exe"),$np,$rc,$t0,$t1,$(awk -v a="$t0" -v b="$t1" 'BEGIN {printf "%.1f", b - a}'),$(out_times .)" >> "$ROOT/timing.csv"
    cd "$ROOT"
}

# what each case needs in all the comparisons
SAME="particles_perturb_factor=0.0 random_strain_legacy=True zarr_output=True"
