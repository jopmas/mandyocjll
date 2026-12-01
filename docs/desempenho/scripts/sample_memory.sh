#!/usr/bin/env bash
# Samples the memory of the processes named $1 on this node every 30 s and appends to $2:
# time, number of processes, step, and the sums and the largest per-process values (MB) of Rss (counts the shared
# pages once per process, as the Slurm MaxRSS), Pss (shared pages divided among the processes) and Anonymous (heap
# and other private memory: the Julia GC heap, PETSc, MUMPS).
name=$1; out=$2; log=$3
echo "seconds,processes,step,rss_sum,pss_sum,anon_sum,rss_max,pss_max,anon_max" > "$out"
start=$(date +%s)
while true; do
    pids=$(pgrep -u "$USER" -x "$name")
    if [ -n "$pids" ]; then
        step=$(grep -a -o "^Step: *[0-9]*\|^step *[0-9]*" "$log" 2>/dev/null | tail -1 | grep -o "[0-9]*$")
        for p in $pids; do cat /proc/$p/smaps_rollup 2>/dev/null; echo "END"; done | awk -v t=$(( $(date +%s) - start )) -v s="${step:-0}" '
            /^Rss:/ {r=$2} /^Pss:/ {p=$2} /^Anonymous:/ {a=$2}
            /^END/ { if (r > 0) { n++; R+=r; P+=p; A+=a; if (r>Rm) Rm=r; if (p>Pm) Pm=p; if (a>Am) Am=a }; r=0 }
            END { if (n > 0) printf "%d,%d,%s,%.0f,%.0f,%.0f,%.0f,%.0f,%.0f\n", t, n, s, R/1024, P/1024, A/1024, Rm/1024, Pm/1024, Am/1024 }' >> "$out"
    fi
    sleep 30
done
