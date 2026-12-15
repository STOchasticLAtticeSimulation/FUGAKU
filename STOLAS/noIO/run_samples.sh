#!/bin/bash
# Run STOLAS for seeds START..END-1 with NPROC processes of NTHREADS threads each.
# Finished seeds are recorded in logs/<SIGMA>/done_<seed> and skipped on restart.
# usage: ./run_samples.sh [START] [END] [NPROC] [NTHREADS]

START=${1:-0}
END=${2:-10000}
NPROC=${3:-4}
NTHREADS=${4:-16}
export SIGMA=${SIGMA:-100.}

NCORES=$(nproc)
NNODES=$(lscpu | awk -F: '/^NUMA node\(s\)/{gsub(/ /,"",$2); print $2}')
NNODES=${NNODES:-1}
LOG=logs/$SIGMA
mkdir -p $LOG

run_slot() {
  local slot=$1
  local c0=$((slot*NTHREADS)) c1=$((slot*NTHREADS+NTHREADS-1))
  local node=$((c0*NNODES/NCORES))
  local bind
  if command -v numactl >/dev/null; then
    bind="numactl --physcpubind=${c0}-${c1} --membind=${node}"
  else
    bind="taskset -c ${c0}-${c1}"
  fi
  for ((s=START+slot; s<END; s+=NPROC)); do
    [ -e $LOG/done_$s ] && continue
    if OMP_NUM_THREADS=$NTHREADS OMP_PROC_BIND=close OMP_PLACES=cores \
       $bind ./STOLAS $s > $LOG/log_$s.txt 2>&1; then
      touch $LOG/done_$s
    else
      echo "seed $s failed (see $LOG/log_$s.txt)" >> $LOG/failed.txt
    fi
  done
}

for ((slot=0; slot<NPROC; slot++)); do
  run_slot $slot &
done
wait
echo "SIGMA=$SIGMA done: $(ls $LOG | grep -c '^done_') seeds"
