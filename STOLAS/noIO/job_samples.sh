#!/bin/bash

#BSUB -J STOLAS
#BSUB -q normal
#BSUB -n 64
#BSUB -R "span[hosts=1]"
#BSUB -o STOLAS.out
#BSUB -e STOLAS.out

export LD_LIBRARY_PATH=/data1/tomoaki/usr/fftw/lib:$LD_LIBRARY_PATH

MODEL=$(grep '^#define MODEL' model.hpp | awk '{print $3}')

data=$(grep -E '^[[:space:]]*const std::string sdatadir' parameters.hpp \
        | sed 's|//.*||' \
        | sed 's/.*= *"\(.*\)".*/\1/')

if [ "$MODEL" -eq 0 ]; then
    model="chaotic"
elif [ "$MODEL" -eq 1 ]; then
    model="Starobinsky"
elif [ "$MODEL" -eq 2 ]; then
    model="USR"
elif [ "$MODEL" -eq 3 ]; then
    model="hybrid"
else
    echo "Unknown MODEL=$MODEL"
    exit 1
fi

mkdir -p "$data"
mkdir -p "$data/$model"
mkdir -p "$data/$model/animation"

ll=0          # first seed
numdata=10000 # number of seeds
nproc=4       # simultaneous runs
nthreads=16   # threads per run

for m in 500.
do
   echo "calPzeta=$m"
   SIGMA=$m ./run_samples.sh $ll $((ll+numdata)) $nproc $nthreads
done
