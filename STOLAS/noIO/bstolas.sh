#!/bin/sh

#$ -S /bin/sh
#$ -cwd
#$ -V
#$ -q all.q
#$ -N chaotic
#$ -o job_out
#$ -e job_out
#$ -pe OpenMP 14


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
mkdir -p "$data/$model/NmapFile"
mkdir -p "$data/$model/zetaFile"
mkdir -p "$data/$model/compactionFile"
mkdir -p "$data/$model/logwFile"
mkdir -p "$data/$model/animation"

if [ "$MODEL" -eq 2 ]; then
    mkdir -p "$data/$model/N1N2File"
fi

ll=0
numdata=1
for ((i=ll; i<ll+numdata; i++))
do
for m in 500.
do
   echo "calPzeta=$m"
   SIGMA=$m ./STOLAS $i
done
done
