#!/bin/bash

if [ "$#" -ne 5 ]; then
    echo "Usage: $0 <system> <n_linear_chains> <min_density> <max_density> <tolerance>"
    exit 1
fi

system=$1
n_linear_chains=$2
min_density=$3
max_density=$4
tolerance=$5

cd ../${system}_${n_linear_chains}linear/
mkdir -p configurations_monodisperse exe log
rm -f configurations_monodisperse/*

gcc -O3 -o exe/main_sampling_monodisperse ../src_monodisperse/main_sampling.c ../src_monodisperse/functions.c ../src_monodisperse/ran2.c -lm

{ time ./exe/main_sampling_monodisperse INPUT_PARAMETERS.DAT ${min_density} ${max_density} ${tolerance} ; } > log/log_sampling_monodisperse.txt 2>&1
