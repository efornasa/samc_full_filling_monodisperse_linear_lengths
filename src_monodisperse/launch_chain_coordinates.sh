#!/bin/bash

if [ "$#" -ne 2 ]; then
    echo "Usage: $0 <system> <n_linear_chains>"
    exit 1
fi

system=$1
n_linear_chains=$2

cd ../${system}_${n_linear_chains}linear/
mkdir -p chain_coordinates_monodisperse/

gcc -O3 -o exe/main_chain_coordinates_monodisperse ../src_monodisperse/main_chain_coordinates.c ../src_monodisperse/functions.c ../src_monodisperse/ran2.c -lm

( time for config_file in configurations_monodisperse/config_*.dat; do
	[ -e "$config_file" ] || continue
	fname=$(basename "$config_file")
	chain_coordinates_monodisperse_file="chain_coordinates_monodisperse/${fname/#config/chain_coordinates}"
	./exe/main_chain_coordinates_monodisperse INPUT_PARAMETERS.DAT "$config_file" > "$chain_coordinates_monodisperse_file"
done
) > log/log_chain_coordinates_monodisperse.txt 2>&1
