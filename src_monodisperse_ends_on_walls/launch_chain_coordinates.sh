#!/bin/bash

if [ "$#" -ne 2 ]; then
    echo "Usage: $0 <system> <n_linear_chains>"
    exit 1
fi

system=$1
n_linear_chains=$2

cd ../${system}_${n_linear_chains}linear/
mkdir -p chain_coordinates_monodisperse_ends_on_walls/

gcc -O3 -o exe/main_chain_coordinates_monodisperse_ends_on_walls ../src_monodisperse_ends_on_walls/main_chain_coordinates.c ../src_monodisperse_ends_on_walls/functions.c ../src_monodisperse_ends_on_walls/ran2.c -lm

( time for config_file in configurations_monodisperse_ends_on_walls/config_*.dat; do
	[ -e "$config_file" ] || continue
	fname=$(basename "$config_file")
	chain_coordinates_monodisperse_ends_on_walls_file="chain_coordinates_monodisperse_ends_on_walls/${fname/#config/chain_coordinates}"
	./exe/main_chain_coordinates_monodisperse_ends_on_walls INPUT_PARAMETERS.DAT "$config_file" > "$chain_coordinates_monodisperse_ends_on_walls_file"
done
) > log/log_chain_coordinates_monodisperse_ends_on_walls.txt 2>&1
