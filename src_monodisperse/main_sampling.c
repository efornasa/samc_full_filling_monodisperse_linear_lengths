//////////////////////////////////////
// efornasa, May 2026							  //
// Main function for SAMC sampling. //
//////////////////////////////////////

// main_sampling.c

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdbool.h>
#include <math.h>

#include "functions.h"

const bool output = true; // output flag	



int main(int argc, char **argv) {
	if (argc != 5) {
		fprintf(stderr, "Usage: %s <parameters_filename> <min_density> <max_density> <tolerance>\n", argv[0]);
		return EXIT_FAILURE;
	}

	const char *parameters_filename = argv[1];
	double min_density= atof(argv[2]);
	double max_density= atof(argv[3]);
	double tolerance = atof(argv[4]);

	size_t i;

	// Construct parameters
	Parameters *param = generate_parameters(parameters_filename);
	if (param) {
		printf("Input parameters:\ndimension = %zu\n", param->dimension);
		for (i = 0; i < param->dimension; i++) printf("lattice_side = %zu %s\n", param->lattice_side[i], param->pbc[i] ? "pbc" : "cbc");
		printf("n_linear_chains = %zu\nn_dumps = %zu\nn_steps_per_dump = %zu\n\n", param->n_linear_chains, param->n_dumps, param->n_steps_per_dump);
	} else {
		fprintf(stderr, "main_sampling: failed to generate input parameters.\n\n");
		return EXIT_FAILURE;
	}

	// Generate nearest-neighbors list
	size_t **nearest_neighbor = generate_nearest_neighbors_list(param->dimension, param->lattice_side);
	if (nearest_neighbor) printf("Nearest-neighbors list generated.\n");
	else {
		fprintf(stderr, "main_sampling: failed to generate nearest-neighbors list.\n\n");
		return EXIT_FAILURE;
	}

	// Initialize configuration
	Configuration *config = initialize_configuration(param, nearest_neighbor);
	if (config) {
		printf("n_sites = %zu\n", config->n_sites);
		printf("End-points:");
		for (i = 0; i < 2 * config->n_linear_chains; i++) printf(" %zu", config->endpoint[i]);
		printf("\n\n");
	} else {
		fprintf(stderr, "Failed to initialize configuration.\n\n");
		return EXIT_FAILURE;
	}


	// Initialize rand state
	long seed = -1; // set random generator seed
	long *idum = &seed;

	// Set target length
	size_t volume = 1;
	for (i = 0; i < config->dimension; i++) volume *= config->lattice_side[i];
	size_t target_length = (min_density + max_density) / 2 * volume / config->n_linear_chains;
	printf("target density in [%g,%g]%\n", 100 * min_density, 100 * max_density);
	printf("target length = %zu +- %zu\n\n", target_length, (size_t)(tolerance * target_length));
	printf("config_index tot_linear_length cpu_time[sec]\n");

	////////////////////////////////////////////////////////////////////////////////////////////////////
	// TRAJECTORY
	samc_trajectory(config, nearest_neighbor, param, idum, output, min_density, max_density, tolerance);
	////////////////////////////////////////////////////////////////////////////////////////////////////

	// Free memory
	free_2d_ull(nearest_neighbor);
	free_configuration(config);
	free(param);
 
	return EXIT_SUCCESS;
}
