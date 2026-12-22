/////////////////////////////
// efornasa, December 2026 //
/////////////////////////////

// functions.c

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdbool.h>
#include <time.h>

#include "functions.h"
#include "ran2.h"


//////////////////////////////////////////////////////////////////////////////
// PARAMETERS CONSTRUCTOR
Parameters *generate_parameters(const char *parameters_parameters_filename) {
	FILE *parameters_file = fopen(parameters_parameters_filename, "r");
	if (!parameters_file) {
		printf("generate_parameters: could not open parameters_file %s\n", parameters_parameters_filename);
		return NULL;
	}
	
	Parameters *param = (Parameters *)malloc(sizeof(Parameters));
	if (!param) {
		printf("generate_parameters: could not allocate memory for parameters.\n");
		fclose(parameters_file);
		return NULL;
	}
 
	char *key = (char *)malloc(64 * sizeof(char));
	char *bc = (char *)malloc(16 * sizeof(char));
	size_t i = 0;

	param->lattice_side = NULL;
	param->pbc = NULL;

	while (fscanf(parameters_file, "%s", key) != EOF) {
		if (strcmp(key, "dimension") == 0) {
			fscanf(parameters_file, "%zu", &param->dimension);
			param->lattice_side = (size_t *)malloc(param->dimension * sizeof(size_t));
			param->pbc = (bool *)malloc(param->dimension * sizeof(bool));
		}
		else if (strcmp(key, "lattice_side") == 0) {
			if (i < param->dimension) {
				fscanf(parameters_file, "%zu %s", &param->lattice_side[i], bc);
				param->pbc[i] = (strcmp(bc, "pbc") == 0);
				i++;
			}
		}
		else if (strcmp(key, "n_linear_chains") == 0) fscanf(parameters_file, "%zu", &param->n_linear_chains);
		else if (strcmp(key, "n_dumps") == 0) fscanf(parameters_file, "%zu", &param->n_dumps);
		else if (strcmp(key, "n_steps_per_dump") == 0) fscanf(parameters_file, "%zu", &param->n_steps_per_dump);
	}
	fclose(parameters_file);

	return param;
}


//////////////////////////////////////////////////////////////////////////////
// GET COORDINATES FROM SITE INDEX
size_t *get_coordinates_from_site_index(size_t dimension, size_t *lattice_side, size_t site_index) {
	size_t *x = (size_t *)malloc(dimension * sizeof(size_t));
	size_t i;
	size_t aux = site_index;
	for (i = 0; i < dimension; i++) {
		x[i] = aux % lattice_side[i];
		aux /= lattice_side[i];
	}

	return x;
}


//////////////////////////////////////////////////////////////////////////////
// GET COORDINATES FROM SITE INDEX
size_t get_site_index_from_coordinates(size_t dimension, size_t *lattice_side, size_t *x) {
	size_t i;
	size_t site_index = 0;
	size_t aux = 1;
	for (i = 0; i < dimension; i++) {
		site_index += aux * x[i];
		aux *= lattice_side[i];
	}

	return site_index;
}


//////////////////////////////////////////////////////////////////////////////
// GENERATE NEAREST_NEIGHBORS LIST
size_t **generate_nearest_neighbors_list(size_t dimension, size_t *lattice_side) {
	size_t i, j;
	size_t n_sites = 1;
	for (i = 0; i < dimension; i++) n_sites *= lattice_side[i];
	size_t **nearest_neighbor = alloc_2d_ull(n_sites, 2 * dimension);

	for (i = 0; i < n_sites; i++) {
		size_t *x = get_coordinates_from_site_index(dimension, lattice_side, i);
		size_t *y = (size_t *)malloc(dimension * sizeof(size_t));
		for (j = 0; j < dimension; j++) y[j] = x[j];
		for (j = 0; j < dimension; j++) {
			if(y[j] == 0) y[j] = lattice_side[j] - 1;
			else y[j] -= 1;
			nearest_neighbor[i][2 * j] = get_site_index_from_coordinates(dimension, lattice_side, y);
			y[j] = x[j];
			if (y[j] == lattice_side[j] - 1) y[j] = 0;
			else y[j] += 1;
			nearest_neighbor[i][2 * j + 1] = get_site_index_from_coordinates(dimension, lattice_side, y);
			y[j] = x[j];
		}
		free(x);
		free(y);
	}

	return nearest_neighbor;
}



//////////////////////////////////////////////////////////////////////////////
// BUILD SNAKE
void build_snake_recursive(size_t dimension, size_t *lattice_side, size_t depth, size_t *coordinate, size_t *path, size_t *idx, int forward) {
	size_t i;
	if (depth == dimension) {
		path[(*idx)++] = get_site_index_from_coordinates(dimension, lattice_side, coordinate);
		return;
	}

	size_t current_side = lattice_side[depth];
	if (forward) {
		for (i = 0; i < current_side; i++) {
			coordinate[depth] = i;
			build_snake_recursive(dimension, lattice_side, depth + 1, coordinate, path, idx, (i % 2 == 0) ? 1 : 0);
		}
	} else {
		for (i = current_side; i-- > 0;) {
			coordinate[depth] = i;
			build_snake_recursive(dimension, lattice_side, depth + 1, coordinate, path, idx, (i % 2 == 0) ? 0 : 1);
		}
	}
}


//////////////////////////////////////////////////////////////////////////////
// INITIALIZE CONFIGURATION
Configuration *initialize_configuration(Parameters *param, size_t **nearest_neighbor) {
	size_t i, j;
	size_t d = param->dimension;
	size_t *L = param->lattice_side;
	bool *PBC = param->pbc;
	size_t n = param->n_linear_chains;
	size_t V = 1;
	for (i = 0; i < d; i++) V *= L[i];

	// Check max number of chains
	size_t n_max = (V % 2 == 0) ? (V / 2 - 1) : ((V - 1) / 2);
	if (n > n_max) {
		printf("initialize_configuration: n_linear_chains must be <= %zu\n", n_max);
		return NULL;
	}

	// Allocate configuration
	Configuration *config = malloc(sizeof(Configuration));
	if (!config) return NULL;
	config->dimension = d;
	config->lattice_side = L;
	config->pbc = PBC;
	config->n_sites = V;
	config->n_linear_chains = n;
	config->connected_site = alloc_2d_ull(V, 2);
	config->endpoint = malloc(2 * n * sizeof(size_t));
	if (!config->connected_site || !config->endpoint) return NULL;

	// Initialize connections
	for (i = 0; i < V; i++) {
		config->connected_site[i][0] = SIZE_MAX;
		config->connected_site[i][1] = SIZE_MAX;
	}

	// Build Hamiltonian snake path
	size_t *path = malloc(V * sizeof(size_t));
	size_t *coordinate = calloc(d, sizeof(size_t));
	size_t idx = 0;
	build_snake_recursive(d, L, 0, coordinate, path, &idx, 1);
	free(coordinate);

	// Connect path
	for (i = 0; i < V - 1; i++) {
		size_t a = path[i];
		size_t b = path[i + 1];
		size_t *csA = config->connected_site[a];
		size_t *csB = config->connected_site[b];
		csA[(csA[0] == SIZE_MAX) ? 0 : 1] = b;
		csB[(csB[0] == SIZE_MAX) ? 0 : 1] = a;
	}

	// Cut (n-1) bonds
	for (j = 1; j < n; j++) {
		size_t cut = (j * V) / n;
		size_t a = path[cut - 1];
		size_t b = path[cut];
		size_t *csA = config->connected_site[a];
		size_t *csB = config->connected_site[b];
		if (csA[0] == b) csA[0] = SIZE_MAX;
		else csA[1] = SIZE_MAX;
		if (csB[0] == a) csB[0] = SIZE_MAX;
		else csB[1] = SIZE_MAX;
	}

	// Collect endpoints
	size_t e = 0;
	for (i = 0; i < V; i++) if (config->connected_site[i][0] == SIZE_MAX || config->connected_site[i][1] == SIZE_MAX) config->endpoint[e++] = i;

	free(path);

	return config;
}


//////////////////////////////////////////////////////////////////////////////
// INITIALIZE CONFIGURATION FROM INPUT FILE
Configuration *copy_configuration_from_config_file(const char *config_config_filename, Parameters *param) {
	size_t i;
	size_t V = 1;
	for (i = 0; i < param->dimension; i++) V *= param->lattice_side[i];
	size_t n_max = (V % 2 == 0) ? (V / 2 - 1) : ((V - 1) / 2);
	if (param->n_linear_chains > n_max) {
		printf("copy_configuration_from_input_config_file: n_linear_chains must be <= %zu\n", n_max);
		return NULL;
	}

	FILE *config_file = fopen(config_config_filename, "r");
	if (!config_file) {
		printf("copy_configuration_from_input_config_file: could not open config_file %s\n", config_config_filename);
		return NULL;
	}

	Configuration *config = (Configuration *)malloc(sizeof(Configuration));
	if (!config) {
		perror("copy_configuration_from_input_config_file: failed to allocate memory for the configuration\n");
		fclose(config_file);
		return NULL;
	}

	config->dimension = param->dimension;
	config->lattice_side = param->lattice_side;
	config->pbc = param->pbc;
	config->n_sites = V;
	config->n_linear_chains = param->n_linear_chains;
	config->endpoint = (size_t *)malloc(2 * param->n_linear_chains * sizeof(size_t));
	config->connected_site = alloc_2d_ull(config->n_sites, 2);

	size_t j = 0;
	for (i = 0; i < config->n_sites; i++) {
		if (fscanf(config_file, "%zu %zu", &config->connected_site[i][0], &config->connected_site[i][1]) == EOF) {
			printf("copy_configuration_from_input_config_file: fatal error while reading input config_file\n");
			exit(1);
		}
		if (config->connected_site[i][0] == SIZE_MAX || config->connected_site[i][1] == SIZE_MAX) {
			config->endpoint[j] = i;
			j++;
		}
	}
	fclose(config_file);

	return config;
}


//////////////////////////////////////////////////////////////////////////////
// CONFIGURATION DESTROYER
void free_configuration(Configuration *config) {
	if (config) {
		if (config->endpoint) free(config->endpoint);
		if (config->connected_site) free_2d_ull(config->connected_site);
		free(config);
	}
}


//////////////////////////////////////////////////////////////////////////////
// SAMC MONTE CARLO MOVE
bool SAMC_MOVE(Configuration *config, size_t **nearest_neighbor, long *idum) {
	if (config->n_linear_chains == 0) return false;

	// Choose reconnecting endpoint (site A)
	size_t e = rand_int(2 * config->n_linear_chains, idum);
	size_t site_A = config->endpoint[e];
	size_t **conn = config->connected_site;
	size_t *csA = conn[site_A];

	size_t dim = config->dimension;
	size_t coordination_number = 2 * dim;
	const size_t *L = config->lattice_side;
	const bool *PBC = config->pbc;

	// Choose unbonded nearest-neighbor of A (site B)
	size_t site_B = nearest_neighbor[site_A][rand_int(coordination_number, idum)];
	while (site_B == csA[0] || site_B == csA[1]) site_B = nearest_neighbor[site_A][rand_int(coordination_number, idum)];

	// Reject if AB edge crosses a non-periodic boundary (no heap allocation)
	size_t auxA = site_A;
	size_t auxB = site_B;
	size_t i;
	for (i = 0; i < dim; i++) {
		size_t cA = auxA % L[i];
		size_t cB = auxB % L[i];
		auxA /= L[i];
		auxB /= L[i];
		size_t diff = (cA > cB) ? (cA - cB) : (cB - cA);
		if (!PBC[i] && diff > 1) return false;
	}

	// Choose site to disconnect from B (site C)
	size_t *csB = conn[site_B];
	size_t c0 = csB[0];
	size_t c1 = csB[1];
	size_t site_C;
	if (c0 == SIZE_MAX && c1 == SIZE_MAX) return false; // guard against vacant site
	if (c0 == SIZE_MAX) site_C = c1;
	else if (c1 == SIZE_MAX) site_C = c0;
	else site_C = (ran2(idum) < 0.5) ? c0 : c1; // B is interior monomer

	size_t *csC = conn[site_C];
	if (csC[0] == SIZE_MAX || csC[1] == SIZE_MAX) return false; // reject if C is endpoint

	// Update endpoint and connected sites
	config->endpoint[e] = site_C;
	if (csA[0] == SIZE_MAX) csA[0] = site_B;
	else csA[1] = site_B;
	if (csB[0] == site_C) csB[0] = site_A;
	else csB[1] = site_A;
	if (csC[0] == site_B) csC[0] = SIZE_MAX;
	else csC[1] = SIZE_MAX;

	return true;
}


//////////////////////////////////////////////////////////////////////////////
// CHECK IF ALL ENDPOINTS LIE ON NON-PERIODIC BOUNDARY WALLS
bool endpoints_on_walls(const Configuration *config) {
	size_t dim = config->dimension;
	const size_t *L = config->lattice_side;
	const bool *PBC = config->pbc;
	const size_t *end = config->endpoint;
	size_t n_ends = 2 * config->n_linear_chains;

	size_t j, k;
	for (j = 0; j < n_ends; j++) {
		bool on_wall = false;
		size_t aux = end[j];
		for (k = 0; k < dim; k++) {
			size_t coord = aux % L[k];
			aux /= L[k];
			if (!PBC[k] && (coord == 0 || coord == L[k] - 1)) {
				on_wall = true;
				break;
			}
		}
		if (!on_wall) return false;
	}
	return true;
}


//////////////////////////////////////////////////////////////////////////////
// CHECK LINEAR CHAIN DENSITY AND MONODISPERSITY
bool check_chain_lengths(const Configuration *config, double min_density, double max_density, double tolerance, bool *visited_end, size_t *tot_length_out) {
	size_t n_lin = config->n_linear_chains;
	size_t n_ends = 2 * n_lin;
	size_t volume = config->n_sites;
	const size_t *end = config->endpoint;
	size_t * const *conn = config->connected_site;

	double min_tot = min_density * (double)volume;
	double max_tot = max_density * (double)volume;
	double target_length = 0.5 * (min_density + max_density) * (double)volume / (double)n_lin - 1.0;
	double min_len = (1.0 - tolerance) * target_length;
	double max_len = (1.0 + tolerance) * target_length;

	memset(visited_end, 0, n_ends * sizeof(bool));

	size_t m = 0;
	size_t tot_length = 0;
	size_t j;
	for (j = 0; j < n_lin; j++) {
		while (m < n_ends && visited_end[m]) m++;
		size_t prev = end[m];
		visited_end[m] = true;
		size_t curr = (conn[prev][0] != SIZE_MAX) ? conn[prev][0] : conn[prev][1];
		size_t length = 0;

		if (curr != SIZE_MAX) {
			length = 1;
			while ((conn[curr][0] != SIZE_MAX) && (conn[curr][1] != SIZE_MAX)) {
				size_t next = (conn[curr][0] != prev) ? conn[curr][0] : conn[curr][1];
				prev = curr;
				curr = next;
				length++;
			}
		} else curr = prev;

		size_t k = m + 1;
		while (k < n_ends && (visited_end[k] || end[k] != curr)) k++;
		if (k < n_ends) visited_end[k] = true;

		// Enforce per-chain monodispersity only when n_linear_chains > 1
		if (n_lin > 1 && ((double)length < min_len || (double)length > max_len)) return false;
		tot_length += length;
		if ((double)tot_length > max_tot) return false; // early exit
	}
	if ((double)tot_length < min_tot) return false;

	*tot_length_out = tot_length;
	return true;
}


//////////////////////////////////////////////////////////////////////////////
// WRITE CONFIGURATION TO DISK
bool write_configuration(const Configuration *config, const char *system_label, size_t config_idx) {
	char config_filename[256];
	snprintf(config_filename, sizeof(config_filename), "configurations_monodisperse_ends_on_walls/config_%s_%zulinear_%09zu.dat", system_label, config->n_linear_chains, config_idx);
	FILE *config_file = fopen(config_filename, "w");
	if (!config_file) {
		fprintf(stderr, "write_configuration: could not open %s for writing.\n", config_filename);
		return false;
	}

	size_t * const *conn = config->connected_site;
	size_t j;
	for (j = 0; j < config->n_sites; j++) fprintf(config_file, "%zu %zu\n", conn[j][0], conn[j][1]);
	fclose(config_file);

	return true;
}


//////////////////////////////////////////////////////////////////////////////
// CONDITIONED MARKOV CHAIN (ENDS ON WALLS + MONODISPERSE / TARGET DENSITY)
void samc_trajectory(Configuration *config, size_t **nearest_neighbor, Parameters *param, long *idum, bool output, double min_density, double max_density, double tolerance) {
	size_t i;
	size_t n_lin = config->n_linear_chains;

	// Build system label string
	size_t sys_len = 1;
	for (i = 0; i < param->dimension; i++) {
		sys_len += (size_t)snprintf(NULL, 0, "%zu", param->lattice_side[i]);
		if (i < param->dimension - 1) sys_len += 1;
	}
	char *system_label = (char *)malloc(sys_len * sizeof(char));
	if (!system_label) return;
	size_t pos = 0;
	for (i = 0; i < param->dimension; i++) {
		pos += (size_t)snprintf(system_label + pos, sys_len - pos, "%zu", param->lattice_side[i]);
		if (i < param->dimension - 1 && pos < sys_len) pos += (size_t)snprintf(system_label + pos, sys_len - pos, "x");
	}
	size_t volume = config->n_sites;
	bool *visited_end = (bool *)malloc(2 * n_lin * sizeof(bool));
	if (!visited_end) {
		free(system_label);
		return;
	}

	// Step 1: Equilibration burn-in from deterministic initial snake
	size_t t_equil = 10 * volume;
	for (i = 0; i < t_equil; i++) SAMC_MOVE(config, nearest_neighbor, idum);

	// Evaluate initial conditioned state at start of stationarity
	size_t tot_length = 0;
	bool in_A = endpoints_on_walls(config) && check_chain_lengths(config, min_density, max_density, tolerance, visited_end, &tot_length);

	// Step 2: Calibrate K-hit stride in stationarity
	size_t t_cal = (param->n_steps_per_dump > 0) ? (4 * param->n_steps_per_dump) : (10 * volume);
	size_t cal_hits = 0;
	for (i = 0; i < t_cal; i++) {
		if (SAMC_MOVE(config, nearest_neighbor, idum)) in_A = endpoints_on_walls(config) && check_chain_lengths(config, min_density, max_density, tolerance, visited_end, &tot_length);
		if (in_A) cal_hits++;
	}
	size_t K = (cal_hits > 0) ? cal_hits : 1;

	// Step 3: Production sampling via K-hit induced Markov chain
	size_t n_generated = 0;
	size_t hits_since_dump = 0;
	size_t total_steps = 0;

	clock_t start = clock();

	while (n_generated < param->n_dumps) {
		if (SAMC_MOVE(config, nearest_neighbor, idum)) in_A = endpoints_on_walls(config) && check_chain_lengths(config, min_density, max_density, tolerance, visited_end, &tot_length);
		total_steps++;

		if (in_A) {
			hits_since_dump++;
			if (hits_since_dump >= K) {
				if (output && !write_configuration(config, system_label, n_generated)) break;

				clock_t now = clock();
				double cpu_time = ((double)(now - start)) / CLOCKS_PER_SEC;
				printf("%zu %zu %g\n", n_generated, tot_length, cpu_time);
				start = now;

				n_generated++;
				hits_since_dump = 0;
			}
		}
	}
	printf("End of Markov chain. %zu configurations generated in %zu production steps (K = %zu).\n", n_generated, total_steps, K);

	free(visited_end);
	free(system_label);
}


//////////////////////////////////////////////////////////////////////////////
// RANDOM INTEGER
size_t rand_int(size_t max_value, long *idum) { return (size_t)(max_value * ran2(idum)); }


//////////////////////////////////////////////////////////////////////////////
// MEMORY ALLOCATION FUNCTION
// Allocate 2D arrays as pointer table (rows) + one contiguous data block, avoiding O(n_sites) small mallocs and drastically reduces fragmentation/overhead
size_t **alloc_2d_ull(size_t rows, size_t cols) {
	if (rows != 0 && cols > SIZE_MAX / rows) return NULL;
	size_t n = rows * cols;
	if (n > SIZE_MAX / sizeof(size_t)) return NULL;
	size_t **a = malloc(rows * sizeof(*a));
	if (!a) return NULL;
	a[0] = malloc(n * sizeof(**a));
	if (!a[0]) { free(a); return NULL; }
	size_t i;
	for (i = 1; i < rows; i++)
	a[i] = a[0] + i * cols;

	return a;
}


// MEMORY CLEANER
void free_2d_ull(size_t **a) {
	if (!a) return;
	free(a[0]);
	free(a);
}


//////////////////////////////////////////////////////////////////////////////
// EXTRACT CHAIN COORDINATES
void print_unwrapped_configuration(Configuration *config) {
	size_t e, i, d;
	int k;
	size_t dim = config->dimension;
	size_t *lattice_side = config->lattice_side;
	size_t n_sites = config->n_sites;
	bool *visited = calloc(n_sites, sizeof(bool));
	size_t n_endpoints = 2 * config->n_linear_chains;

	// LINEAR CHAINS
	for (e = 0; e < n_endpoints; e++) {
		size_t start = config->endpoint[e];
		if (visited[start]) continue;
		size_t prev = SIZE_MAX;
		size_t curr = start;
		long *unwrap = calloc(dim, sizeof(long));
		size_t *coord = get_coordinates_from_site_index(dim, lattice_side, curr);
		for (d = 0; d < dim; d++) unwrap[d] = coord[d];
		size_t length = 0;
		printf("linear ");

		// First pass: count length
		{
			size_t tmp_prev = SIZE_MAX;
			size_t tmp_curr = start;
			while (tmp_curr != SIZE_MAX && !visited[tmp_curr]) {
				visited[tmp_curr] = true;
				length++;
				size_t next = SIZE_MAX;
				int k;
				for (k = 0; k < 2; k++) {
					size_t c = config->connected_site[tmp_curr][k];
					if (c != SIZE_MAX && c != tmp_prev) {
						next = c;
						break;
					}
				}
				tmp_prev = tmp_curr;
				tmp_curr = next;
			}
		}
		printf("%zu\n", length - 1);

		// Reset visited for proper traversal
		curr = start;
		prev = SIZE_MAX;
		for (i = 0; i < length; i++)	{
			printf("%ld", unwrap[0]);
			for (d = 1; d < dim; d++) printf(" %ld", unwrap[d]);
			printf("\n");
			size_t next = SIZE_MAX;
			for (k = 0; k < 2; k++) {
				size_t c = config->connected_site[curr][k];
				if (c != SIZE_MAX && c != prev) {
					next = c;
					break;
				}
			}
			if (next == SIZE_MAX) break;
			size_t *next_coord = get_coordinates_from_site_index(dim, lattice_side, next);
			for (d = 0; d < dim; d++) {
				int step = periodic_step(coord[d], next_coord[d], lattice_side[d]);
				unwrap[d] += step;
			}
			free(coord);
			coord = next_coord;
			prev = curr;
			curr = next;
		}
		free(coord);
		free(unwrap);
	}

	// RINGS
	for (i = 0; i < n_sites; i++) {
		if (visited[i]) continue;
		size_t start = i;
		size_t prev = SIZE_MAX;
		size_t curr = start;
		long *unwrap = calloc(dim, sizeof(long));
		size_t *coord = get_coordinates_from_site_index(dim, lattice_side, curr);
		for (d = 0; d < dim; d++) unwrap[d] = coord[d];
		long total_disp[dim];
		for (d = 0; d < dim; d++) total_disp[d] = 0;
		size_t length = 0;

		// First pass to count
		do {
			visited[curr] = true;
			length++;
			size_t next = (config->connected_site[curr][0] != prev) ? config->connected_site[curr][0] : config->connected_site[curr][1];
			prev = curr;
			curr = next;
		} while (curr != start);
		printf("ring ");

		// Second pass for unwrapping
		prev = SIZE_MAX;
		curr = start;
		bool winding = false;
		printf("%zu\n", length);

		do {
			printf("%ld", unwrap[0]);
			for (d = 1; d < dim; d++) printf(" %ld", unwrap[d]);
			printf("\n");
			size_t next = (config->connected_site[curr][0] != prev) ? config->connected_site[curr][0] : config->connected_site[curr][1];
			size_t *next_coord = get_coordinates_from_site_index(dim, lattice_side, next);
			for (d = 0; d < dim; d++) {
				int step = periodic_step(coord[d], next_coord[d], lattice_side[d]);
				unwrap[d] += step;
				total_disp[d] += step;
			}
			free(coord);
			coord = next_coord;
			prev = curr;
			curr = next;
		} while (curr != start);

		for (d = 0; d < dim; d++) if (total_disp[d] != 0) winding = true;
		if (winding) printf("#winding\n"); // written below coordinates!

		free(coord);
		free(unwrap);
	}

	free(visited);
}


// PERIODIC STEP
static int periodic_step(size_t a, size_t b, size_t lattice_side) {
	if ((a + 1) % lattice_side == b) return +1;
	if ((b + 1) % lattice_side == a) return -1;
	return 0;
}
