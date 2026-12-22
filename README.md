# SAMC sampling of fully packed linear chains with near-equal lengths

> **This is an AI work.** This README was written by an AI model (Claude, by Anthropic).

> **You must provide your own `ran2`.** The random number generator is not included: `ran2.c` contains only an empty placeholder. The code compiles without it, but the results are meaningless and the program may never stop. See [Provide `ran2`](#provide-ran2).

C code for self-assembly Monte Carlo (SAMC) sampling of `n` linear chains on a hypercubic lattice box in which every site is occupied. Sites that do not belong to a linear chain belong to closed rings. Each side of the box can be periodic (`pbc`) or closed by hard walls (`cbc`).

Configurations are written only if the linear chains satisfy the requested total density and have nearly equal lengths.

## Contents

| Path | Purpose |
|---|---|
| `src_monodisperse/` | Condition on density and chain lengths |
| `src_monodisperse_ends_on_walls/` | Same, and every chain end must also lie on a hard wall |
| `16Px8x4_2linear/` | Example run directory, with its `INPUT_PARAMETERS.DAT` |

Each source directory contains the sampler (`main_sampling.c`), the coordinate extractor (`main_chain_coordinates.c`), the shared functions (`functions.c`), the `ran2.c` placeholder and two launch scripts.

## Requirements

- `gcc` (or `clang` available as `gcc`) and `bash`
- your own implementation of `ran2`

## Provide `ran2`

Replace the placeholder in **both** `src_monodisperse/ran2.c` and `src_monodisperse_ends_on_walls/ran2.c`, keeping this interface:

```c
float ran2(long *idum);
```

- It returns a uniform random number in `[0, 1)`. The returned `float` must never equal `1.0`, otherwise the code reads outside its arrays.
- `idum` points to the generator state. The first call receives a negative value (the seed, `-1` by default), which must initialize the generator.

The name refers to the generator in *Numerical Recipes*. Check the licence of any implementation you use before redistributing it.

The seed is set in `main_sampling.c` (`long seed = -1;`). Repeated runs give the same configurations unless you change it.

## Input

The run directory must be named `<system>_<n>linear` and sit next to the source directories. It must contain `INPUT_PARAMETERS.DAT`:

```
dimension		3
lattice_side		16 pbc
lattice_side		8 cbc
lattice_side		4 cbc
n_linear_chains		2
n_dumps			10
n_steps_per_dump	2560
```

| Key | Meaning |
|---|---|
| `dimension` | Lattice dimension; must come before the sides |
| `lattice_side` | Side length and boundary condition, one line per dimension |
| `n_linear_chains` | Number of linear chains, at least 1 |
| `n_dumps` | Number of configurations to write |
| `n_steps_per_dump` | SAMC steps between checks, at least 1; see [Sampling](#sampling) |

The input is not validated. Use sides of at least 3, write `pbc` in lower case (anything else is read as `cbc`), and include every key.

## Run

Run the scripts from inside the source directory:

```bash
cd src_monodisperse
bash launch_sampling.sh 16Px8x4 2 0.7 1.0 0.3
bash launch_chain_coordinates.sh 16Px8x4 2
```

The arguments of `launch_sampling.sh` are `<system> <n_linear_chains> <min_density> <max_density> <tolerance>`. It deletes the configurations of the previous run before starting. For the ends-on-walls version, use the same commands from `src_monodisperse_ends_on_walls`; at least one side must be `cbc`.

### Acceptance criteria

Lengths are counted in **bonds** (monomers minus one). With `V` the number of sites and `n` the number of chains:

- the total length must lie between `min_density * V` and `max_density * V`;
- for `n > 1`, each length must be within a fraction `tolerance` of the target length.

| Version | Target length |
|---|---|
| `src_monodisperse` | `(min_density + max_density)/2 * V/n - 1` |
| `src_monodisperse_ends_on_walls` | `(min_density + max_density)/2 * V/n - 1` |

The target length printed in the log does not include the `- 1`. The program keeps running until it has written `n_dumps` configurations, so it never stops if the criteria cannot be met.

## Sampling

At each step a random chain end bonds to a random neighbouring site that it is not already bonded to, and one bond of that site is removed to keep the box fully packed. Moves that cross a hard wall or would isolate a site are rejected.

- **`src_monodisperse`** checks the criteria once every `n_steps_per_dump` steps and writes the configuration if they are met. There is no separate equilibration stage.
- **`src_monodisperse_ends_on_walls`** first runs `10 V` equilibration steps. It then counts the steps `K` that satisfy the criteria during `4 * n_steps_per_dump` steps, and writes one configuration every `K` such steps. `K` is printed at the end of the log. If it is very small, consecutive configurations are strongly correlated: increase `n_steps_per_dump`.

## Output

Files are written in the run directory. `<version>` is `monodisperse` or `monodisperse_ends_on_walls`.

- `configurations_<version>/config_*.dat`: one line per site with the indices of its two bonded sites. `18446744073709551615` means "no bond" and marks a chain end. The index of site `(x0, x1, x2, ...)` is `x0 + L0*(x1 + L1*(x2 + ...))`.
- `chain_coordinates_<version>/chain_coordinates_*.dat`: for each chain, a line `linear <bonds>` followed by `bonds + 1` coordinate lines, or `ring <bonds>` followed by `bonds` coordinate lines. Coordinates are unwrapped across periodic sides. The line `#winding` follows a ring that winds around the box.
- `log/`: program output and timing. Each written configuration has a line with its index, the total linear length in bonds and the CPU time in seconds.
