# Factored Eikonal with six-tetrahedron pyramidal stencil

This repository contains two C implementations for 3D anisotropic eikonal traveltime modeling and a small set of runnable examples used to compare them.

- `direct_fd/`: standard finite-difference eikonal solver
- `factored_fd/`: multiplicative-factorization eikonal solver
- `examples/`: reproducible example cases and plotting scripts

The top-level tree does not include the wave-equation code itself. Some example scripts call a sibling `SMIwiz/` checkout at `../SMIwiz` for wavefield forward modeling.

## Repository Layout

### `direct_fd/`

Builds a `main` executable that:

- solves the traveltime field and writes `traveltime.bin`
- uses built-in constant `Vp`, `epsilon`, and `delta` values when `use_external_model=0`
- can load external `vp`, `epsilon`, and `delta` volumes from raw float32 binaries
- writes `realtime.bin` and `error.bin` for the homogeneous fallback case

Important runtime parameters:

- grid: `n1`, `n2`, `n3`, `h1`, `h2`, `h3`
- source: `x_source`, `y_source`, `z_source`
- iterations: `iteration`
- external model toggle: `use_external_model=0|1`
- external model files: `vp_file`, `eps_file`, `del_file`

### `factored_fd/`

Builds a `main` executable that:

- solves the factorized eikonal system and writes `traveltime.bin`
- also writes intermediate factorization outputs: `T0.bin`, `tau.bin`, and `coeff_a.bin` through `coeff_e.bin`
- uses the same constant fallback model when external volumes are unavailable
- writes `realtime.bin` and `error.bin` for the homogeneous fallback case

Important runtime parameters:

- grid: `n1`, `n2`, `n3`, `h1`, `h2`, `h3`
- source: `x_source`, `y_source`, `z_source`
- iterations: `niter`
- convergence epsilon: `epsilon`
- external model toggle: `default=1` to try loading model files, otherwise it falls back to constants
- external model files: `Vp`, `epsilon_file`, `delta_file`

### `examples/`

Available cases:

- `examples/homogenous/`: constant-model comparison using the solvers' built-in defaults
- `examples/bp2004/`: BP 2004 volume example
- `examples/overthrust /`: Overthrust volume example

Note: `examples/overthrust /` currently has a trailing space in the directory name, so paths to that example must be quoted.

## Build

Each solver is built independently:

```bash
cd direct_fd && make
cd ../factored_fd && make
```

Both `Makefile`s produce a `main` executable in their own directory.

## Running the Solvers Directly

Homogeneous fallback run:

```bash
cd direct_fd
./main use_external_model=0 n1=101 n2=101 n3=51 h1=100 h2=100 h3=100 x_source=6000 y_source=5000 z_source=2000
```

External-model run with raw float32 volumes in `(x, y, z)` storage order:

```bash
cd direct_fd
./main use_external_model=1 vp_file=/path/to/vp.bin eps_file=/path/to/epsilon.bin del_file=/path/to/delta.bin
```

For the factorized solver, the equivalent arguments are:

```bash
cd factored_fd
./main default=1 Vp=/path/to/vp.bin epsilon_file=/path/to/epsilon.bin delta_file=/path/to/delta.bin
```

Both solvers expect contiguous float32 volumes with shape `n1 x n2 x n3`.

## Example Workflows

### Homogeneous Case

```bash
bash examples/homogenous/run.sh
```

This script:

- builds both solvers
- runs the constant-model case
- stores outputs under `examples/homogenous/output/`

### BP 2004 Case

```bash
bash examples/bp2004/run.sh
```

This script:

- expects `vp.bin`, `epsilon.bin`, and `delta.bin` under `examples/bp2004/input/`
- runs both eikonal solvers
- stores outputs under `examples/bp2004/output/`
- then calls `examples/bp2004/wave_forward.sh`

### Overthrust Case

```bash
bash 'examples/overthrust /run.sh'
```

This script follows the same pattern as the BP 2004 case, but uses the Overthrust grid and writes into `examples/overthrust /output/`.

## Plotting

Each example directory contains its own plotting helpers, for example:

```bash
bash examples/homogenous/plot/plot_all.sh
bash examples/bp2004/plot/plot_all.sh
bash 'examples/overthrust /plot/plot_all.sh'
```

## Wave-Equation Dependency

The BP 2004 and Overthrust example runners invoke:

- `examples/bp2004/wave_forward.sh`
- `examples/overthrust /wave_forward.sh`

Those scripts expect an executable at:

```bash
../SMIwiz/bin/SMIwiz
```

They also expect additional wave-model inputs such as `fvp.bin`, `fepsil.bin`, `fdelta.bin`, `frho`, `fricker`, `fazimul`, and `fdip` inside the example `input/` directories.

If `SMIwiz` is not available, run the eikonal parts only or skip the wave-equation step.
