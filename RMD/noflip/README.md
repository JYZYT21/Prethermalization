# Pure RMD without Global Flips

This folder contains the pure random multipolar driving protocol without global flips.

The purpose of this part is to test whether multipolar temporal correlations can suppress heating and extend the prethermal plateau.

## Files

```text
RMD_Simulation1.jl
Pure_RMD_Scaling.jl
unipolar/observed_quantity.m
dipolar/observed_quantity.m
quadrupolar/observed_quantity.m
tau/Plot_Scaling_PureDTC.m
```

## File descriptions

### `RMD_Simulation1.jl`

This Julia script performs time-domain simulations for pure RMD.

It computes:

- `Cycle`
- `H_eff`
- `Mz`
- `Decorrelator`
- thermalization time extracted from `d = 0.9`

The output files are named in the form:

```text
data_pureRMD_omega_*.csv
data_tau_scaling.csv
```

The script contains the recursive construction of random multipolar sequences.

### `Pure_RMD_Scaling.jl`

This Julia script focuses on thermalization-time scaling for pure RMD.

It computes the mean and standard deviation of `tau*` over random samples and outputs:

```text
data_tau_scaling_PureRMD.csv
```

### `unipolar/observed_quantity.m`

MATLAB plotting script for the unipolar RMD time-domain observables.

### `dipolar/observed_quantity.m`

MATLAB plotting script for the dipolar RMD time-domain observables.

### `quadrupolar/observed_quantity.m`

MATLAB plotting script for the quadrupolar RMD time-domain observables.

### `tau/Plot_Scaling_PureDTC.m`

MATLAB script for plotting and fitting thermalization-time scaling under pure RMD.

## Basic workflow

Run the time-domain simulation:

```bash
julia --threads auto RMD_Simulation1.jl
```

Run the scaling calculation:

```bash
julia --threads auto Pure_RMD_Scaling.jl
```

Then go to the corresponding MATLAB subfolder and run:

```matlab
observed_quantity
```

For thermalization-time scaling:

```matlab
Plot_Scaling_PureDTC
```

## Notes

Before running the scripts, check the following parameters:

```julia
multipolar_order
omega_list_pi
max_cycles
N_samples
```

For `n = 0`, `n = 1`, and `n = 2`, save the corresponding output data in the matching subfolders:

```text
unipolar/
dipolar/
quadrupolar/
tau/
```