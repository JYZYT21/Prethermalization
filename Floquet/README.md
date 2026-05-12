# Floquet Driving

This folder contains the numerical code for the Floquet-driven classical one-dimensional nearest-neighbor spin chain.

The Floquet protocol is used to study prethermalization-like discrete time-crystalline dynamics.

## Files

```text
Simulate_Floquet.jl
Floquet_Scaling.jl
observed_quantity.m
tau_Scaling.m
```

## File descriptions

### `Simulate_Floquet.jl`

This Julia script performs long-time time-domain simulations under Floquet driving.

It computes and outputs:

- `Cycle`
- `H_eff`
- `Mz`
- `Decorrelator`

The output files are named in the form:

```text
data_omega_0.80.csv
data_omega_1.00.csv
data_omega_1.20.csv
data_omega_1.40.csv
```

### `Floquet_Scaling.jl`

This Julia script computes the thermalization time `tau*` for different driving frequencies.

The thermalization time is defined by the first time at which the decorrelator reaches:

```text
d = 0.9
```

The output file is:

```text
data_tau_scaling_Floquet.csv
```

### `observed_quantity.m`

This MATLAB script reads the time-domain `.csv` files and plots:

- Effective energy density
- z-direction magnetization
- Normalized decorrelator

### `tau_Scaling.m`

This MATLAB script reads:

```text
data_tau_scaling_Floquet.csv
```

and plots the thermalization-time scaling. It also fits the scaling exponent in the selected frequency window.

## Basic workflow

Run the Julia simulation:

```bash
julia --threads auto Simulate_Floquet.jl
```

Plot the time-domain observables in MATLAB:

```matlab
observed_quantity
```

Run the scaling calculation:

```bash
julia --threads auto Floquet_Scaling.jl
```

Plot and fit the scaling law:

```matlab
tau_Scaling
```

## Notes

The simulations may take a long time because the code performs long-time evolution and averages over multiple random initial states.

For quick tests, reduce:

```julia
N_samples
max_cycles
omega_list_pi
```