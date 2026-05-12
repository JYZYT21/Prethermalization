# Run Notes

This document records practical notes for running the simulations.

## 1. General workflow

The project uses the following workflow:

```text
Julia simulation -> CSV data -> MATLAB plotting and fitting
```

Julia scripts generate `.csv` files. MATLAB scripts read those `.csv` files from the current working directory.

Therefore, in most cases, run the MATLAB scripts inside the folder that contains the corresponding data files.

## 2. Julia threads

The Julia scripts use multi-threading through `Base.Threads`.

A typical command is:

```bash
julia --threads auto script_name.jl
```

For example:

```bash
julia --threads auto Simulate_Floquet.jl
```

or

```bash
julia --threads auto RMD_Simulation2.jl
```

## 3. Quick test before full simulation

The default simulation parameters can be computationally expensive.

Before a full run, it is recommended to reduce:

```julia
N_samples
max_cycles
omega_list_pi
```

For example:

```julia
N_samples = 4
max_cycles = 10_000
omega_list_pi = [1.0, 1.2]
```

After confirming that the script works, restore the production parameters.

## 4. Thermalization-time threshold

The thermalization time is defined by the first time at which the normalized decorrelator crosses:

```text
d = 0.9
```

If the threshold is not reached within `max_cycles`, the thermalization time is set to `max_cycles`.

## 5. RMD multipolar order

The RMD scripts use:

```julia
multipolar_order = 0
multipolar_order = 1
multipolar_order = 2
```

corresponding to:

```text
0: unipolar
1: dipolar
2: quadrupolar
```

Make sure that the output data are copied or generated into the matching folder.

## 6. Fourier analysis

The Fourier analysis script `FFT.m` reads the RMDTC data file:

```matlab
data_RMDTC_omega_*.csv
```

The parameter

```matlab
target_omega_pi
```

must match the frequency in the filename.

The script uses the data before the decorrelator reaches the thermalization threshold. This avoids mixing the prethermal subharmonic signal with late-time thermalized dynamics.

## 7. Common errors

### MATLAB cannot find the CSV file

Check that:

1. The Julia script has already generated the `.csv` file.
2. MATLAB's current folder is the folder containing the `.csv` file.
3. The filename in the MATLAB script matches the actual filename.

### Julia simulation is too slow

Reduce:

```julia
N_samples
max_cycles
length(omega_list_pi)
```

and run a small test first.

### Scaling plot uses the wrong multipolar order

Check these parameters in the MATLAB scaling scripts:

```matlab
multipolar_order
alpha_subscript
csv_file
```

The conversion from cycle number to physical time depends on the multipolar order in the RMDTC scaling plots.