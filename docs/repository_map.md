# Repository Map

This document describes the organization of the `Prethermalization` repository.

## Top-level structure

```text
Prethermalization/
├── Floquet/
├── RMD/
└── docs/
```

## Floquet

The `Floquet` folder contains scripts for the periodically driven classical spin chain.

```text
Floquet/
├── Simulate_Floquet.jl
├── Floquet_Scaling.jl
├── observed_quantity.m
└── tau_Scaling.m
```

### Purpose

This part is used to reproduce and analyze prethermalization-like discrete time-crystalline dynamics under Floquet driving.

### Main outputs

```text
data_omega_*.csv
data_tau_scaling_Floquet.csv
```

## RMD without global flips

The `RMD/noflip` folder contains pure RMD simulations.

```text
RMD/noflip/
├── RMD_Simulation1.jl
├── Pure_RMD_Scaling.jl
├── unipolar/
├── dipolar/
├── quadrupolar/
└── tau/
```

### Purpose

This part tests how multipolar temporal correlations suppress heating and extend the prethermal plateau.

### Main outputs

```text
data_pureRMD_omega_*.csv
data_tau_scaling_PureRMD.csv
```

## RMD with global flips

The `RMD/flip` folder contains RMD simulations with global spin flips.

```text
RMD/flip/
├── RMD_Simulation2.jl
├── RMDTC_Scaling.jl
├── unipolar/
├── dipolar/
├── quadrupolar/
└── tau/
```

### Purpose

This part studies period-doubled magnetization dynamics and subharmonic spectral response under RMD with global flips.

### Main outputs

```text
data_RMDTC_omega_*.csv
data_tau_scaling_RMDTC.csv
```

## MATLAB plotting folders

The folders

```text
unipolar/
dipolar/
quadrupolar/
tau/
```

are used for organizing MATLAB plotting and fitting scripts according to multipolar order and scaling analysis.

## Data policy

Generated numerical data are ignored by Git by default.

Large `.csv`, `.mat`, `.jld2`, `.h5`, and figure files should not be committed to the repository unless they are small demonstration files.