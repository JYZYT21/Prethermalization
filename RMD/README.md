# Random Multipolar Driving

This folder contains the numerical code for random multipolar driving (RMD) in a classical one-dimensional nearest-neighbor spin chain.

RMD is treated as an independent driving protocol from Floquet driving. It uses structured random temporal sequences with multipolar correlations.

## Subfolders

```text
noflip/
flip/
```

## `noflip/`

This folder contains the pure RMD protocol without global spin flips.

It is used to study:

- Heating suppression
- Prethermal plateau extension
- Thermalization-time scaling
- Multipolar-order dependence

No global flip is applied in this protocol, so it is not used as the main diagnostic of time-crystalline order.

## `flip/`

This folder contains the RMD protocol with global x-direction spin flips at the boundaries of multipolar blocks.

It is used to study:

- Prethermal windows under RMD
- Period-doubled magnetization dynamics
- Subharmonic Fourier peak
- Robustness under small flip imperfections
- Thermalization-time scaling with multipolar order

## Multipolar orders

The code mainly considers:

```text
n = 0: unipolar
n = 1: dipolar
n = 2: quadrupolar
```

Higher multipolar orders can be constructed by extending the recursive block construction in the Julia scripts.