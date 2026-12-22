# Where Lattice Boltzmann Runs Fail

This script measures how a D2Q9 lattice Boltzmann run loses accuracy or stability: through a coarse lattice, a careless corner, a high Mach number, or a viscosity that is too small. It runs a lid-driven cavity, decaying vortices and a thin shear layer, and compares them with a benchmark, an exact solution and each other.

## Overview

- Runs a lid-driven cavity at Re = 100 on 16 to 64 nodes per side at fixed $\tau = 0.6$ and extrapolates the smallest centreline velocity.
- Repeats it with the lid speed also given to the two diagonal links that end in the lid corners, which reduces the order of accuracy from two to one.
- Runs Taylor–Green vortices at lattice velocities from 0.01 to 0.32 on two lattices.
- Rolls up a doubly periodic shear layer at Re = 30,000 on $128 \times 128$ nodes with the BGK and with the regularised collision.
- Draws the relaxation time that a Reynolds number and a lattice size force on the user.

## Mathematical Background

A lattice flow with $N$ nodes per length, velocity $U$ and Reynolds number $\mathrm{Re}$ needs

$$
\tau - \frac12 = \frac{3UN}{\mathrm{Re}}
$$

The BGK collision multiplies every departure from equilibrium by $1 - 1/\tau$. The regularised collision of Latt and Chopard first replaces the departure by the part that carries stress,

```math
f_i^\star = f_i^{\mathrm{eq}} + \left(1 - \frac1\tau\right)\frac{9}{2}\,w_i\sum_{\alpha,\beta}\left(c_{i\alpha}c_{i\beta} - \tfrac13\delta_{\alpha\beta}\right)\Pi_{\alpha\beta}, \qquad \Pi_{\alpha\beta} = \sum_i c_{i\alpha}c_{i\beta}\left(f_i - f_i^{\mathrm{eq}}\right)
```

Walls use half-way bounce-back. A lid moving with speed $U$ changes the reflected population by $-6w_ic_{ix}U$.

## Implementation

- `_advance` is the Numba kernel for both collisions, with periodic edges or walls; `advance` wraps it.
- `cavity` runs to a steady state, `minimum` reads the smallest velocity from a parabola through three nodes, and `extrapolate` removes the leading error with the two finest runs.
- `vortex_error` compares the velocity with the exact decaying vortices after they have lost half their speed.
- `shear_layer` stops when the energy is no longer finite or has grown far beyond its start value.
- The constants at the top of the file set the sizes, speeds and Reynolds numbers.

## Usage

```bash
python main.py                          # print the results and show the figures
python main.py --no-show --output .     # save the figures in the current directory
```

| Flag | Meaning |
| --- | --- |
| `--no-show` | Do not open plot windows |
| `--output DIR` | Create `DIR` and save the figures as PNG files |

## Output

The script takes about 40 s and prints:

```text
cavity N =  16, U = 0.208: min u/U = -0.2153 at y = 0.4731 after 2700 steps; lid on the corner links: -0.1931
cavity N =  24, U = 0.139: min u/U = -0.2145 at y = 0.4621 after 4325 steps; lid on the corner links: -0.1991
cavity N =  32, U = 0.104: min u/U = -0.2142 at y = 0.4602 after 7675 steps; lid on the corner links: -0.2023
cavity N =  48, U = 0.069: min u/U = -0.2141 at y = 0.4592 after 16584 steps; lid on the corner links: -0.2060
cavity N =  64, U = 0.052: min u/U = -0.2140 at y = 0.4586 after 28267 steps; lid on the corner links: -0.2080
extrapolated to an infinite lattice: -0.2140
vortices N = 32: 6.23e-03, 6.15e-03, 5.83e-03, 4.76e-03, 6.15e-03, 3.20e-02
vortices N = 64: 1.54e-03, 1.46e-03, 1.21e-03, 1.58e-03, 8.15e-03, 3.71e-02
shear layer, BGK: reached t = 0.65, E = 0.4819
shear layer, regularised: reached t = 2.00, E = 0.4642
```

![Cavity against the benchmark, and convergence with two corner rules](lbm_cavity.png)

![Error of decaying vortices against the lattice velocity](lbm_mach_error.png)

![Shear layer with the BGK and the regularised collision](lbm_shear_layer.png)

![Relaxation time against Reynolds number](lbm_parameter_chart.png)

## Related Notes

- [The Lattice Boltzmann Algorithm](../../../notes/numerical/lattice_boltzmann/lattice_boltzmann_algorithm.md)
- [The Lattice Boltzmann Method in Practice](../../../notes/numerical/lattice_boltzmann/practical_lbm.md)
