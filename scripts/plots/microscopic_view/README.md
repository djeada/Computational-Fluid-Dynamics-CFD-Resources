# Microscopic vs. Macroscopic View of a Fluid

This script shows when a crowd of molecules can be treated as a continuous fluid, by counting the molecules of air in boxes of growing size. Two further figures contrast molecules with the velocity field they add up to, and a solid with a fluid under the same shear stress.

## Overview

- Draws 150 molecules at seeded random positions, each with the local flow velocity plus a random velocity three times as large, beside the smooth velocity field itself. This panel is a sketch in arbitrary units.
- Draws the number of molecules in 900 boxes with sides from 3 nm to 16 mm, for air at 1 atm and 20 °C, and plots the measured density with the expected scatter.
- Lets the density vary over a length of 1 mm, so that large boxes average over the flow.
- Draws the shear angle of an ideal elastic solid and a viscous fluid while a constant stress acts and after it is removed.
- Prints the number density, the mean spacing and the mean free path.

## Mathematical Background

An ideal gas holds $n = p/(k_BT)$ molecules per unit volume. They are placed independently, so the count in a box of side $L$ follows a Poisson distribution with mean $N = nL^3$ and relative scatter $1/\sqrt{N}$. For hard spheres of diameter $d$ the mean free path is

```math
\lambda = \frac{1}{\sqrt{2}\, \pi d^2 n}
```

The example density is $1 + a\sin(x/\ell)$ with $\ell = 1$ mm and $a = 0.3$. Its mean over a box from $0$ to $L$ is $1 + a\ell(1 - \cos(L/\ell))/L$.

The velocity field in the first figure, $u = \sin(y/2)$ and $v = \cos(x/2)$, is free of divergence.

## Implementation

- `number_density(pressure, temperature)` and `mean_free_path(pressure, temperature, diameter)` evaluate the two formulas above.
- `measured_density(box, rng)` draws the counts. Above a million expected molecules it uses the normal distribution, which NumPy can sample for any mean.
- `box_average(box)` is the exact mean of the example density, written so that it stays accurate for small boxes.
- `molecule_positions`, `velocity` and `continuum_field` supply the first figure.

## Usage

```bash
python main.py                      # open the plot window
python main.py --no-show --output . # save the PNGs without opening a window
```

| Flag | Effect |
| --- | --- |
| `--no-show` | Do not open a plot window |
| `--output DIR` | Create `DIR` and save the PNGs in it |

## Output

![Molecules and the velocity field](microscopic_view.png)

![Density measured in boxes of growing size](density_averaging.png)

![A solid and a fluid under the same stress](solid_fluid_shear.png)

For air at 1 atm and 20 °C the script prints $n = 2.50\times10^{25}$ m⁻³, a mean spacing of 3.4 nm and a mean free path of 66 nm.

## Related Notes

- [Introduction to Fluid Mechanics](../../../notes/fluid_mechanics/intro.md): microscopic vs. macroscopic viewpoints and the continuum hypothesis.
- [The Boltzmann Equation](../../../notes/numerical/lattice_boltzmann/boltzmann_equation.md): the kinetic description and how continuum equations are recovered at small Knudsen number.
- [Continuity Equation](../../../notes/fluid_mechanics/governing_equations/continuity.md): the divergence-free condition satisfied by the plotted field.
