# Kinetic Gas Relaxation

This script follows a gas from colliding molecules to viscosity: it simulates two beams of molecules relaxing to a Maxwellian, shows the distortion that carries viscous stress, and finds the Knudsen number at which viscosity stops describing the gas. All quantities are computed from textbook kinetic theory for nitrogen modelled as hard spheres, and the random collisions use a fixed seed.

## Overview

- Computes the number density and the mean free path of nitrogen and draws the Knudsen number against the size of the flow at three pressures.
- Counts molecules in boxes from nanometres to millimetres in a gas with a density wave, to show between which sizes a density is well defined.
- Draws velocity distributions whose area, centre and width are density, velocity and temperature, and two very different ones that share all three.
- Collides 400,000 molecules in random pairs and follows the distribution, the function $H$ and the difference between the two temperatures.
- Draws the Maxwellian, the sheared distribution and their difference.
- Solves for the exact decay rate of a shear wave in a BGK gas and in the same gas with three velocities.

## Mathematical Background

The mean free path is $\lambda = k_BT/(\sqrt2\pi d^2p)$. In a two-dimensional pair collision the relative velocity is turned by a random angle, which conserves momentum and energy. On average this removes half of $v_x^2 - v_y^2$ from the pair, so $\langle v_x^2\rangle - \langle v_y^2\rangle$ decays as $e^{-t/2}$ with $t$ in collisions per molecule.

A shear rate $G$ in a BGK gas with relaxation time $\tau$ distorts the Maxwellian to first order as

```math
f = f^{\mathrm{eq}}\left(1 - \frac{\tau G}{RT}\, v_x v_y\right), \qquad P_{xy} = -p\,\tau\,G
```

For a shear wave of wavenumber $k$ that decays as $e^{-st}$, put $`K = k\sqrt{RT}\,\tau`$ and $a = (1 - s\tau)/K$. The BGK equation then requires

```math
K = \sqrt{\frac{\pi}{2}}\; e^{a^2/2}\, \mathrm{erfc}\left(\frac{a}{\sqrt2}\right)
```

which gives $s \approx \nu k^2(1 - K^2)$ for small $K$ and has no solution of this kind for $K > \sqrt{\pi/2}$.

## Implementation

- `number_density`, `mean_free_path` and `counted_density` give the numbers of the first two figures.
- `two_beams`, `collide`, `h_function` and `relax` run the collision experiment.
- `maxwellian_1d`, `sheared_distribution` and `shear_stress` evaluate the distributions and integrate the stress.
- `shear_wave_rate(K)` solves the relation above, and `three_velocity_rate(K)` its counterpart for the velocities $0, \pm\sqrt3$. Both return $s\tau$, which is $K^2$ for Navier–Stokes.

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

For nitrogen at 293.15 K and one atmosphere the script prints $n = 2.503\times10^{25}\ \text{m}^{-3}$ and $\lambda = 6.567\times10^{-8}\ \text{m}$. The collisions conserve energy to $10^{-16}$, lower $H$ from $-1.442$ to $-2.366$ and give a stress relaxation time of 1.964 collisions, where the theory says 2.

![Knudsen number against flow size at three pressures](knudsen_numbers.png)

![Density counted in boxes of growing size](averaging_volume.png)

The count scatters in small boxes, has a plateau, and drifts when the box is as large as the flow.

![Velocity distributions and their moments](distribution_moments.png)

![Two beams relax to a Maxwellian](collision_relaxation.png)

![Maxwellian, sheared distribution and difference](sheared_distribution.png)

![Decay rate of a shear wave against the mean free path](shear_wave_knudsen.png)

At $K = 0.1$ the exact rate is 0.990 of the Navier–Stokes value, at $K = 1$ it is 0.697. Three velocities give 0.990 and 0.285.

## Related Notes

- [Introduction to the Lattice Boltzmann Method](../../../notes/numerical/lattice_boltzmann/intro.md)
- [From Newton to Navier–Stokes](../../../notes/numerical/lattice_boltzmann/from_newton_to_nse.md)
- [The Boltzmann Equation](../../../notes/numerical/lattice_boltzmann/boltzmann_equation.md)
