# Potential Flow by Superposition and Conformal Mapping

Builds plane potential flows from a uniform stream, a source, a vortex and a doublet, and maps the flow past a cylinder onto a Joukowski airfoil.

## Overview

- Draws the streamlines of the four elementary flows.
- Draws the flow past a cylinder for three values of the circulation and marks the stagnation points.
- Maps the circle to an airfoil at 6 degrees, with and without the Kutta condition, and plots the pressure coefficient on its surface.
- Prints the lift coefficient.

## Mathematical Background

The complex potential of a cylinder of radius $a$ in a stream $U$ with circulation $\Gamma$, positive counterclockwise, is

$$
F(z) = U\left(z + \frac{a^2}{z}\right) - \frac{i\Gamma}{2\pi}\ln z,
\qquad \frac{dF}{dz} = u - iv
$$

The map $z = \zeta + b^2/\zeta$ turns a circle of radius $R$ through $\zeta = b$ into an airfoil. The Kutta condition and the resulting lift coefficient are

$$
\Gamma = -4\pi UR\sin(\alpha + \beta),
\qquad C_L = 8\pi \frac{R}{c}\sin(\alpha + \beta)
$$

## Implementation

- `cylinder_potential` and `cylinder_velocity` are the two complex functions.
- `kutta_circulation(alpha, centre)` sets the circulation and `airfoil_surface(theta, gamma)` returns points and $C_p$.
- `airfoil_lift(alpha, centre)` uses the Kutta–Joukowski theorem. The test compares it with the integral of the pressure.
- `CENTRE` sets thickness and camber, `ALPHA` the angle of attack.

## Usage

```bash
python main.py                          # show the figures
python main.py --no-show --output .     # save the figures in the current directory
```

## Output

![Elementary flows](potential_elementary_flows.png)

![Cylinder with circulation](potential_cylinder.png)

![Joukowski airfoil](potential_joukowski_airfoil.png)

The default airfoil has $C_L = 1.212$ at 6 degrees.

## Related Notes

- [Potential Flow Theory](../../../notes/fluid_mechanics/inviscid_flow/potential_flow.md)
- [Bernoulli's Equation](../../../notes/fluid_mechanics/inviscid_flow/bernoulli.md)
