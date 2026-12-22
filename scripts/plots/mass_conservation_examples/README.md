# Conservation of Mass in Three Pictures

Shows what the continuity equation says about a contracting nozzle, a parcel of fluid that is stretched, and a gas compressed by a piston.

## Overview

- Draws the speed and five equal shares of the flow in a pipe that narrows from 100 to 40 mm.
- Carries a square with a divergence-free and with a diverging velocity field and prints its area at three times.
- Draws the paths of gas parcels under a piston and the density of the gas.

## Mathematical Background

The nozzle flow follows from the axisymmetric stream function $`\Psi = \frac12V_1R_1^2\,(r/R(x))^2`$, so that

```math
u = V_1\left(\frac{R_1}{R(x)}\right)^2,
\qquad v_r = u\, \frac{r}{R} \frac{dR}{dx}
```

satisfies continuity exactly. The axial speed is taken to be uniform over each section. The square moves with $u = ax$ and either $v = -ay$ or $v = 0$; its area grows as $e^{(\nabla\cdot\mathbf{v})t}$. Under the piston $\rho(t) = \rho_0L_0/L(t)$.

## Implementation

- `nozzle_radius(x)` and `nozzle_velocity(x, r)` define the nozzle.
- `deform(square, t, incompressible)` is the exact motion of the points, and `polygon_area` measures the result.
- `piston_density(t)` is the exact density.
- Dimensions and speeds are constants at the top of the file.

## Usage

```bash
python main.py                          # show the figures
python main.py --no-show --output .     # save the figures in the current directory
```

## Output

![Speed in a contracting nozzle](mass_conservation_nozzle.png)

![A square carried by two flows](mass_conservation_parcels.png)

![Gas under a piston](mass_conservation_piston.png)

The water leaves the nozzle at 12.5 m/s, 6.25 times the inlet speed.

## Related Notes

- [Continuity Equation](../../../notes/fluid_mechanics/governing_equations/continuity.md)
