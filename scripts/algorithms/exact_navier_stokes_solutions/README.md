# Exact Solutions of the Navier–Stokes Equations

Evaluates four exact solutions of the incompressible Navier–Stokes equations: Couette and Poiseuille flow between plates, the wall set suddenly in motion, and the start-up of channel flow.

## Overview

- Plots the flow between a fixed and a moving plate for four pressure gradients.
- Plots Stokes's first problem for water at 1, 10 and 60 s and collapses the profiles onto one curve.
- Sums the Fourier series for a channel in which a pressure gradient is switched on, and compares the centreline speed with frictionless acceleration.

## Mathematical Background

With $\eta = y/h$ and $P = Gh^2/(2\mu U)$, where $G = -dp/dx$:

```math
\frac{u}{U} = \eta + P\,\eta(1 - \eta),
\qquad \frac{u}{U} = \mathrm{erfc}\left(\frac{y}{2\sqrt{\nu t}}\right)
```

```math
\frac{u}{u_{max}} = 4\eta(1 - \eta) - \sum_{n=1,3,\dots}
\frac{32}{n^3\pi^3}\sin(n\pi\eta)\, e^{-n^2\pi^2\nu t/h^2}
```

## Implementation

- `couette_poiseuille(eta, pressure)`, `stokes_first(y, t, nu)` and `channel_startup(eta, tau, terms)` are the three formulas.
- `NU_WATER`, `NU_AIR` and `CHANNEL` set the fluids and the gap.

## Usage

```bash
python main.py                          # show the figures
python main.py --no-show --output .     # save the figures in the current directory
```

## Output

![Couette–Poiseuille profiles](exact_couette_poiseuille.png)

![Stokes's first problem](exact_stokes_first_problem.png)

![Start-up of channel flow](exact_channel_startup.png)

After one minute the motion of the wall has reached 28 mm in water and 109 mm in air, measured at 1% of the wall speed. The channel reaches 95% of its final speed at $`0.307\,h^2/\nu`$.

## Related Notes

- [Navier–Stokes Equations](../../../notes/fluid_mechanics/governing_equations/navier_stokes.md)
- [Pipe Flow](../../../notes/fluid_mechanics/internal_flow/pipes.md)
- [Boundary Layers](../../../notes/fluid_mechanics/viscous_flow/boundary_layers.md)
