# Virtual Work and Stability

Uses virtual work and potential energy to find the force of a toggle clamp, the buckling of a rigid bar on a torsional spring, and the snap-through of a spring-loaded two-bar arch. Equilibria are classified as stable or unstable from the curvature of the energy.

## Overview

- Toggle clamp: squeeze over push against the angle of the links, without friction and with friction in the pins.
- Bar with $k_t = 2$ kN·m/rad and $L = 1$ m: energy for three loads, the fork at the critical load, and the path of a bar that leans by $2^\circ$ from the start.
- Arch with $L = 0.5$ m, $k = 4$ kN/m and a rest angle of $30^\circ$: energy for four loads, all equilibria with their stability, and the load at which it snaps through.

## Mathematical Background

With $y_B = L\sin\theta$, $x_C = 2L\cos\theta$ and spring compression $s = 2L(\cos\theta - \cos\theta_0)$, the total potential energy is

```math
V(\theta) = 2kL^2(\cos\theta - \cos\theta_0)^2 + PL\sin\theta
```

Equilibrium $dV/d\theta = 0$ is the virtual-work equation, which gives the load on the equilibrium path:

```math
\frac{dV}{d\theta} = -4kL^2(\cos\theta - \cos\theta_0)\sin\theta + PL\cos\theta = 0
\implies P = 4kL(\cos\theta - \cos\theta_0)\tan\theta
```

Stability requires

```math
\frac{d^2V}{d\theta^2} = 4kL^2\left(\sin^2\theta - \cos^2\theta + \cos\theta\cos\theta_0\right) - PL\sin\theta > 0
```

The path has a maximum where $dP/d\theta = 0$, which reduces to $\cos^3\theta^* = \cos\theta_0$, with $P^* = 4kL\sin^3\theta^*$; there $d^2V/d\theta^2 = 0$.

The toggle gives $F/P = 1/(2\tan\theta)$. Friction in pins of radius $r$ moves the link force to the edge of a circle of radius $\mu r$ at each end, which adds $\sin^{-1}(2\mu r/L)$ to the angle. The bar has $`V = k_t\theta^2/2 - PL(1 - \cos\theta)`$, hence $P = k_t\theta/(L\sin\theta)$ on its tilted path and $P_{cr} = k_t/L$.

## Implementation

- `toggle_advantage(theta, mu)` returns the force ratio of the clamp.
- `bar_load(theta, imperfection)` returns the load that holds the bar at a tilt, `bar_tilt(load)` the tilt beyond the critical load.
- `potential_energy`, `dv_dtheta` and `d2v_dtheta2` describe the arch; `equilibrium_load(theta)` and `limit_point()` give its path and its largest load.
- `equilibria(load)` finds sign changes of $dV/d\theta$ on a grid, refines them and returns sorted `(theta, stable)` pairs.

## Usage

```bash
python main.py                          # print the results and show the figures
python main.py --no-show --output .     # save the figures in the current directory
```

| Flag | Meaning |
| --- | --- |
| `--no-show` | Do not open a plot window |
| `--output DIR` | Create `DIR` and save the figures as PNGs |

## Output

![A toggle clamp and its force ratio](toggle_clamp.png)

![Energy and equilibria of a bar on a torsional spring](bar_bifurcation.png)

![The two-bar arch, its energy curves and its equilibrium path](statics_virtual_work_stability.png)

```text
limit point: theta* = 17.60 deg, P* = 221.2 N (P*/kL = 0.1106)
P/(kL) = 0: -30.00 deg (stable), +0.00 deg (unstable), +30.00 deg (stable)
P/(kL) = 0.05: -32.20 deg (stable), +5.52 deg (unstable), +27.07 deg (stable)
P/(kL) = 0.09: -33.67 deg (stable), +11.02 deg (unstable), +23.34 deg (stable)
P/(kL) = 0.12: -34.65 deg (stable)
toggle at 20 deg: squeeze/push 1.37, with pin friction 1.31
toggle at 5 deg: squeeze/push 5.72, with pin friction 4.87
bar at 1.25 times its critical load: 64.8 deg
```

## Related Notes

- [Virtual Work and Stability of Equilibrium](../../../notes/applied_mechanics/statics/virtual_work.md)
- [Buckling](../../../notes/applied_mechanics/strength_materials/buckling.md)
