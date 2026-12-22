# Eulerian and Lagrangian Flow Descriptions

This script contrasts the Eulerian and Lagrangian descriptions of fluid motion using the time-dependent Double Gyre flow. Four further figures show a fixed and a drifting thermometer, the difference between streamlines, pathlines and streaklines, the deformation of a small square of fluid, and the meaning of vorticity.

## Overview

- Draws the Double Gyre velocity at $t = 0$ on a 20 × 15 grid, beside the paths of 20 particles released at seeded random positions and integrated with RK4 ($\Delta t = 0.01$, 500 steps by default). Paths are blue for a start in the left half and orange for the right.
- Reads one temperature field along the line of a fixed mast and along that of a balloon drifting at 2 m/s.
- Draws the streamline, a pathline and the streakline through one source in a wind with an oscillating cross component, from closed formulas.
- Deforms a square by pure strain, pure rotation and simple shear, using the matrix exponential of the velocity gradient.
- Carries a paddle around a rigidly rotating fluid and around a free vortex.
- `--steps` changes the first figure only.

## Mathematical Background

### Double Gyre Velocity Field

The flow is derived from the stream function $\psi = A \sin(\pi f(x,t)) \sin(\pi y)$ with

```math
f(x, t) = \varepsilon \sin(\omega t)\, x^2 + \bigl(1 - 2\varepsilon \sin(\omega t)\bigr)
x
```

which gives the velocity components $u = -\partial\psi/\partial y$ and $v = \partial\psi/\partial x$:

$$
u = -\pi A \sin(\pi f)\cos(\pi y)
$$

```math
v = \pi A \cos(\pi f)\sin(\pi y)\, \frac{\partial f}{\partial x}
```

The script uses $A = 0.25$, $\varepsilon = 0.25$, and $\omega = 2\pi$. At $t = 0$ the field is the steady pair of counter-rotating gyres. For $t > 0$ the dividing line between the gyres oscillates about $x = 1$. The normal velocity is zero on all four domain boundaries, so particles stay inside the domain.

### Eulerian Description

The Eulerian field $\mathbf{u}(\mathbf{x}, t)$ gives the velocity at every fixed location $\mathbf{x}$ at time $t$.

### Lagrangian Description

A particle path $\mathbf{X}(t; \mathbf{x}_0)$ satisfies

```math
\frac{d\mathbf{X}}{dt} = \mathbf{u}\!\left(\mathbf{X}(t), t\right),
\qquad \mathbf{X}(0) = \mathbf{x}_0
```

### RK4 Integration

```math
\mathbf{k}_1 = \mathbf{u}(\mathbf{x}^n, t^n), \quad
\mathbf{k}_2 = \mathbf{u}\!\left(\mathbf{x}^n + \tfrac{\Delta t}{2}\mathbf{k}_1, t^n +
\tfrac{\Delta t}{2}\right), \quad
\mathbf{k}_3 = \mathbf{u}\!\left(\mathbf{x}^n + \tfrac{\Delta t}{2}\mathbf{k}_2, t^n +
\tfrac{\Delta t}{2}\right), \quad
\mathbf{k}_4 = \mathbf{u}(\mathbf{x}^n + \Delta t\,\mathbf{k}_3, t^n + \Delta t)
```

$$
\mathbf{x}^{n+1} = \mathbf{x}^n +
\frac{\Delta t}{6}(\mathbf{k}_1 + 2\mathbf{k}_2 + 2\mathbf{k}_3 + \mathbf{k}_4)
$$

### Lines, Elements and Paddles

In the wind $u = U$, $v = V\cos\omega t$, the particle released from the origin at time $s$ is at $x = U(t-s)$, $y = (V/\omega)(\sin\omega t - \sin\omega s)$. Varying $t$ gives a pathline, and varying $s$ the streakline.

In a flow with a uniform velocity gradient $\mathbf{A}$, a point moves as $\mathbf{x}(t) = e^{\mathbf{A}t}\mathbf{x}(0)$.

A small paddle turns at half the vorticity, which is $\Omega$ in a fluid that rotates rigidly at $\Omega$, and zero in a free vortex.

## Implementation

- `double_gyre_velocity(x, y, t, A, epsilon, omega)` returns `(u, v)`, and `rk4_step(x, y, t, dt, velocity_func)` advances all particles by one step.
- `compute_eulerian_field(nx, ny, t)` samples the field, and `compute_lagrangian_trajectories(num_particles, num_steps, dt, seed)` returns an array of shape `(num_particles, num_steps + 1, 2)`.
- `air_temperature(x, t)` is the field of the thermometer example.
- `gusty_wind_lines(now, wind, gust, period)` returns the three lines.
- `deform(points, gradient, time)` applies the matrix exponential, and `paddle_track(start, turn_rate, spin_rate, times)` the motion of a paddle.
- `make_figure`, `plot_moving_probe`, `plot_lines`, `plot_fluid_element` and `plot_paddles` build the figures.

## Usage

```bash
python main.py                                     # open the figure window (500 steps)
python main.py --steps 1000                        # integrate to t = 10
python main.py --no-show --output out --steps 10   # quick headless run; saves the PNGs
```

| Flag | Meaning |
| --- | --- |
| `--no-show` | Do not open a plot window |
| `--output DIR` | Create `DIR` and save the PNGs in it |
| `--steps N` | Number of RK4 time steps (default 500) |

## Output

![Eulerian and Lagrangian views of the Double Gyre](eulerian_lagrangian_flows.png)

Five of the 20 paths visit both halves of the box. The dividing line between the gyres moves, so particles near it can be carried across.

![A fixed and a drifting thermometer](moving_probe.png)

![Streamline, pathline and streakline](streamlines_pathlines_streaklines.png)

![A square under strain, rotation and shear](fluid_element.png)

![Paddles in rigid rotation and in a free vortex](vorticity_paddles.png)

## Related Notes

- [Eulerian and Lagrangian Descriptions](../../../notes/fluid_mechanics/flow_kinematics/eulerian_lagrangian_flows.md)
- [Flow Kinematics](../../../notes/fluid_mechanics/flow_kinematics/flow_kinematics.md)
