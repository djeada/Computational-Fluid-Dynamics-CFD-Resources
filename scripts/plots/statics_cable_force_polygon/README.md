# Cable Force Polygon

Solves the tensions of weights held by cables in the plane and in space, and draws the forces and their closed polygon to scale. It also finds how far an elastic wire sags under a load, when a cable goes slack, and how an arch relates to a hanging cable.

## Overview

- Solves $\sum_i T_i\mathbf{u}_i + \mathbf{F} = \mathbf{0}$ as a linear system in two and three dimensions, and compares the plane case with its closed form.
- Finds the slope at which a stretched wire supplies the tension that its load demands.
- Pushes a weight on three cables sideways until the first cable has no tension left.
- Computes the bending moment in a three-hinged parabolic arch with its load on the whole span or on a part of it.

## Mathematical Background

With unit vectors $\mathbf{u}_i$ from the particle towards each anchor, equilibrium is the square linear system

```math
\begin{bmatrix} \mathbf{u}_1 & \cdots & \mathbf{u}_n \end{bmatrix}\mathbf{T} = -\mathbf{F}_{\mathrm{app}}
```

For two cables at $\theta_1$ and $\theta_2$ above the horizontal on opposite sides,

```math
T_1 = \frac{W\cos\theta_2}{\sin(\theta_1 + \theta_2)}, \qquad T_2 = \frac{W\cos\theta_1}{\sin(\theta_1 + \theta_2)}
```

and for a symmetric cable with both halves at the sag angle $\theta$, $T = W/(2\sin\theta)$.

A wire of rigidity $EA$, straight and unstressed before the load $W$ acts at midspan, settles at the slope $\theta$ with $`EA(1/\cos\theta - 1) = W/(2\sin\theta)`$. For small angles $\theta^3 = W/(EA)$.

A parabolic arch of span $L$ and rise $h$ under a uniform load $w$ carries the thrust $wL^2/(8h)$ and no moment. With half of the span loaded the moment reaches $\pm wL^2/64$ at the quarter points.

## Implementation

- `concurrent_tensions(directions, load)` normalizes the directions and solves the system; `two_cable_closed_form(weight, theta1, theta2)` is the check.
- `elastic_cable(load, half_span, ea, pretension)` returns slope, tension and sag, with a bracketing root finder.
- `slack_push(anchors, weight)` returns the horizontal push at which each cable goes slack.
- `arch_moment(x, span, rise, w, loaded)` returns the moment with the fraction `loaded` of the span under load, from the left.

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

![Forces on a hook, their polygon, and cable tension against slope](statics_cable_force_polygon.png)

![Tension demanded and supplied for an elastic wire](elastic_cable.png)

![Three cables with a sideways push and their tensions](cable_slack.png)

![An arch, its mirror image as a cable, and the moment under half load](cable_and_arch.png)

The two cables carry 718.1 and 879.5 N. The three cables carry 103.1, 266.5 and 209.8 N, and the first goes slack at a push of 74.1 N. The wire settles at $3.33^\circ$ with 1690 N and a sag of 0.291 m. The arch has no moment under full load and 500 kN·m under half load.

## Related Notes

- [Particle Equilibrium](../../../notes/applied_mechanics/statics/particle_equilibrium.md)
- [Structural Analysis](../../../notes/applied_mechanics/statics/structural_analysis.md)
