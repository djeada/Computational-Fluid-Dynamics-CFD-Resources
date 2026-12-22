# Kirsch Stress Field Around a Hole

This script plots the closed-form Kirsch stress field around a circular hole in a plate under uniaxial tension and shows the stress concentration factor of 3 at the hole edge. An infinite linear elastic plate with a hole of radius $a$ carries a remote stress $\sigma_\infty$ along $x$. One figure draws the lines along which the plate is pulled, over a map of the stress; the other shows the decay of the stress beside the hole and its variation along the edge.

## Overview

- Evaluates the Kirsch solution for $\sigma_{rr}$, $\sigma_{\theta\theta}$ and $\tau_{r\theta}$ and converts it to Cartesian components.
- Follows the direction of the larger principal stress from evenly spaced points on the left edge and draws these lines over $\sigma_{xx}/\sigma_\infty$.
- Plots $\sigma_{xx}/\sigma_\infty$ along $x = 0$, with the values at $a$, $2a$, $3a$ and $5a$.
- Plots the hoop stress on the edge, $1 - 2\cos 2\theta$, for $0 \le \theta \le 180^\circ$.
- Prints the edge values at $0^\circ$ and $90^\circ$ and the stress beside the hole at four distances.

## Mathematical Background

With $\theta$ measured from the load axis,

```math
\sigma_{rr} = \frac{\sigma_\infty}{2}\left(1 - \frac{a^2}{r^2}\right) + \frac{\sigma_\infty}{2}\left(1 - \frac{4a^2}{r^2} + \frac{3a^4}{r^4}\right)\cos 2\theta,
\qquad
\sigma_{\theta\theta} = \frac{\sigma_\infty}{2}\left(1 + \frac{a^2}{r^2}\right) - \frac{\sigma_\infty}{2}\left(1 + \frac{3a^4}{r^4}\right)\cos 2\theta
```

```math
\tau_{r\theta} = -\frac{\sigma_\infty}{2}\left(1 + \frac{2a^2}{r^2} - \frac{3a^4}{r^4}\right)\sin 2\theta
```

At $r = a$ the hole is traction free ($\sigma_{rr} = \tau_{r\theta} = 0$) and $\sigma_{\theta\theta} = \sigma_\infty(1 - 2\cos 2\theta)$, which is $3\sigma_\infty$ at $\theta = 90^\circ$ and $-\sigma_\infty$ at $\theta = 0$. Far from the hole the field tends to $\sigma_{xx} = \sigma_\infty$. On the line $x = 0$, $\theta = 90^\circ$ and

$$
\frac{\sigma_{xx}}{\sigma_\infty} = 1 + \frac{a^2}{2r^2} + \frac{3a^4}{2r^4}
$$

whose integral from $a$ to $R$ tends to $\sigma_\infty R$: the ligament carries the load that the missing material would have carried.

## Implementation

- `kirsch_polar(r, theta, a, sigma)` returns $(\sigma_{rr}, \sigma_{\theta\theta}, \tau_{r\theta})$; `kirsch_cartesian(x, y, a, sigma)` rotates them to $(\sigma_{xx}, \sigma_{yy}, \tau_{xy})$.
- `ligament_stress(r_over_a)` gives $\sigma_{xx}/\sigma_\infty$ on $x = 0$.
- `principal_direction(x, y)` returns the unit vector of the larger principal stress and `trace_trajectory(y0, step)` follows it across the plate.
- `plot_trajectories()` and `make_figure()` draw the two figures. Results depend only on $r/a$ and are proportional to $\sigma_\infty$.

## Usage

```bash
python main.py                          # open the figure windows
python main.py --no-show --output .     # save the figures as PNG files
```

| Flag | Meaning |
| --- | --- |
| `--no-show` | Do not open a plot window |
| `--output DIR` | Create `DIR` and save the figures as PNG files |

## Output

The script prints

```text
hoop stress at the hole edge: theta = 90 deg 3.000, theta = 0 deg -1.000 (times sigma_inf)
sigma_xx/sigma_inf on x = 0 at y = 1.5 a: 1.5185
sigma_xx/sigma_inf on x = 0 at y = 2.0 a: 1.2188
sigma_xx/sigma_inf on x = 0 at y = 3.0 a: 1.0741
sigma_xx/sigma_inf on x = 0 at y = 5.0 a: 1.0224
```

![Lines of tension around the hole over the stress along the pull](materials_kirsch_trajectories.png)

The lines crowd together above and below the hole, where the stress rises to three times the remote value. In front of the hole and behind it the plate carries almost nothing. The lines show directions only; their spacing is not an exact measure of the stress.

![Stress beside the hole and around its edge](materials_kirsch_hole.png)

At two radii from the centre the stress is within 22% of the remote value, at five radii within about 2%. Along the edge it varies from $3\sigma_\infty$ at the sides to $-\sigma_\infty$ at the points facing the pull, with zeros at $30^\circ$ and $150^\circ$.

## Related Notes

- [Stress and Strain](../../../notes/applied_mechanics/strength_materials/stress_strain.md)
- [Axial Loading](../../../notes/applied_mechanics/strength_materials/axial_loading.md)
