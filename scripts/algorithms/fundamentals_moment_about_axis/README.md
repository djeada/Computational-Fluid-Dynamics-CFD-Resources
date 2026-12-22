# Moment of a Force About a Point and an Axis

Computes the moment of a 3D force about a point as a cross product and about an axis as a scalar triple product, and shows numerically which of the two depends on the choice of reference point. Two everyday cases lead up to it: a spanner on a bolt and a steering wheel turned by one hand or two.

## Overview

- Computes the moment of a 200 N push on a 0.30 m spanner at any angle, and draws its moment arm.
- Computes $\mathbf{M}_O = \mathbf{r} \times \mathbf{F}$ and $M_a = \hat{\mathbf{u}} \cdot (\mathbf{r} \times \mathbf{F})$ for $\mathbf{F} = (100, -200, 50)$ N at $(0.3, 0.4, 0.2)$ m and an axis with direction $(2, 1, 2)$.
- Splits $\mathbf{M}_O$ into the parts along the axis and across it.
- Moves the reference point along the axis and the force along its line, and records both moments.
- Compares a couple of two 50 N forces with a single 100 N force on a steering wheel.

## Mathematical Background

The moment of $\mathbf{F}$ about a point $Q$ is $`\mathbf{M}_Q = \mathbf{r}_{QP} \times \mathbf{F}`$, with $\mathbf{r}_{QP}$ from $Q$ to any point $P$ on the line of action. The moment about an axis through $A$ with unit vector $\hat{\mathbf{u}}$ is the component of $\mathbf{M}_A$ along the axis:

```math
M_a = \hat{\mathbf{u}} \cdot (\mathbf{r}_{AP} \times \mathbf{F}) =
\begin{vmatrix} u_x & u_y & u_z \\ r_x & r_y & r_z \\ F_x & F_y & F_z \end{vmatrix}
```

Moving $Q$ along the axis to $Q' = Q + s\hat{\mathbf{u}}$ changes the point moment by $`-s\,\hat{\mathbf{u}} \times \mathbf{F}`$, a vector perpendicular to $\hat{\mathbf{u}}$, so $M_a$ is unchanged while $|\mathbf{M}_Q|$ varies. Sliding $P$ along $\mathbf{F}$ adds $`t\,\hat{\mathbf{F}} \times \mathbf{F} = \mathbf{0}`$, so neither moment changes. Since $`|\mathbf{M}_Q|^2 = M_a^2 + |\mathbf{M}_{Q,\perp}|^2`$, the point moment is never smaller than $|M_a|$, and $`|\mathbf{M}_Q| = |\mathbf{F}|\,d_Q`$ with $d_Q$ the distance from $Q$ to the line of action.

## Implementation

- `unit(vector)` normalizes a vector and rejects the zero vector.
- `moment_about_point(about, point, force)` returns $\mathbf{r} \times \mathbf{F}$.
- `moment_about_axis(axis_point, axis_direction, point, force)` evaluates the determinant.
- `split_moment(moment, axis_direction)` returns the parallel and perpendicular parts.
- `invariance_study(shifts)` returns $|\mathbf{M}_Q|$ and $M_a$ over the shifts.
- `spanner_moment(angle_deg)` returns the moment of a push at an angle to the handle.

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

![A spanner with its moment arm, and the moment against the angle](spanner_moment.png)

![Moment about a point and about an axis](fundamentals_moment_about_axis.png)

![A steering wheel turned by two hands and by one](steering_couple.png)

The spanner gives 60, 52.0 and 30 N·m at $90^\circ$, $60^\circ$ and $30^\circ$. For the bracket $\mathbf{M}_O = (60, 5, -100)$ N·m, of size 116.7 N·m, and $M_a = -25$ N·m; the part across the axis is 114.02 N·m. Along the axis $|\mathbf{M}_Q|$ ranges from 25.3 to 341.6 N·m while $M_a$ is constant to round-off. The smallest value stays slightly above 25 N·m because the force has a component along the axis, which adds a moment across it.

## Related Notes

- [Moments and Couples](../../../notes/applied_mechanics/fundamentals/moments_couples.md)
- [Vector Analysis in Mechanics](../../../notes/applied_mechanics/fundamentals/vector_analysis.md)
