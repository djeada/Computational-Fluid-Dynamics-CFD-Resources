# Coplanar Force Resultant

Reduces systems of forces to a single force and finds where it acts: three forces and a couple on a plate, four column loads on a slab, and the water pressure on a gate. The gate is also summed face by face, as a flow solver would do it, to show how the error of the moment falls with the number of faces.

## Overview

- Sums plane forces and their moments about a corner, and moves the resultant sideways until the couple disappears.
- Locates the resultant of parallel loads and computes the linear soil pressure under a rigid slab loaded off centre.
- Sums pressure times area over $n$ equal faces of a gate and compares force and moment with the exact values.

## Mathematical Background

Two force systems are equivalent for a rigid body when they have the same resultant force and the same resultant moment about one (and therefore every) point. For coplanar forces $\mathbf{F}_i$ applied at $(x_i, y_i)$ and couples $C_j$ (counterclockwise positive),

$$
\mathbf{R} = \sum_i \mathbf{F}_i,
\qquad M_O = \sum_i \left(x_i F_{iy} - y_i F_{ix}\right) + \sum_j C_j
$$

If $\mathbf{R} \neq \mathbf{0}$, a single force $\mathbf{R}$ placed at a point $(x, y)$ is equivalent to the system when its moment about $O$ equals $M_O$:

$$
x R_y - y R_x = M_O
$$

This is the equation of the line of action. Its distance from $O$ is $d = |M_O|/|\mathbf{R}|$. If $\mathbf{R} = \mathbf{0}$ the system reduces to a pure couple and has no line of action.

Parallel forces act at $\bar{x} = \sum F_ix_i/\sum F_i$. Under a rigid slab of length $L$ and area $A$, a load $N$ at the eccentricity $e \le L/6$ causes the pressure $`(N/A)(1 + 12ex/L^2)`$. For a linear pressure the sum over $n$ faces gives the exact force, and a moment about the foot of the gate that is too large by $50/n^2$ percent.

## Implementation

- `force_vectors(forces)` converts `(magnitude, angle, point)` triples into arrays of vectors and points; `moment_2d` and `resultant` sum the moments.
- `line_of_action(total, moment)` returns the foot of the perpendicular from the reference point and the direction; it raises `ValueError` for a zero resultant.
- `axis_intercept(total, moment, y)` returns where the line crosses height `y`; it raises `ValueError` for a horizontal resultant.
- `slab_resultant(loads)` and `base_pressure(x, total, eccentricity)` treat the slab; the latter refuses loads outside the middle third, where the slab would lift.
- `gate_faces(n)` returns the force on each face and its height above the bottom.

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

![Forces on a plate, force and couple at a corner, and the single resultant](fundamentals_force_resultant.png)

![Column loads on a slab and the soil pressure below it](slab_resultant.png)

![Pressure on a gate and the error of the moment against the number of faces](pressure_resultant.png)

The plate has $\mathbf{R} = (-100.0, -659.8)$ N, of size 667.3 N, and $M_O = -624.5$ N·m, so the single force passes 0.936 m from $O$ and crosses the edges at 0.947 and 1.250 m. The slab carries 100 kN at $(1.6, 1.5)$ m, with 13.3 and 3.3 kPa at its ends. The gate carries 88.29 kN at 1 m above the bottom; three faces overestimate the moment by 5.6%, six by 1.4%.

## Related Notes

- [Force Systems and Resultants](../../../notes/applied_mechanics/fundamentals/force_systems.md)
- [Moments and Couples](../../../notes/applied_mechanics/fundamentals/moments_couples.md)
