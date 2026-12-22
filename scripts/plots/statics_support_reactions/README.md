# Support Reactions and Constraint

Solves the reactions of simply supported bodies from the $3 \times 3$ equilibrium system and classifies support layouts as determinate, indeterminate or improper from the rank of the reaction matrix. Further cases show when a crane tips, how forces grow close to an improper layout, what a settling prop does, and how a moment varies while a vehicle crosses a beam.

## Overview

- Expands pins, rollers and fixed supports into reaction components and stacks them as columns of a matrix.
- Classifies a layout from the number of columns and the rank, and solves determinate ones.
- Computes the outrigger forces of a mobile crane (illustrative dimensions) and the load at which it tips.
- Computes the force in an inclined link that holds one end of a beam.
- Computes prop force and wall moment of a propped cantilever for any settlement of the prop.
- Evaluates the influence line of a bending moment and moves a two-axle vehicle over it.

## Mathematical Background

A unit force with direction $(d_x, d_y)$ at $(x, y)$ has the moment $x d_y - y d_x$ about the origin, and a unit couple has components $(0, 0, 1)$. Stacking these as columns gives $\mathbf{A}$, and equilibrium of the body is

```math
\mathbf{A}\,\mathbf{R} = -\begin{bmatrix} \sum F_x \\ \sum F_y \\ \sum M_O \end{bmatrix}_{\mathrm{loads}}
```

The body is properly constrained when $`\mathrm{rank}\,\mathbf{A} = 3`$. Parallel reactions make the first two rows dependent, and reactions concurrent at a point $P$ make the moment row a combination of the force rows (moments about $P$ are zero for all of them).

A cantilever of length $L$ and stiffness $EI$ under the load $w$, propped at its tip by a support that sinks by $\Delta$, has the prop force $`R = 3wL/8 - 3EI\Delta/L^3`$ as long as this is positive.

The moment at the section $a$ of a simple beam under a unit load at $x$ is $(L-a)x/L$ for $x \le a$ and $a(L-x)/L$ beyond.

## Implementation

- `reaction_components(supports)` expands a list of `(type, (x, y), normal)` supports and rejects unknown types; `reaction_matrix` and `classify_supports` return the matrix and `(r, rank, label)`.
- `load_resultant(forces, couples)` sums the loads; `solve_reactions(supports, forces, couples)` solves a determinate layout and raises `ValueError` otherwise.
- `crane_reactions(outreach, load)` and `tipping_load(outreach)` treat the crane.
- `inclined_link_reactions(angle_deg)` uses the general solver.
- `propped_cantilever(settlement)` returns prop force and wall moment.
- `influence_moment(x)` and `vehicle_moment(front)` treat moving loads.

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

![Beam reactions and support layouts classified by rank](statics_support_reactions.png)

![A mobile crane and its outrigger forces against the outreach](crane_tipping.png)

![A beam held by an inclined link and the force in the link](nearly_improper.png)

![A propped cantilever and the effect of a sinking prop](propped_cantilever.png)

![An influence line and a vehicle crossing the beam](influence_line.png)

```text
beam reactions: A_x = 0.00 kN, A_y = 10.42 kN, B_y = 14.58 kN
Pin + roller                                       r = 3, rank = 3: determinate
Fixed end (cantilever)                             r = 3, rank = 3: determinate
Pin + two rollers                                  r = 4, rank = 3: indeterminate, degree 1
Three parallel rollers                             r = 3, rank = 2: improper
Pin + roller whose reaction passes through the pin r = 3, rank = 2: improper
Pin only                                           r = 2, rank = 2: improper (partial constraint)
crane, 100 kN at 4 m: rear 70 kN, front 330 kN
link at 90 deg: 5.0 kN
link at 30 deg: 10.0 kN
link at 10 deg: 28.8 kN
link at 1 deg: 286.5 kN
prop sinks 0 mm: 22.50 kN, wall 45.0 kN m
prop sinks 10 mm: 20.83 kN, wall 55.0 kN m
prop sinks 30 mm: 17.50 kN, wall 75.0 kN m
vehicle: largest moment 240 kN m
```

## Related Notes

- [Rigid Body Equilibrium](../../../notes/applied_mechanics/statics/rigid_body_equilibrium.md)
- [Structural Analysis](../../../notes/applied_mechanics/statics/structural_analysis.md)
