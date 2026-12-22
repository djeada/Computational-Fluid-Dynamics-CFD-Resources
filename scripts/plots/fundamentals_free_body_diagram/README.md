# Free-Body Diagram of a Beam

Turns loaded beams, a wall crane and a plank bridge into free-body diagrams, and computes the reactions, internal forces, sag and stress from them.

## Overview

- Solves the three balances of a beam on a pin and a roller under inclined point loads and linearly varying loads, and checks them with moments about the roller.
- Computes $N$, $V$ and $M$ at any cut, and the wrong moment that results from lumping the distributed load before cutting.
- Computes the cable and hinge forces of a wall crane for any position of its hoist.
- Computes sag and stress of a plank under a person who stands, steps on suddenly or lands from a small height.

## Mathematical Background

A linearly varying load from $w_0$ at $x_0$ to $w_1$ at $x_1$ has the resultant and centroid

$$
R = \frac{w_0 + w_1}{2}(x_1 - x_0),
\qquad \bar{x} = x_0 + (x_1 - x_0) \frac{w_0 + 2w_1}{3(w_0 + w_1)}
$$

which reduce to $wL$ at the midpoint for a uniform load and to $\tfrac{1}{2}w_1L$ at $\tfrac{2}{3}L$ from the zero end for a triangular one. With point loads $(P_{x,k}, P_{y,k})$ at $x_k$ and distributed resultants $R_m$ (downward) at $\bar{x}_m$, the equilibrium of a pin–roller beam of length $L$ gives

$$
B_y = \frac{1}{L}\left(\sum_m R_m \bar{x}_m - \sum_k P_{y,k} x_k\right),
\qquad A_y = \sum_m R_m - \sum_k P_{y,k} - B_y,
\qquad A_x = -\sum_k P_{x,k}
$$

The moment equation is taken about $A$ so that it contains one unknown.

A load that varies through zero may have no resultant and still a couple, so the moment is integrated directly, $`\int x\,w\,dx`$, instead of multiplying the resultant by its distance.

A mass that lands on an elastic beam from the height $h$ multiplies the static sag $\delta$ by $1 + \sqrt{1 + 2h/\delta}$, from the balance of energy without losses and without the mass of the beam.

## Implementation

- `point_load_components(loads)` converts `(x, magnitude, angle)` to `(x, F_x, F_y)`.
- `distributed_resultant(x0, x1, w0, w1)` and `distributed_moment(...)` give the resultant with its position, and the moment about the origin.
- `beam_reactions(length, point_loads, distributed)` returns `(A_x, A_y, B_y)` in kN; `equilibrium_residual(reactions, ...)` returns sums that should vanish.
- `internal_forces(x)` counts only the load on the piece left of the cut; `moment_resultant_too_early(x)` makes the mistake on purpose.
- `boom_forces(x)` returns the cable tension and hinge forces of the crane.
- `plank(drop)` returns sag and stress; `None` means a person at rest.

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

![A beam on its supports and its free-body diagram](fundamentals_free_body_diagram.png)

![Internal forces along the beam, with the error of replacing the load too early](section_cut.png)

![A wall crane and the free-body diagrams of its boom](boom_free_bodies.png)

![A plank under a hiker, at rest and landing from a hop](plank_models.png)

The beam has $A_x = -10$ kN, $A_y = 13.638$ kN and $B_y = 18.683$ kN. With the hoist at the tip of the crane the cable carries 18.03 kN and the hinge 15 kN, all of it horizontal. The plank sags 30.4 mm at a stress of 6.28 MPa under a person at rest; a hop of 10 cm raises the stress to 23.5 MPa.

## Related Notes

- [Free-Body Diagrams](../../../notes/applied_mechanics/fundamentals/free_body_diagrams.md)
- [Introduction to Applied Mechanics](../../../notes/applied_mechanics/fundamentals/intro.md)
