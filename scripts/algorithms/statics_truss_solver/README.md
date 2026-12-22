# Plane Truss Solver

Solves a plane pin-jointed truss by the method of joints and by the direct stiffness method, finds the free motion of a mechanism, and draws the forces. The method of joints is assembled for all joints at once into a square linear system, which is solvable only for a determinate truss; the stiffness method solves for the joint displacements and works for indeterminate trusses as well.

## Overview

- Classifies a truss from the count $m + r - 2j$ and the rank of the equilibrium matrix as determinate, indeterminate or unstable.
- Solves all joint equations with one linear solve, and the same truss again with bar stiffness matrices.
- Checks a deflection with the unit-load method, $\Delta = \sum N n L/(EA)$.
- Main example: a Pratt truss of six 3 m panels, 3 m deep, 20 kN at each inner bottom joint, $E = 200$ GPa, $A = 2000$ mm², with and without crossed diagonals.
- Small examples: a three-bar truss, a four-panel truss cut in two, a hinged square that folds, and a beam on a strut.

## Mathematical Background

### Joint Equilibrium

With $\mathbf{u}_{e,i}$ the unit vector along member $e$ pointing away from joint $i$, equilibrium of every joint reads

```math
\sum_{e \ni i} N_e\,\mathbf{u}_{e,i} + \mathbf{R}_i + \mathbf{P}_i = \mathbf{0}
\quad\Longleftrightarrow\quad
\mathbf{A}\begin{bmatrix}\mathbf{N}\\ \mathbf{R}\end{bmatrix} = -\mathbf{P}
```

$\mathbf{A}$ has $2j$ rows and $m + r$ columns. The truss is determinate when $\mathbf{A}$ is square and has full rank, unstable when its rank is below $2j$, and indeterminate to degree $m + r - 2j$ otherwise.

### Direct Stiffness Method

A bar of length $L$, rigidity $EA$ and unit vector $\mathbf{c}$ from joint $i$ to $j$ has the element stiffness matrix

```math
\mathbf{k}_e = \frac{EA}{L}\begin{bmatrix} \mathbf{c}\mathbf{c}^{\mathsf{T}} & -\mathbf{c}\mathbf{c}^{\mathsf{T}} \\ -\mathbf{c}\mathbf{c}^{\mathsf{T}} & \mathbf{c}\mathbf{c}^{\mathsf{T}} \end{bmatrix}
```

The global matrix $\mathbf{K}$ is the sum of the element matrices placed at the degrees of freedom of their joints. With the restrained degrees of freedom set to zero, $\mathbf{K}_{ff}\mathbf{d}_f = \mathbf{p}_f$ gives the displacements, $`N_e = (EA/L)\,\mathbf{c}\cdot(\mathbf{d}_j - \mathbf{d}_i)`$ the member forces, and $\mathbf{R} = (\mathbf{K}\mathbf{d} - \mathbf{p})_r$ the reactions.

### Unit-Load Method

For a determinate truss the displacement of joint $k$ in direction $d$ is

```math
\Delta = \sum_e \frac{N_e\,n_e\,L_e}{E A}
```

where $N_e$ are the member forces under the real loads and $n_e$ those under a unit load at joint $k$ in direction $d$. It is the principle of complementary virtual work and must agree with the stiffness method.

### Mechanisms

The transpose of the equilibrium matrix maps joint movements to bar elongations and support movements. If its null space is not empty, there is a motion that stretches nothing, and the truss folds.

## Implementation

- `pratt_truss(n_panels, panel, height, load, cross_braced)` returns the joint coordinates, the member list, the support dictionary `{joint: (fix_x, fix_y)}` and the joint loads.
- `member_geometry(nodes, members)` returns member lengths and unit vectors; `restrained_dofs(supports)` lists the global degrees of freedom held by supports.
- `equilibrium_matrix(nodes, members, supports)` assembles $\mathbf{A}$ and `classify_truss(...)` returns the degree $m + r - 2j$, the rank deficiency and the classification.
- `method_of_joints(nodes, members, supports, loads)` solves the determinate system and raises `ValueError` otherwise.
- `element_stiffness(unit, length, ea)` and `direct_stiffness(nodes, members, supports, loads, ea)` implement the stiffness method. A mechanism raises `ValueError`: its stiffness matrix is singular, and round-off would otherwise turn it into displacements of any size.
- `unit_load_deflection(nodes, members, supports, loads, joint, direction, ea)` applies the unit-load method using two calls of `method_of_joints`.
- `triangle_truss()` and `bridge_truss()` return the small examples; `mechanism_motion(nodes, members, supports)` returns the joint motion that stretches no bar, or `None`.
- `draw_forces` colours and scales members by force and dashes those that carry nothing.
- Constants `N_PANELS`, `PANEL_WIDTH`, `TRUSS_HEIGHT`, `JOINT_LOAD`, `YOUNG_MODULUS` and `MEMBER_AREA` set the example.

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

![Pratt truss member forces, deflected shape and cross-braced version](statics_truss_solver.png)

![A three-bar truss and the force triangle of its loaded joint](truss_triangle.png)

![A truss cut in two for the method of sections](truss_section.png)

![A hinged square folding, and held by a diagonal](truss_mechanism.png)

![A beam on a strut taken apart](beam_and_strut.png)

```text
Pratt truss: j = 14, m = 25, r = 3, determinate
reactions (kN): A_x = 0.0, A_y = 50.0, B_y = 50.0
largest tension 80.0 kN, largest compression -90.0 kN, zero-force members 3
max |N_joints - N_stiffness| = 3.49e-10 N
midspan deflection: stiffness -7.759 mm, unit load -7.759 mm
cross-braced: m = 31, indeterminate (degree 6), midspan deflection -5.904 mm, largest diagonal 37.9 kN
```

The second diagonals share the shear of each panel, so the largest diagonal force drops from 70.7 to 37.9 kN.

## Related Notes

- [Trusses, Frames and Machines](../../../notes/applied_mechanics/statics/trusses_frames.md)
- [Structural Analysis](../../../notes/applied_mechanics/statics/structural_analysis.md)
- [Virtual Work and Stability of Equilibrium](../../../notes/applied_mechanics/statics/virtual_work.md)
- [The Finite Element Method](../../../notes/numerical/fem/intro.md)
