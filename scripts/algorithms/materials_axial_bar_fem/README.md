# Axial Bar Finite Elements

This script solves statically indeterminate axial bars with two-node finite elements and checks them against the hand solution from equilibrium and compatibility. A steel–aluminium bar fixed between two rigid walls carries a force at the joint and a uniform temperature rise, and a tapered bar checks the deformation integral $`\delta = \int N/(EA)\,dx`$. Two more figures treat a cable that hangs under its own weight and the stress waves in a rod that is struck by a falling mass.

## Overview

- Builds a mesh of eight elements per segment for a bar of steel ($L = 0.4$ m, $A = 600$ mm², $E = 200$ GPa, $\alpha = 12 \times 10^{-6}$ K⁻¹) and aluminium ($L = 0.3$ m, $A = 900$ mm², $E = 70$ GPa, $\alpha = 23 \times 10^{-6}$ K⁻¹), constants `STEEL` and `ALUMINIUM`.
- Applies $P = 60$ kN at the joint B and a temperature rise of 30 K (`LOAD_B`, `DELTA_T`), fixes both ends, and solves for the three load cases.
- Compares the element forces and the displacement of B with the closed-form compatibility solution.
- Checks that the strain energy equals half the work of the load (Clapeyron's theorem).
- Solves a tapered steel bar (width 60 mm to 20 mm, thickness 10 mm, length 1 m, end load 20 kN) with 1 to 64 elements and plots the relative error of the tip displacement.

## Mathematical Background

### Bars

A two-node element of length $L_e$, axial stiffness $EA$ and expansion coefficient $\alpha$, heated by $\Delta T$, contributes

```math
\mathbf{k}_e = \frac{EA}{L_e}\begin{bmatrix} 1 & -1 \\ -1 & 1 \end{bmatrix},
\qquad
\mathbf{f}_e = EA\,\alpha\,\Delta T\begin{bmatrix} -1 \\ 1 \end{bmatrix}
```

to the global system $\mathbf{K}\mathbf{u} = \mathbf{f}$. Fixed nodes are removed from the system, and the element axial force is $`N = EA\left[(u_2 - u_1)/L_e - \alpha\,\Delta T\right]`$. For a bar fixed at both ends with a force $P$ at the joint B, equilibrium gives $N_{BC} = N_{AB} - P$, and zero total elongation gives

```math
N_{AB} = \frac{P f_2 - \Delta T(\alpha_1 L_1 + \alpha_2 L_2)}{f_1 + f_2},
\qquad
f_i = \frac{L_i}{E_iA_i},
\qquad
u_B = N_{AB} f_1 + \alpha_1\,\Delta T\,L_1
```

For a flat bar of thickness $t$ whose width varies linearly from $w_0$ to $w_1$, an end load $P$ gives

$$
\delta = \frac{P}{E}\int_0^L \frac{dx}{A(x)} = \frac{PL}{Et(w_0 - w_1)}\ln
\frac{w_0}{w_1}
$$

Replacing $A(x)$ by its midpoint value in each element is the midpoint rule for this integral, so the error falls as $h^2$.

### Impact on a Rod

The displacement $u(x, t)$ of a rod obeys the wave equation $u_{tt} = c^2u_{xx}$ with $c = \sqrt{E/\rho}$. One end is fixed; at the other a mass $M$ is attached at time zero with the velocity $v = \sqrt{2gh}$, so that $M\ddot u = Mg - EAu_x$ there. The explicit scheme with the time step $\Delta x/c$ transports the waves exactly. Without the mass of the rod, energy conservation gives the common estimate

```math
\delta = \delta_{st}\left(1 + \sqrt{1 + \frac{2h}{\delta_{st}}}\right),
\qquad \delta_{st} = \frac{MgL}{EA}
```

## Implementation

- `build_mesh(segments, per_segment)` returns node positions and element arrays of $EA$ and $\alpha$.
- `solve_bar(x, ea, alpha, delta_t, nodal_loads, fixed)` assembles $\mathbf{K}$ and $\mathbf{f}$, solves on the free nodes with `numpy.linalg.solve`, and returns displacements, element forces and reactions.
- `hand_solution(load, delta_t, seg1, seg2)` evaluates the compatibility solution.
- `taper_exact(...)` and `taper_fem(elements, ...)` give the exact and finite element tip displacements of the tapered bar.
- `strain_energy(x, ea, u)` returns $\sum N^2L/(2EA)$.
- `hanging_cable(y, payload, length, area)` returns stress and displacement at the depth $y$.
- `impact_energy(mass, height, ...)` returns the energy estimate of the stress, `impact_waves(mass, height, ...)` the time and the stress at the fixed end.
- `bar_cases()` solves the three load cases; `make_figure()`, `plot_cable()` and `plot_impact()` draw the figures.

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
force only: N_AB = 35.294 kN (hand 35.294), N_BC = -24.706 kN (hand -24.706), u_B = 0.1176 mm (hand 0.1176), reactions -35.294, -24.706 kN
temperature only: N_AB = -43.359 kN (hand -43.359), N_BC = -43.359 kN (hand -43.359), u_B = -0.0005 mm (hand -0.0005), reactions 43.359, -43.359 kN
both: N_AB = -8.065 kN (hand -8.065), N_BC = -68.065 kN (hand -68.065), u_B = 0.1171 mm (hand 0.1171), reactions 8.065, -68.065 kN
strain energy (force only) = 3.529 J, P u_B / 2 = 3.529 J
tapered bar,  1 elements: tip = 0.25000 mm (exact 0.27465 mm)
tapered bar,  4 elements: tip = 0.27244 mm (exact 0.27465 mm)
tapered bar, 16 elements: tip = 0.27451 mm (exact 0.27465 mm)
tapered bar, 64 elements: tip = 0.27464 mm (exact 0.27465 mm)
impact of 10 kg from 50 mm: energy estimate 56.2 MPa, waves 107.8 MPa at 1.19 ms
```

The reactions are the forces the walls exert on the bar, positive in $+x$.

![Axial bar finite elements](materials_axial_bar_fem.png)

The displacement panel shows that the temperature rise alone barely moves the joint, because the walls suppress the free expansion of both segments, so the force-only and combined curves almost coincide. The stress panel shows superposition: the force puts the steel in tension at 58.8 MPa, the heating adds a uniform compressive force of 43.4 kN, and together the steel carries $-13.4$ MPa and the aluminium $-75.6$ MPa. The tapered bar error falls along the slope $-2$ line from 9% with one element to $3 \times 10^{-5}$ with 64.

![Stress and displacement of a hanging cable](materials_hanging_cable.png)

A steel cable 1000 m long is stressed to 77 MPa at the top by its own weight, whatever its thickness. With 40 kN on 500 mm² it is 157 MPa.

![Stress at the fixed end of a struck rod](materials_rod_impact.png)

A mass of 10 kg falls 50 mm onto the end of a steel rod of 4.9 kg. The reflected waves raise the stress to 108 MPa, almost twice the estimate that neglects the mass of the rod.

## Related Notes

- [Axial Loading](../../../notes/applied_mechanics/strength_materials/axial_loading.md)
- [Finite Element Method](../../../notes/numerical/fem/intro.md)
