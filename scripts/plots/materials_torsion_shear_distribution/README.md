# Torsional Shear Stress Distribution

This script plots torsional shear stress in solid, hollow, rectangular and thin-walled closed sections. A solid shaft of 60 mm diameter and a tube of 70 mm outer and 50 mm inner diameter carry the same torque, which shows why hollow shafts save material. The stress in a solid rectangle is computed from Saint-Venant's series, and a thin ring is compared with the same ring slit open.

## Overview

- Colours the solid and hollow cross-sections by $\tau = T\rho/J$ under $T = 3$ kN m and plots $\tau$ against the radius (`TORQUE_SHAFT`, `D_SOLID`, `D_OUTER`, `D_INNER`).
- Evaluates the stress field of a 50 by 25 mm rectangle under 500 N m, with the lines along which the stress runs and profiles toward both sides.
- Compares a closed ring of 50 mm radius and 2 mm wall with a slit one under 1 kN m, and plots both ratios against $r/t$.
- Prints the polar moments and peak stresses, the rectangle coefficients $\alpha$ and $\beta$ for seven aspect ratios, and the shear flow, wall stresses and twist rate of a 100 by 50 mm tube (median line) with walls of 3, 3, 5 and 2 mm.

## Mathematical Background

For circular shafts

$$
\tau = \frac{T\rho}{J},
\qquad J = \frac{\pi}{32}\left(d_o^4 - d_i^4\right)
$$

For a solid rectangle with long side $a$ and short side $b$, $\tau_{\max} = T/(\alpha a b^2)$ and the torsion constant is $J_t = \beta a b^3$. Saint-Venant's solution (Timoshenko and Goodier) gives, with sums over odd $n$,

```math
\beta = \frac{1}{3}\left[1 - \frac{192}{\pi^5}\frac{b}{a}\sum_{n = 1, 3, \dots}\frac{1}{n^5}\tanh\frac{n\pi a}{2b}\right],
\qquad
\alpha = \beta\left[1 - \frac{8}{\pi^2}\sum_{n = 1, 3, \dots}\frac{1}{n^2\cosh(n\pi a/2b)}\right]^{-1}
```

For a thin-walled closed section with enclosed median area $A_m$ and wall thickness $t(s)$, the shear flow $q = \tau t$ is constant and

```math
q = \frac{T}{2A_m},
\qquad
\tau = \frac{q}{t},
\qquad
\frac{d\phi}{dx} = \frac{T}{4A_m^2 G}\oint\frac{ds}{t}
```

## Implementation

- `polar_moment(d_outer, d_inner)` and `shaft_shear(torque, rho, d_outer, d_inner)` implement the circular-shaft formulas.
- `rectangle_coefficients(aspect, terms)` evaluates the two series, writing $1/\cosh$ in a form that does not overflow. The aspect ratio is long side over short side; values below 1 raise a `ValueError`.
- `rectangle_stress(width, height, y, z, terms)` returns the stress function and both shear stresses for $`G\,d\phi/dx = 1`$.
- `tube_properties(torque, width, height, walls, shear_modulus)` returns the shear flow, a dictionary of wall stresses and the twist rate.
- `ring_closed_and_slit(torque, radius, thickness)` returns the peak stress and the torsion constant of the closed and of the slit ring.
- `make_figure()`, `plot_rectangle()` and `plot_open_closed()` draw the figures.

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
solid 60 mm: J = 1.272e+06 mm^4, tau_max = 70.74 MPa, area = 2827 mm^2
hollow 70/50: J = 1.744e+06 mm^4, tau_max = 60.22 MPa, area = 1885 mm^2
a/b =  1.0: alpha = 0.2082, beta = 0.1406
a/b =  1.5: alpha = 0.2310, beta = 0.1958
a/b =  2.0: alpha = 0.2459, beta = 0.2287
a/b =  3.0: alpha = 0.2672, beta = 0.2633
a/b =  4.0: alpha = 0.2817, beta = 0.2808
a/b =  6.0: alpha = 0.2984, beta = 0.2983
a/b = 10.0: alpha = 0.3123, beta = 0.3123
tube: q = 100000 N/m, tau (MPa): top 33.3, bottom 33.3, left 20.0, right 50.0, twist rate = 1.271e-02 rad/m
ring: closed 31.8 MPa, slit 2387 MPa, stiffness ratio 1875
```

![Shear stress in a solid shaft and a tube](materials_torsion_shear_distribution.png)

The tube has a 15% lower peak stress than the solid shaft and a third less material.

![Shear stress in a rectangular bar](materials_torsion_rectangle.png)

The stress is zero in the corners and largest, 65 MPa, at the middle of the long sides. At the middle of the short sides it is 52 MPa.

![Closed and slit ring](materials_torsion_open_closed.png)

In the closed ring the stress circulates and has the radius as its lever arm. In the slit ring it turns back inside the wall. The slit ring is 1875 times softer and stressed 75 times more.

## Related Notes

- [Torsion](../../../notes/applied_mechanics/strength_materials/torsion.md)
- [Combined Loading](../../../notes/applied_mechanics/strength_materials/combined_loading.md)
