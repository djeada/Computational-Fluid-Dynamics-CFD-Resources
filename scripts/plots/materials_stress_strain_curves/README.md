# Stress-Strain Curves

This script draws model engineering and true stress–strain curves of a ductile and a brittle material. The ductile metal follows the Ramberg–Osgood law between true stress and true strain, from which the engineering curve, the ultimate tensile strength and the onset of necking follow. Further figures explain the neck with the Considère condition, compare materials by stiffness and density on an Ashby chart, and show the effects of strain rate and creep. The parameters are typical values and do not describe particular products.

## Overview

- Models the ductile metal with $E = 200$ GPa, $\sigma_{0.2} = 350$ MPa and Ramberg–Osgood exponent $n = 8$ (constants `E_DUCTILE`, `SIGMA_02`, `N_RO`).
- Converts true to engineering values assuming uniform, constant-volume deformation, and takes the maximum of the engineering stress as the ultimate tensile strength.
- Continues the engineering curve after necking with a parabola that falls to 80% of the UTS at a fracture strain of 0.30 (`FRACTURE_RATIO`, `STRAIN_FRACTURE`); this part is schematic.
- Draws the true curve up to necking and, dotted, the model extrapolated beyond it.
- Integrates the engineering curve for the toughness and computes the modulus of resilience $\sigma_{0.2}^2/(2E)$.
- Finds the 0.2% offset yield strength numerically by intersecting the offset line with the model curve.
- Plots true stress, area and force against true strain, and the crossing of true stress and hardening rate where the neck begins.
- Places six materials in the plane of density and modulus and computes $E/\rho$, $E^{1/2}/\rho$ and $E^{1/3}/\rho$, the indices of a light tie, beam and plate of given stiffness.
- Plots the Cowper–Symonds rate factor of mild steel and the relaxation of a bolt by power-law creep.
- Adds a brittle material with $E = 120$ GPa that fractures at 300 MPa (`E_BRITTLE`, `SIGMA_FRACTURE_BRITTLE`).

## Mathematical Background

The Ramberg–Osgood law in true stress $\sigma_t$ and true strain $\varepsilon_t$ is

$$
\varepsilon_t = \frac{\sigma_t}{E} + 0.002\left(\frac{\sigma_t}{\sigma_{0.2}}\right)^{n}
$$

The plastic part equals 0.002 at $\sigma_t = \sigma_{0.2}$, so the 0.2% offset line $\sigma = E(\varepsilon - 0.002)$ meets the curve exactly at $\sigma_{0.2}$. While the gauge section deforms uniformly, constant volume gives

$$
\varepsilon_e = e^{\varepsilon_t} - 1,
\qquad \sigma_e = \frac{\sigma_t}{1 + \varepsilon_e}
$$

The force $P = \sigma_t A$ is maximum when $dP = 0$; with $dA/A = -d\varepsilon_t$ this is the Considère condition $d\sigma_t/d\varepsilon_t = \sigma_t$, which marks the ultimate tensile strength and the onset of necking. The toughness is $`u_T = \int_0^{\varepsilon_f}\sigma_e\,d\varepsilon_e`$ and the modulus of resilience $u_r = \sigma_{0.2}^2/(2E)$, both in MJ/m³ when stress is in MPa.

## Implementation

- `ramberg_osgood_strain(sigma, modulus, sigma_02, n)` evaluates the law.
- `offset_yield(...)` solves for the intersection with the offset line using `scipy.optimize.brentq`.
- `true_curve(sigma_max, points)` samples the model on a stress grid; `engineering_from_true(eps_true, sigma_true)` converts it.
- `hardening_rate(sigma, ...)` returns $d\sigma_t/d\varepsilon_t$. `ultimate_point(modulus, sigma_02, n)` solves the Considère condition with `brentq` and returns the engineering strain, UTS, true strain and true stress there. The equation always has exactly one solution.
- `engineering_curve(points)` joins the model part up to the UTS with the schematic post-necking part.
- `toughness(eps, sigma)` integrates with the trapezoidal rule.
- `cowper_symonds(rate, d, q)` and `relaxation(time, n)` give the rate factor $1 + (\dot\varepsilon/D)^{1/q}$ and the remaining stress $[1 + (n - 1)t]^{-1/(n-1)}$, with time in units of $`1/(EB\sigma_0^{\,n-1})`$ and the limit $e^{-t}$ for $n = 1$.
- `make_figure()`, `plot_necking()`, `plot_ashby()` and `plot_rate_and_time()` draw the four figures. The table `MATERIALS` holds modulus (GPa) and density (t/m³).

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
0.2 % offset yield = 350.0 MPa (model parameter 350 MPa)
UTS = 516.4 MPa at engineering strain 0.1361 (true strain 0.1276, true stress 586.7 MPa)
toughness = 144.9 MJ/m^3, resilience = 0.306 MJ/m^3
brittle: fracture strain 0.0025, toughness 0.375 MJ/m^3
steel: E/rho = 26.8, E^(1/2)/rho = 1.85, E^(1/3)/rho = 0.76
aluminium 6061-T6: E/rho = 25.6, E^(1/2)/rho = 3.08, E^(1/3)/rho = 1.52
titanium Ti-6Al-4V: E/rho = 25.7, E^(1/2)/rho = 2.41, E^(1/3)/rho = 1.09
concrete C30/37: E/rho = 13.8, E^(1/2)/rho = 2.39, E^(1/3)/rho = 1.34
carbon-epoxy: E/rho = 84.4, E^(1/2)/rho = 7.26, E^(1/3)/rho = 3.21
softwood C24: E/rho = 26.2, E^(1/2)/rho = 7.90, E^(1/3)/rho = 5.30
```

![Model stress-strain curves](materials_stress_strain_curves.png)

In the left panel the true curve (orange) rises above the engineering curve (blue) as the area shrinks, and the engineering curve peaks at 516 MPa where the Considère condition is met. The shaded toughness of the ductile metal is almost 400 times that of the brittle material, although it is only 1.7 times as strong. The right panel shows the gradual yielding typical of the Ramberg–Osgood law with $n = 8$: the curve leaves the line $\sigma = E\varepsilon$ well before $\sigma_{0.2}$, which is why yield is defined by the offset construction.

![Force as the product of true stress and area, and the crossing with the hardening rate](materials_necking.png)

The force has its maximum where hardening can no longer make up for the loss of area. There the hardening rate has fallen to the true stress, at a true strain of 0.128.

![Modulus against density with lines of equal mass](materials_ashby_chart.png)

The lines pass through steel. A material above the beam line gives a lighter beam of the same stiffness; all but steel itself lie above it.

![Rate factor of mild steel and relaxation by creep](materials_rate_and_relaxation.png)

The yield stress doubles at a rate of 40 per second. The bolt loses its tension fast at first and then ever more slowly if the creep exponent is high.

## Related Notes

- [Mechanical Properties of Materials](../../../notes/applied_mechanics/strength_materials/material_properties.md)
- [Stress and Strain](../../../notes/applied_mechanics/strength_materials/stress_strain.md)
