# Hull, Pipe, Rod and Tank: Vibrating with Water

This script computes how water changes the vibration of a ship's hull, of pipes that carry a flow, of a rod in a narrow gap and of the liquid in a tank. The ship, the hose and the whipping record are illustrative examples.

## Overview

- Hull: two-node bending frequency of a free uniform beam with and without added mass, and the wave period that excites it when the ship runs into the waves.
- Pipe held at both ends: frequencies against flow speed up to buckling.
- Hanging hose with a free end: growth rates against flow speed, with the onset of flutter.
- Rod in a tube: added mass against the width of the gap.
- Rectangular tank: first sloshing period against filling depth.

## Mathematical Background

A ship at the speed $U$ meets waves of frequency $f$ at $f_e = f + 2\pi f^2U/g$. A pipe with the fluid mass $m_f$ and the wall mass $m_p$ per length obeys

```math
EI\,y'''' + m_fU^2\,y'' + 2m_fU\,\dot y' + (m_f + m_p)\,\ddot y = 0
```

to which a hanging hose adds the tension from its own weight. A pipe hinged at both ends buckles at $U = (\pi/L)\sqrt{EI/m_f}$. The added mass of a rod of radius $a$ in a tube of radius $b$ is $(b^2 + a^2)/(b^2 - a^2)$ times the displaced mass. The first sloshing period in a tank of length $\ell$ follows from the dispersion relation with $k = \pi/\ell$.

## Implementation

- `free_beam_frequency(line_mass)` and `encounter_frequency(period, speed)` treat the hull.
- `pipe_matrices(support)` integrates products of the beam modes; `pipe_eigenvalues(speed, beta, support, gravity)` solves the eigenvalue problem with `N_MODES = 8` modes; `flutter_speed(beta, gravity)` finds the onset by bisection.
- `hose_properties()` gives stiffness and masses of the hose.
- `confined_added_mass(gap_ratio)` and `sloshing_period(depth, length)` are closed forms.

## Usage

```bash
python main.py                         # print the results and show the figures
python main.py --no-show --output .    # save the three figures
```

| Flag | Meaning |
| --- | --- |
| `--no-show` | Do not open a plot window |
| `--output DIR` | Create `DIR` and save the figures as PNGs |

## Output

![Encounter frequency of a ship, and a bending moment after a slam](hull_girder.png)

The hull bends at 0.613 Hz dry and 0.400 Hz wet. At 12 m/s it meets waves of 5.8 s, 53 m long, at the wet frequency.

![Frequencies of a held pipe and growth rate of a hanging hose](pipe_conveying_fluid.png)

The hose of 1.5 m flutters above 9.07 m/s, and without gravity above 5.97 m/s. For a very light fluid the dimensionless onset speed of a cantilever tends to 4.19; the literature gives 4.21.

![Added mass in a gap and sloshing periods](gap_and_tank.png)

With a tube 1.4 times as wide as the rod the added mass is 3.1 times the displaced mass. A tank of 40 m has the period 8.84 s at 10 m and 7.47 s at 20 m.

## Related Notes

- [Hydroelastic Applications](../../../notes/applied_mechanics/fluid_loading/hydroelastic_applications.md)
