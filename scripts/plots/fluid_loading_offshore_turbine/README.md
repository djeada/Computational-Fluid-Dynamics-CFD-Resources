# Loads and Frequencies of an Offshore Wind Turbine

This script adds up the bending moment that wind, waves and current cause at the foot of an offshore wind turbine, and compares the frequencies of these loads with that of the tower. It does so for a working day and for a storm, for a turbine of about the size of the 5 MW reference turbine of Jonkman and others (rotor 126 m, hub at 90 m) on a 6 m pile in 30 m of water. The sea states, the tower diameter and the natural frequency are illustrative.

## Overview

- Rotor thrust from a thrust coefficient on the swept area.
- Wind on the tower from a logarithmic profile over the sea.
- Wave load on the pile from Morison's equation up to still water, and drag of a uniform current.
- Moments about the seabed, added as if all peaks occurred together, which is an upper estimate.
- Spectra of wind and waves, the once-per-turn and blade-passing bands of the rotor, and the amplification of the tower.

## Mathematical Background

The thrust is $T = C_T\tfrac12\rho U^2\pi R^2$ and acts at the hub. The amplification of a load at the frequency $f$ is $[(1 - r^2)^2 + (2\zeta r)^2]^{-1/2}$ with $r = f/f_1$. Vortices leave the tower at $`f_s = 0.2\,U/D`$.

## Implementation

- `rotor_thrust(wind, ct)` and `tower_load(z, wind)` give the wind loads.
- `seabed_loads(case)` returns force and moment of each load for an entry of `CASES`.
- The wave force, the spectra and the wind profile are imported from the scripts [Morison Wave Force](../../algorithms/fluid_loading_morison_wave_force/), [Wave Spectra](../fluid_loading_wave_spectra/) and [Wind Profiles](../fluid_loading_wind_profile/).

## Usage

```bash
python main.py                         # print the results and show the figures
python main.py --no-show --output .    # save the two figures
```

| Flag | Meaning |
| --- | --- |
| `--no-show` | Do not open a plot window |
| `--output DIR` | Create `DIR` and save the figures as PNGs |

## Output

| Load | Working day: force (MN) | Moment (MN·m) | Storm: force (MN) | Moment (MN·m) |
| --- | --: | --: | --: | --: |
| rotor | 0.739 | 88.7 | 0.232 | 27.8 |
| tower | 0.020 | 1.6 | 0.334 | 26.3 |
| waves | 0.567 | 12.3 | 2.687 | 43.7 |
| current | 0.018 | 0.3 | 0.074 | 1.1 |

The moments add up to 103 and 99 MN·m.

![Loads on the turbine in a storm and the moments at the seabed](turbine_loads.png)

The arrows for wind and water have different scales.

![Spectra of the loads, rotor bands and amplification of the tower](turbine_frequencies.png)

The first frequency of 0.28 Hz lies between the once-per-turn band and the blade-passing band. The amplification is 1.10 for storm waves of 12 s and 1.55 for waves of 6 s.

## Related Notes

- [Fluid Loading on Structures](../../../notes/applied_mechanics/fluid_loading/intro.md)
