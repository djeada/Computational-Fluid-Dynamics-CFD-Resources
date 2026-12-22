# Impulse and Impact

This script compares force pulses of equal impulse and different duration and computes the outcome of central collisions for all mass ratios.

## Overview

- Draws half-sine pulses that stop a 75 kg person from 50 km/h in 100 ms and in 30 ms. The durations are illustrative.
- Prints mean and peak force and the stopping distance.
- Computes the velocities after a collision with a body at rest, elastic and plastic, and the share of kinetic energy lost for three coefficients of restitution.

## Mathematical Background

A half-sine pulse of duration $T$ with the impulse $J$ has the peak $\pi J/(2T)$, and a body it stops from the speed $v$ travels $vT/2$ meanwhile.

With the centre of mass moving at $v_G$ and the coefficient of restitution $e$,

```math
v_{A2} = v_G - \frac{m_B}{m_A + m_B}\, e\,(v_{A1} - v_{B1}),
\qquad v_{B2} = v_G + \frac{m_A}{m_A + m_B}\, e\,(v_{A1} - v_{B1})
```

and the energy lost is $`\tfrac12\frac{m_Am_B}{m_A + m_B}(1 - e^2)(v_{A1} - v_{B1})^2`$.

## Implementation

- `half_sine_pulse(t, impulse, duration)` and `stopping_length(speed, duration)` describe the pulse.
- `collide(m_a, m_b, v_a, v_b, e)` returns both velocities; `energy_loss` the lost energy.
- `plot_pulses` and `plot_outcomes` draw the figures.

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

The impulse is 1042 N·s. Spread over 100 ms it needs a peak of 16.4 kN, over 30 ms one of 54.5 kN. A 2 kg body at 6 m/s that hits 3 kg at rest with $e = 0.7$ rebounds at 0.12 m/s, the other moves off at 4.08 m/s, and 11.0 J are lost.

![Two force pulses with equal area](force_pulses.png)

![Velocities after a collision and energy lost against the mass ratio](collision_outcomes.png)

## Related Notes

- [Impulse and Momentum](../../../notes/applied_mechanics/dynamics/impulse_momentum.md)
