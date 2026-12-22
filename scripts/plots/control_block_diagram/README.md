# Control Loop Block Diagram

This script draws the standard feedback loop with the matching parts of a car cruise control, and simulates that cruise control on a hill. The simulations show what a proportional and a proportional-integral controller do, and what happens when the engine answers one second late.

## Overview

- Draws the forward path: reference $r$, the comparison junction, the error $e$, the controller $C(s)$, the command $u$, the actuator, the junction where the disturbance $d$ enters, the plant $G(s)$ and the output $y$.
- Draws the feedback path: the sensor $H(s)$, the junction where the noise $n$ is added and the measurement $y_m$ returned to the comparison junction with a minus sign.
- Writes the cruise-control counterpart of each element : set speed, engine control unit, throttle and engine, road grade and headwind, car mass and drag, speed and wheel-speed sensor.
- Integrates $m\dot{v} = F_0 + F - \tfrac{1}{2}\rho C_d A v^2 - mgs$ for a car of 1200 kg at 25 m/s on a 2% slope, with the engine force $F$ constant, proportional, or proportional-integral.
- Finds the largest proportional gain that is stable with a delayed engine force.

## Mathematical Background

The diagram represents $u = C(r - y_m)$, $y = G(u_a + d)$ with $u_a$ the actuator output, and $y_m = Hy + n$. Eliminating the internal signals, with the actuator lumped into $G$, gives

```math
Y = \frac{CG}{1 + CGH}R + \frac{G}{1 + CGH}D - \frac{CG}{1 + CGH}N
```

## Implementation

- `block(ax, x, y, text, color)` draws a rounded box with `FancyBboxPatch` and returns its edges.
- `summing_junction(ax, x, y, signs)` draws a circle with the input signs.
- `arrow(ax, points, label)` draws a polyline ending in an arrow head with `FancyArrowPatch`.
- `make_figure()` places the elements; `BLOCK_W`, `BLOCK_H`, `SUM_R`, `Y_MAIN` and `Y_FEEDBACK` set the geometry.
- `simulate_car(kp, ki, delay, t_end, slope)` returns time, speed and controller force; `terminal_speed(slope)` the steady speed with a fixed throttle.
- `critical_gain(delay)` solves $\tan\omega T = -m\omega/b$ and returns the gain at the stability limit.
- `plot_hill()` and `plot_delay()` draw the simulations.

## Usage

```bash
python main.py                          # show the diagram
python main.py --no-show --output .     # save the figures in the current directory
```

| Flag | Meaning |
| --- | --- |
| `--no-show` | Do not open a plot window |
| `--output DIR` | Create `DIR` and save the figures as PNG files |

## Output

With a fixed throttle the car slows from 25 to 5.5 m/s (the linearized drag would predict 13.1 m/s). With $K_p = 600$ N per m/s it loses 0.38 m/s for good, with the PI controller 0.17 m/s for a moment. An engine that is 1 s late makes the loop unstable above $K_p = 1898$ N per m/s.

![Feedback loop with the parts of a cruise control](control_block_diagram.png)

The forward path runs along the top, the measurement returns along the bottom.

![Speed of the car on the hill with three controllers](cruise_control_hill.png)

The proportional controller comes to rest at an error, the integral term removes it.

![Speed of the car with a late engine for three gains](cruise_control_delay.png)

The highest gain is above the limit, and its swings grow.

## Related Notes

- [Introduction to Control Systems](../../../notes/applied_mechanics/control_systems/intro.md)
