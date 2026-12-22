# Car Road Load and Quarter-Car Ride

This script computes the road-load power and energy demand of a mid-size car and the ride response of a quarter-car suspension model. The road-load part splits the tractive force into rolling resistance and aerodynamic drag, finds the speed at which the two are equal, and integrates the wheel energy over a synthetic urban and highway cycle with and without braking-energy recovery. The ride part solves the quarter-car model for single frequencies and for a random road. Further parts treat the gears, braking and anti-lock control, the evaluation of a coastdown test, and the crash of the front structure into a wall.

## Overview

- Uses a 1500 kg car with $C_{rr} = 0.010$, $C_d = 0.30$ and $A = 2.2$ m² in air of density 1.225 kg/m³.
- Computes level-road force, power and wheel energy per 100 km at constant speed, and the crossover speed $U_c$ where rolling and aerodynamic forces are equal.
- Builds a synthetic drive cycle of eight trapezoidal segments (accelerate at 1.0 m/s², cruise at 30 to 120 km/h, brake at 0.8 m/s², stop); it is a generic stop-and-go and highway trace, not a regulatory cycle.
- Integrates positive (traction) and negative (braking) wheel power over the cycle and reports the energy per 100 km without recovery and with 60% of the braking energy recovered.
- Builds the quarter-car mass, damping and stiffness matrices ($m_s = 400$ kg, $m_u = 40$ kg, $k_s = 22$ kN/m, $k_t = 200$ kN/m), computes the undamped natural frequencies, and evaluates the frequency response for damping ratios 0.2 and 0.5.
- Integrates that response over the spectrum of an ISO 8608 class B road at 80 km/h, for all damping ratios and two springs.
- Computes the force at the wheels from a synthetic 104 kW engine with five gears and from an electric motor, with top speed and time to 100 km/h.
- Finds which axle locks first for a given brake balance, and simulates one braked wheel on a wet road with and without anti-lock control.
- Simulates five coastdowns of the same car, with slope, wind and measurement noise, and fits rolling resistance and drag area to each.
- Crushes two front structures of equal energy absorption against a wall at 56 km/h and follows a belted occupant.

The engine, tyre and crush curves are synthetic, with typical magnitudes.

## Mathematical Background

### Road Load

The tractive force at the wheels is

$$
F = m g C_{rr} + \tfrac{1}{2}\rho C_d A U^2 + m g\sin\theta + m a
$$

with mass $m$, rolling-resistance coefficient $C_{rr}$, drag area $C_dA$, speed $U$, road grade $\theta$ and acceleration $a$ (rotating inertia is not included, and $\cos\theta \approx 1$ in the rolling term). The rolling and aerodynamic terms are equal at

$$
U_c = \sqrt{\frac{2 m g C_{rr}}{\rho C_d A}}
$$

The power is $P = FU$ and the wheel energy per unit distance at constant speed is simply $F$, so 1 N corresponds to $10^5$ J = 0.0278 kWh per 100 km. Over a cycle that starts and ends at rest, traction energy minus braking energy equals the work done against rolling resistance and drag.

### Quarter-Car Model

With body displacement $z_s$, wheel displacement $z_u$ and road profile $z_r$,

```math
m_s\ddot z_s + c_s(\dot z_s - \dot z_u) + k_s(z_s - z_u) = 0
```

```math
m_u\ddot z_u - c_s(\dot z_s - \dot z_u) - k_s(z_s - z_u) + k_t(z_u - z_r) = 0
```

The damper is $c_s = 2\zeta\sqrt{k_s m_s}$. For harmonic road input $z_r e^{i\omega t}$ the complex amplitudes solve $(\mathbf{K} - \omega^2\mathbf{M} + i\omega\mathbf{C})\mathbf{z} = (0, k_t)^T z_r$. The undamped frequencies are the roots of

$$
m_s m_u\omega^4 - \left[m_s(k_s + k_t) + m_u k_s\right]\omega^2 + k_s k_t = 0
$$

which for $m_u \ll m_s$ and $k_s \ll k_t$ are close to $\omega_{body} \approx \sqrt{k_s k_t/((k_s + k_t)m_s)}$ and $\omega_{wheel} \approx \sqrt{(k_s + k_t)/m_u}$.

### Random Road

A class B road has the displacement spectrum $`G_d(n) = 64\times10^{-6}\,(n/0.1)^{-2}`$ m³ at the spatial frequency $n$ (cycles/m). A car at speed $U$ meets it at $f = nU$, so the rms of any response $H(f)$ is $`\sqrt{\int |H|^2G_d(f/U)/U\,df}`$.

### Gears and Braking

A torque $T$ through a total ratio $i$ gives $F = Ti\eta/r_w$ at the speed $U = \omega r_w/i$. At the deceleration $a$ the front axle carries $`mg\,b/L + ma\,h/L`$. An axle locks when its share of the braking force exceeds friction times its load. The braked wheel obeys $J\dot\omega = r_wF(s) - T_b$ with the slip $s = 1 - \omega r_w/U$ and Pacejka's formula for $F(s)$.

### Coastdown

With $-m_e\dot U = F_0 + F_2U^2$ and $\tan\beta = U\sqrt{F_2/F_0}$, the angle $\beta$ falls at the constant rate $\sqrt{F_0F_2}/m_e$. This exact solution is fitted to the record, and $C_dA = 2F_2/\rho$.

### Crash

The car obeys $m\ddot x = -F(x)$ with a piecewise linear crush force. The occupant is held by a restraint with some slack, a stiffness and a limiting force of 18 kN.

## Implementation

- `road_load(speed, accel, grade)`, `rolling_force()`, `aero_force(speed)` and `crossover_speed()` implement the road-load relations; `constant_speed_energy(speed)` returns kWh per 100 km.
- `drive_cycle()` builds the speed trace from `CYCLE_SEGMENTS`, and `cycle_energy(t, u)` returns distance, traction and braking energy and the wheel power.
- `quarter_car_matrices(zeta)` returns $\mathbf{M}$, $\mathbf{C}$, $\mathbf{K}$; `natural_frequencies()` solves the undamped eigenvalue problem; `quarter_car_response(freq, zeta)` solves the complex system at each frequency.
- `ride_rms(zeta, spring, speed)` integrates over the road spectrum.
- `engine_torque(rpm)`, `gear_force(speed, gear)`, `best_gear_force(speed)`, `motor_force(speed)`, `traction_limit()`, `top_speed(force)` and `sprint_time(force)` describe the drive.
- `axle_loads`, `ideal_front_share`, `lock_decelerations(front_share, mu)`, `tyre_friction(slip, tyre)` and `brake_one_wheel(torque, speed, abs_on, tyre)` describe braking.
- `coastdown(...)` simulates a record, and `fit_coastdown(t, speed)` returns $F_0$ and $C_dA$.
- `crash(front)` returns time, crush, both decelerations and the movement of the occupant in the car.

## Usage

```bash
python main.py                          # print the results and show the seven figures
python main.py --no-show --output .     # save the seven figures
```

| Flag | Meaning |
| --- | --- |
| `--no-show` | Do not open a plot window |
| `--output DIR` | Create `DIR` and save the figures as PNG |

## Output

Rolling resistance is 147 N and the crossover speed is 19.1 m/s (69 km/h). At 50, 90 and 120 km/h the level-road force is 225, 400 and 596 N, the power 3.1, 10.0 and 19.9 kW, and the wheel energy 6.3, 11.1 and 16.6 kWh per 100 km. The synthetic cycle covers 22.3 km in 1180 s (mean 68 km/h) and needs 14.8 kWh per 100 km of traction energy; 2.3 kWh per 100 km is dissipated in braking, and recovering 60% of it lowers the net demand to 13.4 kWh per 100 km.

![Road-load power, drive cycle and energy demand](car_road_load.png)

The left panel shows the air resistance growing with $U^2$ and overtaking rolling resistance at $U_c$. The middle one shows the wheel power over the cycle, with braking in red. The right one compares constant-speed energy with the cycle values.

The quarter car has its body mode at 1.12 Hz and its wheel-hop mode at 11.86 Hz.

![Quarter-car frequency response](car_quarter_car.png)

With $\zeta = 0.2$ the body resonance is sharp and the body is well isolated between the two modes; with $\zeta = 0.5$ the body peak is suppressed but more wheel motion is transmitted between and above the modes. The right panel shows the tyre deflection: low damping lets the tyre load vary strongly near wheel hop, which costs grip.

![Body acceleration against tyre-load variation on a class B road](car_ride_tradeoff.png)

On the random road $\zeta = 0.2$ gives 0.60 m/s² rms and a tyre load that varies by 10.4%, and $\zeta = 0.5$ gives 0.76 m/s² and 9.2%. No setting is best for both.

![Force at the wheels with five gears and with an electric motor](car_tractive_force.png)

The gears follow the curve of constant power piece by piece, and the motor follows it by itself. The top speeds are 214 and 219 km/h, and the times to 100 km/h 9.4 and 8.5 s. The front tyres can pass on 6.2 kN, less than first gear offers.

![Brake balance, tyre friction against slip, and a wheel with and without anti-lock control](car_braking.png)

With 60% of the braking in front, the rear axle locks first on a dry road, at $0.69g$, although the ideal share at $0.9g$ is 74%. On the wet road the locked wheel needs 61.8 m from 100 km/h, and anti-lock control 54.6 m.

![Five coastdowns and the drag area fitted to each](car_coastdown.png)

The true drag area is 0.660 m². A slope of 0.2% leaves it unchanged and shifts $F_0$ from 147 to 177 or 118 N. A wind of 2 m/s gives 0.736 or 0.585 m²; the mean of both directions is right again.

![Crush force of two fronts, and the decelerations of car and occupant](car_crash_pulse.png)

The staged front stops the car in 0.61 m with a peak of $33g$. The weak one uses 0.69 m and still ends at $149g$.

## Related Notes

- [How Cars Work](../../../notes/applied_mechanics/transportation/cars/how_cars_work.md)
- [Car Design and Manufacturing](../../../notes/applied_mechanics/transportation/cars/manufacturing_and_design_process.md)
