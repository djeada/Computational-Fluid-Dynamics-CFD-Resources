# Friction Curves

Plots the friction force on a block as the push grows from rest to sliding, the capstan ratio $e^{\mu\beta}$ of a rope on a post, and the efficiency of a square-threaded screw with its self-locking range. Three further cases treat a person climbing a ladder, a crate that slides or tips, and the forces that drive a wedge in and pull it out.

## Overview

- Block of 100 N with $\mu_s = 0.5$ and $\mu_k = 0.4$: friction equals the push up to 50 N and is 40 N once it slides.
- Rope: the ratio of the two tensions for four coefficients and up to three turns.
- Screw: the efficiency for four coefficients, with the self-locking range drawn thick.
- Ladder of 5 m and 20 kg against a smooth wall with a person of 80 kg: the friction needed at the foot against the height of the person.
- Crate of 1000 N: the pushes that make it slide and tip, and the position of the floor force.
- Wedge under 5 kN: driving and pulling force against its angle.

## Mathematical Background

Coulomb's law states $|F| \leq \mu_s N$ at rest and $|F| = \mu_k N$ when sliding. For a belt on a drum, an element $d\theta$ is pressed with $`dN = T\,d\theta`$ and friction supports $`dT = \mu\,dN`$, so

```math
\frac{dT}{T} = \mu\,d\theta \implies \frac{T_2}{T_1} = e^{\mu\beta}
```

A square thread of lead angle $\lambda$ is an incline. Raising a load $W$ at mean radius $r$ needs the moment $M = Wr\tan(\lambda + \phi)$, with $\phi = \tan^{-1}\mu$, and the efficiency is the ideal moment $Wr\tan\lambda$ divided by $M$:

```math
\eta = \frac{\tan\lambda}{\tan(\lambda + \phi)}, \qquad
\eta_{\max} \text{ at } \lambda = 45^\circ - \frac{\phi}{2}, \qquad
\eta(\lambda = \phi) = \frac{1 - \mu^2}{2}
```

The screw is self-locking for $\lambda \leq \phi$, where the efficiency is below one half.

A ladder at the angle $\theta$ against a smooth wall, with a person at the fraction $s$ of its length, needs the friction $`(W_\ell/2 + sW_p)/\tan\theta`$ at its foot. A crate pushed at the height $h$ tips at $Wb/(2h)$ and slides at $\mu W$. A wedge of angle $\alpha$ with friction on both faces needs $`W[\tan(\alpha + \phi) + \tan\phi]`$ to go in and $`W[\tan(\phi - \alpha) + \tan\phi]`$ to come out, so it stays put up to $\alpha = 2\phi$.

## Implementation

- `friction_force(push, weight, mu_s, mu_k)` returns the friction for pushes in either direction.
- `capstan_ratio(mu, wrap)` and `screw_efficiency(lead_angle, mu)` take angles in radians.
- `ladder_forces(position, angle_deg)` returns the normal force and friction at the foot, `slip_position(angle_deg, mu)` the fraction of the ladder that can be climbed.
- `crate_limits(height)` returns the pushes for sliding and tipping.
- `wedge_forces(angle_deg)` returns the forces to drive and to pull; a negative second value means that the wedge slides out by itself.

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

![Friction of a block, capstan curves and screw efficiency](statics_friction_curves.png)

![A ladder about to slip and the friction it needs](ladder_climb.png)

![A pushed crate and the map of sliding and tipping](slide_or_tip.png)

![Force to drive and to pull a wedge](wedge_forces.png)

One turn multiplies the tension by 1.87, 3.51, 6.59 and 23.1 for $\mu = 0.1$, 0.2, 0.3 and 0.5. For the screw with $\mu = 0.15$ the efficiency is 0.489 at the self-locking limit and at most 0.742, at $40.7^\circ$. With $\mu = 0.3$ the ladder slips at 41% of its length at $55^\circ$ and at 68% at $65^\circ$; at $75.5^\circ$ it holds to the top. The crate slides at 400 N and tips at 333 N. The wedge of $10^\circ$ needs 4.01 kN in and 2.09 kN out.

## Related Notes

- [Friction](../../../notes/applied_mechanics/statics/friction.md)
