# Added Mass and Flutter of a Wing Section

Computes how much a surrounding fluid lowers the natural frequency of a cylinder, and at what flow speed a wing section that can bend and twist begins to flutter.

## Overview

- Integrates the kinetic energy of the potential flow around a moving cylinder to obtain its added mass.
- Plots the natural frequency in a fluid against the ratio of body mass to displaced mass.
- Follows the two natural frequencies of a wing section as the flow speed rises, finds the speed at which they merge, and integrates the motion just below and above it.

## Mathematical Background

The added mass of a cylinder equals the displaced mass, so $`f/f_0 = \sqrt{m^*/(m^* + 1)}`$.

With steady lift $L = 2\pi\rho bU^2\theta$, time in units of $1/\omega_\theta$, $V = U/(b\omega_\theta)$, $\mu = m/(\pi\rho b^2)$ and $\sigma = \omega_h/\omega_\theta$, the section obeys

```math
\begin{bmatrix}1 & x_\theta \\ x_\theta & r_\theta^2\end{bmatrix}\begin{bmatrix}\ddot h/b \\ \ddot\theta\end{bmatrix} +
\left(\begin{bmatrix}\sigma^2 & 0 \\ 0 & r_\theta^2\end{bmatrix} + \frac{V^2}{\mu}\begin{bmatrix}0 & 2 \\ 0 & -(1 + 2a)\end{bmatrix}\right)\begin{bmatrix}h/b \\ \theta\end{bmatrix} = 0
```

Flutter begins where the two roots $s^2$ coincide, divergence where $V^2 = \mu r_\theta^2/(1 + 2a)$.

## Implementation

- `added_mass()` evaluates the surface integral.
- `section_matrices(speed, offset)` and `eigenvalues(speed, offset)` set up and solve the eigenvalue problem.
- `flutter_speed(offset)` finds the zero of the discriminant; it returns infinity if the frequencies never meet up to $V = 6$.
- `motion(speed)` integrates the equations after a one-degree disturbance.
- The lift follows the angle instantly and there is no damping, so the model gives the mechanism, not a design value.

## Usage

```bash
python main.py                          # show the figures
python main.py --no-show --output .     # save the figures in the current directory
```

## Output

![Frequency in a fluid](added_mass_frequency.png)

![Flutter of a wing section](wing_section_flutter.png)

The added mass is 1.0000 times the displaced mass. Flutter begins at $V = 1.843$ and divergence would follow at $2.828$.

## Related Notes

- [Fluid–Structure Interaction Theory](../../../notes/fluid_mechanics/specialized_topics/fluid_structure_interaction.md)
