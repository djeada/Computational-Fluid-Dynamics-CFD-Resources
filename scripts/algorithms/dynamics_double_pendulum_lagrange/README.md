# Double Pendulum from Lagrange's Equations

This script integrates the Lagrange equations of a planar double pendulum and compares its small-amplitude motion with the normal modes of the linearized equations. Two 1 kg point masses on massless 1 m rods are released in each linear mode shape, from a mixed small-amplitude state and from a large-amplitude state that produces chaotic motion, and the drift of the total energy is used to check the integration.

## Overview

- Solves the two coupled Lagrange equations for $\ddot{\theta}_1$ and $\ddot{\theta}_2$ at every evaluation and integrates the first-order system with `solve_ivp(method="RK45")` at `rtol = 1e-10`.
- Linearizes about the hanging equilibrium to obtain $\mathbf{M}\ddot{\mathbf{q}} + \mathbf{K}\mathbf{q} = \mathbf{0}$ and solves $\mathbf{K}\boldsymbol{\phi} = \omega^2\mathbf{M}\boldsymbol{\phi}$.
- Releases the nonlinear system from rest in each mode shape with a largest angle of 0.02 rad and measures its frequency from the zero crossings of $\theta_1$ over 40 s.
- Computes the spectrum of a release from $\theta_1 = 0.02$ rad, $\theta_2 = 0$, which excites both modes.
- Releases the system from $\theta_1 = 120^\circ$, $\theta_2 = -10^\circ$, draws the path of the lower bob and tracks $E = T + V$.
- Repeats this release with $\theta_1$ changed by $10^{-6}$ rad and plots the growing difference.
- Computes the rest angle and effective potential of a bead on a spinning hoop.
- Integrates a simple pendulum with Euler's method, the leapfrog method and fourth-order Runge–Kutta at the same step and compares their energy errors.

## Mathematical Background

With generalized coordinates $\theta_1$, $\theta_2$ measured from the downward vertical and $\delta = \theta_1 - \theta_2$,

```math
T = \tfrac{1}{2}(m_1 + m_2)l_1^2\dot{\theta}_1^2 + \tfrac{1}{2}m_2l_2^2\dot{\theta}_2^2 + m_2l_1l_2\dot{\theta}_1\dot{\theta}_2\cos\delta,
\qquad
V = -(m_1 + m_2)gl_1\cos\theta_1 - m_2gl_2\cos\theta_2
```

and $\frac{d}{dt}(\partial L/\partial\dot{\theta}_i) - \partial L/\partial\theta_i = 0$ with $L = T - V$ gives

```math
\begin{aligned}
(m_1 + m_2)l_1\ddot{\theta}_1 + m_2l_2\cos\delta\,\ddot{\theta}_2 &= -m_2l_2\sin\delta\,\dot{\theta}_2^2 - (m_1 + m_2)g\sin\theta_1 \\
l_1\cos\delta\,\ddot{\theta}_1 + l_2\ddot{\theta}_2 &= l_1\sin\delta\,\dot{\theta}_1^2 - g\sin\theta_2
\end{aligned}
```

Keeping second-order terms of $T$ and $V$ about $\theta_1 = \theta_2 = 0$ gives

```math
\mathbf{M} = \begin{bmatrix} (m_1 + m_2)l_1^2 & m_2l_1l_2 \\ m_2l_1l_2 & m_2l_2^2 \end{bmatrix},
\qquad
\mathbf{K} = \begin{bmatrix} (m_1 + m_2)gl_1 & 0 \\ 0 & m_2gl_2 \end{bmatrix}
```

For equal masses and lengths $\omega^2 = (g/l)(2 \mp \sqrt{2})$ with mode shapes $\theta_2/\theta_1 = \pm\sqrt{2}$. The exact system conserves $E$, so $E(t) - E(0)$ measures the integration error.

## Implementation

- `accelerations(theta1, theta2, omega1, omega2)` solves the 2 × 2 system above by Cramer's rule; `rhs` wraps it for `solve_ivp`.
- `energy(state)` and `energy_drift(states)` give $E$ and the drift relative to the energy above the rest state, $E_0 - E_{\mathrm{rest}}$.
- `linearized_matrices()` and `linear_modes()` return $\mathbf{M}$, $\mathbf{K}$ and the eigenpairs from `scipy.linalg.eigh`.
- `integrate(state0, duration)` runs RK45 with output every 5 ms; `measured_frequency(t, signal)` interpolates the upward zero crossings.
- `small_amplitude_study()` runs one release per mode; `nudged_release()` the slightly changed large one.
- `hoop_equilibrium(omega)`, `hoop_potential(theta, omega)` and `hoop_frequency(omega)` evaluate the closed forms for the bead: $\cos\theta_0 = g/(R\Omega^2)$ above the critical speed $\sqrt{g/R}$.
- `scheme_energy_error(name, h, duration, start)` returns the relative energy error of one of the `SCHEMES`.
- `make_figure`, `plot_chaos`, `plot_hoop` and `plot_schemes` draw the figures.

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

The linearized frequencies are 2.39720 and 5.78735 rad/s (0.382 and 0.921 Hz), equal to the closed form. The nonlinear releases at 0.02 rad oscillate at 2.39716 and 5.78521 rad/s, within 0.04% of the linear values; the small shift is the amplitude dependence of a pendulum's frequency. The large-amplitude run keeps $`|E - E_0|/(E_0 - E_{\mathrm{rest}})`$ below $1.4\times10^{-9}$ over 20 s.

![Modes of the double pendulum in shape and time, and the spectrum of a mixed release](dynamics_double_pendulum_lagrange.png)

Released in a mode, both angles follow a single harmonic. Any other start gives a sum of the two, and the spectral lines sit on the linearized frequencies (dashed).

![Path of the lower bob and the growth of a small difference](chaos.png)

Two releases that differ by $10^{-6}$ rad are a thousandth of a radian apart after about 8.6 s and a radian after about 14.4 s.

![Effective potential and rest angle of the bead on the hoop](hoop.png)

For $R = 0.2$ m the bottom becomes unstable at 7.00 rad/s, and at 10 rad/s the bead rests at $60.6^\circ$.

![Energy error of Euler, leapfrog and Runge–Kutta integration](integrator_energy.png)

With a step of 0.05 s over 60 s, Euler's method multiplies the energy by 15, the leapfrog error oscillates below 0.5%, and the Runge–Kutta error grows steadily to $1.4\times10^{-4}$.

## Related Notes

- [Lagrangian Mechanics](../../../notes/applied_mechanics/dynamics/lagrangian_mechanics.md)
- [Mechanical Vibrations](../../../notes/applied_mechanics/dynamics/vibrations.md)
- [Work and Energy Methods](../../../notes/applied_mechanics/dynamics/work_energy.md)
