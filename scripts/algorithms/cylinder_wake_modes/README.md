# Cylinder Wake Modes

This script computes vortex shedding behind a cylinder at $Re = 100$ from the Navier–Stokes equations and analyses it with POD, DMD and a three-mode mean-field model. The flow starts from the steady symmetric solution, which is unstable at this Reynolds number, receives a tiny disturbance, and is followed until the shedding is periodic. The whole run takes about 15 seconds.

## Overview

- Solves the two-dimensional vorticity–streamfunction equations on a polar grid of 101 radial and 96 angular points that reaches 40 diameters from the axis.
- Finds the steady solution by suppressing the asymmetric part of the flow, then adds a disturbance of relative size $10^{-5}$ and integrates over 170 time units $D/U$.
- Stores the velocity every $0.25D/U$ on the part of the grid close to the cylinder, with the cell areas as weights: 14,016 values per snapshot.
- Computes the area-weighted POD of the last 98 snapshots, which cover four shedding periods, and prints the energies with and without weights.
- Applies DMD to the periodic flow and to the growing disturbance between $t = 40$ and $65$.
- Fits the mean-field model of Noack et al. (2003), with two shedding modes and one shift mode, and compares its amplitude with the simulation.

## Mathematical Background

### Flow Equations

With the radius written as $r = \frac{1}{2}e^{\xi}$, the vorticity $\omega$ and the streamfunction $\psi$ satisfy

```math
r^2\frac{\partial \omega}{\partial t} + \frac{\partial \psi}{\partial \theta}\frac{\partial \omega}{\partial \xi} - \frac{\partial \psi}{\partial \xi}\frac{\partial \omega}{\partial \theta} = \frac{1}{Re}\left(\frac{\partial^2 \omega}{\partial \xi^2} + \frac{\partial^2 \omega}{\partial \theta^2}\right), \qquad \frac{\partial^2 \psi}{\partial \xi^2} + \frac{\partial^2 \psi}{\partial \theta^2} = -r^2\omega
```

The grid is uniform in $\xi$, so the cells grow with the distance from the wall. Derivatives in $\theta$ are spectral, derivatives in $\xi$ are second-order differences. Time stepping treats diffusion implicitly with BDF2 and convection by second-order extrapolation. Far downstream the viscosity is raised smoothly, which damps the vortices before they reach the outer boundary.

### Weighted POD

The inner product is $`(\mathbf{f}, \mathbf{g}) = \sum_k w_k\,\mathbf{f}_k \cdot \mathbf{g}_k`$ with the cell areas $w_k$. The modes are found by the method of snapshots applied to $\mathbf{W}^{1/2}\mathbf{U}$.

### Mean-Field Model

With $a_1, a_2$ the amplitudes of the two leading POD modes, $a_\Delta$ that of the shift mode (mean minus steady flow, orthonormalized) and $A^2 = a_1^2 + a_2^2$,

```math
\begin{aligned}
\dot{a}_1 &= (\sigma - \beta a_\Delta)\,a_1 - (\omega + \gamma a_\Delta)\,a_2 \\
\dot{a}_2 &= (\sigma - \beta a_\Delta)\,a_2 + (\omega + \gamma a_\Delta)\,a_1 \\
\dot{a}_\Delta &= -\sigma_\Delta a_\Delta + \kappa A^2
\end{aligned}
```

The growth stops at $A = \sqrt{\sigma\sigma_\Delta/(\beta\kappa)}$.

## Implementation

- `WakeSolver` holds the grid, the factored matrices and the time step.
- `simulate()` returns the snapshots, forces, steady flow and weights; the result is cached within a process.
- `weighted_pod(snapshots, weights)` wraps `compute_pod` from [the shared POD code](../../_numerics.py).
- `dmd_eigenvalues(snapshots, weights, rank)` and `cycle_dmd(data, rank)` compute DMD in POD coordinates; `shedding_frequency` finds the frequency from the lift.
- `mean_field(data, pod)` takes $\sigma$ and $\omega$ from the linear stage and the other coefficients from the limit cycle and the transient; `integrate_mean_field` solves the model with the classical Runge–Kutta method.
- `REYNOLDS`, `N_R`, `N_THETA`, `R_OUTER`, `DT`, `T_UNSTEADY`, `DISTURBANCE`, `N_CYCLE` and `LINEAR_WINDOW` set the run and the analysis.

## Usage

```bash
python main.py                      # compute, print and open the figures
python main.py --no-show --output . # save the five figures as PNGs
```

| Flag | Meaning |
| --- | --- |
| `--no-show` | Do not open plot windows |
| `--output DIR` | Create `DIR` and save the figures as PNGs |

## Output

The Strouhal number is 0.163, the mean drag coefficient 1.30 and the lift amplitude 0.325. Williamson's fit to experiments gives $St = 0.164$ at this Reynolds number. On a finer grid of $121 \times 128$ points the values are 0.164, 1.30 and 0.318.

![A snapshot, the mean flow and two POD modes](wake_pod_modes.png)

The mean flow has no vortices. The first two modes are the same pattern shifted by a quarter wavelength.

![POD energies and amplitudes](wake_pod_energy.png)

The energies are 48.6, 46.9, 2.01, 2.01, 0.21 and 0.21%. Without the area weights they would be 51.4, 45.4, 1.42 and 1.38%. The third amplitude oscillates twice per shedding period.

![Correlation matrix of the snapshots and its eigenvectors](wake_snapshot_correlation.png)

The correlation depends only on the time between two snapshots, so its eigenvectors are sine waves.

![DMD eigenvalues and forecast](wake_dmd.png)

DMD of the periodic flow finds the frequencies 0, 0.163, 0.327 and 0.490 $U/D$ with growth rates below $1.2 \times 10^{-4}$. The growing disturbance has the frequency 0.115 and the growth rate 0.121 $U/D$. The linear forecast fails as soon as the growth saturates.

![Mean-field model and simulation](wake_mean_field.png)

The model coefficients are $\beta = 0.056$, $\gamma = 0.142$, $\kappa = 0.133$ and $\sigma_\Delta = 0.212$. The model reaches the simulated amplitude of 1.85 after an overshoot to 2.08. Without the shift mode it grows without limit.

## Related Notes

- [Proper Orthogonal Decomposition](../../../notes/numerical/pod/pod_intro.md)
- [The Method of Snapshots](../../../notes/numerical/pod/snapshot_pod.md)
- [POD and the Singular Value Decomposition](../../../notes/numerical/pod/pod_vs_svd.md)
- [POD-Galerkin Projection](../../../notes/numerical/rom/pod_galerkin_projection.md)
- [Dynamic Mode Decomposition as a Reduced-Order Model](../../../notes/numerical/rom/dmd.md)
