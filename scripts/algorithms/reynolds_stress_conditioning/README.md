# Reynolds Stress Conditioning

This script shows how a 1% error in a turbulence closure reaches the mean velocity of a channel flow, once when the Reynolds stress is inserted as a fixed source and once when the eddy viscosity carries the error. It also tests closures for negative normal stresses and for dependence on the axes.

## Overview

- Solves the fully developed channel with a van Driest mixing length for $Re_\tau = 180$ to $5200$.
- Reduces the turbulent stress, or the eddy viscosity, by 1% and integrates the velocity again.
- Evaluates the normal stresses of the linear $k$-$`\varepsilon`$ closure in a plane strain.
- Fits two closures to 200 synthetic shear flows, one on gradient components and one on three tensors of Pope's basis, and turns the test flow by 0 to 90 degrees.

## Mathematical Background

In wall units $dU^+/dy^+ + \tau_t^+ = 1 - y^+/Re_\tau$. If the stress is too small by the fraction $\varepsilon$, the centre velocity rises by

```math
\delta U_c^+ = \varepsilon\left(\frac{Re_\tau}{2} - U_c^+\right)
```

If the eddy viscosity in $`(1 + \nu_t^+)\,dU^+/dy^+ = 1 - y^+/Re_\tau`$ is too small by $\varepsilon$, the relative error of the velocity is less than $\varepsilon$.

In a plane strain at the rate $S$ the linear closure gives $\overline{u'u'}/k = 2/3 - 2C_\mu Sk/\varepsilon$, negative for $Sk/\varepsilon > 1/(3C_\mu) = 3.70$.

## Implementation

- `channel(re_tau)` integrates the mixing-length model; `perturbed_channel` and `centre_errors` apply the errors.
- `plane_strain_stresses(strain)` evaluates the linear closure.
- `basis`, `true_anisotropy`, `raw_features` and `rotation_study` make the rotation test. The "true" closure is invented.

## Usage

```bash
python main.py                          # show the figures
python main.py --no-show --output .     # save the figures as PNGs in the current directory
```

## Output

![Velocity profiles with both errors, and the error of the centre velocity](stress_error_in_channel.png)

| $Re_\tau$ | 180 | 395 | 590 | 1000 | 2000 | 5200 |
| --- | --- | --- | --- | --- | --- | --- |
| 1% in the stress | 4.6% | 9.8% | 14.3% | 23.3% | 43.9% | 104.5% |
| 1% in the eddy viscosity | 0.46% | 0.52% | 0.54% | 0.57% | 0.60% | 0.64% |

![Normal stresses against strain rate, and errors of two closures in turned axes](closure_checks.png)

The closure fitted to gradient components has an error of 53% at 15 degrees and 119% at 45 degrees. The one on the tensor basis is exact at every angle.

## Related Notes

- [Machine-Learned Turbulence Closures](../../../notes/machine_learning/flow/ml_turbulence_closures.md)
- [Turbulence Modeling](../../../notes/fluid_mechanics/turbulence/modeling.md)
