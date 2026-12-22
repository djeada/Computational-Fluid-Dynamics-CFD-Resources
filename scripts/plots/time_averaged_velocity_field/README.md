# Time-Averaged Velocity Field

This script generates a synthetic noisy longitudinal velocity field on a 200 × 60 grid and compares it with its mean field, the first step of a Reynolds decomposition. The data has no time axis. The statistics are the same at every $x$, so an average over $x$ stands in for the time average.

## Overview

- Builds a grid of 200 points in $x$ (1750 to 1900 mm) and 60 points in $y$ (0 to 60 mm).
- Adds Gaussian fluctuations with an integral length scale of 4 mm and an rms value of 1 m/s to a known mean profile, the one-seventh power law. The fluctuations vanish at the wall, $y = 0$.
- Averages the field over $x$ at each $y$ and subtracts the average to get the fluctuation.
- Plots the field, the fluctuation, and the averaged profile next to the true one with its expected 95% band.

## Mathematical Background

```math
u(x,y) = U(y) + u'(x,y), \qquad
\overline{u}(y) = \frac{1}{N_x}\sum_{i=1}^{N_x} u(x_i, y)
```

The average recovers $U(y)$ because the field is *homogeneous* in $x$: neither the mean nor the statistics of $u'$ depend on $x$. Over a length $\ell$ containing many eddies of integral scale $L$, the standard deviation of the average is

$$
u_{rms} \sqrt{\frac{2L}{\ell}}
$$

which is $0.23\ \text{m/s}$ here.

## Implementation

- Constants: `X_RANGE`, `Y_RANGE` (mm), `NX`, `NY`, `U_EDGE`, `NOISE_STD` (m/s), `LENGTH_SCALE`, `WALL_LAYER` (mm) and `SEED`.
- `smooth_noise(shape, dx, dy, rng)` filters white noise with a Gaussian, which gives the correlation $e^{-r^2/4s^2}$ with integral scale $s\sqrt{\pi}$.
- `synthetic_velocity_field(X, Y, rng, noise_std)` adds the scaled noise to `mean_profile(y)`.
- `streamwise_average(field)` averages a `(NY, NX)` array over its $x$ axis, and `average_error(y)` gives the expected error.
- `plot_fields(seed)` draws the figure and returns it.

## Usage

```bash
python main.py                      # open the figure in a window
python main.py --no-show --output . # save time_averaged_velocity_field.png without opening a window
```

| Flag | Description |
| --- | --- |
| `--no-show` | Do not open a plot window |
| `--output DIR` | Create `DIR` and save the figure there as a PNG |

## Output

![Synthetic field, its fluctuation and its average](time_averaged_velocity_field.png)

A single column of the field (thin gray line) is far from the mean. The average over $x$ (orange) follows the true profile (dashed) to within the expected error.

## Related Notes

- [Reynolds Decomposition](../../../notes/fluid_mechanics/turbulence/reynolds_decomposition.md)
- [Turbulence Statistics](../../../notes/fluid_mechanics/turbulence/statistics.md)
- [Turbulence Modeling in CFD](../../../notes/numerical/cfd/turbulence_modeling.md)
