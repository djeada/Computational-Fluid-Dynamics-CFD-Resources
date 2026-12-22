# Turbulent Flow: Reynolds Decomposition

This script splits a synthetic velocity signal into its time mean and fluctuation, following the Reynolds decomposition used in turbulence modelling. The signal has a prescribed mean, variance and integral time scale, so the script can also show how far a finite record misses the exact statistics.

## Overview

- Generates two correlated velocity components $u(t)$ and $v(t)$ with Gaussian values and an exponential autocorrelation, from a seeded random generator.
- Plots the signal, the fluctuation, the squared fluctuation, and the pairs $(u', v')$ by quadrant.
- Compares the error of the mean over 400 synthetic records with theory, and with the error one would claim by treating all samples as independent.
- Compares the autocorrelation and the spectrum of a long record with the exact curves.

The signal is not turbulence: its spectrum falls like $\omega^{-2}$ and has no inertial range.

## Mathematical Background

The signal is $u = \overline{u} + u'$ with

```math
\overline{u'^2} = \sigma^2, \qquad
\rho(s) = \frac{\overline{u'(t)\,u'(t+s)}}{\sigma^2} = e^{-\lvert s\rvert/\mathcal{T}}, \qquad
E(\omega) = \frac{2\sigma^2\mathcal{T}/\pi}{1 + \omega^2\mathcal{T}^2}
```

Sampled at intervals $\Delta t$, it obeys $`u'_{n+1} = a\,u'_n + \sigma\sqrt{1 - a^2}\,\xi_n`$ with $a = e^{-\Delta t/\mathcal{T}}$ and independent standard normal $\xi_n$. The mean of a record of length $T$ has the standard deviation

```math
\sigma\sqrt{\frac{2\mathcal{T}}{T}\left(1 - \frac{1 - e^{-T/\mathcal{T}}}{T/\mathcal{T}}\right)} \approx \sigma\sqrt{\frac{2\mathcal{T}}{T}}
```

## Implementation

- Constants: `MEAN_VELOCITY` = 12 m/s, `U_RMS` = 0.9 m/s, `V_RMS` = 0.5 m/s, `CORRELATION` = -0.4, `TIME_SCALE` = 8 ms, `TIME_STEP` = 0.4 ms, `DURATION` = 0.4 s and `SEED`.
- `correlated_noise(shape, rng)` applies the recursion with `scipy.signal.lfilter`, starting in the stationary state.
- `synthetic_signal(seed, duration)` returns time, $u$ and $v$.
- `reynolds_decomposition(velocity)` returns the mean and the fluctuation, and `turbulence_statistics(mean, fluctuation)` the variance, the rms, half the variance and the intensity.
- `mean_error(duration)` evaluates the formula above, `autocorrelation(fluctuation, n_lags)` estimates $\rho$, and `exact_spectrum(omega)` gives $E$. The estimated spectrum uses `scipy.signal.welch`.

## Usage

```bash
python main.py                      # open the figures
python main.py --no-show --output . # save the figures without opening a window
```

| Flag | Description |
| --- | --- |
| `--no-show` | Do not open a plot window |
| `--output DIR` | Create `DIR` and save the figures there as PNG files |

## Output

![Signal, fluctuation, squared fluctuation and quadrants](turbulence_plots.png)

The mean of this record is 12.23 m/s although the prescribed mean is 12 m/s. The expected error for a record of 50 integral time scales is 0.18 m/s.

![Running means and the error of the mean](averaging_error.png)

![Autocorrelation and spectrum](correlation_and_spectrum.png)

The estimated spectrum rises above the exact curve near its right edge because fluctuations faster than half the sampling rate are folded back (aliasing).

## Related Notes

- [Reynolds Decomposition](../../../notes/fluid_mechanics/turbulence/reynolds_decomposition.md)
- [Turbulence Statistics](../../../notes/fluid_mechanics/turbulence/statistics.md)
- [RANS Equations](../../../notes/fluid_mechanics/turbulence/rans_equations.md)
- [Turbulence Modeling in CFD](../../../notes/numerical/cfd/turbulence_modeling.md)
