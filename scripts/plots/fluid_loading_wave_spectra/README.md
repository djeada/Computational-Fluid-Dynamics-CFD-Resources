# Pierson–Moskowitz and JONSWAP Wave Spectra

This script plots the Pierson–Moskowitz and JONSWAP spectra of an irregular sea with the same significant wave height and peak period, and synthesises a random-phase time series of the surface elevation from the JONSWAP spectrum. It prints the spectral moments and characteristic periods, so the effect of the peak-enhancement factor $\gamma$ on the shape of the spectrum and on the mean periods can be read off directly. A second figure counts the wave heights in twelve synthetic storms and compares them with Rayleigh's distribution.

## Overview

- Evaluates the two-parameter Pierson–Moskowitz spectrum for $H_s = 4$ m and $T_p = 9$ s.

- Evaluates the JONSWAP spectrum for $\gamma = 1$ (identical to Pierson–Moskowitz), 3.3 and 7, normalising each numerically so that $4\sqrt{m_0} = H_s$, and prints the normalising factor next to the common approximation $1 - 0.287\ln\gamma$.

- Computes the moments $m_0$, $m_1$, $m_2$ by the trapezoidal rule up to 40 rad/s and the mean periods $T_{m01} = 2\pi m_0/m_1$ and $T_z = 2\pi\sqrt{m_0/m_2}$.

- Builds a 1200 s record of surface elevation from 400 harmonic components, one at a random frequency in each of 400 equal bins, with seeded uniform random phases, and checks that $4\sigma_\eta$ of the record is close to $H_s$.

- Synthesises 12 storms of three hours, finds the waves between zero upcrossings and compares their heights with Rayleigh's distribution.

## Mathematical Background

The Pierson–Moskowitz spectrum written with $H_s$ and $\omega_p = 2\pi/T_p$ is

```math
S_{PM}(\omega) = \frac{5}{16} H_s^2\,\omega_p^4\,\omega^{-5} \exp\left[-\frac54\left(\frac{\omega_p}{\omega}\right)^4\right]
```

and the JONSWAP spectrum multiplies it by a peak-enhancement factor,

```math
S_J(\omega) = A_\gamma\,S_{PM}(\omega)\,\gamma^{r},
\qquad
r = \exp\left[-\frac{(\omega - \omega_p)^2}{2\sigma^2\omega_p^2}\right]
```

with $\sigma = 0.07$ for $\omega \le \omega_p$ and $0.09$ above. The spectral moments are $`m_n = \int_0^\infty \omega^n S\,d\omega`$, and $H_s = 4\sqrt{m_0}$ fixes $A_\gamma$. For Pierson–Moskowitz the moments are known in closed form, which gives $`T_z = T_p(1.25\pi)^{-1/4} = 0.710\,T_p`$.

A sample of the sea surface is the sum $\eta(t) = \sum_i a_i\cos(\omega_i t + \varphi_i)$ with $a_i = \sqrt{2S(\omega_i)\Delta\omega}$ and independent uniform phases, so that the variance of the record approaches $m_0$. Equally spaced frequencies would make the record repeat itself after $2\pi/\Delta\omega$, so each frequency is drawn at random within its bin. In a narrow-banded sea the share of waves higher than $H$ is $\exp[-2(H/H_s)^2]$, and the most probable largest of $N$ waves is $H_s\sqrt{\tfrac12\ln N}$.

## Implementation

- `pierson_moskowitz(omega, hs, tp)` and `peak_enhancement(omega, gamma, tp)` evaluate the two factors.
- `jonswap(omega, gamma, hs, tp)` returns the normalised spectrum and $A_\gamma$.
- `spectral_moment(omega, s, n)` integrates $\omega^n S$.
- `random_sea(gamma, duration, n_comp, seed, dt, hs, tp)` builds the time series with `numpy.random.default_rng(seed)`.
- `wave_heights(eta)`, `rayleigh_exceedance(height)`, `largest_wave(n_waves)` and `storm_heights(gamma)` give the statistics of the heights.
- Constants `HS`, `TP`, `GAMMAS`, `OMEGA_MAX`, `N_OMEGA`, `N_COMPONENTS`, `DURATION` and `SEED` set the sea state and the numerics.

## Usage

```bash
python main.py                         # print the moments and show the figures
python main.py --no-show --output .    # save the two figures
```

| Flag | Meaning |
| --- | --- |
| `--no-show` | Do not open a plot window |
| `--output DIR` | Create `DIR` and save the figures as PNGs |

## Output

All three spectra give $4\sqrt{m_0} = 4.000$ m. The peak spectral density rises from 2.05 m² s for Pierson–Moskowitz to 4.44 and 6.46 m² s for $\gamma = 3.3$ and 7, with $A_\gamma = 0.656$ and 0.449 (the approximation gives 0.657 and 0.442). The zero-crossing period grows with $\gamma$: $T_z = 6.39$, 7.00 and 7.46 s, because the energy is concentrated closer to the peak. The synthesised record has $4\sigma_\eta = 4.128$ m.

![Pierson-Moskowitz and JONSWAP spectra with equal significant height, and a random-phase JONSWAP surface elevation record](fluid_loading_wave_spectra.png)

Panel (a) compares the spectra at equal $H_s$: the area under each curve is the same. Panel (b) shows the first 300 s of the synthesised sea; individual crests exceed $H_s/2$ several times in five minutes.

![Wave heights in twelve synthetic storms](wave_heights.png)

Each storm has about 1495 waves. Of these 11.1% exceed $H_s$, against 13.5% after Rayleigh, because the spectrum is not narrow. The largest wave of a storm lies between 6.4 and 8.2 m, with a mean of 7.2 m; Rayleigh's formula gives 7.65 m.

## Related Notes

- [Wave Loading on Offshore Structures](../../../notes/applied_mechanics/fluid_loading/wave_loading.md)
