# Turbulence Statistics

Run a turbulence experiment twice and the two velocity signals will not match. Their statistics will. The average, the spread, the time over which the signal remembers itself and the way its energy is shared among fast and slow fluctuations all come out the same, provided the records are long enough. This note introduces those statistics and answers the question that every experimenter and every user of a large-eddy simulation faces: how long is long enough?

The mean and the fluctuation are defined in [Reynolds Decomposition](./reynolds_decomposition.md). Here the average is written with angle brackets, $\langle u \rangle$, which means the same as the overbar there.

## One Point: The Distribution of Values

Collect many samples of $u$ at one point and draw a normalized histogram. In the limit of many samples it becomes the **probability density function** (PDF) $f(V)$. The probability of finding $u$ between $a$ and $b$ is the area under the curve,

```math
\mathrm{Prob}(a \le u < b) = \int_a^b f(V)\, dV,
\qquad \int_{-\infty}^{\infty} f(V)\, dV = 1
```

and any average follows from it: $`\langle Q(u) \rangle = \int Q(V) f(V)\,dV`$. Four numbers describe its shape well enough for most purposes. The first is the mean. The others are built from the fluctuation $u' = u - \langle u \rangle$:

| Quantity | Definition | What it measures | Gaussian | Uniform | Sine wave |
| --- | --- | --- | --: | --: | --: |
| Variance | $\sigma^2 = \langle u'^2 \rangle$ | spread; $\sigma = u_{rms}$ | $\sigma^2$ | $\sigma^2$ | $\sigma^2$ |
| Skewness | $S = \langle u'^3 \rangle/\sigma^3$ | lopsidedness | 0 | 0 | 0 |
| Flatness | $F = \langle u'^4 \rangle/\sigma^4$ | weight of rare, large values | 3 | 1.8 | 1.5 |

In turbulence far from boundaries the velocity itself is close to Gaussian. Two departures are worth knowing. At the edge of a jet, a wake or a boundary layer the probe sees turbulent and calm fluid in turn. This **intermittency** produces large skewness and flatness. And velocity *gradients* are never Gaussian. The derivative $\partial u/\partial x$ has a skewness of about $-0.5$, and its flatness grows with Reynolds number. The negative skewness is the fingerprint of energy passing from large to small eddies, as the [energy cascade](./energy_cascade.md) explains.

Two components at the same point have a *joint* PDF. In a shear flow its contours are tilted ellipses, and the tilt is measured by the **correlation coefficient**

```math
\rho_{uv} = \frac{\langle u'v' \rangle}{u_{rms}\,v_{rms}},
\qquad -1 \le \rho_{uv} \le 1
```

Values around $-0.4$ to $-0.5$ are typical for much of a boundary layer or channel. The matrix of all covariances $\langle u_i'u_j' \rangle$ is the Reynolds stress tensor.

Three symmetries are used all the time. *Stationary* statistics do not change in time, *homogeneous* ones do not change in space, and *isotropic* ones do not change under rotation or reflection either. Isotropic turbulence has equal normal stresses and no shear stress. The turbulence behind a grid in a wind tunnel comes close to it, but slowly decays, because without a mean shear nothing feeds it.

## Two Times: How Long the Signal Remembers

Multiply the fluctuation by itself a time $s$ later and average. The result, divided by the variance, is the **autocorrelation**:

```math
\rho(s) = \frac{\langle u'(t)\, u'(t + s) \rangle}{\langle u'^2 \rangle},
\qquad \rho(0) = 1
```

It starts at one and falls to zero once the eddy that was at the probe has moved on. The area under it is the **integral time scale**

```math
\mathcal{T} = \int_0^\infty \rho(s)\, ds
```

![Autocorrelation of a synthetic signal with its integral time scale, and its spectrum](../../../scripts/plots/turbulent_flow/correlation_and_spectrum.png)

The left panel shows a synthetic signal whose autocorrelation was prescribed as $e^{-s/\mathcal{T}}$ with $\mathcal{T} = 8\ \text{ms}$. The dashed rectangle has the same area as the shaded region under the curve: as far as the average is concerned, the signal remembers itself perfectly for $\mathcal{T}$ and then not at all. (A signal with a strong periodic part has an autocorrelation that swings below zero, and its integral may be small although the memory is long. Look at the whole curve, not only at its area.)

## How Long Must You Measure?

Average $u$ over a record of length $T$. Another record would give a slightly different average, so the estimate $\overline{u}_T$ is itself a random quantity. To find its variance, write the square of the integral as a double integral and average inside it:

```math
\mathrm{var}(\overline{u}_T) = \frac{1}{T^2}\int_0^T\!\!\int_0^T
\langle u'(t)\,u'(t') \rangle\, dt\, dt' = \frac{\sigma^2}{T^2}\int_0^T\!\!\int_0^T \rho(t - t')\, dt\, dt'
```

If $T$ is much longer than the memory, then for almost every $t$ the inner integral covers the whole correlation curve, both sides of it, and gives $2\mathcal{T}$. The outer integral multiplies by $T$, so

```math
\mathrm{var}(\overline{u}_T) \approx \frac{2\mathcal{T}}{T}\,\sigma^2
```

Compare this with the textbook rule $\sigma^2/N$ for $N$ independent samples. The record is worth only

$$
N_{eff} = \frac{T}{2\mathcal{T}}
$$

independent samples, however fast it was sampled.

![Running means of four synthetic records, and the measured error of the mean against theory](../../../scripts/plots/turbulent_flow/averaging_error.png)

On the left, four synthetic records drift for a long time before they settle; the one that starts highest stays high for a while, because its first samples all belong to the same eddy. On the right, the rms error over 400 such records (circles) follows the formula. The red line is the error one would claim by treating each sample as independent. The signal was sampled every $0.4\ \text{ms}$, twenty times per $\mathcal{T}$, and the claim is too optimistic by a factor of $\sqrt{2 \times 20} = 6.3$.

The variance of the signal converges at a similar rate. For a Gaussian signal with an exponential autocorrelation, the relative error of the estimated $\sigma^2$ is $\sqrt{2\mathcal{T}/T}$. Third and fourth moments need far longer, because they depend on rare events.

## Worked Example: A Hot Wire in a Wind Tunnel

A hot wire measures $U = 12\ \text{m/s}$ and $u_{rms} = 0.9\ \text{m/s}$, and the autocorrelation fits an exponential with $\mathcal{T} = 8\ \text{ms}$. We want the mean to within $`\pm0.5\%`$, or $0.06\ \text{m/s}$, with 95% confidence. For a Gaussian error that means 1.96 standard deviations:

```math
1.96\, u_{rms}\sqrt{\frac{2\mathcal{T}}{T}} \le 0.06\ \text{m/s}
\quad\Longrightarrow\quad
T \ge 2\mathcal{T}\left(\frac{1.96 \times 0.9}{0.06}\right)^2 = 0.016 \times 29.4^2 = 13.8\ \text{s}
```

This record is worth $13.8/0.016 = 864$ independent samples. At $10\ \text{kHz}$ the file would contain 138,000 numbers, but the extra ones say nothing new about the mean. They are needed only to resolve the fast fluctuations.

As a check, put $T = 13.8\ \text{s}$ into the formula for the variance: its relative error is $`\sqrt{0.016/13.8} = 3.4\%`$, so $u_{rms}$ is known to about 1.7%. The mean is known to a quarter of a percent (one standard deviation), the fluctuation much less precisely. This is the usual order of things.

The same estimate governs an unsteady simulation. If an LES of a car wake has $\mathcal{T} = 0.1\ \text{s}$ and $u_{rms}/U = 0.2$, an accuracy of 1% at 95% confidence takes $0.2 \times (0.392/0.01)^2 = 307\ \text{s}$ of simulated time. This is why wake statistics from LES are often less converged than one would like.

## Two Points: How Large the Eddies Are

The correlation between two points separated by a distance $r$ gives the size of the eddies. In isotropic turbulence two functions are enough. For $f(r)$ the velocity component is parallel to the line between the points, for $g(r)$ it is perpendicular:

```math
f(r) = \frac{\langle u_1'(\mathbf{x})\,u_1'(\mathbf{x} + r\mathbf{e}_1) \rangle}{\langle u_1'^2 \rangle},
\qquad
g(r) = \frac{\langle u_2'(\mathbf{x})\,u_2'(\mathbf{x} + r\mathbf{e}_1) \rangle}{\langle u_2'^2 \rangle}
```

Together they fix the correlation between any two components for any separation vector $\mathbf{r}$, where $u'^2$ stands for the variance of a single component:

```math
\langle u_i'(\mathbf{x})\,u_j'(\mathbf{x} + \mathbf{r}) \rangle = u'^2\left[g\,\delta_{ij} + (f - g)
\frac{r_i r_j}{r^2}\right],
\qquad g = f + \frac{r}{2}\frac{df}{dr}
```

The second relation follows from incompressibility. The areas under the two curves are the **integral length scales** $`L_{11} = \int_0^\infty f\,dr`$ and $`L_{22} = \int_0^\infty g\,dr`$, and the relation implies $L_{22} = L_{11}/2$ (Exercise 4). $L_{11}$ is a good measure of the size of the energetic eddies.

Close to $r = 0$ the curves are parabolas, and their curvature defines another length, the **Taylor microscale** $\lambda_g$, through $g \approx 1 - r^2/\lambda_g^2$. It connects the variance to the dissipation rate $\varepsilon$, the rate at which viscosity turns turbulent energy into heat:

```math
\varepsilon = 15\,\nu \left\langle \left(\frac{\partial u_1'}{\partial x_1}\right)^2
\right\rangle = 15\,\nu\, \frac{u'^2}{\lambda_g^2}
```

The first form is how $\varepsilon$ is measured with a single wire. The microscale lies between the largest and the smallest eddies and is not the size of any of them. Its main use is the Reynolds number $R_\lambda = u'\lambda_g/\nu$, the standard label of homogeneous turbulence. It is related to the energy by $`R_\lambda = \sqrt{20\,Re_L/3}`$ with $Re_L = k^2/(\varepsilon\nu)$.

## From Time to Space: Frozen Turbulence

A probe measures in time, while theory speaks of lengths. G. I. Taylor proposed in 1938 that if the fluctuations are weak, the pattern of eddies is carried past the probe almost unchanged, as if frozen. A time lag $s$ then corresponds to a distance $r = Us$, and

```math
L_{11} \approx U\,\mathcal{T},
\qquad \kappa_1 = \frac{2\pi f}{U}
```

where $\kappa_1$ is the streamwise wavenumber (in rad/m) of a fluctuation of frequency $f$. In the example $L_{11} = 12 \times 0.008 = 0.096\ \text{m}$, so the energetic eddies are about ten centimetres long. A fluctuation at $1\ \text{kHz}$ has a wavelength of $U/f = 12\ \text{mm}$.

The hypothesis is good while $u_{rms}/U$ stays below roughly 10 to 20%. Here it is 7.5%. It fails in strongly turbulent jets and in recirculation zones, where there is hardly a mean flow to do the carrying, and it is doubtful very close to a wall, where eddies travel faster than the local mean velocity.

## The Spectrum

The autocorrelation says how the signal is connected in time. Its Fourier transform says how the variance is shared among frequencies. For $\omega \ge 0$ the **frequency spectrum** is

```math
E(\omega) = \frac{2}{\pi}\int_0^\infty R(s)\cos(\omega s)\, ds,
\qquad R(s) = \langle u'^2\rangle\rho(s) = \int_0^\infty E(\omega)\cos(\omega s)\, d\omega
```

This pair is the Wiener–Khinchin theorem. Setting $s = 0$ and $\omega = 0$ gives two facts that make spectra easy to read:

```math
\langle u'^2 \rangle = \int_0^\infty E(\omega)\, d\omega,
\qquad E(0) = \frac{2}{\pi}\langle u'^2 \rangle\,\mathcal{T}
```

The area under the spectrum is the variance, and its height at low frequency is set by the integral time scale. For the exponential autocorrelation the integral can be done by hand:

```math
E(\omega) = \frac{2\sigma^2\mathcal{T}/\pi}{1 + \omega^2\mathcal{T}^2}
```

This is the blue curve in the right panel of the first figure. It is flat up to about $\omega = 1/\mathcal{T} = 125\ \text{rad/s}$, or $20\ \text{Hz}$, and then falls like $\omega^{-2}$. The orange curve is an estimate from a $20\ \text{s}$ record: the record is cut into overlapping segments, and the spectra of the segments are averaged (Welch's method). Its upward bend at the right edge is aliasing. Fluctuations faster than half the sampling rate are not lost but folded back into the measured range, which is why a real signal has to be low-pass filtered before it is sampled.

The model signal is not turbulence, and the spectrum shows where it differs. Real turbulence falls like $\omega^{-5/3}$ (dashed), a little more slowly, over the range of eddies between the largest and the viscous ones, and then much faster.

The same can be done in space. For homogeneous turbulence the **energy spectrum function** $E(\kappa)$ gives the energy of eddies with wavenumber $\kappa$, whatever their direction:

```math
k = \int_0^\infty E(\kappa)\, d\kappa,
\qquad \varepsilon = 2\nu\int_0^\infty \kappa^2 E(\kappa)\, d\kappa
```

The factor $\kappa^2$ moves dissipation to small eddies while the energy stays with the large ones. A probe cannot measure $E(\kappa)$ directly. It sees the *one-dimensional* spectrum along its line, which in isotropic turbulence is

$$
E_{11}(\kappa_1) = \int_{\kappa_1}^\infty
\frac{E(\kappa)}{\kappa}\left(1 - \frac{\kappa_1^2}{\kappa^2}\right)d\kappa,
\qquad L_{11} = \frac{\pi E_{11}(0)}{2\langle u_1'^2\rangle}
$$

Small eddies that lie at an angle to the line look long to the probe. This is why $E_{11}$ stays flat toward $\kappa_1 = 0$, while $E(\kappa)$ itself goes to zero there.

## Related Scripts

- [Turbulent Flow: Reynolds Decomposition](../../../scripts/plots/turbulent_flow/): generates the synthetic signal of this note and compares its averages, autocorrelation and spectrum with the exact ones.
- [Time-Averaged Velocity Field](../../../scripts/plots/time_averaged_velocity_field/): the same averaging error for an average over space instead of time.
- [longitudinal_velocity_fluctuations_and_projections](../../../scripts/plots/longitudinal_velocity_fluctuations_and_projections/): scatter plots of two fluctuating velocity components, a sampled joint PDF, and their projection onto a direction.
- [Correlation Functions](../../../scripts/algorithms/correlation_functions/): plots linear, exponential, Matérn, cubic-spline and Gaussian correlation functions. The script is written for kriging, but the exponential and Gaussian shapes are also the standard model autocorrelations.
- [Mean Velocity Magnitude: Experiment vs CFD Comparison](../../../scripts/plots/mean_velocity_magnitude/): the layout of a validation plot, with synthetic data and the rms difference between two profiles.

## Exercises

**Exercise 1.** A random variable is uniformly distributed on $[-a, a]$. Compute its variance and flatness, and explain why the flatness is below 3.

<details>
<summary>Answer</summary>

The PDF is $f = 1/(2a)$, and the mean is zero. The variance is $`\int_{-a}^{a} V^2/(2a)\,dV = a^2/3`$ and the fourth moment $a^4/5$, so $F = (1/5)/(1/9) = 1.8$. A Gaussian has rare values far from the mean, which raise the fourth moment. The uniform distribution has none beyond $`a = 1.73\,\sigma`$.

</details>

**Exercise 2.** A probe in a flow with $U = 5\ \text{m/s}$, $u_{rms} = 1\ \text{m/s}$ and $\mathcal{T} = 20\ \text{ms}$ has recorded for $30\ \text{s}$. Give the 95% uncertainty of the mean. How long must the record be to halve it?

<details>
<summary>Answer</summary>

The record is worth $30/0.04 = 750$ independent samples. The uncertainty is $1.96 \times 1/\sqrt{750} = 0.072$ m/s, or 1.4% of $U$. The error falls like $1/\sqrt{T}$, so halving it takes four times as long, $120$ s.

</details>

**Exercise 3.** The spectrum of a signal levels off at $E(0) = 4.1\times10^{-3}\ \text{m}^2/\text{s}$ (that is, $\text{m}^2/\text{s}^2$ per rad/s), and its variance is $0.81\ \text{m}^2/\text{s}^2$. Find the integral time scale. If $U = 12\ \text{m/s}$, how large are the eddies?

<details>
<summary>Answer</summary>

$\mathcal{T} = \pi E(0)/(2\sigma^2) = \pi \times 4.1\times10^{-3}/1.62 = 8.0$ ms, and $L_{11} \approx U\mathcal{T} = 95$ mm. This is the hot-wire signal of the worked example, read from its spectrum instead of its autocorrelation.

</details>

**Exercise 4.** Starting from $g = f + \frac{r}{2}\frac{df}{dr}$, show that $L_{22} = L_{11}/2$. Assume that $r f(r) \to 0$ for $r \to \infty$.

<details>
<summary>Answer</summary>

Integrate from $0$ to $\infty$, the last term by parts:

```math
L_{22} = L_{11} + \frac{1}{2}\int_0^\infty r \frac{df}{dr}\, dr
= L_{11} + \frac12\Big(\big[r f\big]_0^\infty - \int_0^\infty f\, dr\Big) = L_{11} - \frac{L_{11}}{2}
```

For $f = e^{-r/L}$ the relation gives $g = (1 - r/2L)e^{-r/L}$, which is negative beyond $r = 2L$. Continuity demands it: fluid that goes up in one place has to come down in another.

</details>

## References

- S. B. Pope, *Turbulent Flows*, Cambridge University Press, 2000. Chapter 3 for random variables, chapter 6 for correlations and spectra.
- H. Tennekes, J. L. Lumley, *A First Course in Turbulence*, MIT Press, 1972. Chapters 6 to 8.
- P. A. Davidson, *Turbulence: An Introduction for Scientists and Engineers*, Oxford University Press, 2004.
- J. S. Bendat, A. G. Piersol, *Random Data: Analysis and Measurement Procedures*, 4th ed., Wiley, 2010.
