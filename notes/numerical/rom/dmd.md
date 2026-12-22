# Dynamic Mode Decomposition as a Reduced-Order Model

A row of pressure sensors behind a cylinder records a wavy signal. How fast does it oscillate, does it grow or decay, and what will it do in the next second? A Fourier transform answers the first question for a steady oscillation, but it assumes that nothing grows or decays. [POD](../pod/pod_intro.md) finds the strongest patterns and says nothing about time. [POD-Galerkin projection](pod_galerkin_projection.md) predicts, but it needs the equations and the solver.

Dynamic mode decomposition (DMD; Schmid 2010) asks for less and gets surprisingly far. It assumes that one linear rule carries each snapshot into the next, whatever the physics behind it, and finds the rule that fits the data best. The eigenvalues of the rule are the growth rates and frequencies, its eigenvectors are the patterns that belong to them. The same rule, applied again and again, is a forecast. This note treats DMD as such a fitted model: how to compute it, what it gets right for a real wake, and four ways in which it goes wrong. The connection to Koopman theory and further data-driven variants are in [Modeling Flow Dynamics](../../machine_learning/flow/flow_dynamics.md).

## Four Snapshots by Hand

Two sensors record four readings, 0.1 s apart:

```math
\mathbf{x}_0 = \begin{pmatrix} 8 \\ 0 \end{pmatrix}, \quad \mathbf{x}_1 = \begin{pmatrix} 0 \\ 4 \end{pmatrix}, \quad \mathbf{x}_2 = \begin{pmatrix} -2 \\ 0 \end{pmatrix}, \quad \mathbf{x}_3 = \begin{pmatrix} 0 \\ -1 \end{pmatrix}
```

We look for a matrix $A$ with $\mathbf{x}_{k+1} = A\mathbf{x}_k$. Put the first three readings into a matrix $X$ and their successors into $X'$. The best fit of $X' = AX$ in the sense of least squares is $A = X'X^T(XX^T)^{-1}$:

```math
X = \begin{pmatrix} 8 & 0 & -2 \\ 0 & 4 & 0 \end{pmatrix}, \quad X' = \begin{pmatrix} 0 & -2 & 0 \\ 4 & 0 & -1 \end{pmatrix}, \quad A = \begin{pmatrix} 0 & -8 \\ 34 & 0 \end{pmatrix}\begin{pmatrix} 1/68 & 0 \\ 0 & 1/16 \end{pmatrix} = \begin{pmatrix} 0 & -0.5 \\ 0.5 & 0 \end{pmatrix}
```

The eigenvalues are $\lambda = \pm 0.5\mathrm{i}$. A complex number has a length and an angle, and both mean something. The length 0.5 says that the amplitude halves from one reading to the next. The angle of 90° says that each reading is a quarter of a period after the last. In general, with the sampling interval $\Delta t$,

```math
\omega = \frac{\ln\lambda}{\Delta t} = g + 2\pi\mathrm{i}f, \qquad g = \frac{\ln\lvert \lambda \rvert}{\Delta t}, \qquad f = \frac{\arg\lambda}{2\pi\,\Delta t}
```

Here $g = \ln 0.5/0.1 = -6.9$ per second and $f = 1/0.4 = 2.5$ Hz. The next reading should be $A\mathbf{x}_3 = (0.5, 0)$.

A flow field has millions of entries instead of two, and $A$ would have $10^{12}$ or more. But the snapshots only explore a small space, and we know good coordinates for it.

## The Algorithm

Let $`\mathbf{x}_0, \dots, \mathbf{x}_{m-1} \in \mathbb{R}^n`$ be snapshots at equal intervals, with $X$ holding the first $m - 1$ and $X'$ the last $m - 1$.

1. Compute the SVD $X \approx U_r\Sigma_rV_r^{\mathsf{H}}$ and keep $r$ terms. The columns of $U_r$ are POD modes (without the mean removed).
2. Write the rule in these coordinates, $\tilde{A} = U_r^{\mathsf{H}}X'V_r\Sigma_r^{-1}$, a matrix of size $r \times r$.
3. Solve $\tilde{A}W = W\Lambda$ for the eigenvalues $\lambda_j$.
4. Form the modes $\Phi = X'V_r\Sigma_r^{-1}W$.
5. Fit amplitudes $\mathbf{b}$ to the first snapshot, $\Phi\mathbf{b} \approx \mathbf{x}_0$.

The snapshots, and the forecast beyond them, are then

```math
\mathbf{x}_k \approx \sum_{j=1}^{r}b_j\,\lambda_j^k\,\boldsymbol{\phi}_j
```

This version is called exact DMD (Tu et al. 2014). Schmid's original uses the modes $U_rW$, which agree when the successors lie in the space of the snapshots.

Step 2 shows what kind of model this is. In the coordinates $\tilde{\mathbf{x}} = U_r^{\mathsf{H}}\mathbf{x}$ the rule is $\tilde{\mathbf{x}}_{k+1} = \tilde{A}\tilde{\mathbf{x}}_k$, a reduced-order model with $r$ unknowns in the same coordinates a POD-Galerkin model would use. Galerkin projection computes its operator from the equations, DMD fits it to data. If the data really come from a linear system and fill the space, both give the same matrix.

|  | POD-Galerkin | DMD |
| --- | --- | --- |
| Operator | projected from the equations | fitted to snapshot pairs |
| Needs the solver | yes | no, measurements suffice |
| Form | as nonlinear as the equations | linear |
| Time step | free | fixed to $\Delta t$ |

## A Wake Before and After It Saturates

The [cylinder wake](../../../scripts/algorithms/cylinder_wake_modes/) at $Re = 100$ offers two very different records: a disturbance that grows on the unstable steady flow, and the periodic shedding it turns into.

![DMD eigenvalues of the shedding cycle, and a DMD forecast of the growing disturbance](../../../scripts/algorithms/cylinder_wake_modes/wake_dmd.png)

On the left are the eigenvalues from 98 snapshots of the periodic flow. All lie on the unit circle to four digits: nothing grows, nothing decays. The one at $\lambda = 1$ is the mean flow. The others have the frequencies 0.163, 0.327 and 0.490 $U/D$, the shedding frequency and its multiples. This is the general result for periodic data, and the reason why DMD works on a flow that is anything but linear: a periodic signal is a sum of harmonics, and each harmonic obeys a linear rule (Rowley et al. 2009).

On the right DMD is fitted to the early growth, from 40 to 65 time units. It finds a growth rate of 0.121 $U/D$ and a frequency of 0.115 $U/D$. These are properties of the steady flow, the leading eigenvalue that a stability analysis would compute, obtained here from data alone. Up to 65 the forecast is excellent. Then the real amplitude levels off at 1.85, and the forecast does not. At time 100 it predicts 32, seventeen times too much.

The failure is built in. A linear rule can grow, decay or oscillate. It cannot approach a limit cycle, since "stop when large enough" is not linear. The shedding frequency also differs from the one during growth by 40%, so neither fit is a model of the other stage. If the whole transition matters, use a nonlinear model such as the [three-mode model](pod_galerkin_projection.md#the-cylinder-wake).

## A Test with Known Answers

To see how accurate the eigenvalues are, the [DMD script](../../../scripts/algorithms/dynamic_mode_decomposition/) builds a signal from three wave packets with known rates, adds noise, and trains on the first 10 of 20 seconds.

![DMD of a noisy synthetic wave field: data, forecast, spectrum and error](../../../scripts/algorithms/dynamic_mode_decomposition/dynamic_mode_decomposition.png)

| Packet | True $\omega$ \[1/s\] | DMD |
| --- | --- | --- |
| steady | $0 + 2\mathrm{i}$ | $-0.0014 + 1.9992\mathrm{i}$ |
| decaying | $-0.15 + 5\mathrm{i}$ | $-0.2046 + 5.0048\mathrm{i}$ |
| growing | $0.05 + 8\mathrm{i}$ | $0.0403 + 7.9993\mathrm{i}$ |

The frequencies are right to 0.1%. The growth rates are all too low, by 0.001 to 0.05. In the training window the error of the reconstruction is 5.6%. At the end of the forecast it is 12.2%.

Which packet is responsible? The decaying one has the worst eigenvalue, but by then it carries only 2% of the signal and causes an error of 1.5%. The growing packet carries 69%, and its small deficit of 0.01 per second accounts for nearly all of the error, 11.9%. An error $\delta g$ in a growth rate multiplies the amplitude by $`e^{\delta g\,t}`$, here $e^{-0.0097 \times 10} = 0.91$ after ten seconds beyond the record. Judge a forecast by the modes that will be large at the end, not by the ones that are large now.

## Noise, Slow Sampling and the Mean

![Growth rate against noise level for three DMD variants, and reported frequency against sampling interval](../../../scripts/algorithms/dynamic_mode_decomposition/dmd_pitfalls.png)

### Noise makes everything look damped

The left panel repeats the test with more noise. The 8 rad/s packet grows at 0.05 per second. With a noise level of 0.05 exact DMD reports no growth at all, and with 0.1 it reports decay at 0.15. An unstable flow is diagnosed as stable.

The cause is the fit. Least squares assumes that $X$ is known exactly and all errors are in $X'$. Noise in $X$ makes the inputs look larger than the signal, so the best rule looks weaker than it is. For a pure oscillation with signal variance $\sigma_s^2$ and noise variance $\sigma_n^2$ in each component,

```math
\lvert \lambda \rvert \approx \frac{1}{1 + \sigma_n^2/\sigma_s^2}
```

More snapshots do not help, because the bias does not average out. What helps is to treat both sides alike. Forward–backward DMD (Dawson et al. 2016) also fits the rule that leads from each snapshot to the *previous* one, $A_b$. It is damped by the same noise. Combining the two as $(AA_b^{-1})^{1/2}$ cancels the damping. Total-least-squares DMD (Hemati et al. 2017) first cleans $X$ and $X'$ together. In the figure both give the right growth rate up to a noise level of 0.15. Optimized DMD (Askham and Kutz 2018) fits the exponentials to the entire record at once,

```math
\min_{\boldsymbol{\omega}, B}\left\lVert X^T - \Psi(\boldsymbol{\omega})B \right\rVert_F, \qquad \Psi_{kj} = e^{\omega_jt_k}
```

It is the least sensitive of all and accepts unequal intervals, at the cost of a nonlinear optimization that needs a good starting guess.

### Slow sampling gives a wrong frequency without warning

An angle is only known up to full turns. If the pattern moves by more than half a period between snapshots, DMD takes the shorter way around and reports a lower frequency, just as a wheel in a film seems to turn backward. The right panel shows it for the 8 rad/s packet. Up to $\Delta t = \pi/8 = 0.39$ s the answer is exact. Beyond that the frequency drops, reaching zero at 0.79 s, where the pattern makes one full turn per snapshot and appears frozen.

The fastest motion *in the data* must be resolved, not the fastest of interest, since fast motions fold down onto slow ones. Very small intervals have their own problem. All eigenvalues crowd near 1, and $g = \ln\lvert \lambda \rvert/\Delta t$ becomes a tiny number divided by another. Ten to thirty snapshots per period of the fastest relevant motion is a good compromise.

### Subtracting the mean can turn DMD into a Fourier transform

In POD the mean is always removed. In DMD this can destroy the result. After subtraction the snapshots add up to zero, so the last one is minus the sum of the others. If the snapshots are otherwise independent, this relation *is* the fitted rule, and its eigenvalues are the roots of unity: $\lvert \lambda \rvert = 1$ and frequencies $k/(m\Delta t)$, whatever the flow did (Chen, Tu and Rowley 2012; Exercise 3).

The script's data show when this happens. Take 12 noisy snapshots, subtract their mean and keep all modes: eleven eigenvalues, all of length 1, at multiples of $1/(12\Delta t)$. The same happens with 200 snapshots if all 199 modes are kept. With 200 snapshots and the rank cut to 6, the three packets are found nearly as before. The truncation breaks the relation. So the danger is real for short records and full rank, and it is easily avoided altogether: leave the mean in, where it appears as a mode with $\lambda = 1$, or subtract a steady solution of the equations.

## How Many Modes, and Which

The rank $r$ is the main choice. With too few modes a motion is missing. With too many, DMD explains the noise by strongly damped modes that mean nothing. Look for a gap in the singular values. For white noise of known strength $\sigma$ in a square $n \times n$ matrix, the optimal cut is at $`\frac{4}{\sqrt{3}}\sqrt{n}\,\sigma`$ (Gavish and Donoho 2014, who also treat other shapes and unknown noise). Then change $r$ by a few and keep only eigenvalues that do not move. A real oscillation needs two modes, a conjugate pair. A single sensor records only one number per instant, so its history must be stacked, several delayed copies in one column, before DMD can see an oscillation.

DMD modes are not perpendicular and not sorted. A mode with a large amplitude $b_j$ may be gone after three snapshots, and two nearly parallel modes may have huge amplitudes that cancel. Rank them by their contribution over the record, for instance $`\sum_k\lvert b_j\lambda_j^k \rvert\,\lVert \boldsymbol{\phi}_j \rVert`$. Fitting $\mathbf{b}$ to all snapshots instead of the first makes the amplitudes less sensitive to noise. Adding a penalty $\gamma\sum_j\lvert b_j \rvert$ switches off the modes that contribute little (Jovanović, Schmid and Nichols 2014).

If the flow is forced by a known input $`\boldsymbol{\upsilon}_k`$, such as a jet, include it in the fit, $`\mathbf{x}_{k+1} \approx A\mathbf{x}_k + B\boldsymbol{\upsilon}_k`$ (Proctor, Brunton and Kutz 2016). Otherwise the response to the jet is mistaken for the flow's own dynamics.

## DMD, POD and Spectral POD

|  | POD | DMD | Spectral POD |
| --- | --- | --- | --- |
| Question | which patterns hold the energy? | which patterns have one frequency and one growth rate? | which patterns hold the energy at each frequency? |
| Modes | perpendicular, sorted | neither | perpendicular and sorted at each frequency |
| Growth rates | no | yes | no |
| Suited to | compression, Galerkin bases | instabilities, periodic flow, short forecasts | stationary turbulence |

A turbulent flow has no small set of exact frequencies. DMD applied to it returns eigenvalues that change from one record to the next. Spectral POD (SPOD; Towne, Schmidt and Colonius 2018) averages instead. Cut the record into $N_b$ overlapping blocks of $N_f$ snapshots, multiply each by a window, take its Fourier transform in time, and at each frequency perform a POD over the $N_b$ transforms. With $\hat{Q}_l$ holding these transforms as columns and $W$ the cell weights,

```math
\frac{1}{N_b}\hat{Q}_l^{\mathsf{H}}W\hat{Q}_l\,\Theta_l = \Theta_l\Lambda_l, \qquad \Psi_l = \frac{1}{\sqrt{N_b}}\hat{Q}_l\Theta_l\Lambda_l^{-1/2}
```

This is the [method of snapshots](../pod/snapshot_pod.md) with Fourier coefficients in place of snapshots. A leading eigenvalue far above the second at some frequency points to one organized mechanism there, such as the wave packets of a jet. The price is a long record: longer blocks give finer frequencies, more blocks give better averages, and the product is limited by the data (Exercise 5).

## Related Scripts

- [Dynamic Mode Decomposition (DMD)](../../../scripts/algorithms/dynamic_mode_decomposition/): applies exact dynamic mode decomposition to a noisy synthetic 1D wave field built from three wave packets whose frequencies and growth rates are known, checks how well DMD recovers them, and shows how noise and slow sampling mislead it.
- [Cylinder Wake Modes](../../../scripts/algorithms/cylinder_wake_modes/): computes vortex shedding behind a cylinder at $Re = 100$ from the Navier–Stokes equations and analyses it with POD, DMD and a three-mode mean-field model.
- [POD-Galerkin Reduced-Order Model of the Burgers Equation](../../../scripts/algorithms/pod_galerkin_burgers/): builds a POD-Galerkin reduced-order model (ROM) of the 1D viscous Burgers equation from snapshots of a 2000-point finite-difference solution, precomputes the reduced constant, linear and quadratic operators offline, and compares ROMs of 1 to 30 modes with the full-order model (FOM) inside the training window, in a later time window and at a new viscosity.
- [Kolmogorov n-Width of Diffusing and Translating Solutions](../../../scripts/plots/rom_n_width_decay/): compares how fast linear subspaces can approximate three parametrized solution families, a diffusing pulse, a translating pulse and a translating step, by plotting the singular values of their snapshot matrices and the worst-case error of projecting the samples onto the best $N$-dimensional subspace.

## Exercises

**Exercise 1.** A DMD eigenvalue computed from snapshots taken every $\Delta t = 0.01$ s is $`\lambda = 0.98\,e^{0.3\mathrm{i}}`$. Find the growth rate, the frequency in Hz and the time in which the mode amplitude halves.

<details>
<summary>Answer</summary>

$g = \ln(0.98)/0.01 = -2.02$ s $`^{-1}`$ and $f = 0.3/(2\pi \times 0.01) = 4.77$ Hz. The amplitude halves after $\ln 2/2.02 = 0.343$ s, about 1.6 periods.

</details>

**Exercise 2.** A flow contains an oscillation at 70 Hz and is sampled every $\Delta t = 0.01$ s. At what frequency does DMD report it, and what sampling interval would be needed to identify it correctly?

<details>
<summary>Answer</summary>

$\arg\lambda = 2\pi \times 70 \times 0.01 = 1.4\pi$, which is equivalent to $-0.6\pi$. The conjugate pair therefore appears at $0.6\pi/(2\pi \times 0.01) = 30$ Hz: the 70 Hz oscillation is aliased to $100 - 70 = 30$ Hz, below the Nyquist limit of 50 Hz. To resolve it, $\Delta t < 1/140$ s is required, and in practice $\Delta t \le 1/700$ s (ten samples per period).

</details>

**Exercise 3.** Take $m = 3$ mean-subtracted snapshots $\mathbf{x}_0, \mathbf{x}_1, \mathbf{x}_2$ of any signal, so that $\mathbf{x}_0 + \mathbf{x}_1 + \mathbf{x}_2 = \mathbf{0}$, with $\mathbf{x}_0$ and $\mathbf{x}_1$ linearly independent. In the companion-matrix formulation of DMD, the last snapshot is written as $\mathbf{x}_2 = c_0\mathbf{x}_0 + c_1\mathbf{x}_1$, and the DMD eigenvalues are the roots of $z^2 - c_1z - c_0$. Find them and interpret the result.

<details>
<summary>Answer</summary>

Mean subtraction gives $\mathbf{x}_2 = -\mathbf{x}_0 - \mathbf{x}_1$, so $c_0 = c_1 = -1$ and the polynomial is $z^2 + z + 1$, with roots $z = e^{\pm 2\pi\mathrm{i}/3}$. These are on the unit circle at the frequency $1/(3\Delta t)$, whatever the data were, a decaying transient or a growing instability. With $m$ snapshots the same argument gives the $m$-th roots of unity other than 1, the frequencies of the discrete Fourier transform, which is the result of Chen, Tu and Rowley (2012).

</details>

**Exercise 4.** A neutral oscillation $\mathbf{x}_k = (\cos(0.3k), \sin(0.3k))$ is sampled at $\Delta t = 0.01$ s with independent Gaussian noise of standard deviation $\sigma_n = 0.1$ on each component. Estimate the modulus of the DMD eigenvalues for a long record, and the spurious growth rate. How would total-least-squares DMD change the result?

<details>
<summary>Answer</summary>

For a long record, $`X'X^{\mathsf{H}}/m \to R\,C`$ and $XX^{\mathsf{H}}/m \to C + \sigma_n^2I$, where $R$ is the rotation by 0.3 rad and $C = \frac{1}{2}I$ the signal covariance. The fitted operator tends to $`R\,C(C + \sigma_n^2I)^{-1} = R/(1 + 2\sigma_n^2)`$, so $\lvert\lambda\rvert \approx 1/1.02 = 0.9804$ and the growth rate is $\ln(0.9804)/0.01 = -1.98$ s $`^{-1}`$, although the oscillation is neutral. A simulation with $2 \times 10^4$ snapshots gives $\lvert\lambda\rvert = 0.9804$. Total-least-squares DMD, which first projects $X$ and $X'$ onto the two leading right singular vectors of $[X;\ X']$, gives $\lvert\lambda\rvert = 1.00000$ for the same data.

</details>

**Exercise 5.** An SPOD analysis uses $10^4$ snapshots sampled at 2 kHz, blocks of $N_f = 256$ snapshots and 50% overlap. How many blocks are there, what are the frequency resolution and the highest resolved frequency, and what changes if the block length is doubled?

<details>
<summary>Answer</summary>

With an overlap of 128 snapshots, $N_b = \lfloor (10^4 - 256)/128 \rfloor + 1 = 77$ blocks. The frequency resolution is $2000/256 = 7.81$ Hz and the Nyquist frequency 1000 Hz. Doubling the block length to 512 halves the resolution to 3.91 Hz but leaves only $\lfloor (10^4 - 512)/256 \rfloor + 1 = 38$ blocks, so the eigenvalue estimates at each frequency are averaged over half as many realizations and converge more slowly.

</details>

## References

- P. J. Schmid, "Dynamic mode decomposition of numerical and experimental data", *Journal of Fluid Mechanics* 656, 5–28, 2010.
- J. H. Tu, C. W. Rowley, D. M. Luchtenburg, S. L. Brunton and J. N. Kutz, "On dynamic mode decomposition: theory and applications", *Journal of Computational Dynamics* 1(2), 391–421, 2014.
- C. W. Rowley, I. Mezić, S. Bagheri, P. Schlatter and D. S. Henningson, "Spectral analysis of nonlinear flows", *Journal of Fluid Mechanics* 641, 115–127, 2009.
- K. K. Chen, J. H. Tu and C. W. Rowley, "Variants of dynamic mode decomposition: boundary condition, Koopman, and Fourier analyses", *Journal of Nonlinear Science* 22(6), 887–915, 2012.
- M. R. Jovanović, P. J. Schmid and J. W. Nichols, "Sparsity-promoting dynamic mode decomposition", *Physics of Fluids* 26(2), 024103, 2014.
- T. Askham and J. N. Kutz, "Variable projection methods for an optimized dynamic mode decomposition", *SIAM Journal on Applied Dynamical Systems* 17(1), 380–416, 2018.
- J. L. Proctor, S. L. Brunton and J. N. Kutz, "Dynamic mode decomposition with control", *SIAM Journal on Applied Dynamical Systems* 15(1), 142–161, 2016.
- S. T. M. Dawson, M. S. Hemati, M. O. Williams and C. W. Rowley, "Characterizing and correcting for the effect of sensor noise in the dynamic mode decomposition", *Experiments in Fluids* 57(3), 42, 2016.
- M. S. Hemati, C. W. Rowley, E. A. Deem and L. N. Cattafesta, "De-biasing the dynamic mode decomposition for applied Koopman spectral analysis of noisy datasets", *Theoretical and Computational Fluid Dynamics* 31(4), 349–368, 2017.
- A. Towne, O. T. Schmidt and T. Colonius, "Spectral proper orthogonal decomposition and its relationship to dynamic mode decomposition and resolvent analysis", *Journal of Fluid Mechanics* 847, 821–867, 2018.
- M. Gavish and D. L. Donoho, "The optimal hard threshold for singular values is $`4/\sqrt{3}`$", *IEEE Transactions on Information Theory* 60(8), 5040–5053, 2014.
