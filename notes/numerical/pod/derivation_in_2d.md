# Two-Point POD: A Worked Example

Two velocity probes stand side by side in a turbulent flow. Their signals look alike but are not equal. Some of what they record is a large eddy that sweeps over both, and some of it is small-scale turbulence that only one of them feels. Can the two be separated, using nothing but the signals?

With two probes, every instant is a point in a plane: the reading of probe $a$ on one axis and the reading of probe $b$ on the other. A long record is a cloud of points, and proper orthogonal decomposition (POD) finds the axes of that cloud. This note does the whole calculation in the plane, where each step can be drawn. Nothing changes later except the number of dimensions: a field with a million values is a point in a space of a million dimensions, and [POD for N Points](derivation_in_n_dim.md) finds the axes of the cloud there.

The problem follows the tutorial of Weiss (2019). The data are synthetic, so that the right answer is known in advance.

## The Signals and Their Cloud

Both probes see a shared large-scale motion $s(t)$, and each has a local motion $\ell(t)$ of its own:

```math
u'_a(t) = s(t) + \ell_a(t), \qquad u'_b(t) = s(t) + \ell_b(t)
```

The three parts are independent random signals. The shared one has the variance $\sigma_s^2 = 2.8$ m²/s² and varies slowly, over about 10 ms. The local ones have $\sigma_\ell^2 = 2.2$ m²/s² and vary over 2 ms. The scripts draw $`M = 10\,000`$ samples at 1 kHz. Primes denote fluctuations: the mean of each signal has been subtracted, which with real data is always the first step.

![Time traces of the two probe signals](../../../scripts/plots/longitudinal_velocity_fluctuations_and_projections/velocity_fluctuations_time_series.png)

The traces rise and fall together on the slow scale and part company on the fast one. The samples are stored in a matrix with one row per probe and one column per instant:

```math
\mathbf{U} = \begin{pmatrix} u'_a(t_1) & u'_a(t_2) & \cdots & u'_a(t_M) \\ u'_b(t_1) & u'_b(t_2) & \cdots & u'_b(t_M) \end{pmatrix} \in \mathbb{R}^{2 \times M}
```

## Variance in Any Direction

A direction in the plane is a pattern of motion. The unit vector $(1, 0)$ means "only probe $a$ moves", $(1, 1)/\sqrt{2}$ means "both move together", and $(1, -1)/\sqrt{2}$ means "they move in opposition". To find how much of a pattern $\boldsymbol{\phi}$ the data contain, project every sample onto it, $a_j = \boldsymbol{\phi}^T\mathbf{u}'_j$, and take the variance of the results:

```math
\mathrm{var}_{\boldsymbol{\phi}} = \frac{1}{M-1}\sum_{j=1}^{M} a_j^2 = \boldsymbol{\phi}^T\left(\frac{1}{M-1}\mathbf{U}\mathbf{U}^T\right)\boldsymbol{\phi} = \boldsymbol{\phi}^T\mathbf{C}\,\boldsymbol{\phi}
```

The ten thousand samples have collapsed into the $2 \times 2$ covariance matrix $\mathbf{C}$. Its diagonal holds the variances of the two probes, and its off-diagonal entry tells how strongly they move together. For the signal model we can write it down exactly. Each variance is $\sigma_s^2 + \sigma_\ell^2 = 5.0$, and only the shared motion contributes to the covariance, $\sigma_s^2 = 2.8$. The record gives

```math
\mathbf{C} = \begin{pmatrix} 5.074 & 2.991 \\ 2.991 & 5.195 \end{pmatrix}\ \text{m}^2/\text{s}^2
```

The small differences are sampling error. The slow motion changes only every 10 ms, so ten seconds of data hold far fewer than ten thousand independent samples of it. The correlation coefficient is $2.991/\sqrt{5.074 \times 5.195} = 0.583$, clearly not zero, and the fluctuation energy of this velocity component, summed over the probes, is $\frac{1}{2}(5.074 + 5.195) = 5.134$ m²/s².

Try the direction $\boldsymbol{\phi} = (2, 1)/\sqrt{5}$. The formula gives

```math
\frac{4 \times 5.074 + 2 \times 2 \times 2.991 + 5.195}{5} = \frac{37.455}{5} = 7.49\ \text{m}^2/\text{s}^2
```

which is already more than either probe has alone.

![Samples projected on a trial direction](../../../scripts/plots/longitudinal_velocity_fluctuations_and_projections/velocity_fluctuations_projection.png)

The orange points are the samples moved onto the trial line, and 7.49 measures how widely they are spread. Imagine turning the line: the spread changes, and somewhere it is largest.

## The Direction of Largest Variance

We maximize $\boldsymbol{\phi}^T\mathbf{C}\boldsymbol{\phi}$ while keeping $\boldsymbol{\phi}$ at unit length, since otherwise a longer arrow would always win. The constraint enters with a Lagrange multiplier $\lambda$, and setting the gradient of $\boldsymbol{\phi}^T\mathbf{C}\boldsymbol{\phi} - \lambda(\boldsymbol{\phi}^T\boldsymbol{\phi} - 1)$ to zero gives

```math
\mathbf{C}\,\boldsymbol{\phi} = \lambda\,\boldsymbol{\phi}
```

The best direction is an eigenvector of the covariance matrix. Multiplying from the left by $\boldsymbol{\phi}^T$ gives $\boldsymbol{\phi}^T\mathbf{C}\boldsymbol{\phi} = \lambda$, so the eigenvalue is the variance along it. A symmetric $2 \times 2$ matrix has two such directions, at right angles. One carries the largest variance and the other the smallest.

For two dimensions the solution has a closed form, with $\theta$ the angle of the first mode to the $u'_a$ axis:

```math
\lambda_{1,2} = \frac{c_{11} + c_{22}}{2} \pm \sqrt{\left(\frac{c_{11} - c_{22}}{2}\right)^2 + c_{12}^2}, \qquad \tan 2\theta = \frac{2c_{12}}{c_{11} - c_{22}}
```

Exercise 2 evaluates these step by step. The result is

```math
\lambda_1 = 8.126\ \text{m}^2/\text{s}^2,\ \ \boldsymbol{\phi}_1 = (0.700, 0.714), \qquad \lambda_2 = 2.143\ \text{m}^2/\text{s}^2,\ \ \boldsymbol{\phi}_2 = (0.714, -0.700), \qquad \theta = 45.6^\circ
```

![Samples projected on the two POD modes](../../../scripts/plots/eigenvector_projection/eigenvector_projection_projections.png)

The arrows are the two modes, drawn with the length $2\sqrt{\lambda}$, and the colored points are the samples projected on them. The long axis is close to "both together", the short one to "in opposition".

## What the Modes Mean

Because we built the signals, we can check whether POD found the physics. For the exact covariance matrix the modes are $(1, 1)/\sqrt{2}$ and $(1, -1)/\sqrt{2}$, and the projections are

```math
a_1 = \frac{u'_a + u'_b}{\sqrt{2}} = \sqrt{2}\,s + \frac{\ell_a + \ell_b}{\sqrt{2}}, \qquad a_2 = \frac{u'_a - u'_b}{\sqrt{2}} = \frac{\ell_a - \ell_b}{\sqrt{2}}
```

with the variances $2\sigma_s^2 + \sigma_\ell^2 = 7.8$ and $\sigma_\ell^2 = 2.2$ m²/s². The large eddy has gone entirely into the first mode, since the difference of the two signals cancels it. The separation is not perfect: half of the local turbulence sits in the first mode as well. POD sorts by correlation, and two probes give only two bins.

The eigenvalues also split the energy. Turning the axes does not change the size of the cloud, so $\lambda_1 + \lambda_2 = c_{11} + c_{22} = 10.269$ m²/s², and the first mode holds $`8.126/10.269 = 79.1\%`$ and the second $`20.9\%`$. In the original axes the split is 49 to 51 and tells us nothing. In the new axes the two amplitudes are also uncorrelated, because with $\boldsymbol{\Phi} = (\boldsymbol{\phi}_1\ \boldsymbol{\phi}_2)$ and $\mathbf{A} = \boldsymbol{\Phi}^T\mathbf{U}$,

```math
\frac{1}{M-1}\mathbf{A}\mathbf{A}^T = \boldsymbol{\Phi}^T\mathbf{C}\,\boldsymbol{\Phi} = \begin{pmatrix} \lambda_1 & 0 \\ 0 & \lambda_2 \end{pmatrix}
```

## Putting the Signals Back Together

Since $\boldsymbol{\Phi}$ only turns the axes, $\boldsymbol{\Phi}\boldsymbol{\Phi}^T = \mathbf{I}$ and nothing has been lost:

```math
\mathbf{U} = \boldsymbol{\Phi}\mathbf{A} = \boldsymbol{\phi}_1\mathbf{a}_1^T + \boldsymbol{\phi}_2\mathbf{a}_2^T
```

Each term is a complete two-probe record of its own: a fixed pattern times one time signal. Dropping the second term leaves the squared error $`\lVert \mathbf{a}_2 \rVert^2 = (M-1)\lambda_2`$, the smallest that any single pattern can achieve.

The split is easiest to see without randomness. In the next figure probe $a$ records $\sin(2\pi ft) + 0.5\sin(4\pi ft)$ and probe $b$ records $\sin(2\pi ft) - 0.5\sin(4\pi ft)$, with $f = 10$ Hz and a little noise ([POD Modes of a Two-Point Velocity Signal](../../../scripts/plots/pod_modes_2d/)).

![Contributions of modes 1 and 2 at the two probes](../../../scripts/plots/pod_modes_2d/pod_modes_2d.png)

Look at the two gray signals: neither is a plain sine wave, and they differ from each other. Mode 1 pulls out the 10 Hz wave that is the same at both probes, with 79.9% of the energy. Mode 2 is the 20 Hz wave, and its sign flips between the panels. The hand calculation agrees. Without noise the covariance matrix has $0.5 + 0.125 = 0.625$ on the diagonal and $0.5 - 0.125 = 0.375$ off it, so the eigenvalues are $1.0$ and $0.25$ m²/s², a split of 80 to 20.

## When the Axes Lie

POD believes the numbers it is given. Suppose probe $b$ has a wrong calibration and reads three times too high. The flow is the same, but the cloud is stretched.

![Variance against direction for calibrated probes and with a gain error at probe b](../../../scripts/plots/eigenvector_projection/eigenvector_projection_variance.png)

Each curve shows the variance along every direction; the modes sit at its top and its bottom. With calibrated probes the maximum is at 45.6°. With the gain error it moves to 78.4°, almost along the axis of probe $b$, and "mode 1" claims 93.8% of the energy. It looks like an excellent low-order description. It says only that probe $b$ has the larger numbers.

The same happens whenever quantities of different size or unit share one matrix: a velocity in m/s beside a pressure in pascals, or a mesh with small cells in one place and large ones in another. The remedy is to decide what the total should measure before computing any mode ([weighted inner products](derivation_in_n_dim.md#cells-of-different-size)).

A second limit is built into the method. The axes describe a cloud completely only if it is an ellipse, as for signals with a joint normal distribution. If the samples lie on a circle, as they do for a travelling wave, the two eigenvalues are equal and any pair of perpendicular axes is as good as another. The amplitudes are then uncorrelated but far from independent, since one fixes the other up to its sign.

## Related Scripts

- [Longitudinal Velocity Fluctuations and Projections](../../../scripts/plots/longitudinal_velocity_fluctuations_and_projections/): plots synthetic two-point velocity fluctuations as time traces, as a scatter cloud, and projected onto a unit vector, which are the first steps of the two-point POD example.
- [Eigenvector Projection of Velocity Fluctuations](../../../scripts/plots/eigenvector_projection/): finds the principal directions of correlated 2D velocity fluctuations from the eigenvectors of their covariance matrix, projects the data onto them, and shows how a calibration error turns them.
- [POD Modes of a Two-Point Velocity Signal](../../../scripts/plots/pod_modes_2d/): applies Proper Orthogonal Decomposition to velocity signals measured at two points, a and b, and plots how much each of the two POD modes contributes to each signal.

## Exercises

**Exercise 1.** Using the sample covariance matrix of this note, compute the variance of the data along $(1, 1)/\sqrt{2}$ and along $(1, -1)/\sqrt{2}$, and compare with the eigenvalues.

<details>
<summary>Answer</summary>

With $\mathrm{var}_{\boldsymbol{\phi}} = \boldsymbol{\phi}^T\mathbf{C}\boldsymbol{\phi}$:

- $(1, 1)/\sqrt{2}$: $(5.074 + 2 \times 2.991 + 5.195)/2 = 8.1255$ m²/s².
- $(1, -1)/\sqrt{2}$: $(5.074 - 2 \times 2.991 + 5.195)/2 = 2.1435$ m²/s².

These are within 0.001 of $\lambda_1 = 8.1261$ and $\lambda_2 = 2.1429$: the principal axes are only $0.6^\circ$ from $\pm 45^\circ$, and a small rotation from the maximum changes the variance only to second order. The two values sum to the trace, $10.269$ m²/s².

</details>

**Exercise 2.** Evaluate the closed-form eigenvalues and the angle $\theta$ for the sample covariance matrix, and the energy fractions.

<details>
<summary>Answer</summary>

The mean of the diagonal is $5.1345$, half the difference is $(5.074 - 5.195)/2 = -0.0605$, and $\sqrt{0.0605^2 + 2.991^2} = 2.9916$. So $\lambda_1 = 8.1261$ and $\lambda_2 = 2.1429$ m²/s².

Since $c_{11} - c_{22} < 0$ and $c_{12} > 0$, $2\theta$ lies in the second quadrant: $2\theta = \mathrm{atan2}(5.982, -0.121) = 91.16^\circ$, so $\theta = 45.58^\circ$ and $\boldsymbol{\phi}_1 = (\cos\theta, \sin\theta) = (0.700, 0.714)$, $\boldsymbol{\phi}_2 = (0.714, -0.700)$ up to sign. The energy fractions are $`8.1261/10.269 = 79.1\%`$ and $`20.9\%`$.

</details>

**Exercise 3.** Take $M = 4$ mean-subtracted samples, $u'_a = (1, 2, -1, -2)$ and $u'_b = (2, 1, -2, -1)$. Compute $\mathbf{C}$, its eigenpairs, the coefficients $\mathbf{A} = \boldsymbol{\Phi}^T\mathbf{U}$, the check $\mathbf{A}\mathbf{A}^T/(M-1) = \boldsymbol{\Lambda}$, the one-mode approximation $\tilde{\mathbf{U}}^1$ and its squared error.

<details>
<summary>Answer</summary>

$`\mathbf{U}\mathbf{U}^T = \begin{pmatrix} 10 & 8 \\ 8 & 10 \end{pmatrix}`$, so $`\mathbf{C} = \frac{1}{3}\begin{pmatrix} 10 & 8 \\ 8 & 10 \end{pmatrix}`$, with $\lambda_1 = 18/3 = 6$, $\lambda_2 = 2/3$, $\boldsymbol{\phi}_1 = (1, 1)/\sqrt{2}$ and $\boldsymbol{\phi}_2 = (1, -1)/\sqrt{2}$.

The rows of $\mathbf{A}$ are $\mathbf{a}_1^T = (3, 3, -3, -3)/\sqrt{2}$ and $\mathbf{a}_2^T = (-1, 1, 1, -1)/\sqrt{2}$. Then $\mathbf{a}_1^T\mathbf{a}_1/3 = (36/2)/3 = 6$, $\mathbf{a}_2^T\mathbf{a}_2/3 = 2/3$ and $\mathbf{a}_1^T\mathbf{a}_2 = 0$, so $\mathbf{A}\mathbf{A}^T/3 = \mathrm{diag}(6, 2/3)$. Mode 1 holds $`6/(20/3) = 90\%`$ of the energy.

$`\tilde{\mathbf{U}}^1 = \boldsymbol{\phi}_1\mathbf{a}_1^T`$ has both rows equal to $(1.5, 1.5, -1.5, -1.5)$. The residual has eight entries of magnitude $0.5$, so $`\lVert \mathbf{U} - \tilde{\mathbf{U}}^1 \rVert_F^2 = 8 \times 0.25 = 2 = (M-1)\lambda_2`$.

</details>

**Exercise 4.** Prove that for a symmetric $\mathbf{C}$ with eigenvalues $\lambda_1 \ge \lambda_2$ the variance $\boldsymbol{\phi}^T\mathbf{C}\boldsymbol{\phi}$ of every unit vector lies between $\lambda_2$ and $\lambda_1$, with the extremes at the eigenvectors.

<details>
<summary>Answer</summary>

Expand $\boldsymbol{\phi} = \alpha_1\boldsymbol{\phi}_1 + \alpha_2\boldsymbol{\phi}_2$ in the orthonormal eigenbasis, with $\alpha_1^2 + \alpha_2^2 = 1$. Then

```math
\boldsymbol{\phi}^T\mathbf{C}\boldsymbol{\phi} = \lambda_1\alpha_1^2 + \lambda_2\alpha_2^2 = \lambda_2 + (\lambda_1 - \lambda_2)\alpha_1^2
```

which increases with $\alpha_1^2 \in [0, 1]$, from $\lambda_2$ at $\boldsymbol{\phi} = \pm\boldsymbol{\phi}_2$ to $\lambda_1$ at $\boldsymbol{\phi} = \pm\boldsymbol{\phi}_1$. For the trial direction $(2, 1)/\sqrt{5}$ and the exact covariance of the model, $\alpha_1^2 = (2 + 1)^2/10 = 0.9$, so the variance is $2.2 + 5.6 \times 0.9 = 7.24$ m²/s², between $2.2$ and $7.8$.

</details>

## References

- J. Weiss, "A tutorial on the proper orthogonal decomposition", AIAA Paper 2019-3333, *AIAA Aviation 2019 Forum*, Dallas, 2019.
- G. Berkooz, P. Holmes and J. L. Lumley, "The proper orthogonal decomposition in the analysis of turbulent flows", *Annual Review of Fluid Mechanics* 25, 1993, pp. 539–575.
- P. Holmes, J. L. Lumley, G. Berkooz and C. W. Rowley, *Turbulence, Coherent Structures, Dynamical Systems and Symmetry*, 2nd ed., Cambridge University Press, 2012.
- I. T. Jolliffe, *Principal Component Analysis*, 2nd ed., Springer, 2002.
- S. B. Pope, *Turbulent Flows*, Cambridge University Press, 2000.
