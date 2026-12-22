# Reynolds Decomposition

Hold a fast velocity probe in the wake of a car, and the reading never settles. It jumps around some typical level, and if the run is repeated the jumps come at different moments. The flow obeys the [Navier–Stokes equations](../governing_equations/navier_stokes.md) all the while, but the details depend so sensitively on the starting state that nobody can predict them, and hardly anybody needs them. An engineer wants the mean drag, the mean heat flux, the mean pressure drop.

In 1895 Osborne Reynolds proposed to split every quantity into a mean and a fluctuation and to average the equations. The idea looks almost too simple to be useful. Its surprise is that the fluctuations do not disappear: they average to zero, but their products do not, and those products act on the mean flow like an additional stress. This note explains the split, says what "mean" can mean, and shows where that stress comes from.

## Splitting a Signal

Write the velocity component $u_i$ (with $i = 1, 2, 3$ for the three directions) and the pressure $p$ as

$$
u_i = U_i + u_i',
\qquad p = P + p'
$$

The capital letter is the mean, also written with an overbar, $U_i = \overline{u_i}$. The prime marks the fluctuation, which is whatever is left. For the three components we also write $u, v, w$, with means $U, V, W$.

![A synthetic velocity signal, its fluctuation, the square of the fluctuation, and the pairs of streamwise and wall-normal fluctuations](../../../scripts/plots/turbulent_flow/turbulence_plots.png)

This signal is synthetic: it was generated with a prescribed mean of $12\ \text{m/s}$, an rms fluctuation of $0.9\ \text{m/s}$ and a known memory time, so that the results can be checked. The first panel shows $u$ and its average, the second the fluctuation. The fluctuation has a mean of zero, by construction, but its square in the third panel never goes below zero, so the mean of the square is positive. Everything in this note grows from that contrast. The fourth panel belongs to a later section.

The average of this record is $12.23\ \text{m/s}$, not $12$. A record of $0.4\ \text{s}$ is too short, and [Turbulence Statistics](./statistics.md) shows how long it ought to be.

## What Is a Mean?

Three kinds of average are in use, and it matters which one is meant.

The most general is the **ensemble average**. Imagine the experiment repeated $N$ times under the same nominal conditions, and average over the repetitions at a fixed point and a fixed time:

$$
\overline{u_i}(\mathbf{x},t) = \lim_{N \to \infty} \frac{1}{N}\sum_{n=1}^{N}
u_i^{(n)}(\mathbf{x},t)
$$

This mean may still vary in time. It makes sense for a starting jet or an engine cycle.

If the statistics do not change in time, the flow is called *statistically stationary*, and one long record is enough. This is the **time average**, the one used in most experiments:

```math
\overline{u_i}(\mathbf{x}) = \lim_{T \to \infty} \frac{1}{T}\int_{t_0}^{t_0+T}
u_i(\mathbf{x},t)\, dt
```

If the statistics do not change along some direction, the flow is *homogeneous* in that direction, and one may take a **spatial average** along it. Fully developed flow between two plates is homogeneous both along the stream and across the span, and simulations of it average over both directions and over time.

![A synthetic velocity snapshot, its fluctuation about the average over x, and the averaged profile compared with the true mean](../../../scripts/plots/time_averaged_velocity_field/time_averaged_velocity_field.png)

The figure takes a single synthetic snapshot and averages each row. One column of the snapshot (thin gray line) wanders widely. The row averages (orange) lie close to the profile that was put in (dashed). They do not match it exactly, because the field is only $150\ \text{mm}$ long and its eddies are about $4\ \text{mm}$ in size. With an rms fluctuation of $1\ \text{m/s}$, the expected error is $\sqrt{2 \times 4/150} = 0.23\ \text{m/s}$.

Using one long record or one large field in place of many experiments is known as the **ergodic hypothesis**. It is the practical basis of nearly all turbulence data.

Flows with a strong regular beat, such as vortex shedding behind a cylinder, need one more idea. Averaging at a fixed phase of the cycle gives a **triple decomposition** into a mean, a periodic part $\hat{u}$ and a random part, $u = U + \hat{u} + u'$. An unsteady RANS calculation aims at $U + \hat{u}$, and it is meaningful only when the beat is much slower than the turbulence.

## The Rules of Averaging

Let $f = F + f'$ and $g = G + g'$. An ensemble average has these properties:

1. It is linear: $\overline{f + g} = F + G$ and $\overline{af} = aF$ for a constant $a$.
2. Averaging a mean changes nothing: $\overline{F} = F$, hence $\overline{f'} = 0$.
3. A mean can be taken out of the average: $`\overline{F g'} = F\,\overline{g'} = 0`$.
4. It commutes with differentiation in space and time: $\overline{\partial f/\partial x} = \partial F/\partial x$.

Now average a product. Two of the four terms vanish by rule 3:

$$
\overline{fg} = \overline{(F + f')(G + g')} = FG + \overline{F g'} + \overline{f' G} +
\overline{f'g'} = FG + \overline{f'g'}
$$

The last term stays. The mean of a product is not the product of the means, unless $f'$ and $g'$ are uncorrelated.

Rule 2 is the one that practical averages break. Take $u = U_0 + a\sin\omega t$ and average over a window $[0, T]$. The result is $U_0 + a(1 - \cos\omega T)/(\omega T)$, which can miss $U_0$ by almost $2a/(\omega T)$. For a disturbance of $a = 1\ \text{m/s}$ at $5\ \text{Hz}$ and a window of one second, the bound is $0.064\ \text{m/s}$. The spatial filters of large-eddy simulation break rule 2 on purpose, which is why they produce extra terms ([Turbulence Modeling](./modeling.md)).

## Why Fluctuations Act Like a Stress

Average the incompressible continuity equation, $\partial u_i/\partial x_i = 0$ (a repeated index is summed). By rule 4 the mean obeys the same equation, $\partial U_i/\partial x_i = 0$, and by subtraction so does the fluctuation.

The momentum equation is different, because it contains the product $u_i u_j$. This product is the flux of momentum: the velocity $u_j$ carries the momentum $\rho u_i$ through a surface facing direction $j$. Its average is

```math
\rho\,\overline{u_i u_j} = \rho U_i U_j + \rho\,\overline{u_i'u_j'}
```

So the mean flow transports momentum, and the fluctuations transport some more. In the averaged equation the extra flux is moved to the side of the stresses, where $`-\rho\,\overline{u_i'u_j'}`$ stands next to the viscous stress. It is called the **Reynolds stress**. No force is hidden in it. It is momentum carried back and forth by eddies, in the same way as viscous stress is momentum carried by molecules. The full derivation is in [RANS Equations](./rans_equations.md).

The nine products form a symmetric tensor with six independent entries:

$$
\overline{u_i'u_j'} =
\begin{pmatrix}
\overline{u'^2} & \overline{u'v'} & \overline{u'w'} \\
\overline{u'v'} & \overline{v'^2} & \overline{v'w'} \\
\overline{u'w'} & \overline{v'w'} & \overline{w'^2}
\end{pmatrix}
$$

The diagonal holds the variances, or normal stresses. The off-diagonal entries are the shear stresses. They cannot be arbitrarily large: the Cauchy–Schwarz inequality gives $\lvert\overline{u'v'}\rvert \le u_{rms}v_{rms}$, where $u_{rms} = \sqrt{\overline{u'^2}}$.

### The Sign of the Shear Stress

Near a wall the mean velocity grows with height, $dU/dy > 0$. A parcel thrown upward, $v' > 0$, comes from a slower layer. On arrival it is slower than its surroundings, so $u' < 0$. This is an **ejection**. A parcel moving down, $v' < 0$, brings fast fluid with it, so $u' > 0$. This is a **sweep**. In both cases the product $u'v'$ is negative.

Look again at the fourth panel of the first figure. The cloud leans to the lower right, and 61% of the points lie in the two quadrants of ejections and sweeps. The lean is modest. The prescribed correlation coefficient is only $-0.4$, a typical value for a boundary layer, yet it is enough to carry nearly all the shear stress in a turbulent flow.

With $\overline{u'v'} < 0$, the stress $`-\rho\,\overline{u'v'}`$ is positive. It has the same sign as the viscous stress $`\mu\,dU/dy`$ and moves momentum in the same direction, from fast layers to slow ones. Eddies behave like a very large viscosity. That observation is the starting point of most turbulence models.

## Energy, Intensity and Anisotropy

Half the trace of the tensor is the **turbulent kinetic energy** per unit mass:

$$
k = \tfrac{1}{2}\left(\overline{u'^2} + \overline{v'^2} + \overline{w'^2}\right)
$$

The mean kinetic energy is $\frac12 U_iU_i + k$; the cross terms average out. A relative measure is the **turbulence intensity**. For one component it is $I_u = u_{rms}/U_{ref}$. For all three it is

```math
I = \frac{\sqrt{2k/3}}{U_{ref}},
\qquad \text{or} \qquad k = \frac{3}{2}\left(I\, U_{ref}\right)^2
```

The factor is chosen so that $I = I_u$ if the fluctuations are equally strong in all directions. The second form is used to set $k$ at the inlet of a simulation.

Near walls the three directions are far from equal. In the simulation of a channel by Moser, Kim and Mansour (1999), at 16 viscous lengths from the wall, the variances in units of the squared friction velocity are $7.67$ for $u'$, $0.32$ for $v'$ and $1.50$ for $w'$. The streamwise component holds 81% of the energy. The deviation from equal shares is measured by the anisotropy tensor

```math
b_{ij} = \frac{\overline{u_i'u_j'}}{2k} - \frac{1}{3}\delta_{ij}
```

where $\delta_{ij}$ is one if $i = j$ and zero otherwise. It vanishes for isotropic turbulence. Here $b_{11} = 0.81 - 0.33 = 0.47$, not far from the largest possible value of $2/3$, which would mean fluctuations along one line only. The isotropic part $`\frac23 k\,\delta_{ij}`$ of the stress acts like a pressure. Only the anisotropic part can carry momentum from one layer to the next.

## Worked Example: Eight Samples

A two-component probe in a boundary layer records eight simultaneous values in m/s.

| Sample | $u$ | $v$ | $u'$ | $v'$ | $u'^2$ | $v'^2$ | $u'v'$ |
| --- | --: | --: | --: | --: | --: | --: | --: |
| 1 | 10.8 | -0.2 | 0.8 | -0.2 | 0.64 | 0.04 | -0.16 |
| 2 | 9.1 | 0.5 | -0.9 | 0.5 | 0.81 | 0.25 | -0.45 |
| 3 | 11.6 | -0.6 | 1.6 | -0.6 | 2.56 | 0.36 | -0.96 |
| 4 | 8.7 | 0.1 | -1.3 | 0.1 | 1.69 | 0.01 | -0.13 |
| 5 | 10.3 | 0.4 | 0.3 | 0.4 | 0.09 | 0.16 | 0.12 |
| 6 | 9.5 | -0.3 | -0.5 | -0.3 | 0.25 | 0.09 | 0.15 |
| 7 | 11.2 | 0.2 | 1.2 | 0.2 | 1.44 | 0.04 | 0.24 |
| 8 | 8.8 | -0.1 | -1.2 | -0.1 | 1.44 | 0.01 | 0.12 |
| Sum | 80.0 | 0.0 | 0 | 0 | 8.92 | 0.96 | -1.07 |

The means are $U = 80.0/8 = 10.0\ \text{m/s}$ and $V = 0$. Dividing the last three sums by eight gives

$$
\overline{u'^2} = 1.115,
\qquad \overline{v'^2} = 0.120,
\qquad \overline{u'v'} = -0.134\ \text{m}^2/ \text{s}^2
$$

The correlation coefficient is $-0.134/\sqrt{1.115 \times 0.120} = -0.37$, negative as the argument above predicts. In air of density $1.2\ \text{kg/m}^3$ the Reynolds shear stress is $1.2 \times 0.134 = 0.16\ \text{Pa}$.

The third component was not measured. Assuming $\overline{w'^2} \approx \overline{v'^2}$, a rough but common guess, $k \approx \frac12(1.115 + 0.12 + 0.12) = 0.68\ \text{m}^2/\text{s}^2$. The streamwise intensity is $`\sqrt{1.115}/10 = 10.6\%`$, while $`I = \sqrt{2 \times 0.678/3}/10 = 6.7\%`$. The two differ because the fluctuations are strongly anisotropic, so a quoted intensity should always say which one it is.

Is $0.16\ \text{Pa}$ plausible? The viscous stress of the same air, with $\mu = 1.8\times10^{-5}\ \text{Pa s}$ and a gradient of $100\ \text{s}^{-1}$, is $0.0018\ \text{Pa}$. The eddies carry almost a hundred times more. Eight samples are far too few for a reliable statistic, of course; they only show the arithmetic.

## When the Density Varies

In flames, in strongly heated flow and at high speed, the density fluctuates too. Averaging the continuity equation then leaves a term $\overline{\rho'u_j'}$, a mean mass flux due to fluctuations, and the momentum equation fills up with similar terms. Favre (1965) removed them by weighting the average with the mass:

$$
\tilde{u}_i = \frac{\overline{\rho u_i}}{\overline{\rho}},
\qquad u_i = \tilde{u}_i + u_i''
$$

Since $`\overline{\rho u_j} = \overline{\rho}\,\tilde{u}_j`$ by definition, mean continuity regains its usual form, and the mean momentum equation keeps a single unknown stress:

```math
\frac{\partial \overline{\rho}}{\partial t} +
\frac{\partial (\overline{\rho}\,\tilde{u}_j)}{\partial x_j} = 0,
\qquad
\frac{\partial (\overline{\rho}\,\tilde{u}_i)}{\partial t} +
\frac{\partial (\overline{\rho}\,\tilde{u}_i\tilde{u}_j)}{\partial x_j} = -\frac{\partial \overline{p}}{\partial x_i} + \frac{\partial}{\partial x_j}\left(\overline{\tau}_{ij} - \overline{\rho\,u_i''u_j''}\right)
```

The price is that $\overline{u_i''}$ is not zero. Instead $`\overline{\rho\,u_i''} = 0`$, and $\overline{u_i''} = -\overline{\rho'u_i'}/\overline{\rho}$. Density and pressure are still averaged in the ordinary way. Compressible RANS codes solve these equations. For boundary layers at moderate supersonic speed, incompressible closures often carry over once the variation of the mean density is accounted for, an observation known as Morkovin's hypothesis.

## Where the Decomposition Falls Short

The split is exact; nothing has been approximated. What it gives up is information. The mean and the six stresses say nothing about the size of the eddies or the order in which they pass, so they cannot predict a peak load, a noise spectrum or the chance of a rare gust. They can also mislead. Where two flow states alternate, for instance in a wake that flips between two sides, the mean is a state that never occurs. And the averaged equations do not close, because the six stresses are new unknowns. That problem is taken up in [RANS Equations](./rans_equations.md).

## Related Scripts

- [Turbulent Flow: Reynolds Decomposition](../../../scripts/plots/turbulent_flow/): splits a synthetic velocity signal into its time mean and fluctuation, and measures how fast averages converge.
- [Time-Averaged Velocity Field](../../../scripts/plots/time_averaged_velocity_field/): averages a synthetic field along a homogeneous direction and compares the result with the true mean.
- [longitudinal_velocity_fluctuations_and_projections](../../../scripts/plots/longitudinal_velocity_fluctuations_and_projections/): scatter plots of two correlated fluctuating components. The tilt of the data cloud is a visual picture of a nonzero correlation like $\overline{u'v'}$.
- [Mean Velocity Magnitude: Experiment vs CFD Comparison](../../../scripts/plots/mean_velocity_magnitude/): the layout of a plot that compares measured and computed mean velocities, with synthetic data.

## Exercises

**Exercise 1.** Show that $\overline{u'^2} = \overline{u^2} - U^2$. A probe reports $\overline{u^2} = 101.2\ \text{m}^2/\text{s}^2$ and $U = 10\ \text{m/s}$. Find $u_{rms}$ and $I_u$. What happens to $u_{rms}$ if the calibration of $\overline{u^2}$ is wrong by 1%?

<details>
<summary>Answer</summary>

$\overline{u^2} = U^2 + 2U\overline{u'} + \overline{u'^2} = U^2 + \overline{u'^2}$. Hence $\overline{u'^2} = 1.2\ \text{m}^2/\text{s}^2$, $u_{rms} = 1.10$ m/s and $`I_u = 11\%`$. An error of 1% in $\overline{u^2}$ is about $1\ \text{m}^2/\text{s}^2$, nearly as large as the answer: $u_{rms}$ would come out as $0.43$ or $1.49$ m/s. Compute the variance from the fluctuations, not as a difference of two large numbers.

</details>

**Exercise 2.** The mean flow in a wide channel is two-dimensional, and its statistics do not change if the spanwise direction is reversed, $z \to -z$. Show that $\overline{u'w'} = \overline{v'w'} = 0$.

<details>
<summary>Answer</summary>

The reflection leaves $u'$ and $v'$ alone and turns $w'$ into $-w'$. If the statistics are unchanged, $\overline{u'w'} = \overline{u'(-w')} = -\overline{u'w'}$, so $\overline{u'w'} = 0$. The same holds for $\overline{v'w'}$. Four of the six components survive.

</details>

**Exercise 3.** A Pitot rake reports the mean *speed* $\overline{\lvert\mathbf{u}\rvert}$; a simulation reports the magnitude of the mean velocity. The mean flow is $U = 20\ \text{m/s}$ along $x$, and $v_{rms} = w_{rms} = 4\ \text{m/s}$. Expand $\lvert\mathbf{u}\rvert$ for small cross-stream fluctuations and estimate the difference.

<details>
<summary>Answer</summary>

$\lvert\mathbf{u}\rvert = \sqrt{u^2 + v'^2 + w'^2} \approx u + (v'^2 + w'^2)/(2U)$. Averaging gives $\overline{\lvert\mathbf{u}\rvert} \approx U + (\overline{v'^2} + \overline{w'^2})/(2U) = 20 + 32/40 = 20.8$ m/s. The two quantities differ by 4% although both are called mean velocity. The magnitude is a nonlinear function, so it does not commute with averaging.

</details>

**Exercise 4.** A flow alternates, with equal probability, between cold dense gas ($\rho = 1.2\ \text{kg/m}^3$, $u = 10\ \text{m/s}$) and hot light gas ($\rho = 0.4\ \text{kg/m}^3$, $u = 20\ \text{m/s}$). Compute $\overline{\rho}$, $\overline{u}$, $\tilde{u}$ and $\overline{\rho'u'}$, and check that $\overline{u''} = -\overline{\rho'u'}/\overline{\rho}$.

<details>
<summary>Answer</summary>

$\overline{\rho} = 0.8\ \text{kg/m}^3$ and $\overline{u} = 15$ m/s. The mass flux is $\overline{\rho u} = (12 + 8)/2 = 10\ \text{kg/(m}^2\text{s)}$, so $\tilde{u} = 10/0.8 = 12.5$ m/s. The fluctuations are $\rho' = \pm 0.4$ and $u' = \mp 5$, so $\overline{\rho'u'} = -2.0\ \text{kg/(m}^2\text{s)}$. Then $\overline{u''} = 15 - 12.5 = 2.5$ m/s, and $2.0/0.8 = 2.5$ m/s as well. The Favre mean leans toward the dense gas because it carries more mass.

</details>

## References

- O. Reynolds, "On the dynamical theory of incompressible viscous fluids and the determination of the criterion", *Philosophical Transactions of the Royal Society of London A* 186, 123–164, 1895.
- S. B. Pope, *Turbulent Flows*, Cambridge University Press, 2000. Chapters 3 and 4.
- H. Tennekes, J. L. Lumley, *A First Course in Turbulence*, MIT Press, 1972.
- D. C. Wilcox, *Turbulence Modeling for CFD*, 3rd ed., DCW Industries, 2006. Favre averaging is in the chapter on compressible flow.
- R. D. Moser, J. Kim, N. N. Mansour, "Direct numerical simulation of turbulent channel flow up to $Re_\tau = 590$", *Physics of Fluids* 11, 943–945, 1999.
