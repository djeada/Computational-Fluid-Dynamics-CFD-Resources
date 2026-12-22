# Machine-Learned Turbulence Closures

A direct simulation of a channel flow gives the Reynolds stress at every distance from the wall, exactly. Put these values into the averaged momentum equation, in place of a turbulence model, and solve for the mean velocity. One would expect the right velocity. With stresses that were correct to better than half a percent, Wu et al. (2019) got velocities that were wrong by up to 35%.

This is the difficulty of learning turbulence models in one sentence. Fitting the stress is not the hard part. The hard part is that the fitted stress has to live inside an equation. This note is about what can be learned, how a good fit turns into a bad flow, and which tests tell in advance. The models themselves, from the mixing length to $k$-$`\varepsilon`$ and SST, are derived in [Turbulence Modeling](../../fluid_mechanics/turbulence/modeling.md).

## The Gap to Be Filled

Averaging the Navier–Stokes equations leaves one unknown, the Reynolds stress $-\overline{u_i'u_j'}$. Nearly all engineering models set it proportional to the mean strain rate $S_{ij}$, as if the eddies were molecules:

```math
-\overline{u_i'u_j'} = 2\nu_tS_{ij} - \tfrac23k\,\delta_{ij}
```

There are three places where data can help.

*The numbers in the model.* Constants such as $C_\mu = 0.09$ were fitted to simple flows and can be fitted to others. This is safe and limited.

*A correction to the model.* A field $\beta(\mathbf{x})$ multiplies one term of a transport equation, usually the production. First find, for each training flow, the $\beta(\mathbf{x})$ that makes the computed flow match the data. This is an inverse problem, solved with [adjoint gradients](optimization.md#one-extra-solve). Then learn $\beta$ as a function of local flow quantities. The procedure is known as field inversion and machine learning (Parish and Duraisamy, 2016). Since the target is found *through* the solver, it is consistent with it. Singh, Medida and Duraisamy (2017) used measured lift alone to improve the prediction of separated flow over airfoils.

*The stress itself.* A network predicts the shape of the stress tensor from the mean velocity gradient. This promises the most and is the most delicate.

In large-eddy simulation the unknown is the stress of the unresolved eddies, and there the same choices exist (Gamahara and Hattori, 2017; Beck, Flad and Munz, 2019).

## A Closure Learned from One Profile

Start with one number. Near a wall, Prandtl's mixing length $\ell = \kappa y$ is too long, because the wall damps the eddies. Write $`\ell = \kappa y\,D(y^+)`$ and learn the damping $D$ from data between $y^+ = 1$ and $100$. Here the data come from Spalding's formula for the law of the wall, which stands in for a simulation.

![Two learned damping functions, and the velocity profiles that they give in the momentum equation](../../../scripts/algorithms/learned_mixing_length_closure/learned_mixing_length_closure.png)

Two forms are fitted. One is van Driest's, $D = 1 - e^{-y^+/A^+}$, with $A^+$ as its only unknown. The data give $A^+ = 24.83$, close to his value of 26. The other is a cubic in $\ln y^+$ with four coefficients. As a fit, the cubic is better: its largest error in $D$ is $0.048$ against $0.076$.

Now put both into the momentum equation and compare the velocities.

| Closure | error of $D$, $y^+ \le 100$ | error of $u^+$, $y^+ \le 100$ | error of $u^+$, $y^+ \le 1000$ |
| --- | --- | --- | --- |
| no damping | 0.94 | 6.2 | 6.4 |
| van Driest | 0.076 | 0.21 | 0.21 |
| cubic | 0.048 | 0.19 | 3.1 |

Inside the training range both do well. Beyond it, the cubic bends back, as cubics do, and at $y^+ = 1000$ it damps eddies that no wall can reach. The formula of van Driest goes to 1 far from the wall whatever its constant. It was not the better fit. It had the right limit built in.

The two columns on the left and right have names. Testing the closure against stress data is *a priori* testing. Solving the flow with it is *a posteriori* testing. Only the second one counts, and the first cannot replace it.

## One Percent Becomes a Hundred

Why does an accurate stress give a wrong velocity? In a channel between two plates the total shear stress falls linearly from the wall to the centre. In wall units,

$$
\frac{dU^+}{dy^+} + \tau_t^+ = 1 - \frac{y^+}{Re_\tau}
$$

where $\tau_t^+$ is the turbulent stress and $Re_\tau$ the half-width in wall units. Away from the wall $\tau_t^+$ carries nearly everything and the velocity gradient is the small remainder. A small error in a large number is a large error in the remainder.

Suppose the stress is too small by the fraction $\varepsilon$. The gradient must make up for it, $`\delta(dU^+/dy^+) = \varepsilon\,\tau_t^+`$. Integrate from the wall to the centre:

```math
\delta U_c^+ = \varepsilon\int_0^{Re_\tau}\left(1 - \frac{y^+}{Re_\tau} - \frac{dU^+}{dy^+}\right)dy^+
= \varepsilon\left(\frac{Re_\tau}{2} - U_c^+\right)
```

**Example.** At $Re_\tau = 1000$ a mixing-length model gives $U_c^+ = 20.6$. An error of 1% changes the centre velocity by $0.01 \times (500 - 20.6) = 4.8$, which is 23%. At $Re_\tau = 5200$ it is $25.8$, more than the velocity itself.

Now make the same 1% error in the eddy viscosity. The equation reads $`(1 + \nu_t^+)\,dU^+/dy^+ = 1 - y^+/Re_\tau`$, and a slightly smaller $\nu_t^+$ makes the gradient larger by at most the same 1%. The velocity is off by at most 1%, at any Reynolds number.

![Velocity profiles with a 1% error in the stress and in the eddy viscosity, and the error of the centre velocity against Reynolds number](../../../scripts/algorithms/reynolds_stress_conditioning/stress_error_in_channel.png)

On the left the red profile is unmistakably wrong, while the blue one covers the exact one. On the right the red error grows in proportion to $Re_\tau$, and the blue one stays near 0.6%.

The remedy follows. Never insert the learned stress as a fixed source. Split off a part proportional to the strain rate, which the solver treats implicitly like a viscosity, and learn only the rest. This is what Wu et al. recommend. It is also the reason why learned corrections *inside* an eddy-viscosity model, though less ambitious, behave better in practice.

## Rules a Closure Must Obey

### The Axes Do Not Matter

Turn the channel by 45 degrees and the flow is the same. A model that was trained on the numbers $\partial u_i/\partial x_j$ does not know this. It has only ever seen $\partial u/\partial y$, and in the turned channel all the numbers are different.

Pope (1975) showed how to build the rule in. Let $\mathbf{s}$ and $\mathbf{w}$ be the symmetric and antisymmetric parts of the velocity gradient, made dimensionless with $k/\varepsilon$. Then any anisotropy tensor $\mathbf{b}$ that depends only on them can be written as

```math
\mathbf{b} = \sum_{n=1}^{10} g_n(\lambda_1, \dots, \lambda_5)\,\mathbf{T}^{(n)},
\qquad
\mathbf{T}^{(1)} = \mathbf{s},\quad
\mathbf{T}^{(2)} = \mathbf{s}\mathbf{w} - \mathbf{w}\mathbf{s},\quad
\mathbf{T}^{(3)} = \mathbf{s}^2 - \tfrac13\mathbf{I}\,\mathrm{tr}\,\mathbf{s}^2,\ \dots
```

The ten tensors turn with the axes. The coefficients depend only on the five invariants, such as $`\mathrm{tr}\,\mathbf{s}^2`$, which do not change at all. So the sum turns correctly, whatever functions $g_n$ are learned. The first term alone is the ordinary eddy viscosity, with $g_1 = -C_\mu$. Ling, Kurzawski and Templeton (2016) let a network supply the $g_n$, and called it a tensor-basis neural network.

![Normal stresses of a linear model against strain rate, and errors of two fitted closures when the axes are turned](../../../scripts/algorithms/reynolds_stress_conditioning/closure_checks.png)

The right panel shows the difference on invented data. Two closures were fitted to the same 200 shear flows, one to gradient components, the other to three basis tensors. Both are exact in the original axes. Turned by 45 degrees, the first has an error of 119%. The second is still exact, though it never saw a turned flow. One can also teach the rule by adding turned copies to the training data, but then it is learned approximately and at the expense of capacity.

The velocity itself must not be an input either. A model that uses it gives a different turbulence on a moving train.

### No Negative Squares

The quantity $\overline{u'u'}$ is the mean of a square. No model may make it negative, and yet the simplest one does. In a flow stretched along $x$ at the rate $S$,

$$
\frac{\overline{u'u'}}{k} = \frac23 - 2C_\mu \frac{Sk}{\varepsilon}
$$

which is zero at $Sk/\varepsilon = 1/(3C_\mu) = 3.7$ and negative beyond, as on the left of the figure. Values of this size occur near stagnation points. More generally all three principal stresses must be non-negative. This condition is called *realizability*. A learned stress can be tested for it at every point, and moved back to the nearest permitted state. If this happens often, the model is outside its range, and a clipped answer should not be trusted either.

### Zero Where It Should Be Zero

In laminar flow the learned term must vanish, and far from walls the distance to the wall must drop out. As in the first example, limits built into the form are worth more than data.

## Does It Generalize?

A closure is trained on a few flows: channels, a periodic hill, a backward-facing step. It is then used on a wing. The hope is that locally the wing resembles something in the training set. Whether it does can be checked by comparing the local inputs, not the shapes: does each cell of the new flow have invariants within the range of the training data? Where not, one can switch back to the base model.

Test on whole flows that were kept out, not on points kept out of a known flow. Neighbouring points of one simulation are nearly copies of each other, and a random split of points tests memory. The same trap with cars is measured in [the note on datasets](../automotive_aerodynamics/datasets.md#splitting-by-geometry-family).

And always run the old flows again. A correction that improves separation and spoils the flat plate has not improved the model. Duraisamy, Iaccarino and Xiao (2019) review what has been achieved and what has not. No learned closure has replaced the standard models in general use, and [their own weaknesses](../../fluid_mechanics/turbulence/modeling.md#choosing-a-model) remain the background against which each claim has to be measured.

A sensible order of tests, from cheap to expensive:

1. Limits, invariance and realizability, on random inputs. No flow is needed.
2. A priori error on whole flows not used in training.
3. A posteriori solution of the training flows, from an ordinary starting field. Does it converge at all?
4. A posteriori solution of new flows, on two grids and at another Reynolds number, next to the unmodified model.

The first two steps are quick, and they are where it is tempting to stop.

## Related Scripts

- [Learned Mixing-Length Closure](../../../scripts/algorithms/learned_mixing_length_closure/): fits the two damping functions and solves the momentum equation with them.
- [Reynolds Stress Conditioning](../../../scripts/algorithms/reynolds_stress_conditioning/): puts the 1% error into a channel and makes the tests for rotation and negative stresses.
- [Turbulent Channel Closures](../../../scripts/algorithms/turbulent_channel_closures/): compares standard closures in the same channel.

## Exercises

1. A stress from a simulation has a statistical error of 0.2%. Up to which $Re_\tau$ can it be inserted as a fixed source if the centre velocity must be right to 2%? Take $U_c^+ = 20$.

   <details><summary>Answer</summary>

   The condition is $0.002(Re_\tau/2 - 20) < 0.02 \cdot 20 = 0.4$, so $Re_\tau/2 < 220$ and $Re_\tau < 440$. This is a low Reynolds number. Industrial flows have values in the tens of thousands.

   </details>

2. Show that a relative error $\varepsilon$ in $\nu_t^+$ changes the velocity gradient by the fraction $`\varepsilon\,\nu_t^+/(1 + \nu_t^+)`$. Where in the channel is this small?

   <details><summary>Answer</summary>

   The gradient is $G = \tau/(1 + \nu_t^+)$. Then $`dG/G = -d\nu_t^+/(1 + \nu_t^+) = -(d\nu_t^+/\nu_t^+)\,\nu_t^+/(1 + \nu_t^+)`$. Near the wall $\nu_t^+ \ll 1$ and the error has no effect. This is why the centre velocity in the figure is off by 0.6% and not by 1%: most of the velocity is gained close to the wall.

   </details>

3. In a simple shear $\partial u/\partial y = \gamma$, compute $\mathbf{s}$, $\mathbf{w}$ and the diagonal of $\mathbf{T}^{(2)}$ for $\gamma k/\varepsilon = 2.5$. What does this term add to the ordinary eddy viscosity?

   <details><summary>Answer</summary>

   $s_{12} = s_{21} = 1.25$, $w_{12} = 1.25$ and $w_{21} = -1.25$. Then $`(\mathbf{s}\mathbf{w})_{11} = s_{12}w_{21} = -1.5625`$ and $`(\mathbf{w}\mathbf{s})_{11} = w_{12}s_{21} = 1.5625`$, so $`T^{(2)}_{11} = -3.125`$ and $`T^{(2)}_{22} = +3.125`$. The linear model gives equal normal stresses in a shear flow. This term makes them differ, as they do in real channels.

   </details>

4. A cell near a stagnation point has $S = 400\ \mathrm{s^{-1}}$, $k = 6\ \mathrm{m^2/s^2}$ and $\varepsilon = 500\ \mathrm{m^2/s^3}$. Is the linear model realizable there? Which $\nu_t$ would just be allowed?

   <details><summary>Answer</summary>

   $Sk/\varepsilon = 4.8 > 3.7$, so it is not: $\overline{u'u'}/k = 0.667 - 0.18 \cdot 4.8 = -0.197$. The limit is $\nu_t = k/(3S) = 0.0050\ \mathrm{m^2/s}$, while the model uses $C_\mu k^2/\varepsilon = 0.00648\ \mathrm{m^2/s}$.

   </details>

## References

- A. Beck, D. Flad and C.-D. Munz, "Deep neural networks for data-driven LES closure models", *Journal of Computational Physics* 398, 108910, 2019.
- K. Duraisamy, G. Iaccarino and H. Xiao, "Turbulence modeling in the age of data", *Annual Review of Fluid Mechanics* 51, 357–377, 2019.
- M. Gamahara and Y. Hattori, "Searching for turbulence models by artificial neural network", *Physical Review Fluids* 2(5), 054604, 2017.
- J. Ling, A. Kurzawski and J. Templeton, "Reynolds averaged turbulence modelling using deep neural networks with embedded invariance", *Journal of Fluid Mechanics* 807, 155–166, 2016.
- E. J. Parish and K. Duraisamy, "A paradigm for data-driven predictive modeling using field inversion and machine learning", *Journal of Computational Physics* 305, 758–774, 2016.
- S. B. Pope, "A more general effective-viscosity hypothesis", *Journal of Fluid Mechanics* 72(2), 331–340, 1975.
- A. P. Singh, S. Medida and K. Duraisamy, "Machine-learning-augmented predictive modeling of turbulent separated flows over airfoils", *AIAA Journal* 55(7), 2215–2227, 2017.
- D. B. Spalding, "A single formula for the law of the wall", *Journal of Applied Mechanics* 28(3), 455–458, 1961.
- J. Wu, H. Xiao, R. Sun and Q. Wang, "Reynolds-averaged Navier–Stokes equations with explicit data-driven Reynolds stress closure can be ill-conditioned", *Journal of Fluid Mechanics* 869, 553–586, 2019.
