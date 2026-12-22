# Modeling Flow Dynamics

A forecast of tomorrow's weather starts from today's. The rule that leads from one to the other is known and expensive. Suppose it were not known, and all we had were a long record of past days. Could the rule be read off from the record?

For fluid flows this is a practical question. After [a reduction](feature_extraction.md) the state of a flow may be a handful of numbers $\mathbf{x}(t)$, and a cheap rule for them would serve for prediction and control. The simplest rule is linear, one matrix that carries each snapshot into the next. That is [dynamic mode decomposition](../../numerical/rom/dmd.md), described in the notes on reduced models. This note begins where it ends: with rules for nonlinear dynamics, and with the question of how far such a rule can be trusted when it is fed its own output.

## Making a Nonlinear Rule Linear

Here is a small system with a square in it:

```math
x_{k+1} = 0.9\, x_k,
\qquad y_{k+1} = 0.5\, y_k + x_k^2
```

A matrix acting on $(x, y)$ cannot reproduce it. But write down also the square, $w = x^2$. It obeys $`w_{k+1} = 0.81\,w_k`$, and so

```math
\begin{pmatrix} x \\ y \\ w \end{pmatrix}_{k+1} =
\begin{pmatrix} 0.9 & 0 & 0 \\ 0 & 0.5 & 1 \\ 0 & 0 & 0.81 \end{pmatrix}
\begin{pmatrix} x \\ y \\ w \end{pmatrix}_k
```

The nonlinear system has become linear, exactly, by adding one more quantity to watch. The eigenvalues are $0.9$, $0.5$ and $0.81$. The last one belongs to no direction in the plane of $x$ and $y$; it says that a part of $y$ decays like $0.81^k$.

This is Koopman's idea (1931). Instead of the state, follow *observables*, functions $g$ of the state. The rule $\mathbf{x}_{k+1} = F(\mathbf{x}_k)$ moves every observable along, $g \mapsto g \circ F$, and this operation is linear in $g$ whatever $F$ is, because $(g + h) \circ F = g \circ F + h \circ F$. The price is that there are infinitely many observables.

The useful ones are the eigenfunctions, observables that are merely multiplied by a number at every step. In the example, try $`\varphi = y + c\,x^2`$. One step gives $`0.5y + x^2 + 0.81c\,x^2`$, and this is $`0.5\,\varphi`$ if $1 + 0.81c = 0.5c$, so $c = -3.226$. The combination $`y - 3.226\,x^2`$ simply halves at every step. Its zero line is the parabola on which the slow motion takes place.

### In Practice

Choose a list of observables, evaluate them on the snapshots, and apply DMD to the enlarged vectors. This is *extended DMD* (Williams, Kevrekidis and Rowley, 2015), and plain DMD is the case where the list holds only the state itself.

The example worked because the list closed: the step of $x^2$ needed nothing new. That is rare. For $x_{k+1} = x_k - x_k^2$, the step of $x^2$ contains $x^3$ and $x^4$, their steps contain $x^8$, and so on. Every finite list then drops something, and the matrix is a compromise fitted to the data. A long list also fits the noise. Two checks belong to it: does a new trajectory, not used in the fit, follow the predicted eigenvalue, and does the eigenvalue survive a change of the list?

A chaotic flow is an even harder case. No finite linear rule can be chaotic: its solutions only grow, decay or oscillate at fixed frequencies.

One remark in the literature needs care. For a statistically steady record it is often said that subtracting the mean turns DMD into a Fourier transform. This holds only for full-rank fits of short records. [Truncation removes the effect](../../numerical/rom/dmd.md#noise-slow-sampling-and-the-mean).

## Reading Off the Equations

Another approach keeps the nonlinearity and asks which terms the equation contains. Write a candidate list, such as $1, x, y, z, x^2, xy, \dots$, evaluate it at all $N$ samples as the columns of a matrix $\boldsymbol\Theta$, and look for coefficients with

```math
\dot{\mathbf{X}} \approx \boldsymbol\Theta(\mathbf{X})\,\boldsymbol\Xi
```

Ordinary least squares would give every candidate a small coefficient. But equations of physics have few terms. So fit, set all coefficients smaller than a threshold $\lambda$ to zero, fit again with the survivors, and repeat until nothing changes. This is *sparse identification of nonlinear dynamics*, SINDy (Brunton, Proctor and Kutz, 2016).

**Example.** For one variable the values $x = 1, 2, 3$ gave the rates $\dot x = 0.7, 0.9, 0.6$, and the candidates are $x$ and $x^2$. The normal equations are

```math
\begin{pmatrix} 14 & 36 \\ 36 & 98 \end{pmatrix}
\begin{pmatrix} \xi_1 \\ \xi_2 \end{pmatrix} =
\begin{pmatrix} 4.3 \\ 9.7 \end{pmatrix}
```

with the solution $\xi_1 = 0.95$, $\xi_2 = -0.25$. This is growth that saturates at $x = 0.95/0.25 = 3.8$. With the threshold $\lambda = 0.1$ both terms stay. With $\lambda = 0.3$ the second one goes, the refit gives $\dot x = 0.307x$, and the model grows without limit. The threshold compares the size of the coefficients, so it depends on units: with $x$ measured in tenths the second coefficient would be $-0.025$. Scale the variables first, so that a coefficient of size one means a contribution of size one.

### Finding the Lorenz Equations

Now a test with a known answer. The Lorenz system

$$
\dot x = 10(y - x),
\qquad \dot y = x(28 - z) - y,
\qquad \dot z = xy - \tfrac83 z
$$

is a strongly simplified model of convection and is [chaotic](../../../scripts/simulations/lorenz_attractor/). From 5000 samples with a little noise, and 20 candidates for each of the three equations, exactly the seven true terms are found. The worst coefficient is off by 0.2%.

![True and identified coefficients, both attractors, and x(t) of the two systems](../../../scripts/algorithms/sindy_lorenz/sindy_lorenz.png)

Started from the same point, the two systems first differ by more than 1 at $t = 5.6$, and from about $t = 7$ they go separate ways. This is no fault of the method. In the Lorenz system a small difference grows on average like $e^{0.906t}$, so it doubles every $0.77$ time units. A hundred times more accurate coefficients would buy only $\ln100/0.906 = 5.1$ more. What the model does get right for all times is the shape of the attractor and the statistics.

### When It Fails

![Terms and error against the threshold, and the number of correct models against noise](../../../scripts/algorithms/sindy_lorenz/sindy_pitfalls.png)

For this figure the noise is $0.1$, about 1% of the signal. With a small threshold spurious terms remain, but they do little harm: the error of the vector field is about 0.1%. Between $\lambda = 0.1$ and $0.66$ the model has the seven right terms. Just above, the terms with coefficient one are lost, and the error jumps to 55%. It is safer to err on the side of too many terms.

On the right is the more serious limit. The derivative is not measured but computed, and differences amplify noise. With $\dot x \approx (x_{k+1} - x_{k-1})/(2\Delta t)$ and noise $\sigma$ on every sample, the noise of the derivative is $`\sigma/(\sqrt2\,\Delta t)`$. For $\sigma = 0.1$ and $\Delta t = 0.002$ that is $35$, as large as the derivative itself. The more accurate formula with four points, used here, gives $48$. Ten different noise samples gave the right structure seven times. Fitting a cubic to 51 neighbouring points and differentiating that gave it nine times. At $\sigma = 0.3$ both methods mostly fail. Sampling faster makes the differences worse, not better, unless the extra samples are used for smoothing.

For flows, SINDy is applied to a few mode amplitudes, never to the grid values: the number of candidates grows too fast. For the wake of a cylinder it finds the [mean-field model](../../numerical/rom/pod_galerkin_projection.md) of three equations. Physical knowledge can enter as constraints. The quadratic term of an incompressible flow, for example, only passes energy between modes, which is a linear condition on the coefficients (Loiseau and Brunton, 2018).

## Networks That Step in Time

If no list of candidates suggests itself, a general function can take its place: $`\mathbf{x}_{k+1} = \mathbf{x}_k + \Delta t\,\mathcal{N}(\mathbf{x}_k)`$ with a [neural network](../fundamentals/neural_networks.md) $\mathcal{N}$. There are a few standard variants.

A *recurrent* network, such as an LSTM, carries hidden numbers from step to step. It is the right choice when the state is only partly observed. A single probe behind a cylinder does not tell whether the velocity is about to rise or fall, but its last few values do.

A *neural ODE* learns the right side of $\dot{\mathbf{x}} = \mathcal{N}(\mathbf{x})$ and leaves the time step to an ODE solver. It accepts samples at irregular times, and the loss compares trajectories, so no derivative of noisy data is needed. The training must differentiate through the solver and is slower.

For whole fields, [neural operators](../neural_networks/neural_operators.md) and [graph networks](../neural_networks/graph_neural_networks.md) play the part of $\mathcal{N}$.

## Fed with Its Own Output

All these models are trained to make one step from a *correct* state. In use they start from their own last result. The difference decides everything.

Let the one-step error be $\delta$, and let the map multiply small differences by $\Lambda$ per step. The error after $n$ steps is then

```math
e_n = \Lambda e_{n-1} + \delta
\quad\Rightarrow\quad
e_n = \delta\,\frac{\Lambda^n - 1}{\Lambda - 1}
```

For a decaying flow, $\Lambda < 1$, it stays below $\delta/(1 - \Lambda)$. For $\Lambda = 1$ it grows like $n\delta$. For $\Lambda > 1$ it explodes. With $`\delta = 0.1\%`$ and $\Lambda = 1.02$, a hundred steps give $`31\%`$.

![Rollout of a linear and a quadratic one-step map against the Lorenz system](../../../scripts/algorithms/sindy_lorenz/one_step_and_rollout.png)

Two maps were fitted to noise-free Lorenz data with a step of $0.02$. The linear one has a one-step error of 12% and dies out to a constant within a few time units. It cannot do anything else. The quadratic one has an error of 0.75%, which would look excellent in a table. It leaves the truth after $0.2$ time units by the strict measure, and is visibly wrong from about 4. A cubic map, with 0.026%, holds for $3.2$. The one-step error alone does not tell whether a model is useful.

So test by rolling out, from several starting points, for as long as the model will be used. For chaotic flows compare the first few doubling times point by point and after that only statistics: mean, variance, spectrum. A model that is unstable in the long run can be helped. Train on several steps in sequence instead of one. Or add a little noise to the training inputs, so that it learns to return from slightly wrong states; Sanchez-Gonzalez et al. (2020) use this for particle simulations. Or keep the conservation laws by construction, for example by predicting fluxes between cells instead of cell values.

## Which One?

| Situation | First choice |
| --- | --- |
| Oscillation, or slow growth or decay about a steady state | [DMD](../../numerical/rom/dmd.md) |
| A few variables, low noise, an equation is wanted | SINDy |
| The flow equations and modes are available | [POD-Galerkin](../../numerical/rom/pod_galerkin_projection.md) |
| Partly observed state, long records | recurrent network |
| Whole fields, many trajectories for training | neural operator or graph network |

Whatever is chosen, compare it with two trivial forecasts: *nothing changes*, and *the average*. For short times the first one is surprisingly good, and for long times the second.

And a model of the dynamics is valid where it was trained. A rule learned at Reynolds number 100 knows nothing about 200, where a cylinder wake becomes three-dimensional. [The note on POD-Galerkin](../../numerical/rom/pod_galerkin_projection.md) shows such failures for a model that has the equations built in. One that has learned them from data is not better off.

## Related Scripts

- [SINDy on the Lorenz System](../../../scripts/algorithms/sindy_lorenz/): identifies the equations, scans threshold and noise, and compares one-step errors with rollouts.
- [Lorenz Attractor Simulation](../../../scripts/simulations/lorenz_attractor/): shows how neighbouring trajectories separate.
- [Dynamic Mode Decomposition (DMD)](../../../scripts/algorithms/dynamic_mode_decomposition/): fits the linear rule to a field with known frequencies.
- [Cylinder Wake Modes](../../../scripts/algorithms/cylinder_wake_modes/): computes a wake and its three-equation mean-field model.
- [POD-Galerkin Reduced-Order Model of the Burgers Equation](../../../scripts/algorithms/pod_galerkin_burgers/): builds a POD-Galerkin reduced-order model (ROM) of the 1D viscous Burgers equation from snapshots of a 2000-point finite-difference solution, precomputes the reduced constant, linear and quadratic operators offline, and compares ROMs of 1 to 30 modes with the full-order model (FOM) inside the training window, in a later time window and at a new viscosity.

## Exercises

1. For $x_{k+1} = 0.8x_k$, $y_{k+1} = 0.9y_k + 0.2x_k^2$, find the Koopman eigenfunction of the form $`y + c\,x^2`$ and its eigenvalue. Starting from $x = 1$, $y = 0$, what is $y$ after ten steps?

   <details><summary>Answer</summary>

   One step gives $0.9y + (0.2 + 0.64c)x^2$, which equals $0.9(y + cx^2)$ for $c = 0.2/(0.9 - 0.64) = 0.769$. The eigenvalue is $0.9$. At the start $\varphi = 0.769$. After ten steps $\varphi = 0.769 \cdot 0.9^{10} = 0.2682$ and $x^2 = 0.64^{10} = 0.0115$, so $y = 0.2682 - 0.769 \cdot 0.0115 = 0.259$.

   </details>

2. A velocity signal has noise of $0.02$ m/s and changes on a time scale of $0.1$ s with an amplitude of $1$ m/s. With central differences, which sampling interval keeps the noise of the derivative below 10% of a typical derivative of $10$ m/s²? Is the difference formula still accurate there?

   <details><summary>Answer</summary>

   $\sigma/(\sqrt2\Delta t) < 1$ m/s² requires $\Delta t > 0.0141$ s. For a signal $\sin(t/T)$ with $T = 0.1$ s the relative error of the central difference is $`(\Delta t/T)^2/6 = 0.33\%`$. That is fine. The best interval is the one at which both errors are similar, here somewhat longer still.

   </details>

3. A learned map has a one-step error of 0.05%. The error may reach 5%. How many steps are allowed for $\Lambda = 1$, for $\Lambda = 1.05$ and for $\Lambda = 0.98$?

   <details><summary>Answer</summary>

   For $\Lambda = 1$: $n = 100$. For $\Lambda = 1.05$: $(1.05^n - 1)/0.05 = 100$ gives $1.05^n = 6$ and $n = 36.7$, so 36 steps. For $\Lambda = 0.98$ the error never exceeds $`0.05\%/0.02 = 2.5\%`$, and there is no limit.

   </details>

4. The example with three samples gave $\dot x = 0.95x - 0.25x^2$. What are the residuals at the three samples? Does the result prove that the two candidates are the right ones?

   <details><summary>Answer</summary>

   The model gives $0.70, 0.90, 0.60$ at $x = 1, 2, 3$, so all residuals are zero. With three candidates and three samples a zero residual would have been automatic and would have proved nothing. With two it is a mild confirmation. One should ask for more samples, not for more terms.

   </details>

## References

- S. L. Brunton, J. L. Proctor and J. N. Kutz, "Discovering governing equations from data by sparse identification of nonlinear dynamical systems", *Proceedings of the National Academy of Sciences* 113(15), 3932–3937, 2016.
- B. O. Koopman, "Hamiltonian systems and transformation in Hilbert space", *Proceedings of the National Academy of Sciences* 17(5), 315–318, 1931.
- J. N. Kutz, S. L. Brunton, B. W. Brunton and J. L. Proctor, *Dynamic Mode Decomposition: Data-Driven Modeling of Complex Systems*, SIAM, 2016.
- J.-C. Loiseau and S. L. Brunton, "Constrained sparse Galerkin regression", *Journal of Fluid Mechanics* 838, 42–67, 2018.
- I. Mezić, "Analysis of fluid flows via spectral properties of the Koopman operator", *Annual Review of Fluid Mechanics* 45, 357–378, 2013.
- C. W. Rowley, I. Mezić, S. Bagheri, P. Schlatter and D. S. Henningson, "Spectral analysis of nonlinear flows", *Journal of Fluid Mechanics* 641, 115–127, 2009.
- A. Sanchez-Gonzalez, J. Godwin, T. Pfaff, R. Ying, J. Leskovec and P. W. Battaglia, "Learning to simulate complex physics with graph networks", *Proceedings of the 37th International Conference on Machine Learning*, 8459–8468, 2020.
- M. O. Williams, I. G. Kevrekidis and C. W. Rowley, "A data-driven approximation of the Koopman operator: Extending dynamic mode decomposition", *Journal of Nonlinear Science* 25(6), 1307–1346, 2015.
