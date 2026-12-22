# Optimization with CFD and Machine Learning

Which shape carries the most load on a film of oil? In 1918 Rayleigh asked this about a flat pad sliding over a wall. He did not search among pads that looked reasonable. He let the gap be any function of the position, and calculus gave him a surprise: not a smooth wedge, but a sudden step.

The question is typical. A design is described by numbers $\mathbf{p}$, a simulation returns one number $J(\mathbf{p})$, and we want the $\mathbf{p}$ that makes $J$ smallest or largest. Every value of $J$ costs hours. This note is about spending as few of them as possible. It has two halves. If the solver can supply derivatives, hundreds of design variables are possible. If not, a surrogate model proposes the next run, and that works for about ten to twenty.

## The Price of a Derivative

A gradient tells for every variable whether to turn it up or down. The obvious way to get it is to change one variable after the other by a small step $h$ and run again:

```math
\frac{\partial J}{\partial p_i} \approx
\frac{J(\mathbf{p} + h\,\mathbf{e}_i) - J(\mathbf{p})}{h}
```

With $d$ variables this takes $d + 1$ runs. It has a second problem, the choice of $h$. The formula itself has an error proportional to $h$. But every run also has an error $\delta$, from round-off or from an iteration stopped early, and dividing by $h$ blows it up to about $\delta/h$. The best step balances the two. For a function with values, slopes and curvatures of order one it is $h \approx \sqrt\delta$, and the error of the derivative is also about $\sqrt\delta$. A solver converged to six digits yields gradients with three.

![Gradient of the pad's load with respect to 100 gaps, and the error of finite differences against the step](../../../scripts/algorithms/adjoint_slider_bearing/adjoint_gradient.png)

The right panel shows this for Rayleigh's pad. With exact arithmetic the best step is $10^{-6}$, with an error of $10^{-6}$. If the load is converged only to $10^{-6}$, the best step is $0.006$, the best error 1%, and with the innocent-looking step $10^{-6}$ the derivative is wrong by a factor of hundreds.

## One Extra Solve

There is a way to get all derivatives at once. Write the discretized flow equations as $`\mathbf{A}(\mathbf{p})\,\mathbf{u} = \mathbf{b}(\mathbf{p})`$, and let $J = \mathbf{c}^T\mathbf{u}$. Differentiate the equations with respect to $p_i$:

```math
\mathbf{A}\,\frac{\partial\mathbf{u}}{\partial p_i} = \frac{\partial\mathbf{b}}{\partial p_i} - \frac{\partial\mathbf{A}}{\partial p_i}\mathbf{u}
```

Solving this for each $i$ would again need $d$ solves. But we do not want $\partial\mathbf{u}/\partial p_i$, only its product with $\mathbf{c}$. So define one vector $\boldsymbol\lambda$ by

$$
\mathbf{A}^T\boldsymbol\lambda = \mathbf{c}
$$

Then $`\mathbf{c}^T\partial\mathbf{u}/\partial p_i = \boldsymbol\lambda^T\mathbf{A}\,\partial\mathbf{u}/\partial p_i`$, and

```math
\frac{\partial J}{\partial p_i} = \boldsymbol\lambda^T\left(\frac{\partial\mathbf{b}}{\partial p_i} - \frac{\partial\mathbf{A}}{\partial p_i}\mathbf{u}\right)
```

The *adjoint* vector $\boldsymbol\lambda$ does not depend on $i$. One flow solve and one adjoint solve give the whole gradient, for ten variables or ten thousand. For a nonlinear solver $\mathbf{A}$ is the Jacobian at the converged state, and the rest is the same. This idea made aerodynamic shape optimization possible (Jameson, 1988). [Backpropagation](../fundamentals/neural_networks.md) in a neural network is the same trick.

What does $\boldsymbol\lambda$ mean? If the equation at point $j$ is disturbed by a small source $\delta b_j$, the objective changes by $`\lambda_j\,\delta b_j`$. It is a map of where the objective is sensitive.

### A Pad with Two Gaps

**Example.** The pressure $P$ in a thin film obeys $(H^3P')' = H'$, where $H$ is the gap in units of its smallest value and lengths are divided by the pad length. The load is $`W = \int_0^1P\,dx`$. Take two halves with the gaps $H_1 = a$ and $H_2 = 1$. The only unknown is the pressure $P$ in the middle. The flow $H - H^3P'$ must be the same in both halves:

$$
a - 2a^3P = 1 + 2P \quad\Rightarrow\quad P = \frac{a - 1}{2(a^3 + 1)}
$$

and the pressure is a triangle, so $W = P/2$. For $a = 2$: $P = 1/18 = 0.0556$ and $W = 0.0278$.

Now the adjoint. The equation is $AP = b$ with $A = 2(a^3 + 1) = 18$ and $b = a - 1$, and $W = cP$ with $c = \tfrac12$. So $\lambda = c/A = 1/36$. With $\partial b/\partial a = 1$ and $\partial A/\partial a = 6a^2 = 24$,

$$
\frac{\partial W}{\partial a} = \frac1{36}\left(1 - 24 \cdot
\frac1{18}\right) = -0.00926
$$

Differentiating $W(a)$ directly gives the same. The front gap is too wide and should be reduced.

### A Hundred Gaps

With 100 cells, start from the best straight wedge and follow the gradient, with a method that also learns the curvature on the way (L-BFGS; Nocedal and Wright, 2006).

![Gap and pressure of the best taper, after five iterations and at the optimum, and the load during the iteration](../../../scripts/algorithms/adjoint_slider_bearing/bearing_optimization.png)

The optimizer knows nothing of steps, and builds one: a gap of $1.87$ over the first 72 cells and $1$ behind. The load rises from $0.0267$ to $0.0344$, by 29%. The exact optimum has the gap $1 + \sqrt3/2 = 1.866$ up to $x = 0.718$, and the same load. It took 77 evaluations of load and gradient, or 154 linear solves. With finite differences it would have been 7777.

Two warnings belong to this success.

*The optimum is only as good as the question.* The figure below runs both pads at gaps they were not designed for. Below about a third of the design gap the plain wedge is better. If the pad has to work under several conditions, the objective must contain all of them, for example as a weighted sum.

![Load of both pads at other gaps, relative to the best possible load at that gap](../../../scripts/algorithms/adjoint_slider_bearing/bearing_off_design.png)

*The optimizer exploits every weakness of the model.* If the turbulence model misses a separation, the optimizer will find the shape for which it does. Check the final design on a finer grid and with another model.

A gradient also leads only to the next local optimum. Different starting points help, and so do the methods of the next section.

## Letting a Model Propose

Many solvers have no adjoint, or the objective is too rough for one. With few variables, one can then fit a surrogate to the runs made so far and ask it where to go. [Kriging](../../numerical/surrogates/kriging.md) is well suited, since at every point it gives a prediction $\hat y$ and an uncertainty $\hat s$.

Going to the lowest prediction is too greedy: the search digs where it has already dug. Going to the largest uncertainty explores without aim. We need a fair exchange rate between the two.

Let $y_{\min}$ be the best value so far. A run that gives $y$ is an improvement of $\max(y_{\min} - y, 0)$. According to the model, $y$ is normally distributed with mean $\hat y$ and standard deviation $\hat s$. So write $`y = \hat y + \hat s\,t`$ with a standard normal $t$, and $z = (y_{\min} - \hat y)/\hat s$. There is an improvement if $t < z$, and its average is

```math
\mathrm{EI} = \int_{-\infty}^{z}\left(y_{\min} - \hat y - \hat s\,t\right)\varphi(t)\,dt
= (y_{\min} - \hat y)\,\Phi(z) + \hat s\,\varphi(z)
```

because $`\int_{-\infty}^zt\,\varphi(t)\,dt = -\varphi(z)`$. This is the *expected improvement* (Jones, Schonlau and Welch, 1998). The first term rewards a good prediction, the second one uncertainty.

**Example.** The best drag coefficient so far is $0.300$. At A the model predicts $0.299 \pm 0.0005$, at B $0.310 \pm 0.010$. For A, $z = 2$ and $\mathrm{EI} = 0.001 \times 0.977 + 0.0005 \times 0.054 = 0.00100$. For B, $z = -1$ and $\mathrm{EI} = -0.010 \times 0.159 + 0.010 \times 0.242 = 0.00083$. The nearly certain gain of one count is worth about as much as a gamble at a place whose prediction is ten counts worse. Neither purely greedy nor purely curious search would have seen that.

![Surrogate and expected improvement during a search, and the gap to the optimum against the number of runs](../../../scripts/algorithms/bayesian_optimization/bayesian_optimization.png)

The top rows follow a search in one variable. The function has a false minimum of $0.295$ and a true one of $0.270$. With three samples the model is hopeless and the criterion spreads its bets. After five more runs it has found the right valley. At the bottom, the median distance to the optimum over ten repetitions is $1.6 \times 10^{-7}$ after 15 runs, where random search has $5.6 \times 10^{-3}$. In two variables, after 30 runs, it is $0.006$ against $2.1$.

This procedure is called *Bayesian optimization*. A few points about its use:

- Start with a [spread-out design](../../numerical/surrogates/one_stage_sampling.md), often five to ten runs per variable. With fewer, the uncertainty itself is not to be trusted.
- Stop when the largest expected improvement is smaller than anything that matters, say half a drag count.
- A constraint, such as a minimum lift, gets a surrogate of its own. Multiply the EI by the probability that the constraint is met.
- Failed runs should be entered as failures and not left out, or the search will return to the same place.
- If a cheaper, less accurate solver exists, combine both as in [hierarchical kriging](../../numerical/surrogates/hierarchical_kriging.md). It helps only when the errors of the cheap one vary slowly.

With growing dimension the method fades. The volume to be explored grows exponentially, while the uncertainty tells less and less. Beyond about twenty variables use gradients, or first reduce the variables: by a [sensitivity analysis](../automotive_aerodynamics/deformation_parameters.md#which-parameters-matter), or by a shape basis learned from existing designs, as in [Machine Learning on CAD Geometry](../geometry/ml_on_cad.md).

If a run costs seconds, none of this is needed. An evolution strategy that learns the shape of the landscape, CMA-ES (Hansen and Ostermeier, 2001), is hard to beat for rough functions, at the price of thousands of runs.

## Two Objectives

Low drag and high downforce exclude each other. There is then no best design, but a set of designs in which nothing can be improved without giving something up, the *Pareto front*.

Design A with $C_d = 0.30$, $C_l = 0.10$ beats B with $0.31$, $0.12$, if both should be small. C with $0.28$, $0.15$ neither beats A nor is beaten by it. The front consists of A and C.

One can minimize $w_1C_d + w_2C_l$ for several weights. That finds only those parts of the front that bulge towards the origin. Holding one objective below a limit and minimizing the other finds them all, as do genetic algorithms that carry along a whole population of compromises (NSGA-II; Deb et al., 2002). Show the decision makers the front and not a weighted sum. The weights are the decision.

## Control Instead of Shape

Sometimes the design is not a shape but a rule: how strongly to blow or suck, given the present sensor readings. The number of possible rules is enormous, and an action pays off only later. *Reinforcement learning* handles this by trial. The rule is a network. It is run many times in the simulation, and actions that were followed by better results become more probable.

Rabault et al. (2019) used it to control two small jets on a cylinder at $Re = 100$, in two dimensions, and lowered the drag by about 8%. The method makes sense where the simulation is cheap enough to be repeated very often and a feedback rule is needed. For a fixed shape the methods above are the cheaper way.

## Which Method?

| Situation | Method |
| --- | --- |
| Adjoint available, smooth objective | gradient method, several starts |
| No gradient, up to about 20 variables, hours per run | Bayesian optimization |
| No gradient, seconds per run | evolution strategy |
| Two accuracies of solver | [multi-fidelity surrogate](../../numerical/surrogates/hierarchical_kriging.md) |
| Feedback control | reinforcement learning, or a [reduced model](../../numerical/rom/rom.md) with classical control |

The limits in the table are rules of thumb.

## Related Scripts

- [Adjoint Optimization of a Slider Bearing](../../../scripts/algorithms/adjoint_slider_bearing/): computes the adjoint gradient, compares it with finite differences and finds Rayleigh's step.
- [Bayesian Optimization](../../../scripts/algorithms/bayesian_optimization/): runs expected improvement on a drag-like function and on a test function with two variables.
- [Hierarchical Kriging](../../../scripts/algorithms/hierarchical_kriging_multifidelity/): combines a cheap and an expensive model.

## Exercises

1. For the pad with two halves, find the best front gap $a$ and its load. How much is lost against Rayleigh's optimum of $0.0344$, where the position of the step is free?

   <details><summary>Answer</summary>

   Setting the derivative of $(a - 1)/(a^3 + 1)$ to zero gives $a^3 + 1 = 3a^2(a - 1)$, or $2a^3 - 3a^2 - 1 = 0$, with the solution $a = 1.678$. The load is $W = 0.678/(4 \cdot 5.72) = 0.0296$, which is 14% less.

   </details>

2. A drag solver is converged to $10^{-4}$ relative to the drag. Design variables are scaled so that the drag changes by about 10% over their range of 1, with similar curvature. Which step would you use for one-sided differences, and how accurate is the gradient?

   <details><summary>Answer</summary>

   With $J \approx 1$, the noise contributes about $10^{-4}/h$ and the formula about $`\tfrac12 \cdot 0.1\,h`$. They are equal at $h = \sqrt{10^{-4}/0.05} = 0.045$. Each is then $0.0022$, together about 4% of a slope of $0.1$. Good enough for a direction, not for the last steps of an optimization.

   </details>

3. The best value so far is $0.300$. The model predicts $0.302 \pm 0.002$ at a new point. Compute the expected improvement in drag counts. A run costs as much as a gain of $0.1$ count is worth. Do you run it?

   <details><summary>Answer</summary>

   $z = -1$, and $\mathrm{EI} = -0.002 \cdot 0.1587 + 0.002 \cdot 0.2420 = 0.000167$, or $0.17$ counts. Yes, although the prediction is worse than the best design.

   </details>

4. Five designs have $(C_d, C_l) = (0.27, 0.16)$, $(0.28, 0.12)$, $(0.29, 0.13)$, $(0.30, 0.08)$, $(0.31, 0.05)$. Which are on the Pareto front, if both are to be small? Which one minimizes $`C_d + 0.3\,C_l`$?

   <details><summary>Answer</summary>

   $(0.29, 0.13)$ is beaten by $(0.28, 0.12)$. The other four form the front. The weighted sums of these are $0.318$, $0.316$, $0.324$ and $0.325$, so the second design wins. With a weight of $0.5$ they are $0.350$, $0.340$, $0.340$ and $0.335$, and the last one does. The answer lies in the weight.

   </details>

## References

- K. Deb, A. Pratap, S. Agarwal and T. Meyarivan, "A fast and elitist multiobjective genetic algorithm: NSGA-II", *IEEE Transactions on Evolutionary Computation* 6(2), 182–197, 2002.
- A. I. J. Forrester, A. Sóbester and A. J. Keane, *Engineering Design via Surrogate Modelling: A Practical Guide*, Wiley, 2008.
- N. Hansen and A. Ostermeier, "Completely derandomized self-adaptation in evolution strategies", *Evolutionary Computation* 9(2), 159–195, 2001.
- A. Jameson, "Aerodynamic design via control theory", *Journal of Scientific Computing* 3(3), 233–260, 1988.
- D. R. Jones, M. Schonlau and W. J. Welch, "Efficient global optimization of expensive black-box functions", *Journal of Global Optimization* 13(4), 455–492, 1998.
- J. Nocedal and S. J. Wright, *Numerical Optimization*, 2nd ed., Springer, 2006.
- J. Rabault, M. Kuchta, A. Jensen, U. Réglade and N. Cerardi, "Artificial neural networks trained through deep reinforcement learning discover control strategies for active flow control", *Journal of Fluid Mechanics* 865, 281–302, 2019.
- Lord Rayleigh, "Notes on the theory of lubrication", *Philosophical Magazine* 35(205), 1–12, 1918.
- B. Shahriari, K. Swersky, Z. Wang, R. P. Adams and N. de Freitas, "Taking the human out of the loop: A review of Bayesian optimization", *Proceedings of the IEEE* 104(1), 148–175, 2016.
