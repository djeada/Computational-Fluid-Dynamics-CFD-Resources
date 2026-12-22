# Surrogate Models in CFD

One simulation of a car takes a night on a cluster. A designer who wants to vary five shape parameters would like a thousand answers by lunchtime. The way out is to run a few dozen simulations, fit a cheap function through the results, and ask the function instead. Such a function is called a **surrogate model**, a metamodel or a response surface.

The idea is simple, and so is the danger. The function always answers, also where it knows nothing. This note compares the main kinds of surrogate on one small example, shows how to find out whether an answer can be trusted, and explains why everything becomes hard when the number of inputs grows.

A surrogate sees only numbers going in and a number coming out. It knows nothing about the Navier–Stokes equations. [Reduced-order models](../rom/rom.md) are different: they shrink the equations themselves.

## The Task

Collect the inputs in a vector $x$ with $d$ entries, for example an angle of attack and four shape parameters, each scaled to the range from 0 to 1. One run returns an output such as the drag coefficient,

$$
y = f(x)
$$

The function $f$ exists, but each value costs hours. With a budget of $N$ runs we choose points $x^{(1)}, \dots, x^{(N)}$, compute $y_i = f(x^{(i)})$, and build a cheap function $\hat y(x)$ that stays close to $f$ everywhere, not only at the samples. Closeness is measured by the root-mean-square error over the design space,

```math
\varepsilon_{\mathrm{RMS}} = \left(\int_{[0,1]^d} \left(\hat{y}(x) - f(x)\right)^2 dx\right)^{1/2}
```

which in practice is estimated from test points that the fit has not seen. An error has a meaning only beside something else: the variation of $f$, or the accuracy the user needs. In aerodynamics the natural unit is the *drag count*, $10^{-4}$ in $C_D$ for aircraft and usually $10^{-3}$ for road vehicles. Say which one you mean.

## Three Fits to the Same Data

Suppose eight runs have been made along a single input. The black curve is the truth, which in real life nobody sees. It is a standard test function, $f(x) = (6x - 2)^2\sin(12x - 4)$, that has a gentle part, a valley and a steep rise.

![Eight samples fitted by a quadratic, a polynomial of degree 7 and a radial basis function](../../../scripts/algorithms/radial_basis_functions/surrogate_families.png)

**A quadratic** has three coefficients, so it cannot pass through eight points. Least squares finds the best compromise, and the compromise misses the valley completely. Its error is $3.70$. More runs would not help, because no quadratic has this shape.

**A polynomial of degree 7** has eight coefficients and passes through every point. Its error at the samples is zero. Between them it swings, most of all near the ends, and its error is $1.18$.

**A radial basis function** also passes through every point. It is a sum of eight bumps, one at each sample, with heights chosen to fit. A bump far away has no influence, so nothing swings, and the error is $0.30$.

The lesson is in the second case. *Zero error at the samples says nothing about the error between them.*

The families in common use differ in what they assume and what they return:

| Family | Form | Fits exactly? | Tells its own error? | Suits |
| --- | --- | --- | --- | --- |
| Polynomial of degree 1 or 2 | sum of powers | no | regression statistics | screening, gentle trends |
| [Radial basis functions](radial_basis_functions.md) | sum of bumps at the samples | yes, or smoothed | no | scattered data, up to about ten inputs |
| [Kriging](kriging.md) | trend plus a random process tied to the data | yes, or smoothed | yes, $\hat s(x)$ | expensive runs, adaptive sampling, optimization |
| Polynomial chaos, sparse grids | orthogonal polynomials, structured points | depends | decay of the coefficients | uncertainty with known input distributions |
| [Neural networks](../../machine_learning/fundamentals/neural_networks.md) | nested nonlinear functions | no | only through ensembles | thousands of runs, whole flow fields |

## Finding the Error Without the Truth

The most direct check is a set of extra runs kept out of the fit. It is honest, and it is expensive, since those runs teach the model nothing.

*Leave-one-out cross-validation* uses the samples twice. Remove sample $i$, refit, and predict the removed value. The difference $`e_i = y_i - \hat{y}_{-i}(x^{(i)})`$ is an error at a point the model has not seen. Doing this for all samples seems to need $N$ fits. For radial basis functions and kriging it needs one. If the coefficients solve $A\mathbf{c} = \mathbf{y}$, then (Rippa, 1999)

```math
e_i = \frac{c_i}{(A^{-1})_{ii}}
```

[The note on radial basis functions](radial_basis_functions.md#leaving-one-out-for-free) derives this in three lines. For kriging, and for models with a polynomial trend, the same formula holds with the larger matrix that includes the trend, and with $\mathbf{c}$ replaced by the first $N$ entries of its solution.

**Example.** Take two samples, $y = 1$ at $x = 0$ and $y = 2$ at $x = 1$, and the bump $e^{-r^2}$. The matrix has ones on the diagonal and $e^{-1} = 0.3679$ beside it. Solving gives $\mathbf{c} = (0.3056, 1.8876)$, and the diagonal of the inverse is $1/(1 - e^{-2}) = 1.1565$. So $e_1 = 0.3056/1.1565 = 0.264$ and $e_2 = 1.8876/1.1565 = 1.632$. Check the second by hand: without that sample the model is $e^{-x^2}$, which predicts $0.368$ at $x = 1$. The error is $2 - 0.368 = 1.632$.

Leaving out a point at the edge turns interpolation into extrapolation, so the errors there look worse than they are. In general the estimate is slightly pessimistic, as each fit has one sample less.

### When the Test Set Comes from the Wrong Place

Cross-validation has a blind spot. It tests the model on points drawn from the same region as the training points.

![Surrogates trained on one design family and tested on another](../../../scripts/plots/cross_design_generalization/cross_design_generalization.png)

This synthetic example has two families of cars that occupy different corners of the design space. Model 1 was trained on family X. Cross-validation promises an error of 2.1 counts, here of $0.001$, and on new cars of family X it has 1.7. On family Y the error is 26.8. The model gave no warning. Nothing in the data of family X could have told it. A validation set must look like the questions that will be asked.

## From Inputs to Answers

A surrogate study usually runs like this.

1. *Define the inputs, their ranges and the output.* Scale all inputs to $[0, 1]$, so that distances mean the same in every direction.
2. *Choose the points.* A [space-filling design](one_stage_sampling.md) spreads the first runs evenly.
3. *Run the cases* with the same mesh family, settings and convergence criteria. Otherwise the surrogate learns the numerics. Keep a record of failed runs.
4. *Fit, and validate* on unseen data.
5. *Add runs* where the model is weakest ([Adaptive Sampling](adaptive_sampling.md)), or bring in a [cheaper simulation](hierarchical_kriging.md) for the general shape.
6. *Use it, and confirm the final answer with a real run.* An optimizer moves towards places where the model is optimistic, and these are often the places where it is wrong.

Real CFD outputs carry noise from incomplete convergence and from remeshing. A model that passes through every value then fits the noise as well. The cure is [to smooth](radial_basis_functions.md#noisy-data) by a controlled amount.

### What It Is Used For

*Optimization.* The model proposes a design, a real run checks it, and the model is refitted. With kriging this is called Bayesian optimization, described in [Optimization with CFD and Machine Learning](../../machine_learning/flow/optimization.md).

*Uncertainty.* If the inflow angle is known only to half a degree, how uncertain is the drag? Evaluate the surrogate for $100{,}000$ random angles and look at the spread.

*Sensitivity.* Which input matters most? Sobol indices divide the variance of the output among the inputs. In the synthetic drag model of [this script](../../../scripts/algorithms/sobol_sensitivity_analysis/) the rear window alone explains 47.5% of the variance, and 58.5% together with its interactions. The estimate takes 57,344 evaluations, which is hopeless with CFD and takes well under a second with a formula.

## The Curse of Dimensionality

A hundred points on a line are dense. The same hundred points in a square form a $10\times10$ grid. In a cube with ten dimensions they are lost. If each point stands for a small cube of side $\ell$, then $N\ell^d = 1$ and

```math
\ell = N^{-1/d}
```

For $N = 100$ this is $0.01$ on a line, $0.1$ in a square, and $0.63$ in ten dimensions. Each sample must then speak for nearly two thirds of the range of every input.

![Error of a radial basis function against the number of samples for 1, 2, 4 and 8 inputs](../../../scripts/algorithms/radial_basis_functions/curse_of_dimensionality.png)

The figure measures the effect with a smooth function, a sine wave in each input, all equally important. With one input, 16 samples give an error of half a percent. With two inputs, 64 samples give 2.6%. With four inputs it takes 512 samples to reach 4.2%. With eight, 512 samples still leave an error of 35%, and the first 16 were worse than using the mean value.

So how can people build surrogates with 10 or 20 inputs? Because in most real problems the inputs are not equally important. If only two of eight matter and the model knows it, the red curve becomes the green one. This is the reason to screen inputs first, to use few and well-chosen shape parameters, and to prefer models with a separate length scale for each input, as kriging has. Removing a useless input is worth more than doubling the number of runs.

## Related Scripts

- [Radial Basis Functions](../../../scripts/algorithms/radial_basis_functions/): computes the comparison of the three fits and the study of dimensions.
- [Cross-Design Generalization](../../../scripts/plots/cross_design_generalization/): trains on one synthetic design family and tests on another.
- [Sobol Sensitivity Analysis](../../../scripts/algorithms/sobol_sensitivity_analysis/): estimates sensitivity indices of a synthetic drag model and compares them with the exact values.
- [Kriging Interpolation](../../../scripts/algorithms/kriging_interpolation/): fits the same test function with a model that returns its own error.
- [Correlation Functions](../../../scripts/algorithms/correlation_functions/): plots six correlation functions used in kriging surrogate models (linear, exponential, Matérn 3/2, Matérn 5/2, cubic spline and Gaussian) for several values of the correlation parameter $\theta$.
- [Design Space Distribution via Sobol Sequences](../../../scripts/plots/design_space_distribution/): draws a four-dimensional scrambled Sobol design of 512 geometry variants and shows all of its 2D projections and 1D marginals in a scatter matrix, with the discrepancy of each projection compared against a random design of the same size.
- [RBF Shape Parameter Trade-Off](../../../scripts/plots/rbf_shape_parameter_tradeoff/): sweeps the shape parameter $\varepsilon$ of Gaussian and multiquadric radial basis function interpolants of Franke's 2D test function and plots the true error, Rippa's leave-one-out cross-validation (LOOCV) estimate of it, and the condition number of the interpolation matrix.

## Exercises

**Exercise 1.** An airfoil study has $d = 5$ shape parameters, and one RANS run costs 4 CPU-hours. How many runs, and CPU-hours, does a full factorial design with 3 levels per parameter need? With 5 levels? Compare with a Latin hypercube plan of $N = 50$ runs.

<details>
<summary>Answer</summary>

3 levels: $3^5 = 243$ runs, i.e. 972 CPU-hours. 5 levels: $5^5 = 3125$ runs, i.e. 12500 CPU-hours. The LHS plan needs 50 runs, i.e. 200 CPU-hours. Its cost does not grow exponentially with $d$.

</details>

**Exercise 2.** A full quadratic response surface in $d$ variables has $(d + 1)(d + 2)/2$ coefficients. How many are needed for $d = 5$, $10$ and $20$? Can a 50-sample data set support a quadratic fit for $d = 10$?

<details>
<summary>Answer</summary>

$d = 5$: 21 coefficients. $d = 10$: 66. $d = 20$: 231. With $N = 50 < 66$ samples, the least-squares problem for $d = 10$ is underdetermined, so a full quadratic cannot be fitted; a reduced polynomial, kriging or an RBF model is needed instead.

</details>

**Exercise 3.** A hold-out set of five CFD results has $y = (0.80, 0.95, 1.10, 1.22, 1.30)$, and the surrogate predicts $\hat{y} = (0.82, 0.93, 1.12, 1.18, 1.31)$. Compute RMSE, MAE and $R^2 = 1 - \sum(y - \hat{y})^2 / \sum(y - \bar{y})^2$.

<details>
<summary>Answer</summary>

The errors are $(0.02, -0.02, 0.02, -0.04, 0.01)$, and their squares sum to $0.0029$.

- RMSE $= \sqrt{0.0029/5} = 0.0241$.
- MAE $= 0.11/5 = 0.022$.
- $\bar{y} = 1.074$ and $\sum(y - \bar{y})^2 = 0.16352$, so $R^2 = 1 - 0.0029/0.16352 = 0.982$.

</details>

**Exercise 4.** In the dimension study, estimate the slope of the curve for four inputs between 128 samples (error $0.18$) and 512 samples (error $0.042$). How many samples would be needed for an error of 1%, if the slope stays the same?

<details>
<summary>Answer</summary>

The slope is $`\ln(0.18/0.042)/\ln 4 = 1.455/1.386 = 1.05`$, so the error falls about like $1/N$. From $0.042$ to $0.01$ is a factor of 4.2, which needs $`4.2^{1/1.05} = 3.9`$ times as many samples, about 2000. With one CPU-hour per run that is still possible. With a night per run it is not.

</details>

## References

- J. Sacks, W. J. Welch, T. J. Mitchell and H. P. Wynn, "Design and analysis of computer experiments", *Statistical Science* 4(4), 409–423, 1989.
- A. I. J. Forrester, A. Sóbester and A. J. Keane, *Engineering Design via Surrogate Modelling: A Practical Guide*, Wiley, 2008.
- N. V. Queipo, R. T. Haftka, W. Shyy, T. Goel, R. Vaidyanathan and P. K. Tucker, "Surrogate-based analysis and optimization", *Progress in Aerospace Sciences* 41(1), 1–28, 2005.
- T. W. Simpson, J. D. Peplinski, P. N. Koch and J. K. Allen, "Metamodels for computer-based engineering design: survey and recommendations", *Engineering with Computers* 17(2), 129–150, 2001.
- A. I. J. Forrester and A. J. Keane, "Recent advances in surrogate-based optimization", *Progress in Aerospace Sciences* 45(1–3), 50–79, 2009.
- D. R. Jones, M. Schonlau and W. J. Welch, "Efficient global optimization of expensive black-box functions", *Journal of Global Optimization* 13(4), 455–492, 1998.
- S. Rippa, "An algorithm for selecting a good value for the parameter c in radial basis function interpolation", *Advances in Computational Mathematics* 11(2–3), 193–210, 1999.
- D. Xiu and G. E. Karniadakis, "The Wiener–Askey polynomial chaos for stochastic differential equations", *SIAM Journal on Scientific Computing* 24(2), 619–644, 2002.
- H.-J. Bungartz and M. Griebel, "Sparse grids", *Acta Numerica* 13, 147–269, 2004.
- A. Saltelli, M. Ratto, T. Andres, F. Campolongo, J. Cariboni, D. Gatelli, M. Saisana and S. Tarantola, *Global Sensitivity Analysis: The Primer*, Wiley, 2008.
