# Kriging

In the 1950s the mining engineer Danie Krige had to estimate how much gold lay between a few boreholes in South Africa. The cores told him the exact content at a few places. The question was not only what to expect in between, but also how far to trust the answer before digging a shaft.

A designer with a few expensive simulations is in the same position. *Kriging* gives a prediction at every point together with an estimate of its error. The second part is what sets it apart from other [surrogates](intro.md): the model says where it is ignorant, and this tells us where to run the next simulation. In machine learning the same method is called Gaussian process regression (Rasmussen and Williams, 2006).

## Functions Drawn at Random

The central idea takes some getting used to. The simulation is not random: run it twice, and it gives the same answer. But *before* it has been run we do not know the answer, and we can express what we expect by imagining that the function was drawn at random from a large collection. Then each run throws away all functions that disagree with it.

![Random functions of a Gaussian process, and random functions that pass through five samples](../../../scripts/algorithms/kriging_interpolation/gaussian_process_draws.png)

On the left are six functions from such a collection. All of them vary smoothly and stay within a certain range. On the right are six that also pass through five known values. They agree at the samples and spread out in between. Their average is the prediction. Their spread is the uncertainty.

To describe the collection we write

$$
y(x) = \beta + z(x)
$$

with an unknown constant $\beta$ and a random part $z$ of mean zero. The random part is a *Gaussian process*: its values at any set of points follow a joint normal distribution. All values have the same variance $\sigma^2$, and two values are correlated the more strongly, the closer their points are:

```math
\mathrm{Cov}\left[z(x), z(\tilde{x})\right] = \sigma^2 R(|x - \tilde{x}|)
```

The function $R$ is the *correlation function*. It equals 1 at distance zero and falls towards zero at large distance. A simple choice is the Gaussian, $R(h) = e^{-\theta h^2}$. The parameter $\theta$ sets how quickly the function forgets: the correlation has dropped to one half at the distance $\sqrt{\ln2/\theta}$.

The whole model has three unknown numbers, $\beta$, $\sigma^2$ and $\theta$. The data will determine all of them.

## The Best Weights

We look for a prediction that is a weighted sum of the known values, $\hat y(x) = \sum_i\lambda_iy_i$. Two demands fix the weights.

*It should be right on average*, whatever $\beta$ is. The average of $\hat y$ is $\beta\sum\lambda_i$, so the weights must add up to one.

*Its mean squared error should be as small as possible.* Let $R$ also denote the matrix of correlations between the samples, and $r(x)$ the vector of correlations between the samples and the new point. Since the weights add to one, $\beta$ cancels from the error, and

```math
\mathbb{E}\left[(\hat y - y)^2\right] = \sigma^2\left(1 + \lambda^TR\lambda - 2\lambda^Tr\right)
```

Minimizing this under the constraint, with a Lagrange multiplier $\mu$, gives a linear system:

```math
\begin{pmatrix} R & \mathbf{1} \\ \mathbf{1}^T & 0 \end{pmatrix}
\begin{pmatrix} \lambda \\ \mu \end{pmatrix} =
\begin{pmatrix} r(x) \\ 1 \end{pmatrix}
```

where $\mathbf{1}$ is a column of ones. Solving it and collecting terms gives the prediction in a form that is easier to read:

```math
\hat{y}(x) = \hat\beta + r(x)^T R^{-1}\left(\mathbf{y} - \mathbf{1}\hat{\beta}\right),
\qquad
\hat{\beta} = \frac{\mathbf{1}^T R^{-1}\mathbf{y}}{\mathbf{1}^T R^{-1}\mathbf{1}}
```

It starts from the estimated mean and adds a correction for each sample, which counts only as far as the correlation reaches. Far from all samples the prediction returns to $\hat\beta$. At a sample it returns the sample, because $r$ is then a column of $R$.

The error left over with these best weights is

```math
\hat s^2(x) = \sigma^2\left(1 - r^T R^{-1} r + \frac{\left(1 - \mathbf{1}^T R^{-1} r\right)^2}{\mathbf{1}^T R^{-1}\mathbf{1}}\right)
```

The first part is the variance of $z$ minus what the samples explain. The last part is the price for not knowing $\beta$. At a sample $\hat s = 0$.

### Two Samples by Hand

**Example.** Two runs gave $y = 1$ at $x = 0$ and $y = 3$ at $x = 1$. Take $\theta = 1$, so the correlation between them is $\rho = e^{-1} = 0.368$. By symmetry $\hat\beta = 2$. The deviations from it are $-1$ and $+1$, and applying $R^{-1}$ to them just divides by $1 - \rho = 0.632$:

$$
\hat y(x) = 2 + \frac{e^{-(1 - x)^2} - e^{-x^2}}{0.632}
$$

In the middle the two bumps cancel and $\hat y = 2$. At $x = 0.25$ they are $0.570$ and $0.939$, and $\hat y = 2 - 0.370/0.632 = 1.415$. The corresponding weights are $0.79$ and $0.21$.

For the uncertainty, the bracket above is $0.126$ in the middle and $0.067$ at $x = 0.25$. The variance is estimated below as $\sigma^2 = 1/(1 - \rho) = 1.58$. So the prediction in the middle is $2.00 \pm 0.45$, one standard error. Whether to believe this $0.45$ is another matter. It rests on two samples and on a value of $\theta$ that we simply assumed.

## Letting the Data Choose

How probable are the observed values, if the model has certain parameters? That is the *likelihood*, and we choose the parameters that make it largest. For fixed $\theta$ the best $\beta$ is the $\hat\beta$ above, and the best variance is

```math
\hat{\sigma}^2 = \frac{1}{N}(\mathbf{y} - \mathbf{1}\hat{\beta})^T R^{-1}(\mathbf{y} - \mathbf{1}\hat{\beta})
```

Inserting both leaves a function of $\theta$ alone, up to a constant:

```math
\ln L_c(\theta) = -\frac{N}{2}\ln\hat{\sigma}^2(\theta) - \frac{1}{2}\ln\det R(\theta)
```

The first term asks for a model that explains the data with little variance. The second rewards the flexible smooth models only as far as the data need them. The maximum has to be found numerically, and there may be several.

The next figure does this for nine equally spaced samples of the function $(6x - 2)^2\sin(12x - 4)$. The correlation function is a cubic,

```math
R(h) = \begin{cases}
1 - 6(\theta h)^2 + 6(\theta h)^3 & \theta h < 0.5, \\
2(1 - \theta h)^3 & 0.5 \le \theta h < 1, \\
0 & \theta h \ge 1,
\end{cases}
```

which is exactly zero beyond the distance $1/\theta$.

![Likelihood against the correlation parameter, and predictions with too long, best and too short a correlation](../../../scripts/algorithms/kriging_interpolation/kriging_interpolation.png)

The maximum lies at $\theta = 2.03$, with $\hat\beta = 3.87$ and $\hat\sigma^2 = 53.7$. Each sample then influences points up to $0.49$ away. The error of the prediction is $0.28$, and the true curve stays inside the band $\hat y \pm 2\hat s$ everywhere.

With $\theta = 1.75$ the correlation is too long. The model tries to be smoother than the data allow, overshoots, and has an error of $0.66$. With $\theta = 5$ it is too short. Between the samples the model sags back towards the mean, its band swells, and the error is $0.47$. For $\theta \ge 8$ the samples would no longer touch each other at all, and the prediction would be a flat line with spikes.

Maximum likelihood does not promise the smallest error. Here $\theta = 2.5$ would have given $0.19$. The likelihood cannot know this, since it sees only the samples.

### Too Few Samples

With very few samples the likelihood goes wrong in a systematic way. For two samples the formula can be worked out:

$$
\ln L_c = \frac12\ln \frac{1 - \rho}{1 + \rho}
$$

It is largest for $\rho = 0$. Two different values are always best explained by two *independent* draws, so the likelihood asks for an infinitely short correlation, whatever the values are. With three to five samples this tendency can still win. The model then consists of spikes on a flat line. It shows up in [the first step of adaptive sampling](adaptive_sampling.md#watching-it-work) and ruins [hierarchical kriging with three samples](hierarchical_kriging.md#how-many-samples-does-it-take). The practical protection is a lower limit on the correlation length, for example the spacing of the samples.

## A Confident Mistake

The band $\hat y \pm 2\hat s$ should contain about 95% of the truth. That holds if the function really looks like a draw from the process, with the estimated parameters. Now take five samples of the same function that happen to miss the valley:

![Five samples miss the valley, and the true function lies far outside the confidence band](../../../scripts/algorithms/kriging_interpolation/kriging_missed_valley.png)

The five values suggest a gentle curve. The likelihood therefore picks a long correlation, and the band is narrow. The truth lies outside it over 67% of the interval. The model does not know what it has not seen, and it has no way to suspect it.

The band describes the uncertainty *given that the model is right*. It treats $\theta$ and $\sigma^2$ as exact, so with few samples it is generally too narrow. A test is the leave-one-out error divided by the predicted standard error at the same point. Values beyond $\pm3$ mean that the band cannot be trusted (Jones, Schonlau and Welch, 1998).

## Choosing the Correlation

| Correlation | Formula | Functions are |
| --- | --- | --- |
| Exponential | $e^{-\theta h}$ | continuous but jagged |
| Matérn 3/2 | $`(1 + \sqrt{3}\theta h)\,e^{-\sqrt{3}\theta h}`$ | once differentiable |
| Matérn 5/2 | $\left(1 + \sqrt{5}\theta h + \frac{5}{3}\theta^2 h^2\right)e^{-\sqrt{5}\theta h}$ | twice differentiable |
| Cubic | see above | twice differentiable |
| Gaussian | $e^{-\theta h^2}$ | infinitely differentiable |

![Six correlation functions for three values of theta](../../../scripts/algorithms/correlation_functions/correlation_functions.png)

What matters is the shape near distance zero. A curve that starts flat gives smooth functions, and a curve that starts with a corner gives jagged ones (Stein, 1999). The Gaussian assumes extreme smoothness. For most simulation outputs Matérn 5/2 is a safer assumption.

Smoothness also has a numerical price. If the correlation is long, neighbouring rows of $R$ become almost equal.

![Condition number of the correlation matrix against theta for four correlation functions](../../../scripts/algorithms/condition_number_of_the_correlation_matrix/condition_number_of_the_correlation_matrix.png)

For ten points on $[0, 1]$ and $\theta = 1$ the condition number is $3\times10^{14}$ for the Gaussian and $3\times10^4$ for the cubic spline. (The cubic spline in this figure and the one before reaches twice as far as the cubic above at the same $\theta$.) Beyond about $10^{16}$ no digit of the solution is reliable.

The usual repair is a small number $\epsilon$ added to the diagonal of $R$, called the *nugget*. A value of $10^{-10}$ to $10^{-6}$ is enough for this purpose. A larger nugget models noise: $\epsilon$ is then the ratio of the noise variance to $\sigma^2$, and the prediction no longer passes through the data. For noisy simulations it is estimated together with $\theta$. The effect is the same as [smoothing in radial basis functions](radial_basis_functions.md#noisy-data).

### Several Inputs

With $d$ inputs each one gets its own parameter,

```math
R(x, \tilde{x}) = \exp\left(-\sum_{k=1}^{d}\theta_k (x_k - \tilde{x}_k)^2\right)
```

A small $\theta_k$ says that the output hardly changes with input $k$. The fitted values therefore show which inputs matter, and the unimportant ones hardly cost samples. The price is a search for the maximum in $d$ dimensions, where each trial needs a factorization of $R$, about $N^3/3$ operations.

## Trends

The constant $\beta$ can be replaced by a sum of known functions, $\beta_1f_1(x) + \dots + \beta_Kf_K(x)$. The column of ones becomes a matrix $F$ with the values of these functions at the samples, and the same formulas hold:

```math
\hat{y}(x) = f(x)^T\hat{\beta} + r(x)^T R^{-1}\left(\mathbf{y} - F\hat{\beta}\right),
\qquad
\hat{\beta} = \left(F^T R^{-1} F\right)^{-1} F^T R^{-1} \mathbf{y}
```

With a constant it is called *ordinary* kriging, with polynomials *universal* kriging, and with a mean that is known beforehand *simple* kriging. Ordinary kriging is the usual choice. A polynomial trend takes over outside the samples and can run away. A trend that carries real knowledge is another matter, and a cheap simulation can provide one. That is [hierarchical kriging](hierarchical_kriging.md).

The prediction is a constant plus a weighted sum of correlation functions centred at the samples. So kriging is at the same time an [RBF interpolant](radial_basis_functions.md) with a constant added. The curve is the same. What the statistical view adds is the band around it and the likelihood.

## Limits

The matrix is full, and beyond some ten thousand samples the cost becomes prohibitive without approximations. The model assumes the same smoothness everywhere. A response that is flat in one half of the design space and has a shock in the other violates this, and one $\theta$ cannot serve both. And as the missed valley shows, no formula replaces a sensible set of samples.

## Related Scripts

- [Kriging Interpolation](../../../scripts/algorithms/kriging_interpolation/): fits the nine-sample example, draws the random functions and shows the missed valley.
- [Correlation Functions](../../../scripts/algorithms/correlation_functions/): plots the correlation functions of the table.
- [Condition Number of the Correlation Matrix](../../../scripts/algorithms/condition_number_of_the_correlation_matrix/): computes the condition number against $\theta$.
- [Bayesian Optimization](../../../scripts/algorithms/bayesian_optimization/): uses the prediction and its error to search for a minimum.
- [Learning Paradigms on Flow Data](../../../scripts/plots/ml_learning_paradigms/): places regression among other tasks of machine learning.
- [Adaptive Sampling with Kriging](../../../scripts/algorithms/adaptive_sampling_kriging/): grows a kriging surrogate of a two-dimensional test function from an 8-point Latin hypercube to 40 samples by adding one point at a time, once by maximizing the kriging mean squared error and once by maximizing a leave-one-out cross-validation error indicator times the kriging standard deviation, and compares both with one-shot maximin Latin hypercubes of the same size.
- [Hierarchical Kriging for Multi-Fidelity Data](../../../scripts/algorithms/hierarchical_kriging_multifidelity/): fits a hierarchical kriging model to the one-dimensional Forrester test case, using a kriging model of 11 cheap low-fidelity samples as the trend of a kriging model of a few expensive high-fidelity samples, and compares it with ordinary kriging of the high-fidelity samples alone.

## Exercises

**Exercise 1.** For the Gaussian correlation $R(h) = \exp(-\theta h^2)$ with $\theta = 10$, compute $R(0.125)$ and $R(0.5)$, and the distance $h_{1/2}$ at which the correlation drops to $0.5$. How does $h_{1/2}$ change if $\theta$ is multiplied by 4?

<details>
<summary>Answer</summary>

$R(0.125) = e^{-0.15625} = 0.8553$ and $R(0.5) = e^{-2.5} = 0.0821$. From $\exp(-\theta h^2) = 1/2$, $h_{1/2} = \sqrt{\ln 2/\theta} = 0.2633$. Multiplying $\theta$ by 4 halves $h_{1/2}$, to $0.1316$. So $\theta$ behaves like an inverse squared length scale: larger $\theta$ means faster decay of correlation.

</details>

**Exercise 2.** Repeat the two-sample example with $\theta = 4$. Find $\hat y$ at $x = 0.25$, the variance $\hat\sigma^2$, and the standard error in the middle. Which value of $\theta$, 1 or 4, has the higher likelihood?

<details>
<summary>Answer</summary>

Now $\rho = e^{-4} = 0.0183$. At $x = 0.25$ the correlations are $e^{-0.25} = 0.7788$ and $e^{-2.25} = 0.1054$, so $`\hat y = 2 - 0.6734/0.9817 = 1.314`$, closer to the first sample than before because the correlation is shorter. The variance is $`\hat\sigma^2 = 1/(1 - \rho) = 1.019`$. The bracket in the middle is $0.773$, so $`\hat s = \sqrt{0.773\times1.019} = 0.89`$, twice as large. The likelihoods are $`\frac12\ln\frac{0.6321}{1.3679} = -0.386`$ and $`\frac12\ln\frac{0.9817}{1.0183} = -0.018`$. The shorter correlation wins, as it always does with two samples.

</details>

**Exercise 3.** With the cubic correlation function of the nine-sample example and $\theta = 2.5$, compute the correlation between samples at lags $h = 0, 0.125, 0.25, 0.375, 0.5$. How many nonzero entries does the $9 \times 9$ matrix $R(\theta)$ have?

<details>
<summary>Answer</summary>

With $\xi = \theta h$:

| $h$ | 0 | 0.125 | 0.25 | 0.375 | 0.5 |
| --- | --- | --- | --- | --- | --- |
| $\xi$ | 0 | 0.3125 | 0.625 | 0.9375 | 1.25 |
| $R$ | 1 | $1 - 6\xi^2 + 6\xi^3 = 0.59717$ | $2(1 - \xi)^3 = 0.10547$ | $2(1 - \xi)^3 = 0.00049$ | 0 |

Only lags of up to three spacings are nonzero, so $R$ is banded with half-bandwidth 3. It has $9 + 2(8 + 7 + 6) = 51$ nonzeros out of 81. Compactly supported correlations give sparse, better-conditioned matrices.

</details>

**Exercise 4.** Three samples lie at $x = 0$, $0.5$ and $1$, with $R(h) = e^{-2h^2}$. The kriging weights for $x = 0.25$ are $0.484$, $0.677$ and $-0.161$. Check that they satisfy the constraint. Why can a weight be negative, and what follows for predictions of a positive quantity?

<details>
<summary>Answer</summary>

The sum is $0.484 + 0.677 - 0.161 = 1.000$. The far sample lies behind the middle one. If the far value is high compared with the middle one, the function rises to the right, and so it is probably lower on the left. The negative weight expresses this slope. A weighted sum with negative weights can leave the range of the data. A drag or a density predicted by kriging can therefore become negative. Fitting the logarithm avoids that.

</details>

**Exercise 5.** Prove the interpolation property using the kriging system: at a sample point $x = x^{(i)}$, show that $\lambda = e_i$, $\mu = 0$ solves the system, so $\hat{y}(x^{(i)}) = y_i$, and that the MSE formula gives zero.

<details>
<summary>Answer</summary>

At $x^{(i)}$ the correlation vector is column $i$ of $R$, $r = R e_i$, and $f(x^{(i)}) = F^T e_i$ (row $i$ of $F$ as a column). Then $R e_i + F \cdot 0 = r$ and $F^T e_i = f$, so $(\lambda, \mu) = (e_i, 0)$ solves the system. The saddle-point matrix is nonsingular when $R$ is positive definite and $F$ has full column rank, so the solution is unique and $\hat{y}(x^{(i)}) = e_i^T Y = y_i$.

For the error, write $M$ for the saddle-point matrix. Then $M^{-1}(r, f)^T = (e_i, 0)^T$, so the quadratic form equals $(r, f)^T(e_i, 0)^T = r_i = R(0) = 1$, and $\mathrm{MSE} = \sigma^2(1 - 1) = 0$.

</details>

## References

- D. G. Krige, "A statistical approach to some basic mine valuation problems on the Witwatersrand", *Journal of the Chemical, Metallurgical and Mining Society of South Africa* 52(6), 119–139, 1951.
- G. Matheron, "Principles of geostatistics", *Economic Geology* 58(8), 1246–1266, 1963.
- J. Sacks, W. J. Welch, T. J. Mitchell and H. P. Wynn, "Design and analysis of computer experiments", *Statistical Science* 4(4), 409–423, 1989.
- N. A. C. Cressie, *Statistics for Spatial Data*, revised ed., Wiley, 1993.
- D. R. Jones, M. Schonlau and W. J. Welch, "Efficient global optimization of expensive black-box functions", *Journal of Global Optimization* 13(4), 455–492, 1998.
- M. L. Stein, *Interpolation of Spatial Data: Some Theory for Kriging*, Springer, 1999.
- T. J. Santner, B. J. Williams and W. I. Notz, *The Design and Analysis of Computer Experiments*, Springer, 2003.
- C. E. Rasmussen and C. K. I. Williams, *Gaussian Processes for Machine Learning*, MIT Press, 2006.
- A. I. J. Forrester, A. Sóbester and A. J. Keane, *Engineering Design via Surrogate Modelling: A Practical Guide*, Wiley, 2008.
