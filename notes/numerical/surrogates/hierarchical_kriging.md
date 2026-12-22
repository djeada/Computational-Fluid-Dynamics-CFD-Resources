# Hierarchical Kriging and Variable-Fidelity Modelling

A fine-mesh simulation costs a night, and the budget allows four of them. A coarse mesh gives an answer in minutes. It is wrong, by an amount nobody knows. Should one throw the coarse answers away?

They are wrong in their values, but perhaps right in their *shape*. If the coarse model shows a dip in the drag at a certain angle, the fine model probably has one there too. *Variable-fidelity* methods take the shape from many cheap runs and the correct level from a few expensive ones. This note develops the simplest such method, hierarchical kriging. It shows a case in which four expensive runs beat twelve, and another in which the cheap model gains nothing and nobody is warned. It builds on [the note on kriging](kriging.md).

## Correcting a Cheap Model

Call the expensive result $y(x)$ and the cheap one $y_l(x)$. The oldest idea is to correct the cheap model at the points where both are known. One can add a correction, $\hat y = y_l + \delta$, or multiply by one, $\hat y = \gamma y_l$, and interpolate $\delta$ or $\gamma$ between the samples. An additive correction cannot repair a wrong amplitude economically. A multiplicative one fails where $y_l$ passes through zero.

Hierarchical kriging (Han and Görtz, 2012) uses both and lets the data decide the mixture:

```math
y(x) = \beta_0\,\hat y_l(x) + z(x)
```

First, ordinary kriging is fitted to the many cheap samples. Its prediction $\hat y_l$ is a smooth function that can be evaluated anywhere. Then a second kriging model is fitted to the few expensive samples, with $\hat y_l$ as its *trend*. The number $\beta_0$ scales the cheap model as a whole. The random part $z$ takes care of the rest.

Compare this with ordinary kriging, where the trend is a constant. Between the samples ordinary kriging falls back to a mean value. Hierarchical kriging falls back to the scaled cheap model, which is a far better guess, if the cheap model deserves it.

### A Scale by Hand

**Example.** Three expensive runs gave $\mathbf{y} = (1.2, 2.1, 3.3)$. The cheap model says $F = (1.0, 2.0, 3.0)$ at the same points. Ignore correlations for the moment, $R = I$. Then $\beta_0$ is the ordinary least-squares factor,

$$
\beta_0 = \frac{F^T\mathbf{y}}{F^TF} = \frac{1.2 + 4.2 + 9.9}{1 + 4 + 9} = \frac{15.3}{14} = 1.093
$$

The cheap model is 9% too low overall. What remains is $\mathbf{y} - \beta_0F = (0.107, -0.086, 0.021)$, less than a tenth of the original values. Only this small remainder has to be interpolated.

### The Prediction

The formulas are those of kriging with a trend, with one column $F$ that holds the cheap predictions at the expensive samples:

```math
\hat{y}(x) = \beta_0\,\hat{y}_l(x) + r(x)^T R^{-1}(\mathbf{y} - \beta_0 F),
\qquad
\beta_0 = \frac{F^T R^{-1} \mathbf{y}}{F^T R^{-1} F}
```

The error estimate is

```math
\hat s^2(x) = \sigma^2\left[1 - r^T R^{-1} r + \frac{\left(r^T R^{-1} F - \hat{y}_l(x)\right)^2}{F^T R^{-1} F}\right]
```

The prediction passes through all expensive samples. It need not pass through the cheap ones, and the two sets of points may lie anywhere. The parameter $\theta$ of the second model is found by maximum likelihood, as usual. Since each level is a complete kriging model, one can continue with a third and a fourth level.

In $\hat s$ there is no trace of the uncertainty of the cheap model itself. If its samples are sparse, the band is too narrow.

## Four Runs That Beat Twelve

Forrester, Sóbester and Keane (2007) introduced a test that has become the standard:

```math
y(x) = (6x - 2)^2 \sin(12x - 4),
\qquad y_l(x) = \tfrac12\, y(x) + 10\,(x - \tfrac12) + 5
```

The cheap function has half the amplitude and an added slope. By eye the two have little in common: the squared correlation coefficient between them is $0.54$.

![Kriging of four expensive samples, hierarchical kriging with eleven cheap samples, and the error against the number of expensive samples](../../../scripts/algorithms/hierarchical_kriging_multifidelity/hierarchical_kriging_multifidelity.png)

On the left, ordinary kriging of four expensive samples. All four miss the valley, and the error is $5.62$. In the middle the same four samples are combined with eleven cheap ones. The prediction lies on the truth, with an error of $0.059$, nearly a hundred times less.

Why does this work so well, in spite of the poor correlation? From the definition, $y - 2y_l = -20x$. The expensive function is twice the cheap one plus a *straight line*. The fit finds $\beta_0 = 1.993$ and a very long correlation for $z$, and four samples are plenty for a straight line. The correlation coefficient was the wrong question. The right one is: *how complicated is the difference, after scaling?*

The right panel repeats the comparison with 20 random sets of expensive samples for each number:

| Expensive samples | 3 | 4 | 6 | 8 | 10 | 12 |
| --- | --: | --: | --: | --: | --: | --: |
| Kriging, median error | 4.96 | 4.68 | 2.66 | 1.13 | 0.198 | 0.088 |
| Hierarchical kriging, median error | 4.98 | 0.064 | 0.055 | 0.054 | 0.047 | 0.042 |

From four samples on, hierarchical kriging is far ahead. It then stops improving at about $0.05$. That is the error of the cheap *surrogate*, $0.028$, multiplied by $\beta_0 \approx 2$. Beyond this point more cheap runs help, and more expensive ones do not. With 14 expensive samples ordinary kriging needs no help any more. Its median error drops below $0.01$, while the combined model, held back by its cheap trend, stays at $0.04$.

### How Many Samples Does It Take?

The first column is a surprise. With three expensive samples the method fails completely, although three points should be enough for a scale and a line. The reason is not a lack of information. It is the choice of $\theta$. As [the note on kriging](kriging.md#too-few-samples) explains, the likelihood of very few samples prefers no correlation at all, and here it drives $\theta$ towards the upper end of its search range. If instead $\theta$ is held at $0.01$, a long correlation, the median error with three samples is $0.060$. A plausible limit on $\theta$ can be worth more than another expensive run.

## When the Cheap Model Misleads

Coarse meshes and simple models often predict a feature in the wrong place. Stall comes too late, a shock sits too far back. To imitate this, let the cheap function have exactly the right shape, but shifted by a tenth of the interval: $y_l(x) = y(x - 0.1)$.

![Hierarchical kriging with a cheap model whose valley is in the wrong place, and the median errors with a good, a misleading and no cheap model](../../../scripts/algorithms/hierarchical_kriging_multifidelity/misleading_low_fidelity.png)

On the left, the prediction for the four classic samples follows the cheap model into its valley, at the wrong place. The factor $\beta_0 = 1.56$ looks harmless. The error for this design is $3.08$, less than without the cheap model, which had missed the valley altogether. But this is luck. Over the random designs on the right, the misleading model gives $5.55$ with four samples, against $4.68$ without any cheap model. Up to seven samples it is worse, and after that there is no clear difference. All cheap runs were wasted.

No scale and no smooth correction can move a valley. A shift of a sharp feature makes the difference between the models *more* complicated than either of them. How can one notice this in practice? Compute a few pairs of cheap and expensive results before spending the budget, and plot the difference. Later, compare the leave-one-out errors of the two models, with and without the cheap trend. If the trend does not lower them, leave it out.

## Is It Worth the Money?

If one expensive run costs $c_h$ and one cheap run $c_l$, the design with 4 expensive and 11 cheap runs costs as much as $`4 + 11\,c_l/c_h`$ expensive ones. For a ratio of 10 that is $5.1$ runs, for a ratio of 5 it is $6.2$. Ordinary kriging needed more than 12 expensive samples to come near the same error. So in this example the cheap model pays off as soon as it is about 1.4 times cheaper.

The cost ratio is rarely the problem in CFD. Halving the number of cells in each direction makes a steady computation roughly 8 times cheaper in three dimensions, and a panel method is cheaper by orders of magnitude. What decides is whether the models see the same physics.

## Co-Kriging

Kennedy and O'Hagan (2000) proposed a more complete model. The expensive function is a multiple of the cheap one plus an independent process, $y = \rho y_l + \delta$, and *both* are random processes that are fitted together. All samples enter one large covariance matrix:

```math
C = \begin{pmatrix} \sigma_l^2 R_l(X_l, X_l) & \rho\,\sigma_l^2 R_l(X_l, X_h) \\ \rho\,\sigma_l^2 R_l(X_h, X_l) & \rho^2\sigma_l^2 R_l(X_h, X_h) + \sigma_d^2 R_d(X_h, X_h) \end{pmatrix}
```

where $X_l$ and $X_h$ are the cheap and the expensive sample points, and $R_l$, $R_d$ and $\sigma_l^2$, $\sigma_d^2$ belong to $y_l$ and $\delta$.

|  | Correction | Hierarchical kriging | Co-kriging |
| --- | --- | --- | --- |
| Relation | $y_l + \delta$ or $`\gamma\,y_l`$ | $\beta_0\hat y_l + z$ | $`\rho\,y_l + \delta`$ |
| Size of the matrix | expensive samples | each level separately | all samples together |
| Error band includes the cheap model's | no | no | yes |
| Sample points | cheap value needed at the expensive points | anywhere | simplest if nested |
| Suits | smooth difference, very cheap model | many cheap samples, several levels | few cheap samples, honest error bands |

Co-kriging is preferable when the error band will decide where to sample next. The three methods share the weakness of the previous section, since all of them assume that a scaled cheap model plus something simple gives the expensive one.

## Related Scripts

- [Hierarchical Kriging for Multi-Fidelity Data](../../../scripts/algorithms/hierarchical_kriging_multifidelity/): computes both examples of this note and the studies with random designs.
- [Kriging Interpolation](../../../scripts/algorithms/kriging_interpolation/): the single-fidelity method on the same test function.
- [Correlation Functions](../../../scripts/algorithms/correlation_functions/): plots six correlation functions used in kriging surrogate models (linear, exponential, Matérn 3/2, Matérn 5/2, cubic spline and Gaussian) for several values of the correlation parameter $\theta$.

## Exercises

**Exercise 1.** Two expensive runs give $\mathbf{y} = (2, 5)$ where the cheap model gives $F = (1, 3)$. Compute $\beta_0$ with $R = I$, and the remainders. At a third point the cheap model gives $2$. Predict the expensive value there, far from both samples. What would a constant trend, ordinary kriging, have predicted?

<details>
<summary>Answer</summary>

$`\beta_0 = (2 + 15)/(1 + 9) = 1.7`$, with remainders $(0.3, -0.1)$. Far from the samples the correction vanishes and the prediction is $`1.7 \times 2 = 3.4`$. Ordinary kriging would fall back to the mean, $3.5$. The two are close only by accident. At a point where the cheap model gives $6$, the predictions would be $10.2$ and still $3.5$.

</details>

**Exercise 2.** Using the form $`\hat{y}(x) = \beta_0\,\hat{y}_l(x) + r(x)^T R^{-1}(Y - \beta_0 F)`$, prove that hierarchical kriging interpolates the HF data: $\hat{y}(x^{(i)}) = y_i$.

<details>
<summary>Answer</summary>

At a sample point, the correlation vector is the $i$-th column of $R$, so $r(x^{(i)}) = R e_i$, and $\hat{y}_l(x^{(i)}) = F_i$. Therefore

```math
\hat{y}(x^{(i)}) = F_i\beta_0 + e_i^T R R^{-1}(Y - F\beta_0) = F_i\beta_0 +
(y_i - F_i\beta_0) = y_i
```

This holds for any $\beta_0$ and any LF model, provided $R$ is nonsingular (no nugget term).

</details>

**Exercise 3.** The HF response is $y(x) = 2x + 0.5x(1 - x)$ and the LF model is $\hat{y}_l(x) = 2x$. HF samples are taken at $x = 0, 0.5, 1$, with correlation $R(h) = \exp(-10h^2)$. Compute $\beta_0$ and the hierarchical kriging prediction at $x = 0.25$, and compare with $\hat{y}_l(0.25)$, $\beta_0\hat{y}_l(0.25)$ and the true value.

<details>
<summary>Answer</summary>

$Y = (0, 1.125, 2)$ and $F = (0, 1, 2)$. The off-diagonal correlations are $e^{-2.5} = 0.0821$ (neighbours) and $e^{-10} \approx 4.5 \times 10^{-5}$.

Solving gives $\beta_0 = 1.0225$ and residuals $Y - \beta_0 F = (0, 0.1025, -0.0450)$. With $r(0.25) = (e^{-0.625}, e^{-0.625}, e^{-5.625})$, the prediction is $\hat{y}(0.25) = 0.5639$.

For comparison, $\hat{y}_l(0.25) = 0.5$, $\beta_0\hat{y}_l(0.25) = 0.5112$ and $y(0.25) = 0.59375$. The correlation correction closes about 68% of the gap between the LF model and the truth using only three expensive samples. The rest comes from the limited sample density and the choice of $\theta$.

</details>

**Exercise 4.** Suppose the HF data are an exact multiple of the LF values at the samples, $Y = cF$. Show that $\beta_0 = c$ and that the predictor reduces to $`\hat{y}(x) = c\,\hat{y}_l(x)`$ everywhere. Why is this a desirable property for variable-fidelity modelling?

<details>
<summary>Answer</summary>

$\beta_0 = (F^T R^{-1} F)^{-1} F^T R^{-1}(cF) = c$, so $Y - \beta_0 F = 0$ and the correlation term vanishes. Then $`\hat{y}(x) = \beta_0\,\hat{y}_l(x) = c\,\hat{y}_l(x)`$ for every $x$. When the LF model has the correct shape and is only mis-scaled, hierarchical kriging recovers the scaled model exactly and introduces no spurious bumps between samples.

</details>

**Exercise 5.** An HF RANS run costs 200 core-hours and an LF run on a mesh coarsened by a factor of two in each direction costs 25 core-hours. A study can afford 2000 core-hours. Compare the HF-only design with a multi-fidelity design of 6 HF and 32 LF runs. Using the Forrester results of the note as a guide, which design would you expect to be more accurate, and what must be checked first?

<details>
<summary>Answer</summary>

The HF-only design has $2000/200 = 10$ runs. The multi-fidelity design costs $6 \times 200 + 32 \times 25 = 1200 + 800 = 2000$ core-hours, the same budget; the cost ratio is $c_h/c_l = 8$. In the Forrester case, kriging on 10 HF samples has a median error of 0.20, while hierarchical kriging with 6 HF samples and 11 LF samples reaches 0.055, so the multi-fidelity design is expected to be about four times more accurate, and more LF samples would lower its error floor further. This expectation rests on the coarse-mesh results having the same shape as the fine-mesh ones up to a scale and a smooth correction. Before committing the budget, a few paired LF/HF runs should confirm that the discrepancy is smooth (for example that separation occurs at similar parameter values on both meshes); otherwise the LF runs add little.

</details>

## References

- M. C. Kennedy and A. O'Hagan, "Predicting the output from a complex computer code when fast approximations are available", *Biometrika* 87(1), 1–13, 2000.
- A. I. J. Forrester, A. Sóbester and A. J. Keane, "Multi-fidelity optimization via surrogate modelling", *Proceedings of the Royal Society A* 463(2088), 3251–3269, 2007.
- A. I. J. Forrester, A. Sóbester and A. J. Keane, *Engineering Design via Surrogate Modelling: A Practical Guide*, Wiley, 2008.
- Z.-H. Han and S. Görtz, "Hierarchical Kriging model for variable-fidelity surrogate modeling", *AIAA Journal* 50(9), 1885–1896, 2012.
- L. Le Gratiet and J. Garnier, "Recursive co-kriging model for design of computer experiments with multiple levels of fidelity", *International Journal for Uncertainty Quantification* 4(5), 365–386, 2014.
- D. J. J. Toal, "Some considerations regarding the use of multi-fidelity Kriging in the construction of surrogate models", *Structural and Multidisciplinary Optimization* 51(6), 1223–1245, 2015.
- B. Peherstorfer, K. Willcox and M. Gunzburger, "Survey of multifidelity methods in uncertainty propagation, inference, and optimization", *SIAM Review* 60(3), 550–591, 2018.
