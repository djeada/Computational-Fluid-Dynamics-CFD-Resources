# Adaptive Sampling

Forty simulations are to map the drag of a wing over two parameters. Over most of the square the drag changes gently. In one corner the flow separates, and there it shoots up. A design that spreads the forty points evenly spends most of them where nothing happens.

It would be better to start with a few points, look at the result, and put the next ones where they are needed. But where is that? The truth is unknown, so only the surrogate itself can say where it is weak. This is the central difficulty of adaptive sampling. A model that has missed something does not know it. This note builds two rules for choosing the next point and measures them against a simple even design. One of them turns out to be worse than no strategy at all.

The aim here is a model that is accurate *everywhere*. When only the minimum is wanted, the same loop is called [Bayesian optimization](../../machine_learning/flow/optimization.md).

## The Loop

1. Run a small [space-filling design](one_stage_sampling.md), say a quarter to a half of the budget.
2. Fit the surrogate, including its parameters.
3. Compute a *criterion* on many candidate points. It is cheap, since it uses only the surrogate.
4. Run the simulation at the point with the largest value, and return to step 2.

The loop stops when the budget is spent or the model is good enough. Everything depends on the criterion.

## Rule One: Go Where the Model Is Uncertain

[Kriging](kriging.md) predicts its own error $\hat s(x)$. The obvious rule is to sample where this is largest:

```math
x_{\mathrm{new}} = \arg\max_x\ \hat{s}^2(x)
```

For ordinary kriging with correlation matrix $R$ and correlations $r(x)$ to the new point,

```math
\frac{\hat{s}^2(x)}{\sigma^2} = 1 - r^T R^{-1} r + \frac{\left(1 - \mathbf{1}^T R^{-1} r\right)^2}{\mathbf{1}^T R^{-1}\mathbf{1}}
```

**Example.** Two samples lie at $x = 0$ and $x = 1$, with $R(h) = e^{-2h^2}$. The correlation between them is $\rho = e^{-2} = 0.1353$, and the middle has the correlation $e^{-0.5} = 0.6065$ with both. Then

```math
r^TR^{-1}r = \frac{2\cdot0.6065^2}{1 + 0.1353} = 0.648,
\qquad \mathbf{1}^TR^{-1}r = \frac{2\cdot0.6065}{1.1353} = 1.0685,
\qquad \mathbf{1}^TR^{-1}\mathbf{1} = \frac{2}{1.1353} = 1.7616
```

and $\hat s^2/\sigma^2 = 1 - 0.648 + 0.0685^2/1.7616 = 0.355$. This is the maximum in $[0, 1]$, so the rule picks the middle.

Now look at what is missing from the calculation: the measured values. For given correlation parameters, $\hat s^2/\sigma^2$ depends only on *where* the samples are, not on what was found there. The rule fills the largest gap, and it would do so in the same way for a flat function and for one with a cliff. It cannot learn that one corner is difficult.

## Rule Two: Go Where the Model Is Fickle

If the prediction at $x$ changes a lot when a single sample is removed, it rests on thin evidence. Let $\hat{y}_{-i}$ be the model without sample $i$ and average the changes:

```math
e(x) = \frac{1}{N} \sum_{i=1}^{N} \left|\hat{y}_{-i}(x) - \hat{y}(x)\right|
```

This quantity does see the values. In a flat region, removing a sample changes nothing. Near a cliff it changes a lot. But $e(x)$ is not zero at existing samples, so it is multiplied by the uncertainty, which is:

```math
x_{\mathrm{new}} = \arg\max_x\ e(x)\,\hat{s}(x)
```

The first factor points to difficulty, the second keeps the points apart. In the jargon, the rule balances *exploitation* and *exploration*. It needs $N$ extra fits per step, a trifle beside a simulation.

### Watching It Work

![Three steps of adaptive sampling in one dimension, with the model above and the criterion below](../../../scripts/algorithms/adaptive_sampling_kriging/infill_steps.png)

Here the rule starts from five samples of the test function $(6x - 2)^2\sin(12x - 4)$. The red line marks the next sample.

The first step goes badly. The fitted correlation length is far too short, a known failure of [maximum likelihood with few samples](kriging.md#too-few-samples). The model is a flat line with spikes, it is equally ignorant everywhere, and the criterion spends a run at $0.975$, right beside an existing sample. Yet the run is not lost. Two close samples with similar values show the model that the function is smooth, and in the second panel it has recovered. The next point goes into the slope of the valley, at $0.655$. The error falls from $3.64$ to $1.46$ and then $0.97$.

This is typical. The parameters found from few samples are unreliable, so they must be refitted at every step, at least in the beginning.

## A Fair Comparison

The [script](../../../scripts/algorithms/adaptive_sampling_kriging/) applies both rules to a function of two inputs with a gentle wave and one narrow peak. Each run starts from an 8-point Latin hypercube and adds points one by one up to 40. The competitor is a Latin hypercube of the same final size, chosen all at once. All of it is repeated for 20 random starts, because single runs differ widely.

![Designs of forty points from both rules and from a one-shot Latin hypercube, and the mean error against the number of samples](../../../scripts/algorithms/adaptive_sampling_kriging/adaptive_sampling_kriging.png)

The table gives the mean error, divided by the standard deviation of the function. A value of 1 is as bad as guessing the mean.

| Samples | 8 | 16 | 24 | 32 | 40 |
| --- | --: | --: | --: | --: | --: |
| Rule one, uncertainty | 0.95 | 0.88 | 0.76 | 0.71 | 0.70 |
| Rule two, cross-validation | 0.95 | 0.70 | 0.57 | 0.43 | 0.35 |
| One-shot Latin hypercube | 0.93 | 0.64 | 0.62 | 0.50 | 0.43 |

*Rule one loses.* It is worse than the even design throughout, and at 40 samples it beats it in only 2 of 20 runs. The left design shows why. Of its 32 added points, 25 lie on the boundary of the square, and only one near the peak. A point at the edge has neighbours on one side only, so its uncertainty is large, and the rule keeps running there.

*Rule two wins, but by less than one might hope.* It places 13 of 32 points near the peak. At 40 samples its mean error is 20% lower than that of the even design, and it is better in 15 of 20 runs. At 16 samples it is still behind. An adaptive method first has to find the peak before it can profit from it.

The size of the gain depends on the function. A response with one difficult corner favours adaptive sampling. A response that is equally difficult everywhere does not, and an even design is then as good and can run in one batch.

## Other Rules

*Integrated error.* Choose the point that lowers $\hat s^2$ most on average over the whole square. This avoids the attraction of the boundary, at the cost of an integral for each candidate. It still ignores the measured values.

*Expected improvement.* When searching for a minimum, the criterion is the average amount by which a run would beat the best value so far, $y_{\min}$:

```math
\mathrm{EI}(x) = (y_{\min} - \hat{y})\,\Phi(z) + \hat{s}\,\varphi(z),
\qquad z = \frac{y_{\min} - \hat{y}}{\hat{s}}
```

with the standard normal density $\varphi$ and its integral $\Phi$. It is large where the prediction is low and also where the uncertainty is high (Jones, Schonlau and Welch, 1998). The [note on optimization](../../machine_learning/flow/optimization.md) derives it.

*Voronoi cells.* Every sample owns the region that is closer to it than to any other sample. Large cells need points, and so do cells where the function is far from linear, as judged from the neighbouring samples (Crombecq et al., 2011). This works with any surrogate, since it uses only the data.

## Several Runs at Once

A cluster can run eight cases as easily as one. But the eighth point should take the first seven into account, and their results are not there yet. A trick helps: *pretend*. Choose the first point, insert the model's own prediction as if it were the result, and choose the next (Ginsbourger, Le Riche and Carraro, 2010). At the pretended sample the uncertainty is zero, so the following points move elsewhere. When all runs are finished, the real values replace the invented ones. This is called the *kriging believer*. A *constant liar* inserts a fixed value instead, such as the lowest one found so far.

For rule one the pretence is exact as long as $\theta$ is not refitted, because the values do not matter. Exercise 4 shows it.

## When to Stop, and What Can Go Wrong

The budget is the usual end. Better is a target: stop when the leave-one-out error, or the error on a few independent test runs, is small enough for the purpose. For optimization, stop when the largest expected improvement is smaller than anything that matters.

Do not judge the final model by the adaptively chosen points. They crowd where the function is difficult and give too dark a picture. An evenly spread test set is fair.

*The feature that was never seen.* If no starting sample touches the peak, the model is smooth there and quite certain of it. [The missed valley](kriging.md#a-confident-mistake) in the kriging note is such a case. Neither rule will be drawn to that place. A decent starting design, and an occasional point chosen for distance alone, are the insurance.

*Points on top of each other.* Near a cliff the rule may place samples so close together that the correlation matrix becomes nearly singular. A nugget or a minimum distance prevents this.

*Failed runs.* If the mesher or solver fails in some corner, the criterion will ask for the same corner again and again. Mark such regions, and do not simply drop the points.

## Related Scripts

- [Adaptive Sampling with Kriging](../../../scripts/algorithms/adaptive_sampling_kriging/): runs the comparison of this note and the one-dimensional steps.
- [Bayesian Optimization](../../../scripts/algorithms/bayesian_optimization/): applies expected improvement to a drag-like function and to a standard test with two inputs.
- [Sampling Strategies Comparison](../../../scripts/plots/sampling_strategies_comparison/): compares the designs that can serve as a start.

## Exercises

**Exercise 1.** A 1D surrogate is the piecewise-linear interpolant of the data $(0, 0)$, $(0.5, 1)$ and $(1, 0)$, extended linearly beyond its end points. For each sample compute the leave-one-out error $|\hat{y}_{-i}(x^{(i)}) - y_i|$. Which samples are most influential, and what does this say about CV-based criteria near the domain boundary?

<details>
<summary>Answer</summary>

- Remove $x = 0.5$: the interpolant of $(0,0)$ and $(1,0)$ is $0$, so the error is $1$.
- Remove $x = 0$: the line through $(0.5, 1)$ and $(1, 0)$ is $2 - 2x$, which predicts $2$ at $x = 0$, so the error is $2$.
- Remove $x = 1$: the line $2x$ predicts $2$ at $x = 1$, so the error is $2$.

The end points look most influential because removing them turns interpolation into extrapolation. CV error indicators tend to be inflated near the boundary of $\Omega$, and in practice they are combined with a distance or MSE factor, as in the note.

</details>

**Exercise 2.** For minimization, the expected improvement is $`\mathrm{EI}(x) = (y_{\min} - \hat{y})\,\Phi(z) + \hat{s}\,\varphi(z)`$ with $z = (y_{\min} - \hat{y})/\hat{s}$. With $y_{\min} = 1.0$, compare candidate A ($\hat{y} = 1.2$, $\hat{s} = 0.3$) with candidate B ($\hat{y} = 0.95$, $\hat{s} = 0.05$). Which is chosen, and what happens if $\hat{s}_A = 0.4$?

<details>
<summary>Answer</summary>

- A: $z = -0.667$, $\Phi = 0.2525$, $\varphi = 0.3194$, so $\mathrm{EI} = -0.2 \times 0.2525 + 0.3 \times 0.3194 = 0.0453$.
- B: $z = 1$, $\Phi = 0.8413$, $\varphi = 0.2420$, so $\mathrm{EI} = 0.05 \times 0.8413 + 0.05 \times 0.2420 = 0.0542$.

B is chosen: exploitation near the current best. With $\hat{s}_A = 0.4$: $z = -0.5$, $\Phi = 0.3085$, $\varphi = 0.3521$, so $\mathrm{EI}_A = 0.0791$ and A (exploration) wins. EI balances the two through the uncertainty $\hat{s}$.

</details>

**Exercise 3.** Show that for a general trend $f(x)^T\beta$ with regression matrix $F$, far from all samples, where $r(x) \to 0$, the error $\mathrm{MSE} = \hat s^2$ tends to $\sigma^2\left(1 + f(x)^T (F^T R^{-1} F)^{-1} f(x)\right)$. Evaluate the limit for the two-sample example of the text, and explain why it exceeds $\sigma^2$.

<details>
<summary>Answer</summary>

With $S = F^T R^{-1} F$, the block inverse is

```math
\begin{pmatrix} R & F \\ F^T & 0 \end{pmatrix}^{-1} = \begin{pmatrix} R^{-1} - R^{-1}F S^{-1} F^T R^{-1} & R^{-1}F S^{-1} \\ S^{-1}F^T R^{-1} & -S^{-1} \end{pmatrix}
```

With $r = 0$ the quadratic form reduces to the lower-right block: $(0, f)^T M^{-1} (0, f) = -f^T S^{-1} f$. Hence $\mathrm{MSE} \to \sigma^2(1 + f^T S^{-1} f)$.

For the example, $S = 1.7616$, so the limit is $`\sigma^2(1 + 1/1.7616) = 1.5677\,\sigma^2`$. It exceeds the process variance because, besides the random fluctuation $z(x)$, the trend coefficient $\beta$ is estimated from only two samples, and its uncertainty adds to the prediction error.

</details>

**Exercise 4.** Two CFD cases can run in parallel. Starting from the two-sample example of the text (samples at 0 and 1, $\theta = 2$ fixed), choose a batch of two points by the kriging believer heuristic with the max-MSE criterion. Show that the result does not depend on the believed value, and find the second point.

<details>
<summary>Answer</summary>

The first point is the maximizer of the MSE, $x = 0.5$, as computed in the text. The believer adds $(0.5, \hat{y}(0.5))$ to the data. The MSE formula involves only $R$, $r(x)$, $F$ and $f(x)$, which depend on the locations $0, 0.5, 1$ and on $\theta$, not on the $y$ values, so $\mathrm{MSE}/\sigma^2$ after the addition is the same for any believed value (only the estimate of $\sigma^2$ would change, which scales the MSE uniformly and does not move its maximum). Scanning $[0, 1]$ with the three-point model gives the maximum $\mathrm{MSE}/\sigma^2 = 0.0183$ at $x = 0.2296$, and by symmetry the same value at $x = 0.7704$; either can be the second point. The maximum lies slightly closer to the end sample than to the middle one, because the end sample has a neighbour on one side only. For criteria that use the values, such as EI or the cross-validation indicator, the believed value does change the second point.

</details>

**Exercise 5.** In the comparison, rule two is better than the one-shot design in 15 of 20 runs. If both were equally good, each run would be a fair coin toss. How likely are 15 or more wins by chance? What would 4 wins out of 5 have shown?

<details>
<summary>Answer</summary>

The probability of at least 15 heads in 20 tosses is $`\left[\binom{20}{15} + \binom{20}{16} + \dots + \binom{20}{20}\right]/2^{20} = 21\,700/1\,048\,576 = 2.1\%`$. Chance is an unlikely explanation. For 4 or 5 out of 5 it is $`6/32 = 19\%`$, which shows next to nothing. Comparisons of sampling strategies need many repetitions.

</details>

## References

- M. C. Shewry and H. P. Wynn, "Maximum entropy sampling", *Journal of Applied Statistics* 14(2), 165–170, 1987.
- J. Sacks, W. J. Welch, T. J. Mitchell and H. P. Wynn, "Design and analysis of computer experiments", *Statistical Science* 4(4), 409–423, 1989.
- D. R. Jones, M. Schonlau and W. J. Welch, "Efficient global optimization of expensive black-box functions", *Journal of Global Optimization* 13(4), 455–492, 1998.
- A. I. J. Forrester, A. Sóbester and A. J. Keane, *Engineering Design via Surrogate Modelling: A Practical Guide*, Wiley, 2008.
- D. Ginsbourger, R. Le Riche and L. Carraro, "Kriging is well-suited to parallelize optimization", in Y. Tenne and C.-K. Goh (eds.), *Computational Intelligence in Expensive Optimization Problems*, Springer, 131–162, 2010.
- K. Crombecq, D. Gorissen, D. Deschrijver and T. Dhaene, "A novel hybrid sequential design strategy for global surrogate modeling of computer experiments", *SIAM Journal on Scientific Computing* 33(4), 1948–1974, 2011.
- H. Liu, Y.-S. Ong and J. Cai, "A survey of adaptive sampling for global metamodeling in support of simulation-based complex engineering design", *Structural and Multidisciplinary Optimization* 57(1), 393–416, 2018.
