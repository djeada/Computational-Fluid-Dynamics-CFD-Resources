# One-Stage Sampling Plans

You have the budget for nine simulations and two inputs to explore. The cluster will run all nine tonight, so the points must be chosen now, before anything is known about the result. Where should they go?

With nothing known about the function, only geometry can guide the choice. The points should cover the square evenly, no two of them should be nearly the same, and none of the nine runs should be wasted if one of the inputs turns out not to matter. These wishes conflict with each other. This note follows the nine points through four designs, shows how to measure their quality, and then scales up to larger budgets. Plans that use the first results to choose the next points are the subject of [Adaptive Sampling](adaptive_sampling.md).

All inputs are scaled to $[0, 1]$. An angle $q$ between $5$ and $15$ degrees becomes $x = (q - 5)/10$.

## Nine Points in a Square

![Nine points placed as a factorial, a random and an optimized Latin hypercube and a Halton set, with their projections and largest holes](../../../scripts/plots/sampling_strategies_comparison/nine_point_designs.png)

The marks along the axes are the projections of the points, the values that each input takes on its own. The gray disc is the largest hole.

The **factorial** design is what most people draw first: three values for each input and all their combinations. It looks perfect. But look at the marks. Nine runs have tested only *three* values of $x_1$. If $x_2$ turns out to have no influence, three groups of three runs give the same answer, and six simulations were wasted.

The **random Latin hypercube** repairs this. Each axis is divided into nine intervals, and each interval is used exactly once. Nine runs, nine values of each input. But the points are arranged by chance, and some places are crowded while others stay empty.

The **best Latin hypercube** has the same nine marks on each axis, and its points are also as far apart as this rule allows.

The **Halton** points come from a formula and will be explained below.

## Factorial Designs

With $n$ levels for each of $d$ inputs a full factorial needs

$$
N = n^d
$$

runs. Three levels and six inputs make 729. Each run repeats the levels of all others, so the design is poor value for a surrogate. It has one strength: with two levels, high and low, it separates the effect of every input and every interaction.

When there are many inputs and only the important ones have to be found, a fraction of the corners is enough. For three inputs, coded $-1$ and $+1$, take all four combinations of $A$ and $B$ and set $C = AB$:

| Run | $A$ | $B$ | $C = AB$ |
| --- | --- | --- | --- |
| 1 | $-1$ | $-1$ | $+1$ |
| 2 | $+1$ | $-1$ | $-1$ |
| 3 | $-1$ | $+1$ | $-1$ |
| 4 | $+1$ | $+1$ | $+1$ |

Four runs instead of eight, and each column is balanced. The price is stated in the header: the effect of $C$ cannot be told apart from the interaction of $A$ and $B$. They are *aliased*. Plackett and Burman (1946) found two-level designs for any multiple of four that test up to $N - 1$ inputs in $N$ runs, for example eleven inputs in twelve. They are meant for one purpose, to decide which inputs deserve a closer look (Montgomery, 2017).

## Latin Hypercubes

The rule behind the second design is easy to state for any number of points and inputs (McKay, Beckman and Conover, 1979). Divide each axis into $N$ equal intervals. For each input $k$ shuffle the numbers $1$ to $N$ into a random order $\pi_k$. Point $i$ then goes into the interval $\pi_k(i)$ of input $k$, either at its centre or at a random place inside:

```math
x_k^{(i)} = \frac{\pi_k(i) - u_{ik}}{N}, \qquad u_{ik} = \tfrac{1}{2} \text{ or random in } (0, 1)
```

**Example.** The random design in the figure uses

```math
\pi_1 = (2, 9, 4, 1, 8, 3, 7, 5, 6), \qquad \pi_2 = (5, 2, 1, 8, 4, 9, 6, 7, 3)
```

The first point lies in interval 2 of $x_1$ and interval 5 of $x_2$. The centres are at $(2 - \frac12)/9 = 0.167$ and $(5 - \frac12)/9 = 0.5$. The second lies at $(0.944, 0.167)$, and so on. Each number from 1 to 9 appears once in each list, which is all the rule demands.

Any $N$ is possible, and leaving out an input leaves a Latin hypercube in the others. But the rule cares only about the axes. If the two lists happen to be equal, all points lie on the diagonal, and that is a legal Latin hypercube. So random ones are never used as they come. One searches for a good one.

## What Is a Good Design?

### Distances

The first measure looks at the closest pair of points. In the random design these are, among others, points 1 interval apart in one direction and 2 in the other. Their distance is $\sqrt{1 + 4}/9 = 0.248$. The best design reaches $\sqrt{1 + 9}/9 = 0.351$. A *maximin* design makes the smallest distance as large as possible, so that no run repeats its neighbour (Johnson, Moore and Ylvisaker, 1990). A *minimax* design makes the largest hole as small as possible. That is closer to what interpolation needs, but much harder to compute.

Many designs share the same smallest distance. Morris and Mitchell (1995) break the tie with

```math
\phi_p = \left(\sum_{i < j} d_{ij}^{-p}\right)^{1/p}
```

where $d_{ij}$ are the distances between all pairs. For large $p$, say 50, the closest pairs dominate the sum, and $\phi_p$ is roughly one over the smallest distance. Among equals it prefers the design with fewer close pairs. The usual search starts with a random Latin hypercube and swaps two entries in one of the lists at a time, which never breaks the rule. The simplest version draws many random ones and keeps the best.

### Discrepancy

The second measure counts. A box that covers 20% of the square should contain 20% of the points. The *discrepancy* is the typical violation over all boxes. The version used here is the centred $L_2$ discrepancy of Hickernell (1998), which has a closed formula:

```math
\mathrm{CD}^2 = \left(\frac{13}{12}\right)^d - \frac{2}{N}\sum_{i=1}^{N}\prod_{k=1}^{d}\left(1 + \frac{1}{2}a_{ik} - \frac{1}{2}a_{ik}^2\right) + \frac{1}{N^2}\sum_{i,j=1}^{N}\prod_{k=1}^{d}\left(1 + \frac{1}{2}a_{ik} + \frac{1}{2}a_{jk} - \frac{1}{2}\left|x_{ik} - x_{jk}\right|\right)
```

with $`a_{ik} = |x_{ik} - \frac12|`$. SciPy returns $\mathrm{CD}^2$ from `scipy.stats.qmc.discrepancy(X, method="CD")`. Discrepancy matters because it bounds the error of an average: the mean of $f$ over the points differs from the true mean by at most the discrepancy times a measure of the variation of $f$ (Niederreiter, 1992, for the version with boxes anchored at the origin).

### The Scores

| Design | Smallest distance | $\phi_{50}$ | $\mathrm{CD}^2$ |
| --- | --: | --: | --: |
| Factorial | 0.500 | 2.10 | 0.0610 |
| Random Latin hypercube | 0.248 | 4.16 | 0.0063 |
| Best Latin hypercube | 0.351 | 2.99 | 0.0038 |
| Halton | 0.167 | 5.98 | 0.0104 |
| Independent random points (mean) |  |  | 0.0432 |

The two measures disagree strongly about the factorial. It wins on distance, since its points sit on the edges as far apart as they can. On discrepancy it is even worse than random points, since eight of its nine points lie on the boundary and only one in the interior. The projections had already shown its weakness.

The lesson is to look at both numbers, and at the projections. The best Latin hypercube is good at everything. The square roots of the last column show how much a careful design gains over random points: $\sqrt{0.0432/0.0038} = 3.4$ times lower discrepancy.

## Sequences That Never End

A Latin hypercube of nine points cannot be extended to ten. All intervals would change. *Low-discrepancy sequences* fill the square in such a way that every beginning of the sequence is already well spread.

The simplest works in one dimension. Write the numbers 1, 2, 3, 4, 5 in binary, 1, 10, 11, 100, 101, and mirror the digits at the point: $0.1$, $0.01$, $0.11$, $0.001$, $0.101$. In decimals this is

$$
\tfrac12,\ \tfrac14,\ \tfrac34,\ \tfrac18,\ \tfrac58,\ \dots
$$

Each new point falls into one of the largest gaps. The Halton sequence does this in base 2 for the first input, base 3 for the second, base 5 for the third, and so on with the primes. The first point is $(\frac12, \frac13)$ and the second $(\frac14, \frac23)$. With many inputs the primes become large, and neighbouring inputs march in step for a long time.

The *Sobol sequence* uses base 2 for every input, with cleverly chosen reorderings of the digits. When the number of points is a power of two, all boxes of certain shapes contain exactly the right number of points. Stop at 32 or 64, not at 50. *Scrambling* shuffles the digits at random in a way that keeps this balance (Owen, 1995). It removes the point at the origin and allows an estimate of the error by repeating the design with another shuffle.

![Random, Latin hypercube and scrambled Sobol designs of 32 points, and their discrepancy against the number of points](../../../scripts/plots/sampling_strategies_comparison/sampling_strategies_comparison.png)

With 32 points, the random design leaves 8 of its 32 columns empty and has a pair of points only $0.015$ apart. The lower panel shows what happens for larger designs. Random points and unoptimized Latin hypercubes improve like $N^{-1/2}$. Sobol points improve nearly like $N^{-1}$. At 1024 points their discrepancy is 21 times lower than that of random points.

In theory the advantage fades with many inputs. The bound for the classical discrepancy is of the order $(\ln N)^d/N$, which is useless for ten inputs. In practice the sequences stay good, because their projections onto pairs of inputs are good, and most responses depend mainly on single inputs and pairs. The next figure checks this for a design of 512 car shapes with four parameters:

![Scatter matrix of a four-dimensional Sobol design with the discrepancy of each projection](../../../scripts/plots/design_space_distribution/design_space_distribution.png)

Every interval of every parameter contains 32 cars, whereas a random design has between 21 and 43. Each pair of parameters is covered about ten times more evenly. Such a check costs seconds and should be done before the first simulation starts.

A related trick makes Latin hypercubes that also cover every *pair* of inputs evenly. They are built from orthogonal arrays (Tang, 1993). Nine points can fill all nine cells of a $3\times3$ grid in each pair of four inputs. This is worth the trouble if interactions between pairs are expected.

## How to Choose

| Situation | Design |
| --- | --- |
| Many inputs, which ones matter? | fractional factorial or Plackett–Burman |
| Fixed budget, one batch | Latin hypercube optimized for $\phi_p$ or distance |
| Budget may grow | scrambled Sobol sequence, in powers of two |
| Runs one after another | small space-filling start, then [adaptive sampling](adaptive_sampling.md) |

How many runs? A common rule for a first kriging model is $N = 10d$ (Loeppky, Sacks and Welch, 2009). It assumes a smooth response dominated by a few inputs. [The dimension study](intro.md#the-curse-of-dimensionality) shows what happens when all inputs matter equally: 80 runs for eight inputs are then only about a quarter better than guessing the mean.

Finally, no geometric design can protect against a small feature that falls between the points. If stall is expected in one corner of the design space, put more points there.

The practical side for vehicle data sets, with rules for splitting into training and test sets, is in [Design of Experiments and Dataset Construction](../../machine_learning/automotive_aerodynamics/datasets.md).

## Related Scripts

- [Sampling Strategies Comparison](../../../scripts/plots/sampling_strategies_comparison/): scores the nine-point designs and compares random, Latin hypercube and Sobol points of growing number.
- [Design Space Distribution via Sobol Sequences](../../../scripts/plots/design_space_distribution/): checks all projections of a design with four inputs.
- [Adaptive Sampling with Kriging](../../../scripts/algorithms/adaptive_sampling_kriging/): starts from an optimized Latin hypercube and adds points one at a time.
- [Sobol Sensitivity Analysis](../../../scripts/algorithms/sobol_sensitivity_analysis/): estimates first-order and total Sobol sensitivity indices of a synthetic five-parameter drag model with the Saltelli sampling scheme and checks them against the exact values.

## Exercises

**Exercise 1.** How many points does a full factorial design with 4 levels per variable need for $d = 6$? How many distinct midpoint Latin hypercube designs exist for $N$ points in $d$ dimensions (counting designs as point sets), and how many for $N = 9$, $d = 2$?

<details>
<summary>Answer</summary>

Full factorial: $4^6 = 4096$ points.

LHDs: order the points by their first coordinate. Each of the remaining $d - 1$ coordinates can be any permutation of $`\{1, \ldots, N\}`$, giving $(N!)^{d-1}$ distinct designs. For $N = 9$, $d = 2$: $9! = 362880$ designs.

</details>

**Exercise 2.** Low-discrepancy sequences achieve $D_N^* = \mathcal{O}((\log N)^d/N)$ against $\mathcal{O}(N^{-1/2})$ for random sampling. Evaluate both rates for $N = 10^4$ with $d = 2$ and $d = 10$ (ignoring constants). What does the comparison suggest?

<details>
<summary>Answer</summary>

$N^{-1/2} = 0.01$.

- $d = 2$: $(\ln 10^4)^2/10^4 = 9.21^2/10^4 = 0.0085$, already slightly better than random.
- $d = 10$: $9.21^{10}/10^4 \approx 4.4 \times 10^5$, meaningless as a bound.

The asymptotic advantage appears only for very large $N$ when $d$ is high. In practice Sobol sequences still perform well in moderate dimensions, because the responses depend mostly on low-dimensional projections, but the bound alone does not guarantee it.

</details>

**Exercise 3.** For the random Latin hypercube of the text, evaluate $\phi_p = \left(\sum_{i < j} d_{ij}^{-p}\right)^{1/p}$ for $p = 2$ and $p = 50$, and compare with $1/\delta_{\min}$. Explain the limit $p \to \infty$.

<details>
<summary>Answer</summary>

Over all 36 pairwise distances, $\phi_2 = 14.08$ and $\phi_{50} = 4.157$, while $1/\delta_{\min} = 4.025$.

For large $p$ the sum is dominated by the $k$ pairs at the minimum distance, so $\phi_p \approx k^{1/p}/\delta_{\min}$. Here $k = 5$, and $5^{1/50} \times 4.025 = 4.157$. As $p \to \infty$ the factor $k^{1/p}$ tends to 1, so minimizing $\phi_p$ becomes maximizing $\delta_{\min}$, and for finite $p$ designs with fewer pairs at the minimum distance are preferred.

</details>

**Exercise 4.** Compute points 3 and 4 of the Halton sequence in bases 2 and 3. Then find the distance between points 1 and 4.

<details>
<summary>Answer</summary>

Three is $11$ in base 2, mirrored $`0.11_2 = \frac12 + \frac14 = \frac34`$, and $10$ in base 3, mirrored $`0.01_3 = \frac19`$. Four is $100$ in base 2, giving $\frac18$, and $11$ in base 3, giving $`\frac13 + \frac19 = \frac49`$. The points are $(0.75, 0.111)$ and $(0.125, 0.444)$. Point 1 is $(0.5, 0.333)$, so the distance is $`\sqrt{0.375^2 + 0.111^2} = 0.391`$.

</details>

**Exercise 5.** Write a short script that enumerates all $9!$ midpoint LHDs with $\pi_1$ equal to the identity and finds the design with the largest $\delta_{\min}$. Report the best $\delta_{\min}$, a permutation that attains it, and the improvement over the random design of the text.

<details>
<summary>Answer</summary>

The exhaustive search gives $\delta_{\min} = \sqrt{40}/18 \approx 0.3514$, attained by $\pi_2 = (3, 6, 9, 2, 5, 8, 1, 4, 7)$ (that is, $\pi_2(i) = 3i \bmod 10$) and by its mirror image $(7, 4, 1, 8, 5, 2, 9, 6, 3)$. The points form a rotated lattice in which each nearest-neighbour pair is offset by $(1, 3)$ or $(3, -1)$ interval units. The improvement over the random design is a factor $\sqrt{40}/\sqrt{20} = \sqrt{2} \approx 1.41$. Exhaustive search is only possible for tiny $N$, which is why larger designs rely on heuristics such as simulated annealing.

</details>

## References

- M. D. McKay, R. J. Beckman and W. J. Conover, "A comparison of three methods for selecting values of input variables in the analysis of output from a computer code", *Technometrics* 21(2), 239–245, 1979.
- M. E. Johnson, L. M. Moore and D. Ylvisaker, "Minimax and maximin distance designs", *Journal of Statistical Planning and Inference* 26(2), 131–148, 1990.
- M. D. Morris and T. J. Mitchell, "Exploratory designs for computational experiments", *Journal of Statistical Planning and Inference* 43(3), 381–402, 1995.
- R. L. Plackett and J. P. Burman, "The design of optimum multifactorial experiments", *Biometrika* 33(4), 305–325, 1946.
- B. Tang, "Orthogonal array-based Latin hypercubes", *Journal of the American Statistical Association* 88(424), 1392–1397, 1993.
- F. J. Hickernell, "A generalized discrepancy and quadrature error bound", *Mathematics of Computation* 67(221), 299–322, 1998.
- A. B. Owen, "Randomly permuted (t, m, s)-nets and (t, s)-sequences", in *Monte Carlo and Quasi-Monte Carlo Methods in Scientific Computing*, Lecture Notes in Statistics 106, Springer, 299–317, 1995.
- A. B. Owen, "Scrambled net variance for integrals of smooth functions", *The Annals of Statistics* 25(4), 1541–1562, 1997.
- H. Niederreiter, *Random Number Generation and Quasi-Monte Carlo Methods*, SIAM, 1992.
- D. C. Montgomery, *Design and Analysis of Experiments*, 9th ed., Wiley, 2017.
- J. L. Loeppky, J. Sacks and W. J. Welch, "Choosing the sample size of a computer experiment: a practical guide", *Technometrics* 51(4), 366–376, 2009.
