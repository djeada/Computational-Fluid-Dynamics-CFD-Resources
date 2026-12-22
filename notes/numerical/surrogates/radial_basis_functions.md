# Radial Basis Function Interpolation

Somebody hands you fifty points scattered over a map, each with a measured height, and asks for the height everywhere else. The points lie on no grid. There is no natural way to connect them, and no polynomial that would not go wild somewhere.

Here is a simple way out. Put a bump on each point, and add up the bumps. If their heights are chosen well, the sum passes through every measured value. Nothing in this recipe needs a grid, and it works in any number of dimensions, because a bump needs only one number: the distance to its centre. This is *radial basis function* interpolation, RBF for short. In CFD it serves as a [surrogate](intro.md) for expensive outputs, carries loads between meshes that do not match, and moves the points of a mesh when its boundary moves (de Boer, van der Schoot and Bijl, 2007).

Two questions remain, and they fill this note: what shape should the bumps have, and how wide should they be?

## Two Bumps by Hand

Write the bump as $\varphi(r)$, a function of the distance $r$. The interpolant through $N$ samples $x^{(j)}$ is

```math
s(x) = \sum_{j=1}^{N} c_j\,\varphi\left(\lVert x - x^{(j)} \rVert\right)
```

and demanding $s(x^{(i)}) = y_i$ gives $N$ linear equations for the $N$ heights,

```math
A\mathbf{c} = \mathbf{y}, \qquad A_{ij} = \varphi\left(\lVert x^{(i)} - x^{(j)} \rVert\right)
```

**Example.** Two samples in one dimension, $y = 1$ at $x = 0$ and $y = 2$ at $x = 1$, with the Gaussian bump $\varphi = e^{-r^2}$. The distance between them is 1, so the off-diagonal entries are $e^{-1} = 0.3679$:

```math
\begin{pmatrix} 1 & 0.3679 \\ 0.3679 & 1 \end{pmatrix}\begin{pmatrix} c_1 \\ c_2 \end{pmatrix} = \begin{pmatrix} 1 \\ 2 \end{pmatrix}
\qquad\Longrightarrow\qquad
c_1 = \frac{1 - 2\cdot0.3679}{1 - 0.3679^2} = 0.3056,
\qquad c_2 = 1.8876
```

The first height is small, since at $x = 0$ the second bump already contributes $1.8876\times0.3679 = 0.694$. Halfway between the samples $s(0.5) = e^{-0.25}(0.3056 + 1.8876) = 1.708$. Far away, at $x = 4$, $s = 0.0002$. The bumps have ended, and the model says zero with full confidence.

## Kernels

The function $\varphi$ is called the kernel. These are the common ones, with a parameter $\varepsilon$ that sets the width where there is one:

| Kernel | $\varphi(r)$ | Smoothness | Polynomial needed |
| --- | --- | --- | --- |
| Gaussian | $e^{-(\varepsilon r)^2}$ | all derivatives | none |
| Inverse multiquadric | $\left(1 + (\varepsilon r)^2\right)^{-1/2}$ | all derivatives | none |
| Multiquadric (Hardy, 1971) | $\left(1 + (\varepsilon r)^2\right)^{1/2}$ | all derivatives | constant, optional |
| Linear | $r$ | continuous | constant, optional |
| Cubic | $r^3$ | two derivatives | linear |
| Thin-plate spline | $r^2 \ln r$ | one derivative | linear |
| Wendland $C^2$ (up to three inputs) | $`(1 - \varepsilon r)_+^4\,(4\varepsilon r + 1)`$ | two derivatives | none |

The subscript $+$ means that the Wendland kernel is zero beyond $r = 1/\varepsilon$. Its matrix is mostly zeros when the bumps reach only a few neighbours, which matters when there are many thousands of points.

Several of these are not bumps at all. The multiquadric and the cubic *grow* with distance. That is no obstacle, because the heights can be negative and large values cancel. A thin-plate spline in two dimensions even has a physical meaning: it is the shape of a thin elastic sheet pinned at the samples.

![Three kernels fitted to eight samples, and the errors of all six kernels](../../../scripts/algorithms/radial_basis_functions/radial_basis_functions.png)

Six kernels were fitted to the same eight samples of the test function $(6x - 2)^2\sin(12x - 4)$. All of them pass through the samples, and on the left they are hard to tell apart. Their errors between the samples range from $0.30$ to $0.80$. The Gaussian is best here because the function is very smooth and the width was reasonable. With another function the order can change.

### Is the System Always Solvable?

If two samples coincide, two rows of $A$ are equal and there is no solution. Otherwise, for the kernels without a polynomial in the table, there is always exactly one. Their matrices are *positive definite*: $\mathbf{c}^TA\mathbf{c} > 0$ for every $\mathbf{c} \neq 0$. Exercise 3 proves it for the Gaussian.

The cubic and the thin-plate spline have this property only for those $\mathbf{c}$ that are orthogonal to linear functions (Micchelli, 1986). So one adds a linear polynomial to the sum, with coefficients $\mathbf{b}$, and demands this orthogonality as extra equations. In one dimension the polynomial is $b_1 + b_2x$ and

```math
\begin{pmatrix} A & P \\ P^T & 0 \end{pmatrix}
\begin{pmatrix} \mathbf{c} \\ \mathbf{b} \end{pmatrix} =
\begin{pmatrix} \mathbf{y} \\ \mathbf{0} \end{pmatrix},
\qquad P = \begin{pmatrix} 1 & x^{(1)} \\ \vdots & \vdots \\ 1 & x^{(N)} \end{pmatrix}
```

The polynomial has a benefit of its own. If the data lie on a straight line, the solution is $\mathbf{c} = 0$ and the line itself. And far from the data the model continues the trend instead of dropping to zero. It is often added to the Gaussian for this reason as well.

## How Wide Should a Bump Be?

Narrow bumps, with large $\varepsilon$, do not touch each other. The model is a row of spikes and is nearly zero in between. Wide bumps overlap and give a smooth surface. So make them as wide as possible?

Think about what happens to the matrix. Very wide bumps are nearly flat, and flat bumps at different places look alike. The columns of $A$ become nearly equal, and the system becomes nearly unsolvable. The *condition number* measures this. If it is $10^k$, about $k$ digits are lost in the solution. A computer has 16.

![Test function with 50 samples, the error against the shape parameter, and the condition number](../../../scripts/plots/rbf_shape_parameter_tradeoff/rbf_shape_parameter_tradeoff.png)

Here 50 samples of a two-dimensional function were interpolated with 80 different widths. Follow the solid blue curve for the Gaussian from right to left. At $\varepsilon = 30$, spikes, the error is $0.43$. It falls to $0.018$ at $\varepsilon = 4.6$, where the condition number is a harmless $8\times10^3$. Further left the bumps become too wide for this function, and the error rises again. Below $\varepsilon \approx 1$ the condition number passes $10^{16}$ and the curve becomes jagged. These jumps are rounding errors. The answer now depends on the last digit of the computer.

Accuracy and a healthy matrix pull in opposite directions for all smooth kernels (Schaback, 1995). There is no formula for the best width, because it depends on the function. But the data can choose it.

### Leaving One Out for Free

Remove sample $i$, fit the rest, and look at the error $e_i$ at the removed point. The width with the smallest errors is a good choice. The solid way would need $N$ fits for each width. Rippa (1999) saw that one is enough.

Let $s_{-i}$ be the interpolant without sample $i$. At the removed point it has the value $y_i - e_i$. Now consider the interpolation of *all* points, with $y_i$ replaced by $y_i - e_i$. The function $s_{-i}$ solves this problem, with height zero on bump $i$. Since the solution is unique, its heights are

```math
\mathbf{c}' = A^{-1}(\mathbf{y} - e_i\mathbf{e}_i) = \mathbf{c} - e_i\,A^{-1}\mathbf{e}_i
```

where $\mathbf{e}_i$ is the $i$-th unit vector. The $i$-th entry of this must be zero, so

```math
e_i = \frac{c_i}{(A^{-1})_{ii}}
```

One inverse gives all $N$ errors. The dashed curves in the figure are computed in this way. They lie above the true errors, because each fit has one sample less, but they have their minimum in nearly the right place: $\varepsilon = 3.9$ for the Gaussian, where the true error is $0.026$. That is 1.5 times the best possible, obtained without a single extra run.

## Noisy Data

A drag coefficient from a simulation carries noise from incomplete convergence, from averaging an unsteady flow, and from remeshing. A model that passes through every value takes this noise for truth. The remedy is a small number $\lambda$ on the diagonal:

```math
(A + \lambda I)\,\mathbf{c} = \mathbf{y}
```

The fitted values are $A\mathbf{c} = \mathbf{y} - \lambda\mathbf{c}$, so the model may now miss each sample by $\lambda c_i$. For a positive definite kernel the solution minimizes

```math
\sum_i \left(y_i - s(x^{(i)})\right)^2 + \lambda\,\mathbf{c}^T A\,\mathbf{c}
```

a compromise between closeness to the data and smoothness.

![Noisy samples interpolated and smoothed, and the leave-one-out error against the smoothing](../../../scripts/algorithms/radial_basis_functions/rbf_noisy_data.png)

Thirty samples with artificial noise of standard deviation 1 were fitted with the Wendland kernel. The interpolant wiggles through all of them. The formula for the leave-one-out error holds unchanged with $A + \lambda I$, and it finds $\lambda = 0.056$. The smoothed model has an error of $0.74$ instead of $0.96$ against the noise-free function. Over 50 repetitions with different noise the median errors are $0.68$ and $1.18$. In every repetition the smoothed model was better.

Smoothing has another effect that is welcome even without noise. It adds $\lambda$ to every eigenvalue of $A$ and so limits the condition number.

## Limits

*Direction.* A radial bump is round. If the drag changes rapidly with one input and slowly with another, no single width fits both. Scale the inputs to $[0, 1]$ first. If that is not enough, give each input its own width, which is what [kriging](kriging.md) does as a rule.

*Extrapolation.* Bumps know nothing outside the cloud of samples. The model there is zero, or the polynomial.

*Size.* The matrix is full for all kernels except Wendland's. Storage grows as $N^2$ and the solution as $N^3$. Ten thousand samples need $800\ \text{MB}$ for the matrix, and a hundred thousand need another method.

*No error bar.* The interpolant returns a value and nothing else. Kriging with a Gaussian correlation and a constant trend gives the very same curve as a Gaussian RBF with a constant added. It arrives there from a statistical model, and this model also delivers an estimate of the error at each point.

## Related Scripts

- [Radial Basis Functions](../../../scripts/algorithms/radial_basis_functions/): fits the six kernels and the noisy data.
- [RBF Shape Parameter Trade-Off](../../../scripts/plots/rbf_shape_parameter_tradeoff/): sweeps the width and records the true error, the leave-one-out estimate and the condition number.
- [Condition Number of the Correlation Matrix](../../../scripts/algorithms/condition_number_of_the_correlation_matrix/): shows the same conflict for the correlation functions of kriging.
- [Cross-Design Generalization](../../../scripts/plots/cross_design_generalization/): is a synthetic illustration of why a surrogate trained on one design family can fail on another: three ridge-regression models trained on family X, family Y and both are tested on held-out designs of each family.
- [Kriging Interpolation](../../../scripts/algorithms/kriging_interpolation/): builds an ordinary kriging model of the Forrester function $y(x) = (6x-2)^2 \sin(12x-4)$ from nine equally spaced samples with a compactly supported cubic correlation function, estimates the correlation parameter $\theta$ by maximum likelihood, and compares the predictor and its $\pm 2\hat{s}$ band for $\theta$ below, at and above the estimate.

## Exercises

**Exercise 1.** Interpolate $y = 1, 2, 0$ at $x = 0, 1, 3$ with the linear kernel $\varphi(r) = r$ and no polynomial. Find the heights and $s(2)$. What does the interpolant look like?

<details>
<summary>Answer</summary>

The equations are $`c_2 + 3c_3 = 1`$, $`c_1 + 2c_3 = 2`$ and $`3c_1 + 2c_2 = 0`$. They give $`c_1 = \frac23`$, $`c_2 = -1`$ and $`c_3 = \frac23`$. Then $`s(2) = \frac23\cdot2 - 1\cdot1 + \frac23\cdot1 = 1`$. That is the mean of the neighbouring values 2 and 0. A sum of functions $`|x - x^{(j)}|`$ is straight between the samples, so the interpolant connects the data by straight lines.

</details>

**Exercise 2.** For six equally spaced points on $[0, 1]$ (spacing 0.2), compute the 2-norm condition number of the Gaussian RBF matrix for $\varepsilon = 1$, $10$ and $100$. Discuss the trade-off in choosing $\varepsilon$.

<details>
<summary>Answer</summary>

$\mathrm{cond}(A) \approx 3.4 \times 10^6$ for $\varepsilon = 1$, $1.07$ for $\varepsilon = 10$, and $1.00$ for $\varepsilon = 100$.

Small $\varepsilon$ gives wide, nearly identical basis functions: the matrix is almost singular, but the interpolant is smooth. Large $\varepsilon$ gives narrow bumps that barely overlap ($e^{-(10 \times 0.2)^2} = e^{-4} \approx 0.018$ between neighbours): the matrix is well conditioned, but the interpolant drops toward zero between samples. Good choices balance accuracy and conditioning, for example by minimizing Rippa's LOOCV error.

</details>

**Exercise 3.** Show that the Gaussian RBF matrix $A_{ij} = \exp(-\varepsilon^2(x_i - x_j)^2)$ is positive definite for distinct points $x_1, \ldots, x_N \in \mathbb{R}$, so the interpolation system always has a unique solution. Use the Fourier representation $`e^{-\varepsilon^2 h^2} = \frac{1}{2\varepsilon\sqrt{\pi}}\int_{-\infty}^{\infty} e^{-\omega^2/(4\varepsilon^2)}\,e^{i\omega h}\,d\omega`$.

<details>
<summary>Answer</summary>

For any real $\mathbf{c} \ne 0$,

```math
\mathbf{c}^T A \mathbf{c} = \sum_{j,k} c_j c_k
e^{-\varepsilon^2(x_j - x_k)^2} = \frac{1}{2\varepsilon\sqrt{\pi}}\int_{-\infty}^{\infty}
e^{-\omega^2/(4\varepsilon^2)}\left|\sum_j c_j e^{i\omega x_j}\right|^2 d\omega \ge 0
```

The weight $e^{-\omega^2/(4\varepsilon^2)}$ is strictly positive, so the integral vanishes only if $\sum_j c_j e^{i\omega x_j} = 0$ for all $\omega$. For distinct $x_j$ the exponentials are linearly independent, which forces $\mathbf{c} = 0$. Hence $\mathbf{c}^T A \mathbf{c} > 0$ for all $\mathbf{c} \ne 0$, and $A$ is nonsingular. The same argument (Bochner's theorem) holds in $\mathbb{R}^d$.

</details>

**Exercise 4.** Interpolate $y = 2x$ at $x = 0, 0.2, \ldots, 1$ with the cubic kernel $\varphi(r) = r^3$, first without and then with a linear tail, $s(x) = \sum_j c_j|x - x^{(j)}|^3 + b_0 + b_1 x$ with side conditions $\sum_j c_j = 0$ and $\sum_j c_j x^{(j)} = 0$. Evaluate $s(0.1)$ in both cases.

<details>
<summary>Answer</summary>

Without the tail, the weights are $\mathbf{c} \approx (9.010, -15.179, 3.447, 1.392, -9.015, 4.216)$ and $s(0.1) = 0.2421$ against the exact $0.2$, a 21% error, even though the data are linear.

With the tail, the augmented system

```math
\begin{pmatrix} A & P \\ P^T & 0 \end{pmatrix}\begin{pmatrix} \mathbf{c} \\ \mathbf{b} \end{pmatrix} = \begin{pmatrix} \mathbf{y} \\ \mathbf{0} \end{pmatrix}, \qquad P = [\mathbf{1}, \mathbf{x}]
```

gives $\mathbf{c} = 0$ and $(b_0, b_1) = (0, 2)$, so $s(x) = 2x$ exactly and $s(0.1) = 0.2$. The cubic kernel is conditionally positive definite of order 2, and the linear tail both guarantees solvability and reproduces linear trends.

</details>

**Exercise 5.** Repeat the two-sample example of the text with the smoothing system $(A + \lambda I)\mathbf{c} = \mathbf{y}$ for $\lambda = 0.1$ and $\lambda = 1$. Compute the fitted values at the two data points, the residuals, and the condition numbers, and compare with the interpolant.

<details>
<summary>Answer</summary>

The interpolant has $\mathrm{cond}(A) = (1 + e^{-1})/(1 - e^{-1}) = 2.164$.

- $\lambda = 0.1$: $\mathbf{c} = (0.3389, 1.7048)$, fitted values $A\mathbf{c} = (0.9661, 1.8295)$, residuals $\lambda\mathbf{c} = (0.0339, 0.1705)$, condition number 2.005.
- $\lambda = 1$: $\mathbf{c} = (0.3271, 0.9398)$, fitted values $(0.6729, 1.0602)$, residuals $(0.3271, 0.9398)$, condition number 1.451.

The residuals equal $\lambda\mathbf{c}$, as derived in the note. With a decaying kernel and no tail, smoothing shrinks the fit toward zero, so a large $\lambda$ removes the trend along with the noise; in practice a tail or a constant mean is added and $\lambda$ is chosen by LOOCV.

</details>

## References

- R. L. Hardy, "Multiquadric equations of topography and other irregular surfaces", *Journal of Geophysical Research* 76(8), 1905–1915, 1971.
- C. A. Micchelli, "Interpolation of scattered data: distance matrices and conditionally positive definite functions", *Constructive Approximation* 2, 11–22, 1986.
- R. Schaback, "Error estimates and condition numbers for radial basis function interpolation", *Advances in Computational Mathematics* 3, 251–264, 1995.
- H. Wendland, "Piecewise polynomial, positive definite and compactly supported radial functions of minimal degree", *Advances in Computational Mathematics* 4, 389–396, 1995.
- S. Rippa, "An algorithm for selecting a good value for the parameter c in radial basis function interpolation", *Advances in Computational Mathematics* 11(2–3), 193–210, 1999.
- T. A. Driscoll and B. Fornberg, "Interpolation in the limit of increasingly flat radial basis functions", *Computers & Mathematics with Applications* 43(3–5), 413–422, 2002.
- M. D. Buhmann, *Radial Basis Functions: Theory and Implementations*, Cambridge University Press, 2003.
- H. Wendland, *Scattered Data Approximation*, Cambridge University Press, 2005.
- G. E. Fasshauer, *Meshfree Approximation Methods with MATLAB*, World Scientific, 2007.
- A. de Boer, M. S. van der Schoot and H. Bijl, "Mesh deformation based on radial basis function interpolation", *Computers & Structures* 85(11–14), 784–795, 2007.
- A. I. J. Forrester, A. Sóbester and A. J. Keane, *Engineering Design via Surrogate Modelling: A Practical Guide*, Wiley, 2008.
