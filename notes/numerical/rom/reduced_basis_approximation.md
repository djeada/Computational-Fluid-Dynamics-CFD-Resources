# Reduced Basis Approximation

Suppose a reduced model tells you that the hottest point of a component is at 78 degrees. The limit is 80. Is the design safe? That depends on whether the model is wrong by one degree or by five, and the only way to find out seems to be the expensive simulation the model was meant to replace.

The reduced basis method answers the question without that simulation. For problems like heat conduction it delivers with every result a number that the error cannot exceed. The number is cheap, because it needs only the residual, the amount by which the reduced solution fails to satisfy the equations. And since it is cheap, it can be evaluated at thousands of parameter values, find the one where the model is worst, and tell us where to compute the next expensive solution. This note develops both uses. It assumes the ideas of [Parametrized Variational Problems](parameterized_variational_problems.md) and calls the underlying finite element solution the truth, as in [Truth Discretization](discretization_techniques.md).

## A Cooled Rod with One Basis Vector

A rod is heated evenly and loses heat along its length at a rate proportional to its temperature, with a coefficient $\mu$. With three inner points and all constants scaled to one, the truth is

```math
A(\mu)\,\mathbf{u} = \mathbf{f}, \qquad A(\mu) = A_1 + \mu I = \begin{pmatrix} 2 + \mu & -1 & 0 \\ -1 & 2 + \mu & -1 \\ 0 & -1 & 2 + \mu \end{pmatrix}, \qquad \mathbf{f} = \begin{pmatrix} 1 \\ 1 \\ 1 \end{pmatrix}
```

We take a crude basis with a single vector, the constant temperature $\mathbf{z} = (1, 1, 1)/\sqrt{3}$.

Offline we compute $\mathbf{z}^TA_1\mathbf{z} = 2/3$, $\mathbf{z}^T\mathbf{z} = 1$ and $\mathbf{z}^T\mathbf{f} = \sqrt{3}$. Online, for any $\mu$, the reduced equation is $`(2/3 + \mu)\,u_r = \sqrt{3}`$. For $\mu = 1$ it gives $u_r = 1.039$ and

```math
\mathbf{u}_N = (0.6,\ 0.6,\ 0.6), \qquad \text{while the truth is } \ \mathbf{u} = (0.571,\ 0.714,\ 0.571)
```

The error has the length 0.121. Now pretend we do not know the truth. Insert $\mathbf{u}_N$ into the equation and see what is left:

```math
\mathbf{r} = \mathbf{f} - A\mathbf{u}_N = \begin{pmatrix} 1 \\ 1 \\ 1 \end{pmatrix} - \begin{pmatrix} 1.2 \\ 0.6 \\ 1.2 \end{pmatrix} = \begin{pmatrix} -0.2 \\ 0.4 \\ -0.2 \end{pmatrix}, \qquad \lVert \mathbf{r} \rVert = 0.490
```

The error satisfies $A\mathbf{e} = \mathbf{r}$. The matrix stretches every vector by at least its smallest eigenvalue, here $3 - \sqrt{2} = 1.586$, so $\mathbf{e}$ cannot be longer than

```math
\lVert \mathbf{e} \rVert \le \frac{0.490}{1.586} = 0.309
```

We have bounded the error, without computing it. The bound is 2.55 times too large. It could have been at most 2.78 times too large, the ratio of the largest to the smallest eigenvalue. The rest of this note does the same for real problems.

## The Reduced Problem

The truth is a system of size $N_h$ in which the parameter is separated from the matrices:

```math
A(\mu)\,\mathbf{u}(\mu) = \mathbf{f}(\mu), \qquad A(\mu) = \sum_{q=1}^{Q_a}\theta_q(\mu)A_q, \qquad \mathbf{f}(\mu) = \sum_{q=1}^{Q_f}\theta_q^f(\mu)\mathbf{f}_q
```

Sizes are measured with the matrix $X$ of the inner product, $`\lVert \mathbf{v} \rVert_X^2 = \mathbf{v}^TX\mathbf{v}`$. The basis consists of truth solutions at $N$ chosen parameters, made orthonormal in that product and stored in the columns of $Z$. The reduced solution $\mathbf{u}_N = Z\mathbf{u}_r$ follows from the Galerkin system

```math
\left(\sum_q\theta_q(\mu)\,Z^TA_qZ\right)\mathbf{u}_r = \sum_q\theta_q^f(\mu)\,Z^T\mathbf{f}_q
```

Why use solutions as a basis? As $\mu$ varies over $p$ parameters, the solutions trace out a surface of only $p$ dimensions in the space of $N_h$ dimensions. If the surface is smooth, a few of its points span a flat space that passes close to all the others. For diffusion problems it is smooth, and the error falls exponentially with $N$. For moving fronts it is not ([n-width](rom.md#how-small-can-the-basis-be)).

The orthonormalization is not cosmetic. Solutions at neighboring parameters are almost parallel, and a matrix built from almost parallel vectors is almost singular. In an orthonormal basis the condition number of the reduced matrix is at most $\gamma/\alpha$, that of the original problem.

By [Céa's lemma](discretization_techniques.md#how-far-from-the-best), the reduced solution is within the factor $\gamma/\alpha$ of the best combination of the basis vectors. For symmetric problems it is the best one in the energy norm (Exercise 3).

## The Error Bound

The coercivity constant $\alpha(\mu)$ plays the role of the smallest eigenvalue. Multiply the error equation $A\mathbf{e} = \mathbf{r}$ by $\mathbf{e}^T$:

```math
\alpha\lVert \mathbf{e} \rVert_X^2 \le \mathbf{e}^TA\mathbf{e} = \mathbf{e}^T\mathbf{r} \le \lVert \mathbf{e} \rVert_X\lVert \mathbf{r} \rVert_{X'}, \qquad \lVert \mathbf{r} \rVert_{X'} = \sqrt{\mathbf{r}^TX^{-1}\mathbf{r}}
```

Divide by $\lVert \mathbf{e} \rVert_X$. If only a lower bound $\alpha_{\mathrm{LB}} \le \alpha$ is known, the inequality still holds:

```math
\lVert \mathbf{u}(\mu) - \mathbf{u}_N(\mu) \rVert_X \le \Delta_N(\mu) = \frac{\lVert \mathbf{r}(\mu) \rVert_{X'}}{\alpha_{\mathrm{LB}}(\mu)}
```

The ratio of bound to error is called the effectivity $\eta$. It is at least 1, or the bound would be false. It is at most $\gamma/\alpha_{\mathrm{LB}}$, because the residual cannot exceed $\gamma\lVert \mathbf{e} \rVert_X$. This limit does not depend on $N$: the bound shrinks together with the error.

Where does $\alpha_{\mathrm{LB}}$ come from? For materials with piecewise constant properties it is free. If $X$ belongs to a reference parameter $\bar{\mu}$, all $A_q$ are positive semi-definite and all factors positive, then

```math
\alpha_{\mathrm{LB}}(\mu) = \min_q\frac{\theta_q(\mu)}{\theta_q(\bar{\mu})}
```

For the [thermal block](parameterized_variational_problems.md#the-thermal-block) this is the smallest conductivity. In other cases one solves some eigenvalue problems offline and a small linear program online, the successive constraint method (Huynh et al. 2007).

## An Output Is More Accurate Than Its Field

Often only one number is wanted, $s = \boldsymbol{\ell}^T\mathbf{u}$. If $A$ is symmetric and the output uses the load itself, $\boldsymbol{\ell} = \mathbf{f}$, something pleasant happens. The error is perpendicular to the reduced space in the energy product, so

```math
s - s_N = \mathbf{f}^T\mathbf{e} = \mathbf{u}^TA\mathbf{e} = \mathbf{e}^TA\mathbf{e} \quad \Longrightarrow \quad 0 \le s - s_N \le \frac{\lVert \mathbf{r} \rVert_{X'}^2}{\alpha_{\mathrm{LB}}}
```

The output error is the *square* of the field error. A field that is right to 1% gives an output right to about 0.01%. The sign is known too: the reduced output is always too small. For other outputs one solves a second reduced problem, with $\boldsymbol{\ell}$ as its load, and uses it to correct the first. The error is then a product of two small numbers, one from each problem.

## Letting the Bound Choose the Basis

At which parameters should the expensive solutions be computed? A regular grid wastes most of them. The weak greedy algorithm (Veroy et al. 2003) asks the reduced model itself:

1. Pick a large training set of parameters, a tolerance, and a first parameter.
2. Compute the truth there, orthonormalize it against the basis, and add it.
3. Evaluate the bound $\Delta_N(\mu)$, relative to the size of the solution, for every parameter of the training set.
4. If the largest value is below the tolerance, stop. If not, go to the parameter where it occurs and repeat from step 2.

Each round costs one truth solve and thousands of cheap bounds. The algorithm is called weak because it uses the bound instead of the true error. It still converges about as fast as the best possible basis: if the $n$-width falls exponentially, so does the greedy error (Binev et al. 2011, Buffa et al. 2012).

[POD](../pod/pod_intro.md) is the alternative. It needs the truth at all training parameters and then compresses, minimizing the mean error, whereas the greedy method aims at the worst case. For a steady problem with several parameters the greedy method saves most of the solves. In a time-dependent problem every run delivers hundreds of snapshots anyway, and the two are combined: greedy in the parameters and POD in time (Haasdonk and Ohlberger 2008).

## The Thermal Block

The [script](../../../scripts/algorithms/reduced_basis_thermal_block/) applies all of this to a square of $2 \times 2$ blocks. One conductivity is fixed at 1 and three vary between 0.1 and 10. The truth has 4160 unknowns, the training set 1000 parameters, spread evenly on a logarithmic scale so that 0.1 to 1 is covered as densely as 1 to 10.

![Temperature field of one thermal block, and the greedy decay of bound and error](../../../scripts/algorithms/reduced_basis_thermal_block/reduced_basis_thermal_block.png)

On the right, the orange line is the largest relative bound over the training set and the blue one the largest true error over 50 other parameters. Both fall by about seven to eight orders of magnitude over 25 solutions: the bound from 32 to $1.6 \times 10^{-7}$, the error from 0.91 to $1.0 \times 10^{-8}$. The first few steps gain little, since the greedy method is still visiting the corners of the parameter range. After the starting point $(1, 1, 1)$ it picks $(9.3, 8.4, 0.1)$, then $(0.1, 6.7, 4.8)$, then $(6.5, 0.1, 9.2)$: always one or two blocks near an extreme.

Does this choice pay? With 15 solutions the greedy basis has a worst test error of 0.028%. Fifteen parameters drawn at random give a median of 0.11% over seven draws. The gain here is a factor of about four; its other benefit is that the bound tells you when to stop.

![Effectivity of the bound, and time per query](../../../scripts/algorithms/reduced_basis_thermal_block/thermal_block_bound_and_cost.png)

The left panel shows the price of certainty. For a typical parameter the bound is two to four times the true error, and in the worst case 39 times. It never drops below 1 and never comes near the theoretical limit of 100. The right panel shows the cost: 5 ms for the finite element solve, 0.012 ms for the reduced solve with 25 unknowns, and about 0.03 ms with the bound. That is a factor of roughly 200, and it grows with the size of the mesh, since the reduced cost does not.

## When the Bound Itself Is Computed Badly

Look again at the dashed red line in the first figure. It is the same bound from the same basis, and it stops falling near $10^{-6}$. Someone who saw only this line would conclude that the method has converged and that more basis functions are useless.

The formula is to blame. The residual depends linearly on known coefficients:

```math
X^{-1}\mathbf{r}(\mu) = W\mathbf{c}(\mu)
```

The columns of $W$ are $X^{-1}\mathbf{f}_q$ and $X^{-1}A_q\mathbf{z}_n$, computed offline, and $\mathbf{c}$ holds the factors $\theta_q^f$ and $`-\theta_q(\mathbf{u}_r)_n`$. The textbook recipe precomputes $`G = W^TXW`$ and evaluates $`\lVert \mathbf{r} \rVert_{X'}^2 = \mathbf{c}^TG\mathbf{c}`$. This is a sum of terms of order one that must cancel to give, say, $`10^{-18}`$. Computers carry 16 digits, so the sum cannot be trusted below $`10^{-16}`$, and its square root not below $`10^{-8}`$. Dividing by a small $`\alpha_{\mathrm{LB}}`$ raises that floor further.

The remedy is not to square. Factor $W = OR$ offline, with $O$ orthonormal in the $X$ product and $R$ a small triangular matrix. Then $`\lVert \mathbf{r} \rVert_{X'} = \lVert R\mathbf{c} \rVert_2`$ costs the same online and is accurate down to $10^{-16}$. The orange line uses it. It is the same loss of digits that separates the [SVD from the snapshot matrix](../pod/pod_vs_svd.md#what-squaring-destroys). Casenave, Ern and Lelièvre (2014) discuss it in detail.

## What the Certificate Does Not Say

The bound is a theorem, but it is a theorem about three things that must be kept in mind.

It measures the distance to the truth, not to reality or to the exact solution of the PDE. A model with a certified error of $10^{-7}$ on a mesh that is wrong by 15% is wrong by 15% ([mesh error](discretization_techniques.md#the-reduced-model-inherits-the-mesh-error)).

It holds for every single query, but the greedy method has checked its tolerance only on the training set. Between the training points the bound may be larger. It will say so when asked.

It needs coercivity, or at least an inf-sup constant that is not too small. For advection–diffusion at a Péclet number of 100, $\gamma/\alpha$ is 16, and at $10^5$ it is about 16,000, so the bound could be useless there. For unsteady nonlinear flow, the factor $1/\alpha$ turns into something that grows exponentially in time. There one falls back on testing, as with [POD-Galerkin models](pod_galerkin_projection.md).

## Related Scripts

- [Certified Reduced Basis Method for a Thermal Block](../../../scripts/algorithms/reduced_basis_thermal_block/): builds a certified reduced basis model of steady heat conduction in a 2D thermal block with three parametrized conductivities, using a weak greedy algorithm driven by the residual-based error bound $`\lVert r(\mu) \rVert_{X'}/\alpha_{\mathrm{LB}}(\mu)`$.
- [Parametrized Advection–Diffusion](../../../scripts/algorithms/parametrized_advection_diffusion/): solves a 1D advection–diffusion problem for a range of diffusivities with linear finite elements and shows how the stability constants, the oscillations of a coarse mesh and the mesh error limit a reduced basis model.
- [Kolmogorov n-Width of Diffusing and Translating Solutions](../../../scripts/plots/rom_n_width_decay/): compares how fast linear subspaces can approximate three parametrized solution families, a diffusing pulse, a translating pulse and a translating step, by plotting the singular values of their snapshot matrices and the worst-case error of projecting the samples onto the best $N$-dimensional subspace.

## Exercises

**Exercise 1.** A snapshot matrix has singular values $\sigma = (10, 4, 1.5, 0.5, 0.2)$. Choose $N$ so that $\sum_{i \le N}\sigma_i^2$ is at least 99% and at least 99.9% of $\sum_i\sigma_i^2$.

<details>
<summary>Answer</summary>

The squares are $100, 16, 2.25, 0.25, 0.04$, with total $118.54$. The cumulative fractions are $0.8436, 0.9786, 0.9976, 0.9997, 1$. So $N = 3$ for 99% and $N = 4$ for 99.9%.

</details>

**Exercise 2.** Build a two-vector basis from the snapshots at $\mu = 0$ and $\mu = 10$ of the cooled rod, orthonormalize it, and solve the reduced problem at $\mu = 1$. Explain why the error is zero to machine precision.

<details>
<summary>Answer</summary>

The snapshots are $\mathbf{u}(0) = A_1^{-1}\mathbf{f} = (1.5, 2, 1.5)$ and $\mathbf{u}(10) = (13/142, 7/71, 13/142) \approx (0.0915, 0.0986, 0.0915)$. After Gram–Schmidt the Galerkin system gives $\mathbf{u}_N(1) = (4/7, 5/7, 4/7)$, equal to the truth.

$A(\mu)$ and $\mathbf{f}$ are unchanged by reversing the node order, so every truth solution is symmetric, $\mathbf{u} = (p, q, p)$. These vectors form a two-dimensional subspace, which the two independent snapshots span. The solution manifold lies entirely in $V_N$, and by quasi-optimality the Galerkin error is bounded by the best-approximation error, which is zero.

</details>

**Exercise 3.** Let $A(\mu)$ be symmetric positive definite and let $\mathbf{a}$ solve the Galerkin system $Z^TAZ\mathbf{a} = Z^T\mathbf{f}$. Prove that $Z\mathbf{a}$ minimizes the energy-norm error, $`\lVert \mathbf{u}_h - Z\mathbf{a} \rVert_A \le \lVert \mathbf{u}_h - Z\mathbf{b} \rVert_A`$ for all $\mathbf{b}$, where $`\lVert \mathbf{v} \rVert_A^2 = \mathbf{v}^TA\mathbf{v}`$.

<details>
<summary>Answer</summary>

Galerkin orthogonality: $Z^TA(\mathbf{u}_h - Z\mathbf{a}) = Z^T\mathbf{f} - Z^TAZ\mathbf{a} = \mathbf{0}$. For any $\mathbf{b}$, write $\mathbf{u}_h - Z\mathbf{b} = (\mathbf{u}_h - Z\mathbf{a}) + Z(\mathbf{a} - \mathbf{b})$. Then

```math
\lVert \mathbf{u}_h - Z\mathbf{b} \rVert_A^2 = \lVert \mathbf{u}_h - Z\mathbf{a} \rVert_A^2 + 2(\mathbf{a} - \mathbf{b})^TZ^TA(\mathbf{u}_h - Z\mathbf{a}) + \lVert Z(\mathbf{a} - \mathbf{b}) \rVert_A^2 = \lVert \mathbf{u}_h - Z\mathbf{a} \rVert_A^2 + \lVert Z(\mathbf{a} - \mathbf{b}) \rVert_A^2
```

The last term is non-negative, which proves the claim. This is Céa's lemma with constant 1 in the energy norm, and it explains why the reduced solution in Exercise 2 is exact.

</details>

**Exercise 4.** In the cooled rod at $\mu = 1$ take the total temperature $s = \mathbf{f}^T\mathbf{u}$ as output. Compute $s$, $s_N$, the error and its bound for the one-vector basis.

<details>
<summary>Answer</summary>

$s = 4/7 + 5/7 + 4/7 = 13/7 = 1.857$ and $s_N = 1.8$. The error is 0.057, or 3.1%, while the field error is 11%. The bound is $`\lVert \mathbf{r} \rVert^2/\alpha = 0.24/1.586 = 0.151`$, 2.65 times the error. The reduced output is smaller than the true one, as it must be.

</details>

**Exercise 5.** Someone uses $\alpha_{\mathrm{LB}} = 2$ for the cooled rod at $\mu = 1$, arguing that $A_1$ has the eigenvalue 1 or more. What is the bound, and is it safe? What about $\mu = 1$ with the correct but simple estimate $\alpha \ge \mu$?

<details>
<summary>Answer</summary>

The bound would be $0.490/2 = 0.245$. It happens to exceed the error 0.121, but it is not a bound: the smallest eigenvalue of $A_1$ is $2 - \sqrt{2} = 0.586$, so $\alpha = 1.586 < 2$, and a residual along the corresponding eigenvector would give an error larger than claimed. An effectivity above 1 in one test does not prove a constant.

The estimate $\alpha \ge \mu = 1$ is always valid, because $A_1$ is positive definite. It gives 0.490, safe and four times too large.

</details>

## References

- A. Quarteroni, A. Manzoni and F. Negri, *Reduced Basis Methods for Partial Differential Equations: An Introduction*, Springer, 2016.
- J. S. Hesthaven, G. Rozza and B. Stamm, *Certified Reduced Basis Methods for Parametrized Partial Differential Equations*, SpringerBriefs in Mathematics, Springer, 2016.
- K. Veroy, C. Prud'homme, D. V. Rovas and A. T. Patera, "A posteriori error bounds for reduced-basis approximation of parametrized noncoercive and nonlinear elliptic partial differential equations", 16th AIAA Computational Fluid Dynamics Conference, AIAA Paper 2003-3847, 2003.
- G. Rozza, D. B. P. Huynh and A. T. Patera, "Reduced basis approximation and a posteriori error estimation for affinely parametrized elliptic coercive partial differential equations", *Archives of Computational Methods in Engineering* 15(3), 229–275, 2008.
- D. B. P. Huynh, G. Rozza, S. Sen and A. T. Patera, "A successive constraint linear optimization method for lower bounds of parametric coercivity and inf-sup stability constants", *Comptes Rendus Mathématique* 345(8), 473–478, 2007.
- P. Binev, A. Cohen, W. Dahmen, R. DeVore, G. Petrova and P. Wojtaszczyk, "Convergence rates for greedy algorithms in reduced basis methods", *SIAM Journal on Mathematical Analysis* 43(3), 1457–1472, 2011.
- A. Buffa, Y. Maday, A. T. Patera, C. Prud'homme and G. Turinici, "A priori convergence of the greedy algorithm for the parametrized reduced basis method", *ESAIM: Mathematical Modelling and Numerical Analysis* 46(3), 595–603, 2012.
- B. Haasdonk and M. Ohlberger, "Reduced basis method for finite volume approximations of parametrized linear evolution equations", *ESAIM: Mathematical Modelling and Numerical Analysis* 42(2), 277–302, 2008.
- F. Casenave, A. Ern and T. Lelièvre, "Accurate and online-efficient evaluation of the a posteriori error bound in the reduced basis method", *ESAIM: Mathematical Modelling and Numerical Analysis* 48(1), 207–229, 2014.
