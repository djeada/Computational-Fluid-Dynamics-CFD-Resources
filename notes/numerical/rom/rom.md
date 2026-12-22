# Reduced-Order Modeling

One flow solution around a wing takes two hours. An optimizer that wants a thousand of them needs 83 days, and a controller that wants an answer every millisecond cannot use the solver at all. Yet when the thousand solutions are laid side by side, they look alike. The boundary layer grows a little thicker, the suction peak a little higher. The solver has millions of unknowns because it must be able to represent any flow. The solutions we ask for use very little of that freedom.

A reduced-order model (ROM) exploits this. It computes a few solutions with the expensive model, takes them (or patterns extracted from them) as building blocks, and describes every new solution as a combination of these blocks. The unknowns are then the ten or fifty coefficients of the combination. Two questions remain, and they organize the whole subject: which blocks, and which equations for the coefficients?

## Three Unknowns Reduced to Two

Let the "expensive" model be the system $A\mathbf{u} = \mathbf{f}$ with

```math
A = \begin{pmatrix} 4 & -1 & 0 \\ -1 & 4 & -1 \\ 0 & -1 & 4 \end{pmatrix}, \qquad \mathbf{f} = \begin{pmatrix} 1 \\ 2 \\ 2 \end{pmatrix}, \qquad \mathbf{u} = A^{-1}\mathbf{f} = \begin{pmatrix} 0.446 \\ 0.786 \\ 0.696 \end{pmatrix}
```

Suppose all solutions seen so far were symmetric, with equal first and last entries. Two blocks describe every such vector, and we put them in the columns of a basis matrix:

```math
V = \begin{pmatrix} 1/\sqrt{2} & 0 \\ 0 & 1 \\ 1/\sqrt{2} & 0 \end{pmatrix}, \qquad \mathbf{u} \approx \mathbf{u}_N = V\mathbf{u}_r
```

Inserting $V\mathbf{u}_r$ gives three equations for two unknowns, which in general cannot all hold. Galerkin's choice is to require that the leftover, the residual $\mathbf{f} - AV\mathbf{u}_r$, be perpendicular to the blocks. That is two equations, $V^T(\mathbf{f} - AV\mathbf{u}_r) = \mathbf{0}$, or

```math
A_N\mathbf{u}_r = \mathbf{f}_N, \qquad A_N = V^TAV = \begin{pmatrix} 4 & -\sqrt{2} \\ -\sqrt{2} & 4 \end{pmatrix}, \qquad \mathbf{f}_N = V^T\mathbf{f} = \begin{pmatrix} 3/\sqrt{2} \\ 2 \end{pmatrix}
```

The solution is $\mathbf{u}_r = (0.808, 0.786)$, so $\mathbf{u}_N = (0.571, 0.786, 0.571)$.

Look at what the small model did. The middle value is right. The two ends are both 0.571, the average of the true values 0.446 and 0.696, because the blocks cannot tell the ends apart. The error is 0.177, or 15% of the solution. With a symmetric load such as $(1, 2, 1)$ the reduced model is exact. So the quality of a reduced model is decided first by the blocks: it can be excellent for one input and miss something obvious for the next.

## Which Equations for the Coefficients

In general, the full-order model (FOM) is a discretized PDE that depends on parameters $\mu$, such as a Reynolds number, an angle of attack or a conductivity. It has $N_h$ unknowns and can be written as a residual that must vanish, or as a system of ODEs:

```math
\mathbf{R}_h(\mathbf{u}_h; \mu) = \mathbf{0} \qquad \text{or} \qquad \frac{d\mathbf{u}_h}{dt} = \mathbf{F}_h(\mathbf{u}_h, t; \mu)
```

The reduced solution is $\mathbf{u}_N = \bar{\mathbf{u}} + V\mathbf{u}_r$, with $N \ll N_h$ columns in $V$ and a fixed reference state $\bar{\mathbf{u}}$, often the mean flow. A projection-based ROM asks that the residual be perpendicular to $N$ test vectors, the columns of a matrix $W$:

```math
W^T\mathbf{R}_h(\bar{\mathbf{u}} + V\mathbf{u}_r; \mu) = \mathbf{0}
```

Galerkin projection takes $W = V$. If $A$ is symmetric and positive definite, this returns the best combination of the blocks when the error is measured in the energy norm $\sqrt{\mathbf{e}^TA\mathbf{e}}$. That is why the averages came out so sensibly above.

Flow problems are usually neither symmetric nor linear, and the guarantee is lost. The least-squares Petrov–Galerkin method (LSPG; Carlberg, Bou-Mosleh and Farhat 2011) goes back to first principles and picks the coefficients that make the residual as small as possible at each time step:

```math
\mathbf{u}_r = \arg\min_{\mathbf{y}}\left\lVert \mathbf{R}_h(\bar{\mathbf{u}} + V\mathbf{y}; \mu) \right\rVert^2 \quad \Longrightarrow \quad W = JV, \qquad J = \frac{\partial \mathbf{R}_h}{\partial \mathbf{u}}
```

It is often stable where Galerkin is not, and it is the usual choice for compressible flow with shocks. In exchange the test vectors change during the solution, and the result depends on the time step (Carlberg, Barone and Antil 2017). For incompressible flow Galerkin remains common, since everything can be computed in advance ([POD-Galerkin Projection](pod_galerkin_projection.md)).

The third route does not need the equations at all. Operator inference (Peherstorfer and Willcox 2016) assumes the form $`\dot{\mathbf{u}}_r = \mathbf{c} + L\mathbf{u}_r + H(\mathbf{u}_r \otimes \mathbf{u}_r)`$ that a projection would give and fits the coefficients to data. [Dynamic mode decomposition](dmd.md) fits a linear map from each snapshot to the next. Neural networks can do the same with more freedom ([Modeling Flow Dynamics](../../machine_learning/flow/flow_dynamics.md)). Such models need no access to the solver's source code. They give up the link to the equations, and with it most error estimates and conservation laws, unless these are built into the fit.

## How the Cost Leaves the Mesh Behind

A small system is not yet a fast one. Computing $V^TA(\mu)V$ for a new $\mu$ still means assembling a matrix of size $N_h$. The gain appears when all large objects are handled once, before any question is asked. Often the parameters enter as simple factors:

```math
A(\mu) = \sum_{q=1}^{Q}\theta_q(\mu)A_q \quad \Longrightarrow \quad A_N(\mu) = \sum_{q=1}^{Q}\theta_q(\mu)\,V^TA_qV
```

The small matrices $V^TA_qV$ do not depend on $\mu$. Computing them belongs to the offline stage, together with the expensive solutions and the basis. The online stage, repeated for each new $\mu$, adds $Q$ small matrices and solves an $N \times N$ system. The number $N_h$ no longer appears.

How much is gained? In the [thermal block script](../../../scripts/algorithms/reduced_basis_thermal_block/) a finite element solve with 4160 unknowns takes about 5 ms. The reduced model with 25 unknowns takes 0.012 ms, and 0.03 ms with a guaranteed error bound: roughly 200 times faster, for one of the smallest meshes anybody would use. The offline stage has to be earned back first. With the two-hour wing solution and 50 snapshots, that happens after 51 queries (Exercise 1).

## How Small Can the Basis Be?

Everything so far assumed that a few blocks suffice. Do they? Take the set of all solutions as $\mu$ varies and ask for the best $N$ blocks anyone could choose. The largest error that remains is called the Kolmogorov $n$-width of the set:

```math
d_N = \inf_{\dim V_N = N}\ \sup_{\mu}\ \inf_{\mathbf{v} \in V_N}\lVert \mathbf{u}_h(\mu) - \mathbf{v} \rVert
```

It is a property of the solutions, not of a method. No clever algorithm gets below it with a fixed linear basis. Three families show how different it can be ([script](../../../scripts/plots/rom_n_width_decay/)).

![Members of three solution families and their best approximation with three modes](../../../scripts/plots/rom_n_width_decay/solution_families.png)

The first pulse only changes its width. Three modes reproduce it almost perfectly. The second pulse keeps its shape and moves. To a list of point values, a pulse at one place has nothing in common with the same pulse somewhere else, and three modes give half the height and false waves on both sides. The third is a step that moves, a simple stand-in for a shock.

![Singular values and worst-case errors for the three families against the number of modes](../../../scripts/plots/rom_n_width_decay/rom_n_width_decay.png)

With 5 modes the worst errors are 2% for the diffusing pulse, 79% for the moving pulse and 36% for the step. With 20 modes they are $10^{-12}$, 0.7% and 17%. With 100 modes the step is still wrong by 5.7%. Its error falls as $N^{-1/2}$, so half the error costs four times the modes (Exercise 4).

This is the main dividing line of the field. Diffusion smooths, and its solutions compress. Transport moves things, and its solutions do not. A flow with a moving shock, a contact discontinuity or a gust front belongs to the second kind. The remedies change the rules instead of the basis: different bases for different parts of the parameter range, coordinates that move with the feature, bases that adapt during the run, or curved instead of flat approximation spaces found by an autoencoder (Lee and Carlberg 2020).

A related limit appears as soon as a model leaves its data. The next figure is for a pulse that steepens into a front, governed by the [Burgers equation](pod_galerkin_projection.md#a-front-in-the-burgers-equation).

![Error of a reduced Burgers model inside and outside its training data, and its cost](../../../scripts/algorithms/pod_galerkin_burgers/burgers_rom_error.png)

Within the time covered by snapshots each extra mode pays off, down to an error of $6 \times 10^{-7}$ with 30 modes. For a slightly different viscosity the error stops near 1%. For later times it never falls below 30%, because the front has moved to a place where no snapshot had one. The three curves come from the same model. A test on the training data would only have shown the first.

## Nonlinear Terms

The offline–online split worked because $\mu$ entered as a factor. A general nonlinear term $\mathbf{f}(\mathbf{u})$ spoils it. To project $V^T\mathbf{f}(\bar{\mathbf{u}} + V\mathbf{u}_r)$ one must rebuild the full field, evaluate $\mathbf{f}$ in every cell and project, so the cost is that of the large model again.

The way out is to notice that the nonlinear term also has a small basis. Collect snapshots of $\mathbf{f}$ itself, compute $m$ POD modes $U$, and determine their coefficients from only $m$ points of the mesh. With the matrix $P$ that selects these points,

```math
\mathbf{f} \approx U(P^TU)^{-1}P^T\mathbf{f}
```

This is the discrete empirical interpolation method (DEIM; Chaturantabut and Sorensen 2010), a discrete form of the empirical interpolation method of Barrault et al. (2004). The approximation is exact at the chosen points, and between them the modes fill in. The points are found one at a time. The first is where the first mode is largest. Each further point is where the next mode is worst predicted by those already chosen.

The price of looking at so few points is a factor in the error:

```math
\lVert \mathbf{f} - U(P^TU)^{-1}P^T\mathbf{f} \rVert \le \lVert (P^TU)^{-1} \rVert_2\;\lVert \mathbf{f} - UU^T\mathbf{f} \rVert
```

As an example take the functions $e^{-\mu x^2}$ on 200 points, for $\mu$ between 1 and 20. The best approximation with 4 modes has a worst error of 0.8%; DEIM, which looks at 4 of the 200 values, reaches 1.7%. With 8 modes the two are $5 \times 10^{-6}$ and $8 \times 10^{-6}$. The guaranteed factor is between 8 and 11 throughout, and the actual loss is about a factor of two at most.

Using more points than modes and fitting by least squares is [gappy POD](../pod/gappy_pod.md). It is less sensitive to noise and is part of the GNAT method, which combines it with LSPG. The convective term of incompressible flow needs none of this. It is quadratic, and its products of modes can be computed in advance.

## Can the Answer Be Trusted?

A reduced model always returns a smooth, plausible field. The wrong ones do not look wrong. For linear problems of diffusion type there is a remarkable remedy: the residual can be computed without knowing the true solution, and it gives a guaranteed bound on the error at small cost ([Reduced Basis Approximation](reduced_basis_approximation.md)). The same bound tells the offline stage where the next expensive solution is needed most.

For unsteady nonlinear flows no useful guarantee exists. Bounds can be derived, but they grow exponentially in time and soon say nothing. In practice one compares with a few full solutions at parameters and times that were not used for training, and one watches quantities with a known budget, such as the kinetic energy.

Energy is worth watching for a second reason. Small scales in a flow drain energy from large ones. A truncated basis has no small scales, so a Galerkin model can keep energy it should lose, and its amplitudes grow too large. [POD-Galerkin Projection](pod_galerkin_projection.md#energy-with-nowhere-to-go) shows the effect with two modes and discusses the cures.

All these checks compare the reduced model with the full one. Neither knows whether the full model is right. If the mesh is too coarse, the ROM reproduces the coarse-mesh answer faithfully ([Truth Discretization](discretization_techniques.md)).

## Choosing a Method

| Family | Basis from | Equations | Error control | Suited to |
| --- | --- | --- | --- | --- |
| [Certified reduced basis](reduced_basis_approximation.md) | solutions picked by an error bound | Galerkin | guaranteed bound | linear steady or diffusive problems with many queries |
| [POD-Galerkin](pod_galerkin_projection.md) | POD of snapshots | Galerkin, quadratic for incompressible flow | tests on held-out runs | laminar and transitional incompressible flow, control |
| LSPG, GNAT | POD of snapshots | minimum residual, few mesh points | residual size | compressible flow, stiff nonlinear solvers |
| Galerkin with DEIM | POD of state and nonlinear term | Galerkin, few mesh points | DEIM factor times best error | general nonlinear PDEs |
| [DMD](dmd.md) | POD of snapshots | fitted linear map | tests | periodic flows, growth of small disturbances, diagnosis |
| Operator inference | POD of snapshots | fitted polynomial model | tests | polynomial PDEs without access to the code |
| Autoencoder models | curved space learned from data | learned or projected | tests | moving fronts, slow $n$-width decay |

Start from the singular values of a few snapshots. They cost nothing beyond data you already have and show which side of the dividing line you are on. If they fall by orders of magnitude within twenty modes, a linear basis will work, and the choice among the first six rows depends on whether you can access the solver and need a guarantee. If they do not, more snapshots will not help.

## Related Scripts

- [Kolmogorov n-Width of Diffusing and Translating Solutions](../../../scripts/plots/rom_n_width_decay/): compares how fast linear subspaces can approximate three parametrized solution families, a diffusing pulse, a translating pulse and a translating step, by plotting the singular values of their snapshot matrices and the worst-case error of projecting the samples onto the best $N$-dimensional subspace.
- [POD-Galerkin Reduced-Order Model of the Burgers Equation](../../../scripts/algorithms/pod_galerkin_burgers/): builds a POD-Galerkin reduced-order model (ROM) of the 1D viscous Burgers equation from snapshots of a 2000-point finite-difference solution, precomputes the reduced constant, linear and quadratic operators offline, and compares ROMs of 1 to 30 modes with the full-order model (FOM) inside the training window, in a later time window and at a new viscosity.
- [Certified Reduced Basis Method for a Thermal Block](../../../scripts/algorithms/reduced_basis_thermal_block/): builds a certified reduced basis model of steady heat conduction in a 2D thermal block with three parametrized conductivities, using a weak greedy algorithm driven by the residual-based error bound $`\lVert r(\mu) \rVert_{X'}/\alpha_{\mathrm{LB}}(\mu)`$.
- [Dynamic Mode Decomposition (DMD)](../../../scripts/algorithms/dynamic_mode_decomposition/): applies exact dynamic mode decomposition to a noisy synthetic 1D wave field built from three wave packets whose frequencies and growth rates are known, checks how well DMD recovers them, and shows how noise and slow sampling mislead it.
- [Cylinder Wake Modes](../../../scripts/algorithms/cylinder_wake_modes/): computes vortex shedding behind a cylinder at $Re = 100$ from the Navier–Stokes equations and analyses it with POD, DMD and a three-mode mean-field model.
- [Gappy POD Reconstruction](../../../scripts/algorithms/gappy_pod_reconstruction/): reconstructs complete flow fields from incomplete data with gappy POD: a POD basis built from complete snapshots of a synthetic cylinder wake is fitted by least squares to held-out snapshots of which only 50% of the points, a few point sensors, or the part upstream of a hidden region are known.

## Exercises

**Exercise 1.** One high-fidelity solve takes 2 hours. The offline phase uses $N_s = 50$ snapshots plus 1 hour for POD and operator assembly, and each online ROM query takes 1 second. After how many parameter queries does the ROM become cheaper in total than running the high-fidelity model for each query?

<details>
<summary>Answer</summary>

The offline cost is $50 \times 2 + 1 = 101$ h. Each query saves $2$ h $- 1$ s. The ROM wins when $`q\,(2 - 1/3600) > 101`$, i.e. $q > 50.5$, so from 51 queries onward. If the snapshots are also useful results in themselves, the break-even comes earlier.

</details>

**Exercise 2.** For $N_h = 10^6$ and $N = 20$, estimate the double-precision storage of the basis matrix $V \in \mathbb{R}^{N_h \times N}$ and of a reduced operator $A_N \in \mathbb{R}^{N \times N}$. If $`A(\mu) = \sum_{q=1}^{3}\theta_q(\mu)A_q`$ is affine, what must be stored for the online phase?

<details>
<summary>Answer</summary>

$V$: $10^6 \times 20 \times 8 = 1.6 \times 10^8$ bytes (160 MB). $A_N$: $400 \times 8 = 3.2$ kB. With affine dependence, store the three reduced matrices $V^TA_qV$ (9.6 kB in total), the reduced load vectors and the functions $\theta_q$. Online, assemble $`A_N(\mu) = \sum_q \theta_q(\mu)\,V^TA_qV`$ without touching any $N_h$-sized object. $V$ itself is needed only to reconstruct full fields.

</details>

**Exercise 3.** A DEIM basis for a nonlinear term on four points has the (non-orthonormal) columns $\mathbf{u}_1 = (1, 3, 2, 1)^T$ and $\mathbf{u}_2 = (0, 1, -1, 3)^T$. Find the two DEIM indices, the DEIM approximation of $\mathbf{f} = (2, 4, 0, 5)^T$, its error, and compare with the error of the orthogonal projection of $\mathbf{f}$ onto the same span.

<details>
<summary>Answer</summary>

The largest entry of $\mathbf{u}_1$ is at index 2, so $p_1 = 2$. Interpolating $\mathbf{u}_2$ by $\mathbf{u}_1$ at index 2 gives the coefficient $1/3$ and the residual $\mathbf{u}_2 - \mathbf{u}_1/3 = (-1/3, 0, -5/3, 8/3)$, so $p_2 = 4$.

Interpolation at indices 2 and 4 solves $3c_1 + c_2 = 4$, $c_1 + 3c_2 = 5$, so $c = (7/8, 11/8)$ and the approximation is $(0.875, 4, 0.375, 5)$. The error is $(1.125, 0, -0.375, 0)$ with norm 1.186. The orthogonal projection has error norm 1.179, so DEIM is within 0.6% of the best approximation in this span while evaluating only two of the four entries. With an orthonormalized basis the bound factor is $`\lVert (P^TU)^{-1} \rVert_2 = 1.52`$, so the guaranteed error is at most $1.52 \times 1.179 = 1.79$.

</details>

**Exercise 4.** Show that the family of unit steps $u(x;\mu) = H(\mu - x)$ on $(0, 1)$, $\mu \in [0, 1]$, cannot be approximated in $L^2$ by an $N$-dimensional space spanned by the $N$ steps at $\mu_k = k/N$ with error better than order $N^{-1/2}$, and explain what this means for a POD-Galerkin model of a moving shock.

<details>
<summary>Answer</summary>

The span of the steps $H(\mu_k - x)$ is the space of functions that are constant on each interval $(\mu_{k-1}, \mu_k)$. For a step at $\mu$ inside such an interval, the best piecewise-constant approximation on that interval is the mean value $\theta = (\mu - \mu_{k-1})N$, and the squared $L^2$ error is $\theta(1 - \theta)/N$. The worst case, $\theta = 1/2$, gives an error of $1/(2\sqrt{N})$, which decays like $N^{-1/2}$. The general lower bound, valid for every $N$-dimensional subspace, has the same rate. A linear ROM of a flow with a moving shock therefore needs about four times as many modes for each halving of the error. The truncated expansions also oscillate around the shock.

</details>

**Exercise 5.** In the three-unknown example, replace the second block by a better one: keep $\mathbf{v}_1 = (1, 0, 1)/\sqrt{2}$, $\mathbf{v}_2 = (0, 1, 0)$ and add $\mathbf{v}_3 = (1, 0, -1)/\sqrt{2}$. Without solving a $3 \times 3$ system, find the third coefficient and the solution.

<details>
<summary>Answer</summary>

$`A\mathbf{v}_3 = (4, 0, -4)/\sqrt{2} = 4\mathbf{v}_3`$, which is perpendicular to the other two blocks. The third equation is therefore separate, $`4u_{r,3} = \mathbf{v}_3 \cdot \mathbf{f} = (1 - 2)/\sqrt{2}`$, so $`u_{r,3} = -0.177`$. It adds $`-0.177\,\mathbf{v}_3 = (-0.125, 0, 0.125)`$ to the earlier result: $(0.571 - 0.125, 0.786, 0.571 + 0.125) = (0.446, 0.786, 0.696)$, the exact solution. The size of the missing coefficient is exactly the error of the two-block model.

</details>

## References

- P. Benner, S. Gugercin and K. Willcox, "A survey of projection-based model reduction methods for parametric dynamical systems", *SIAM Review* 57(4), 483–531, 2015.
- A. Quarteroni, A. Manzoni and F. Negri, *Reduced Basis Methods for Partial Differential Equations: An Introduction*, Springer, 2016.
- J. S. Hesthaven, G. Rozza and B. Stamm, *Certified Reduced Basis Methods for Parametrized Partial Differential Equations*, SpringerBriefs in Mathematics, Springer, 2016.
- K. Carlberg, C. Bou-Mosleh and C. Farhat, "Efficient non-linear model reduction via a least-squares Petrov–Galerkin projection and compressive tensor approximations", *International Journal for Numerical Methods in Engineering* 86(2), 155–181, 2011.
- K. Carlberg, M. Barone and H. Antil, "Galerkin v. least-squares Petrov–Galerkin projection in nonlinear model reduction", *Journal of Computational Physics* 330, 693–734, 2017.
- B. Peherstorfer and K. Willcox, "Data-driven operator inference for nonintrusive projection-based model reduction", *Computer Methods in Applied Mechanics and Engineering* 306, 196–215, 2016.
- M. Barrault, Y. Maday, N. C. Nguyen and A. T. Patera, "An 'empirical interpolation' method: application to efficient reduced-basis discretization of partial differential equations", *Comptes Rendus Mathématique* 339(9), 667–672, 2004.
- S. Chaturantabut and D. C. Sorensen, "Nonlinear model reduction via discrete empirical interpolation", *SIAM Journal on Scientific Computing* 32(5), 2737–2764, 2010.
- K. Lee and K. T. Carlberg, "Model reduction of dynamical systems on nonlinear manifolds using deep convolutional autoencoders", *Journal of Computational Physics* 404, 108973, 2020.
- Z. Wang, I. Akhtar, J. Borggaard and T. Iliescu, "Proper orthogonal decomposition closure models for turbulent flows: a numerical comparison", *Computer Methods in Applied Mechanics and Engineering* 237–240, 10–26, 2012.
