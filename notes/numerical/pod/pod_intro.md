# Proper Orthogonal Decomposition

Look at a cylinder shedding vortices and you see one motion, repeated: vortices leave alternately from the top and the bottom and drift downstream. Look at the data file and you see something else. The simulation behind the figures below stores 14,016 velocity values at every instant, and nothing in that list of numbers says that the flow is simple. Proper orthogonal decomposition (POD) closes this gap. Given a collection of flow fields, it finds the spatial patterns that describe the whole collection with the fewest terms.

The central idea is a competition. Fix the number of patterns you are willing to keep, say two. Among all possible pairs of patterns, which pair leaves the smallest error when every snapshot is rebuilt from it? For the wake the winning pair captures 95.5% of the fluctuation energy, so 14,016 numbers per instant shrink to two amplitudes with an average error of 21%. The same mathematics is called principal component analysis in statistics and the Karhunen–Loève expansion in probability theory.

## Three Snapshots by Hand

Take a "flow" with three points, seen at three instants:

```math
\mathbf{u}_1 = \begin{pmatrix} 7 \\ 6 \\ 3 \end{pmatrix}, \qquad \mathbf{u}_2 = \begin{pmatrix} 3 \\ 6 \\ 7 \end{pmatrix}, \qquad \mathbf{u}_3 = \begin{pmatrix} 5 \\ 3 \\ 5 \end{pmatrix}
```

The average over the three instants is $\bar{\mathbf{u}} = (5, 5, 5)$. We want to describe how the flow departs from this mean, so we subtract it. The fluctuations are

```math
\mathbf{u}'_1 = \begin{pmatrix} 2 \\ 1 \\ -2 \end{pmatrix}, \qquad \mathbf{u}'_2 = \begin{pmatrix} -2 \\ 1 \\ 2 \end{pmatrix}, \qquad \mathbf{u}'_3 = \begin{pmatrix} 0 \\ -2 \\ 0 \end{pmatrix}
```

Their total energy, the sum of all squares, is $9 + 9 + 4 = 22$. Now test a few candidate patterns. A pattern $\boldsymbol{\phi}$ is a vector of length one, and the best multiple of it for a given snapshot is the projection $a = \boldsymbol{\phi} \cdot \mathbf{u}'$. The energy it captures is the sum of $a^2$ over the snapshots.

| Pattern $\boldsymbol{\phi}$ | Projections $a$ | Energy captured | Share |
| --- | --- | --- | --- |
| $(1, 1, 1)/\sqrt{3}$: all points together | $(1, 1, -2)/\sqrt{3}$ | 2 | 9% |
| $(0, 1, 0)$: the middle point alone | $(1, 1, -2)$ | 6 | 27% |
| $(1, 0, 0)$: the first point alone | $(2, -2, 0)$ | 8 | 36% |
| $(1, 0, -1)/\sqrt{2}$: the ends in opposition | $(4, -4, 0)/\sqrt{2}$ | 16 | 73% |

The last pattern wins, and no other unit vector does better. It is the first POD mode. The second mode is the best pattern at right angles to it, here $(0, 1, 0)$ with 27%. Together they hold $16 + 6 = 22$, everything. Three snapshots with their mean removed never need more than two modes, because the three fluctuations sum to zero and the third is fixed by the other two.

Keeping only the first mode leaves out 27% of the energy. The error it makes is larger than that number suggests: error is a length and energy is a length squared, so the relative error is $`\sqrt{6/22} = 52\%`$. This square root returns below, when we choose how many modes to keep.

## What "Best" Means

For a real flow, replace the three points by a domain $\Omega$ and the three instants by $M$ of them. Split the velocity into a mean and a fluctuation, $`\mathbf{u}(\mathbf{x}, t) = \bar{\mathbf{u}}(\mathbf{x}) + \mathbf{u}'(\mathbf{x}, t)`$, and measure overlap and size with the inner product

```math
(\mathbf{f}, \mathbf{g}) = \int_\Omega \mathbf{f}(\mathbf{x}) \cdot \mathbf{g}(\mathbf{x})\, d\mathbf{x}, \qquad \lVert \mathbf{f} \rVert^2 = (\mathbf{f}, \mathbf{f})
```

For a velocity field $\lVert \mathbf{u}' \rVert^2$ is twice the kinetic energy of the fluctuation per unit density, which is why the word energy is used for any field.

POD asks for orthonormal patterns $\boldsymbol{\phi}_1, \dots, \boldsymbol{\phi}_r$ that make the average squared error as small as possible:

```math
\min_{(\boldsymbol{\phi}_i, \boldsymbol{\phi}_j) = \delta_{ij}} \ \overline{\left\lVert \mathbf{u}' - \sum_{i=1}^{r} a_i\,\boldsymbol{\phi}_i \right\rVert^2}, \qquad a_i(t) = (\mathbf{u}'(\cdot, t), \boldsymbol{\phi}_i)
```

The overbar is the average over the snapshots. Because the error is perpendicular to the patterns, Pythagoras gives $`\lVert \mathbf{u}' \rVert^2 = \sum_{i \le r} a_i^2 + \lVert \text{error} \rVert^2`$. The left side is fixed by the data. Minimizing the error is therefore the same as maximizing the captured energy $`\sum_{i \le r} \overline{a_i^2}`$, which is what the table did.

## From a Competition to an Eigenvalue Problem

Trying candidates works for three points, not for thousands. To find the winner directly, write out the energy captured by one pattern:

```math
\overline{(\mathbf{u}', \boldsymbol{\phi})^2} = \int_\Omega \int_\Omega \phi_i(\mathbf{x})\, R_{ij}(\mathbf{x}, \mathbf{x}')\, \phi_j(\mathbf{x}')\, d\mathbf{x}'\, d\mathbf{x}, \qquad R_{ij}(\mathbf{x}, \mathbf{x}') = \overline{u'_i(\mathbf{x}, t)\, u'_j(\mathbf{x}', t)}
```

Here $i$ and $j$ number the velocity components, and repeated ones are summed. All the data enter through $R_{ij}$, the two-point correlation: how much the velocity at $\mathbf{x}$ and the velocity at $\mathbf{x}'$ rise and fall together ([Turbulence Statistics](../../fluid_mechanics/turbulence/statistics.md)). A pattern scores well when it links places that move together.

We maximize this under the constraint $(\boldsymbol{\phi}, \boldsymbol{\phi}) = 1$. With a Lagrange multiplier $\lambda$, setting the first variation of $\overline{(\mathbf{u}', \boldsymbol{\phi})^2} - \lambda(\boldsymbol{\phi}, \boldsymbol{\phi})$ to zero gives

```math
\int_\Omega R_{ij}(\mathbf{x}, \mathbf{x}')\, \phi_j(\mathbf{x}')\, d\mathbf{x}' = \lambda\, \phi_i(\mathbf{x})
```

This is an eigenvalue problem, posed for functions instead of vectors. Its operator is symmetric and never negative, so its eigenvalues are real, $\lambda_1 \ge \lambda_2 \ge \dots \ge 0$, and its eigenfunctions can be chosen orthonormal. Multiplying by $\phi_i$ and integrating shows what $\lambda$ means: it is the energy captured by that mode. Three facts follow.

1. The modes are orthogonal in space and the amplitudes are uncorrelated in time, $`\overline{a_k a_l} = \lambda_k\delta_{kl}`$.
2. The energies add up, $`\sum_k \lambda_k = \overline{\lVert \mathbf{u}' \rVert^2}`$, so $\lambda_k$ divided by the sum is the share of mode $k$.
3. Every mode is a combination of snapshots and inherits what all snapshots have in common. If each one is free of divergence and zero on the walls, so is each mode. This is what makes POD modes a good basis for [reduced models](../rom/pod_galerkin_projection.md).

With a finite number of points the integral becomes a matrix product. [Two-Point POD](derivation_in_2d.md) does this for a case that can be drawn, and [POD for N Points](derivation_in_n_dim.md) for a full field.

## Why the First r Modes Are the Best r

The first mode wins the competition for one pattern. It is less obvious that the first two eigenfunctions are the best *pair*; perhaps two others, neither of them a winner alone, do better together. They do not. Take any orthonormal patterns $\boldsymbol{\psi}_1, \dots, \boldsymbol{\psi}_r$ and expand them in the modes, $`\boldsymbol{\psi}_i = \sum_k c_{ik}\boldsymbol{\phi}_k`$. The energy they capture is

```math
\sum_{i=1}^{r} \overline{(\mathbf{u}', \boldsymbol{\psi}_i)^2} = \sum_k \lambda_k\,p_k, \qquad p_k = \sum_{i=1}^{r} c_{ik}^2
```

Think of $p_k$ as the fraction of mode $k$ that the patterns contain. It cannot exceed one, and the fractions add up to $r$. With a budget of $r$ whole modes to spend, the best purchase is the $r$ largest eigenvalues, each taken completely. So

```math
\sum_{i=1}^{r} \overline{(\mathbf{u}', \boldsymbol{\psi}_i)^2} \ \le \ \sum_{i=1}^{r} \lambda_i
```

and the POD modes reach equality. For a matrix of snapshots this is the Eckart–Young theorem ([POD and the SVD](pod_vs_svd.md#best-low-rank-approximation)). "Best" always refers to the chosen inner product. A different weighting of points or variables gives different modes, and on a stretched mesh the weighting must be put in by hand ([weighted inner products](derivation_in_n_dim.md#cells-of-different-size)).

## A Real Wake in Two Numbers

The [Cylinder Wake Modes](../../../scripts/algorithms/cylinder_wake_modes/) script solves the two-dimensional Navier–Stokes equations around a cylinder at $Re = 100$ and waits until the shedding is periodic. The computed Strouhal number is 0.163; Williamson's fit to experiments, $St = -3.3265/Re + 0.1816 + 1.6 \times 10^{-4}Re$, gives 0.164. POD is then applied to 98 velocity fields that cover four shedding periods.

![A vorticity snapshot, the mean flow and the first two POD modes of the wake at Re = 100](../../../scripts/algorithms/cylinder_wake_modes/wake_pod_modes.png)

Compare the snapshot with the mean at the top: the mean has two smooth shear layers and no vortices, although it is made of nothing but fields with vortices. The modes below supply what is missing. Each is a row of alternating blobs, and mode 2 is mode 1 moved downstream by a quarter of a wavelength.

That shift explains why the modes come in pairs. A single mode is a fixed picture whose brightness changes; it can flicker but it cannot travel. A travelling wave needs two such pictures, because

```math
\cos(kx - \omega t) = \cos kx\,\cos\omega t + \sin kx\,\sin\omega t
```

![Energy per mode of the wake, and the amplitudes of modes 1 to 3 plotted against each other](../../../scripts/algorithms/cylinder_wake_modes/wake_pod_energy.png)

On the left, the bars come two by two: 48.6 and 46.9%, then 2.0 and 2.0%, then 0.2 and 0.2%. The second pair is the second harmonic, at twice the shedding frequency. On the right, the state of the whole flow is a point that runs once around the blue circle per shedding period, while the third amplitude goes up and down twice. A flow with 14,016 values per instant has become a clock hand.

## How Many Modes to Keep

The share of energy in the first $r$ modes and the root-mean-square relative error of rebuilding the snapshots from them are

```math
E(r) = \frac{\sum_{i \le r}\lambda_i}{\sum_i\lambda_i}, \qquad \varepsilon(r) = \sqrt{1 - E(r)}
```

The square root is easy to forget. For the wake, two modes hold 95.5% of the energy and leave an error of 21%; four modes hold 99.5% and leave 6.8%. A basis with "99% of the energy" is a basis with a 10% error.

Real spectra fall more slowly when small scales are present. The next example is a synthetic wake: three harmonics of a vortex street plus thirty weak travelling structures and noise, so that the ingredients are known ([POD Energy and Truncation](../../../scripts/plots/pod_energy_and_truncation/)).

![Energy spectrum of a synthetic wake and the number of modes needed for 90 and 99% of the energy](../../../scripts/plots/pod_energy_and_truncation/pod_energy_and_truncation.png)

Four modes reach 90%, and 99% takes 26. The images show what this buys.

![One snapshot of the synthetic wake rebuilt with 1, 2, 5 and 10 modes](../../../scripts/plots/pod_energy_and_truncation/truncated_snapshots.png)

With one mode the blobs are in roughly the right places but too weak, and with two they reach full strength. The tilt of the vortices needs the harmonics, and after ten modes what is left over is fine-grained and has no visible order.

There is no universal threshold. If the spectrum has a clear gap, cut there. If the data are noisy, the noise level sets the cut ([choosing the rank](../../machine_learning/flow/feature_extraction.md#choosing-the-rank)). If the modes serve a purpose, such as predicting a drag coefficient, judge them by the error in that quantity and not by their energy.

## Four Ways to Be Misled

The first is to forget the mean. The figure uses a synthetic field of three waves on a uniform stream ([POD Analysis for Flow Fields](../../../scripts/plots/pod_analysis_for_flow_fields/)).

![Energy shares with and without the mean removed, and energy left out against rms error](../../../scripts/plots/pod_analysis_for_flow_fields/pod_analysis_for_flow_fields.png)

With the mean removed, modes 1 and 2 hold 34 and 33%: one travelling wave. With the mean left in, "mode 1" is the uniform stream with 57%, and every share after it is measured against the wrong total. The spectrum looks more concentrated than it is, and this is the usual reason for a reported "99% in the first mode". The right panel repeats the warning about square roots: at six modes 10% of the energy is missing and the error is 31%.

The second is to trust a basis outside its data. The wake basis reproduces the shedding cycle to 0.8% with eight modes. Now ask the same eight modes for the steady flow, the symmetric solution that exists at the same Reynolds number but is unstable. Its difference from the mean is missed completely: the relative error is 99.99%. No snapshot contained that change of the mean, so no mode does. [POD-Galerkin Projection](../rom/pod_galerkin_projection.md#the-cylinder-wake) shows what this does to a model, and how one extra mode repairs it.

The third is to read energy as importance. The steady flow of the last paragraph differs from the shedding flow by motions that grow from almost nothing. Weak modes can feed an instability, radiate sound, or drain energy from the strong ones.

The fourth is to expect few modes from anything that moves sharply. The smooth vortex street needs two modes per harmonic. A moving shock needs hundreds, because a front at one place looks nothing like the same front elsewhere; [Reduced-Order Modeling](../rom/rom.md#how-small-can-the-basis-be) puts numbers on this.

## POD Beside Its Relatives

|  | POD | DMD | Spectral POD | Fourier |
| --- | --- | --- | --- | --- |
| Where the basis comes from | the data | the data | the data | fixed in advance |
| What a mode is best at | capturing energy | following a linear rule $\mathbf{u}_{j+1} \approx \mathbf{A}\mathbf{u}_j$ | capturing energy at one frequency | nothing in particular |
| Time signal of a mode | any | one frequency and growth rate | one frequency | any |
| Snapshots | in any order | equally spaced in time | a long equally spaced record | any |

A POD amplitude may mix several frequencies, while a mode of [dynamic mode decomposition](../rom/dmd.md) has exactly one. In a direction in which the flow is statistically the same everywhere, POD has nothing to discover and returns Fourier modes (Exercise 4).

Lumley proposed POD for turbulence in 1967 as an objective definition of a coherent structure: the pattern that correlates best with the flow on average. It became practical with the method of snapshots of Sirovich (1987), which replaces an eigenvalue problem of the size of the mesh by one of the size of the record ([The Method of Snapshots](snapshot_pod.md)). Today the modes are used to compress data ([POD and the SVD](pod_vs_svd.md)), to fill gaps and place sensors ([Gappy POD](gappy_pod.md)), and to build [reduced-order models](../rom/rom.md).

## Related Scripts

- [Cylinder Wake Modes](../../../scripts/algorithms/cylinder_wake_modes/): computes vortex shedding behind a cylinder at $Re = 100$ from the Navier–Stokes equations and analyses it with POD, DMD and a three-mode mean-field model.
- [POD Energy and Truncation](../../../scripts/plots/pod_energy_and_truncation/): computes the POD of a synthetic cylinder-wake velocity field on a stretched mesh and shows how the number of retained modes $r$ follows from the eigenvalue spectrum.
- [POD Analysis for Flow Fields](../../../scripts/plots/pod_analysis_for_flow_fields/): performs Proper Orthogonal Decomposition (POD) on a synthetic 100 × 50 snapshot matrix with and without removing the mean flow.
- [Airfoil Shape PCA](../../../scripts/algorithms/airfoil_shape_pca/): builds a linear shape space for NACA 4-digit airfoils by principal component analysis (PCA) of their surface coordinates and shows how few modes are needed to describe the family.
- [Flow Regime Clustering with POD and k-means](../../../scripts/plots/flow_regime_clustering/): groups the snapshots of a synthetic wake that switches between three flow regimes into clusters, by projecting them onto their leading POD modes and running k-means on the POD coefficients.
- [Eigenvector Projection of Velocity Fluctuations](../../../scripts/plots/eigenvector_projection/): finds the principal directions of correlated 2D velocity fluctuations from the eigenvectors of their covariance matrix, projects the data onto them, and shows how a calibration error turns them.
- [Gappy POD Reconstruction](../../../scripts/algorithms/gappy_pod_reconstruction/): reconstructs complete flow fields from incomplete data with gappy POD: a POD basis built from complete snapshots of a synthetic cylinder wake is fitted by least squares to held-out snapshots of which only 50% of the points, a few point sensors, or the part upstream of a hidden region are known.
- [Image Compression Using SVD](../../../scripts/algorithms/image_compression_using_svd/): compresses a grayscale image by keeping only its $r$ largest singular values and the matching singular vectors, then compares the rank-$`r`$ reconstructions with the original.
- [POD Spatial Modes and Temporal Coefficients](../../../scripts/plots/pod_modes_and_temporal_coefficients/): extracts the first three POD spatial modes and their temporal coefficients from a synthetic two-dimensional, time-dependent field and plots them.
- [POD-Galerkin Reduced-Order Model of the Burgers Equation](../../../scripts/algorithms/pod_galerkin_burgers/): builds a POD-Galerkin reduced-order model (ROM) of the 1D viscous Burgers equation from snapshots of a 2000-point finite-difference solution, precomputes the reduced constant, linear and quadratic operators offline, and compares ROMs of 1 to 30 modes with the full-order model (FOM) inside the training window, in a later time window and at a new viscosity.
- [Proper Orthogonal Decomposition (POD)](../../../scripts/algorithms/pod/): performs Proper Orthogonal Decomposition on a synthetic spatio-temporal field by taking the singular value decomposition of the mean-subtracted snapshot matrix, and compares the accuracy of the SVD with that of the snapshot correlation matrix.
- [Snapshot Proper Orthogonal Decomposition (Snapshot POD)](../../../scripts/algorithms/snapshot_pod/): computes POD modes of a synthetic spatio-temporal field with the snapshot method, which solves an eigenvalue problem for the $M \times M$ temporal correlation matrix instead of the much larger $N \times N$ spatial one.

## Exercises

**Exercise 1.** A snapshot set has POD eigenvalues $\lambda = (12, 6, 1.5, 0.3, 0.15, 0.05)$. How many modes are needed for at least 90% and at least 99% of the energy, and what is the rms relative reconstruction error in each case?

<details>
<summary>Answer</summary>

The total is $\sum_i \lambda_i = 20$, and the cumulative fractions are $0.60, 0.90, 0.975, 0.99, 0.9975, 1$. So $r = 2$ reaches 90% and $r = 4$ reaches 99%. The rms relative errors are $\sqrt{1 - 0.9} = 0.316$ and $\sqrt{1 - 0.99} = 0.1$: even 99% of the energy leaves a 10% error.

</details>

**Exercise 2.** A 3D CFD case has $N = 10^6$ degrees of freedom per snapshot and $M = 200$ snapshots. Compare the double-precision storage of the $N \times N$ spatial correlation matrix with that of the $M \times M$ snapshot correlation matrix and of the snapshot matrix itself.

<details>
<summary>Answer</summary>

$N \times N$: $10^{12} \times 8$ bytes $= 8$ TB. $M \times M$: $200^2 \times 8$ bytes $= 320$ kB. The snapshot matrix: $2 \times 10^8 \times 8$ bytes $= 1.6$ GB. Only methods that work with the snapshot matrix or the $M \times M$ matrix are feasible ([The Method of Snapshots](snapshot_pod.md), [POD and the SVD](pod_vs_svd.md)).

</details>

**Exercise 3.** On the periodic domain $0 \le x < L$ with $L = 2\pi n/k$ for an integer $n$, consider the travelling wave $u'(x, t) = \cos(kx - \omega t)$, averaged over one period in time. Compute the two-point correlation $R(x, x')$, find the POD modes and eigenvalues, and compare with the standing wave $u'(x, t) = \cos(kx)\cos(\omega t)$.

<details>
<summary>Answer</summary>

The time average of $\cos(kx - \omega t)\cos(kx' - \omega t)$ is $R(x, x') = \frac{1}{2}\cos(k(x - x'))$. Since $\cos(k(x - x')) = \cos kx \cos kx' + \sin kx \sin kx'$, the operator has rank two, with orthonormal eigenfunctions $\sqrt{2/L}\cos kx$ and $\sqrt{2/L}\sin kx$. For the first,

```math
\int_0^L \tfrac{1}{2}\cos(k(x - x'))\sqrt{2/L}\cos kx'\, dx' = \tfrac{1}{2}\cdot\tfrac{L}{2}\sqrt{2/L}\cos kx
```

so $\lambda_1 = \lambda_2 = L/4$, 50% of the energy each. One mode can only represent a standing pattern; the wave needs the pair. For the standing wave $R = \frac{1}{2}\cos kx \cos kx'$, which has the single eigenfunction $\sqrt{2/L}\cos kx$ with $\lambda_1 = L/4$ and 100% of the energy. Sampled at $N = 64$ points and $M = 200$ instants spread over whole periods, the discrete eigenvalues are both $NM/(4(M-1)) = 16.08$, which tends to $N/4 = 16$ as $M$ grows.

</details>

**Exercise 4.** In a statistically homogeneous, periodic direction $x$ of length $L$, the correlation depends only on the separation, $R(x, x') = R(x - x')$. Show that the Fourier modes $e^{i\kappa x}$ with $\kappa = 2\pi n/L$ are eigenfunctions of the POD operator, and identify the eigenvalues.

<details>
<summary>Answer</summary>

Substitute $s = x - x'$:

```math
\int_0^L R(x - x')\, e^{i\kappa x'}\, dx' = e^{i\kappa x}\int R(s)\, e^{-i\kappa s}\, ds = \hat{R}(\kappa)\, e^{i\kappa x}
```

where periodicity lets the integral over $s$ run over any interval of length $L$. The eigenvalues are the Fourier coefficients $\hat{R}(\kappa)$ of the correlation, which by the Wiener–Khinchin theorem are the energy spectrum. POD in a homogeneous direction is therefore Fourier analysis, and POD only gives new information in inhomogeneous directions, such as the wall-normal direction of a boundary layer.

</details>

## References

- J. L. Lumley, "The structure of inhomogeneous turbulent flows", in A. M. Yaglom and V. I. Tatarski (eds.), *Atmospheric Turbulence and Radio Wave Propagation*, Nauka, Moscow, 1967, pp. 166–178.
- L. Sirovich, "Turbulence and the dynamics of coherent structures. Part I: Coherent structures", *Quarterly of Applied Mathematics* 45(3), 1987, pp. 561–571.
- G. Berkooz, P. Holmes and J. L. Lumley, "The proper orthogonal decomposition in the analysis of turbulent flows", *Annual Review of Fluid Mechanics* 25, 1993, pp. 539–575.
- P. Holmes, J. L. Lumley, G. Berkooz and C. W. Rowley, *Turbulence, Coherent Structures, Dynamical Systems and Symmetry*, 2nd ed., Cambridge University Press, 2012.
- K. Taira, S. L. Brunton, S. T. M. Dawson, C. W. Rowley, T. Colonius, B. J. McKeon, O. T. Schmidt, S. Gordeyev, V. Theofilis and L. S. Ukeiley, "Modal analysis of fluid flows: An overview", *AIAA Journal* 55(12), 2017, pp. 4013–4041.
- J. Weiss, "A tutorial on the proper orthogonal decomposition", AIAA Paper 2019-3333, *AIAA Aviation 2019 Forum*, Dallas, 2019.
- A. Towne, O. T. Schmidt and T. Colonius, "Spectral proper orthogonal decomposition and its relationship to dynamic mode decomposition and resolvent analysis", *Journal of Fluid Mechanics* 847, 2018, pp. 821–867.
- S. L. Brunton and J. N. Kutz, *Data-Driven Science and Engineering: Machine Learning, Dynamical Systems, and Control*, 2nd ed., Cambridge University Press, 2022.
- C. H. K. Williamson, "Oblique and parallel modes of vortex shedding in the wake of a circular cylinder at low Reynolds numbers", *Journal of Fluid Mechanics* 206, 1989, pp. 579–627.
