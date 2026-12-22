# POD for N Points

A planar PIV measurement gives a few thousand velocity vectors per image, and a simulation gives millions of values per time step. Each snapshot is a point in a space with that many dimensions, and proper orthogonal decomposition looks for the axes of the cloud the snapshots form. With two probes the cloud can be drawn ([Two-Point POD](derivation_in_2d.md)). With $N$ points it cannot, but the algebra is the same: build a covariance matrix, find its eigenvectors, project.

This note carries out those steps for a general field, first on an example small enough for paper. It then proves the four properties that every later note relies on, and deals with a question that did not arise for two probes: what to do when the points of the mesh do not represent equal amounts of space.

## From Fields to a Matrix

Write each snapshot as one long column. For one velocity component on a grid of $N_x \times N_y$ points the column has $N = N_xN_y$ entries. With several components, put all values of $u$ first, then all of $v$, and so on. The order is a matter of taste, but it must be the same for every snapshot, and it must be undone before a mode is plotted.

Subtract the time average $\bar{\mathbf{u}} = \frac{1}{M}\sum_j\mathbf{u}_j$ from each of the $M$ columns and set them side by side:

```math
\mathbf{U} = \begin{pmatrix} \mathbf{u}'_1 & \mathbf{u}'_2 & \cdots & \mathbf{u}'_M \end{pmatrix} = \begin{pmatrix} u'(\mathbf{x}_1, t_1) & \cdots & u'(\mathbf{x}_1, t_M) \\ \vdots & \ddots & \vdots \\ u'(\mathbf{x}_N, t_1) & \cdots & u'(\mathbf{x}_N, t_M) \end{pmatrix} \in \mathbb{R}^{N \times M}
```

A row is the history of one point, a column is the whole field at one instant. The functions `create_snapshot_matrix` and `compute_pod` in [scripts/_numerics.py](../../../scripts/_numerics.py) use this layout. Some texts, Weiss (2019) among them, store snapshots as rows; their formulas have every transpose swapped.

## A Four-Point Field on Paper

Four points and three instants, mean already removed:

```math
\mathbf{U} = \begin{pmatrix} 1 & 0 & -1 \\ 0 & 1 & -1 \\ -1 & 1 & 0 \\ 2 & -1 & -1 \end{pmatrix}
```

Each row sums to zero, as it must after subtracting a mean. The covariance matrix compares every point with every other point, averaging over time:

```math
\mathbf{C} = \frac{1}{M-1}\mathbf{U}\mathbf{U}^T = \frac{1}{2}\mathbf{U}\mathbf{U}^T = \begin{pmatrix} 1 & 0.5 & -0.5 & 1.5 \\ 0.5 & 1 & 0.5 & 0 \\ -0.5 & 0.5 & 1 & -1.5 \\ 1.5 & 0 & -1.5 & 3 \end{pmatrix}
```

Read it before solving anything. Point 4 fluctuates most, with variance 3. Points 1 and 4 move together (1.5), points 3 and 4 move oppositely ($-1.5$), and points 2 and 4 are unrelated (0). A good first pattern should therefore be large at point 4, positive at 1, negative at 3 and absent at 2. The eigenvector with the largest eigenvalue is exactly that:

```math
\boldsymbol{\phi}_1 = \frac{1}{\sqrt{6}}\begin{pmatrix} 1 \\ 0 \\ -1 \\ 2 \end{pmatrix}, \quad \lambda_1 = 4.5, \qquad \boldsymbol{\phi}_2 = \frac{1}{\sqrt{6}}\begin{pmatrix} 1 \\ 2 \\ 1 \\ 0 \end{pmatrix}, \quad \lambda_2 = 1.5
```

You can check the first with one row. The first row of $\mathbf{C}$ times $(1, 0, -1, 2)$ is $1 + 0.5 + 3 = 4.5$, which is $\lambda_1$ times the first entry.

The other two eigenvalues are zero. Three columns that sum to zero span at most a plane, so at most $M - 1 = 2$ modes can carry energy, however many points there are. The shares are $`4.5/6 = 75\%`$ and $`25\%`$.

Projecting the snapshots on the modes gives the amplitudes at the three instants, $\mathbf{a}_1 = (6, -3, -3)/\sqrt{6}$ and $\mathbf{a}_2 = (0, 3, -3)/\sqrt{6}$. To rebuild the largest entry of the data, point 4 at the first instant, take $\frac{2}{\sqrt{6}} \times \frac{6}{\sqrt{6}} + 0 = 2$, as it should be.

## The General Recipe

As in two dimensions, the variance of the data along a unit vector is $\boldsymbol{\phi}^T\mathbf{C}\boldsymbol{\phi}$, and making it stationary leads to an eigenvalue problem:

```math
\mathbf{C} = \frac{1}{M-1}\mathbf{U}\mathbf{U}^T \in \mathbb{R}^{N \times N}, \qquad \mathbf{C}\,\boldsymbol{\phi}_i = \lambda_i\,\boldsymbol{\phi}_i, \qquad \lambda_1 \ge \lambda_2 \ge \dots \ge 0
```

This is the discrete form of the integral equation in [Proper Orthogonal Decomposition](pod_intro.md#from-a-competition-to-an-eigenvalue-problem), with $C_{kl}$ as the estimate of the correlation between the points $\mathbf{x}_k$ and $\mathbf{x}_l$. Collect the modes as the columns of $\boldsymbol{\Phi}$. The amplitudes and the reconstruction are

```math
\mathbf{A} = \boldsymbol{\Phi}^T\mathbf{U}, \qquad \mathbf{U} = \boldsymbol{\Phi}\mathbf{A} = \sum_i \boldsymbol{\phi}_i\,\mathbf{a}_i^T, \qquad u'(\mathbf{x}_k, t_j) = \sum_i a_i(t_j)\,\phi_i(\mathbf{x}_k)
```

Row $i$ of $\mathbf{A}$ is the time history of mode $i$. Each term of the sum is a fixed picture multiplied by one time signal, and stopping after $r$ terms gives the rank-$`r`$ approximation $\mathbf{U}_r$.

The next figure applies the recipe to a synthetic field with $N = 1500$ points and $M = 100$ snapshots. It was built from three patterns, each with its own time signal, plus weak noise ([POD Spatial Modes and Temporal Coefficients](../../../scripts/plots/pod_modes_and_temporal_coefficients/)).

![First three POD modes and coefficients of a synthetic field](../../../scripts/plots/pod_modes_and_temporal_coefficients/pod_modes_and_temporal_coefficients.png)

POD was told nothing about the three patterns, yet each row shows one of them: a single cell with a 0.5 Hz signal, two cells side by side at 1 Hz, two cells on top of each other at 1.5 Hz. The shares are 68.7, 24.7 and 6.3%. The sign of a mode is arbitrary. Mode 2 may come out with red and blue exchanged and its time signal upside down; the product is the same.

This clean result needs an ingredient that real flows rarely supply. The patterns are orthogonal in space and their signals are nearly uncorrelated in time. If the time signals of two structures are correlated, POD mixes them, because it must produce uncorrelated amplitudes. In the [POD script](../../../scripts/algorithms/pod/), where the signals overlap by 14%, each mode contains about 10% of its neighbors. A POD mode is a statistical axis. It need not be a physical structure.

## Four Properties and Their Proofs

1. The modes are orthonormal, $\boldsymbol{\Phi}^T\boldsymbol{\Phi} = \mathbf{I}$. For two eigenvectors of the symmetric matrix $\mathbf{C}$, $`\lambda_i\boldsymbol{\phi}_k^T\boldsymbol{\phi}_i = \boldsymbol{\phi}_k^T\mathbf{C}\boldsymbol{\phi}_i = \lambda_k\boldsymbol{\phi}_k^T\boldsymbol{\phi}_i`$. If $\lambda_i \ne \lambda_k$, the product $\boldsymbol{\phi}_k^T\boldsymbol{\phi}_i$ must vanish. Within a repeated eigenvalue an orthonormal set can be chosen.

2. The amplitudes are uncorrelated, and the variance of the $i$-th is $\lambda_i$:

   ```math
   \frac{1}{M-1}\mathbf{A}\mathbf{A}^T = \boldsymbol{\Phi}^T\mathbf{C}\,\boldsymbol{\Phi} = \boldsymbol{\Lambda}
   ```

3. The eigenvalues add up to the total variance, because the trace of a matrix does not change when the axes are turned:

   ```math
   \sum_i \lambda_i = \mathrm{tr}\,\mathbf{C} = \frac{1}{M-1}\lVert \mathbf{U} \rVert_F^2
   ```

4. The error of a truncation is the energy left out. The neglected part is $\sum_{i > r}\boldsymbol{\phi}_i\mathbf{a}_i^T$. Its terms are orthogonal to each other, so their squares add:

   ```math
   \lVert \mathbf{U} - \mathbf{U}_r \rVert_F^2 = \sum_{i > r}\lVert \mathbf{a}_i \rVert^2 = (M-1)\sum_{i > r}\lambda_i
   ```

No other set of $r$ patterns has a smaller error. That proof is in [Proper Orthogonal Decomposition](pod_intro.md#why-the-first-r-modes-are-the-best-r).

## Cells of Different Size

So far every point has counted equally. On a CFD mesh that is a mistake. A region covered by many small cells has many entries in the column vector, and the plain sum of squares sees it as a large region.

Here is the effect in miniature. A channel is split into a left and a right half of equal area. The velocity fluctuation in the left half is $+1$ in both snapshots, and in the right half it is $+2$ and then $-2$. (With $M - 1 = 1$ and no mean removed, to keep the arithmetic short.) The energy of the left half is $1 + 1 = 2$, that of the right half $4 + 4 = 8$, so the flow divides 20 to 80. Now refine the left half into two cells. The data become

```math
\mathbf{U} = \begin{pmatrix} 1 & 1 \\ 1 & 1 \\ 2 & -2 \end{pmatrix}, \qquad \mathbf{U}\mathbf{U}^T = \begin{pmatrix} 2 & 2 & 0 \\ 2 & 2 & 0 \\ 0 & 0 & 8 \end{pmatrix}
```

with the eigenvalues 8 and 4. The left half suddenly holds 33%, although the flow has not changed.

The cure is to give every entry the area or volume $w_k$ of its cell. In the discrete inner product

```math
(\mathbf{f}, \mathbf{g})_W = \sum_k w_k f_k g_k = \mathbf{f}^T\mathbf{W}\mathbf{g} \approx \int_\Omega f\,g\, dV
```

the sum approximates an integral and no longer depends on the mesh. Maximizing the energy in this product leads to $\mathbf{C}\mathbf{W}\boldsymbol{\phi} = \lambda\boldsymbol{\phi}$. The matrix $\mathbf{C}\mathbf{W}$ is not symmetric, but there is no need for a new solver. Multiply each row of the data by $\sqrt{w_k}$, writing $\hat{\mathbf{U}} = \mathbf{W}^{1/2}\mathbf{U}$, and set $\boldsymbol{\psi} = \mathbf{W}^{1/2}\boldsymbol{\phi}$. The problem becomes an ordinary POD:

```math
\frac{1}{M-1}\hat{\mathbf{U}}\hat{\mathbf{U}}^T\boldsymbol{\psi} = \lambda\boldsymbol{\psi}, \qquad \boldsymbol{\phi} = \mathbf{W}^{-1/2}\boldsymbol{\psi}, \qquad \boldsymbol{\Phi}^T\mathbf{W}\boldsymbol{\Phi} = \mathbf{I}
```

So: scale the rows by $\sqrt{w_k}$, compute, and divide the modes by $\sqrt{w_k}$. The eigenvalues and the amplitudes need no correction. In the example the weights are $(0.5, 0.5, 1)$. The scaled first two rows are $(\sqrt{0.5}, \sqrt{0.5})$, and the eigenvalues are 8 and 2: 80 to 20 again.

![Energy of the first two modes on meshes with increasing stretching, with and without weights](../../../scripts/plots/pod_energy_and_truncation/mesh_weighting.png)

The figure repeats the test with a synthetic wake on five meshes of the same size, refined more and more toward the centerline ([POD Energy and Truncation](../../../scripts/plots/pod_energy_and_truncation/)). With area weights the first two modes hold 80.7% on every mesh. Without them the share climbs from 80.7 to 88.6%, because the small cells sit where the vortices are strongest. The red curve is a property of the mesh generator, not of the flow.

Finite elements use the mass matrix for $\mathbf{W}$. It is not diagonal, and its Cholesky factor $\mathbf{W} = \mathbf{L}\mathbf{L}^T$ takes the place of the square root: $\hat{\mathbf{U}} = \mathbf{L}^T\mathbf{U}$ and $\boldsymbol{\phi} = \mathbf{L}^{-T}\boldsymbol{\psi}$. Variables with different units, such as velocity and pressure in a compressible flow, also need weights, chosen so that the sum is an energy (Exercise 3; Rowley, Colonius and Murray 2004).

With all three velocity components and volume weights, $\lambda_i/2$ is the turbulent kinetic energy of mode $i$, per unit density and integrated over the domain. With one component or one plane, as in most PIV studies, it is the energy of what was measured. In a turbulent flow the shares are modest: Weiss (2019) finds about 20% of the longitudinal energy in the first mode and 8% in the second for a separation bubble. A shedding cylinder at $Re = 100$, with over 95% in two modes, is an exception.

## Why Nobody Forms C

The recipe has a practical flaw. For $N = 5805$, a PIV grid of $129 \times 45$ vectors, $\mathbf{C}$ takes 270 MB. For $N = 10^6$ it takes $10^{12} \times 8$ bytes, or 8 TB, and its eigenvalues would need some $10^{18}$ operations. Almost all of that would be spent on eigenvalues that are zero, since at most $M - 1$ are not. [The Method of Snapshots](snapshot_pod.md) and the [singular value decomposition](pod_vs_svd.md) compute the same modes without forming the matrix.

## Related Scripts

- [POD Spatial Modes and Temporal Coefficients](../../../scripts/plots/pod_modes_and_temporal_coefficients/): extracts the first three POD spatial modes and their temporal coefficients from a synthetic two-dimensional, time-dependent field and plots them.
- [POD Energy and Truncation](../../../scripts/plots/pod_energy_and_truncation/): computes the POD of a synthetic cylinder-wake velocity field on a stretched mesh and shows how the number of retained modes $r$ follows from the eigenvalue spectrum.
- [Proper Orthogonal Decomposition (POD)](../../../scripts/algorithms/pod/): performs Proper Orthogonal Decomposition on a synthetic spatio-temporal field by taking the singular value decomposition of the mean-subtracted snapshot matrix, and compares the accuracy of the SVD with that of the snapshot correlation matrix.
- [Cylinder Wake Modes](../../../scripts/algorithms/cylinder_wake_modes/): computes vortex shedding behind a cylinder at $Re = 100$ from the Navier–Stokes equations and analyses it with POD, DMD and a three-mode mean-field model.
- [Eigenvector Projection of Velocity Fluctuations](../../../scripts/plots/eigenvector_projection/): finds the principal directions of correlated 2D velocity fluctuations from the eigenvectors of their covariance matrix, projects the data onto them, and shows how a calibration error turns them.
- [Longitudinal Velocity Fluctuations and Projections](../../../scripts/plots/longitudinal_velocity_fluctuations_and_projections/): plots synthetic two-point velocity fluctuations as time traces, as a scatter cloud, and projected onto a unit vector, which are the first steps of the two-point POD example.
- [POD Analysis for Flow Fields](../../../scripts/plots/pod_analysis_for_flow_fields/): performs Proper Orthogonal Decomposition (POD) on a synthetic 100 × 50 snapshot matrix with and without removing the mean flow, and plots the share of the energy in each mode and the error of a truncated reconstruction.
- [POD Modes of a Two-Point Velocity Signal](../../../scripts/plots/pod_modes_2d/): applies Proper Orthogonal Decomposition to velocity signals measured at two points, a and b, and plots how much each of the two POD modes contributes to each signal.

## Exercises

**Exercise 1.** A PIV data set has $129 \times 45$ vectors per snapshot and $M = 3580$ snapshots. Estimate the double-precision storage of the covariance matrix $\mathbf{C}$ for the longitudinal component alone and for both in-plane components, and compare with the $M \times M$ matrix $\mathbf{U}^T\mathbf{U}$.

<details>
<summary>Answer</summary>

For $u'$ alone $N = 5805$, and $\mathbf{C}$ needs $5805^2 \times 8 \approx 2.70 \times 10^8$ bytes (270 MB). With $u'$ and $v'$, $`N = 11\,610`$ and $\mathbf{C}$ needs $1.08 \times 10^9$ bytes (1.08 GB, four times more). The $M \times M$ matrix needs $3580^2 \times 8 \approx 1.03 \times 10^8$ bytes (103 MB) in both cases, since it does not depend on $N$.

</details>

**Exercise 2.** For the four-point field of this note, compute $\lVert \mathbf{U} \rVert_F^2$ and verify property 4 for $r = 1$ by subtracting the one-mode reconstruction entry by entry.

<details>
<summary>Answer</summary>

The squares sum to $\lVert \mathbf{U} \rVert_F^2 = 2 + 2 + 2 + 6 = 12 = (M-1)(4.5 + 1.5)$. The one-mode reconstruction is

```math
\mathbf{U}_1 = \boldsymbol{\phi}_1\mathbf{a}_1^T = \begin{pmatrix} 1 & -0.5 & -0.5 \\ 0 & 0 & 0 \\ -1 & 0.5 & 0.5 \\ 2 & -1 & -1 \end{pmatrix}, \qquad \mathbf{U} - \mathbf{U}_1 = \begin{pmatrix} 0 & 0.5 & -0.5 \\ 0 & 1 & -1 \\ 0 & 0.5 & -0.5 \\ 0 & 0 & 0 \end{pmatrix}
```

The squared error is $4 \times 0.25 + 2 = 3 = (M-1)\lambda_2$. The first snapshot and the fourth point are already exact.

</details>

**Exercise 3.** At one point of an acoustic field the velocity fluctuates by $\pm 1$ m/s and, uncorrelated with it, the pressure by $\pm 2$ kPa. What share of the total does the pressure mode hold if the vector is $(u', p')$ with $p'$ in kPa? In Pa? If $p'$ is replaced by $p'/(\rho c)$ with $\rho = 1.2$ kg/m³ and $c = 340$ m/s?

<details>
<summary>Answer</summary>

The signals are uncorrelated, so the modes are the two axes and the shares are the shares of the variances.

In kPa: $`4/(1 + 4) = 80\%`$. In Pa: $4 \times 10^6/(1 + 4 \times 10^6)$, which is 100% to six digits. The answer depends on the unit, so neither number means anything.

With $\rho c = 408$ kg/(m² s), the scaled pressure is $2000/408 = 4.90$ m/s, with the variance 24.0 m²/s², and the share is $`24.0/25.0 = 96\%`$. This one has a meaning, because $\frac{1}{2}\rho(u'^2 + (p'/\rho c)^2)$ is the acoustic energy density.

</details>

**Exercise 4.** A cell with area $w$ is split into two cells with areas $w/2$ in which the field has the same value as before. Show that the nonzero eigenvalues of the weighted POD do not change.

<details>
<summary>Answer</summary>

The nonzero eigenvalues of $\hat{\mathbf{U}}\hat{\mathbf{U}}^T$ are those of $\hat{\mathbf{U}}^T\hat{\mathbf{U}}$ (property used by the [method of snapshots](snapshot_pod.md)). An entry of that matrix is

```math
(\hat{\mathbf{U}}^T\hat{\mathbf{U}})_{jl} = \sum_k w_k\,u'_{kj}\,u'_{kl}
```

The split cell contributed $`w\,u'_{kj}u'_{kl}`$. The two halves contribute $`\frac{w}{2}u'_{kj}u'_{kl}`$ each, the same in total. The matrix is unchanged, so its eigenvalues are too. Without weights the contribution doubles.

</details>

## References

- J. Weiss, "A tutorial on the proper orthogonal decomposition", AIAA Paper 2019-3333, *AIAA Aviation 2019 Forum*, Dallas, 2019.
- P. Holmes, J. L. Lumley, G. Berkooz and C. W. Rowley, *Turbulence, Coherent Structures, Dynamical Systems and Symmetry*, 2nd ed., Cambridge University Press, 2012.
- K. Taira, S. L. Brunton, S. T. M. Dawson, C. W. Rowley, T. Colonius, B. J. McKeon, O. T. Schmidt, S. Gordeyev, V. Theofilis and L. S. Ukeiley, "Modal analysis of fluid flows: An overview", *AIAA Journal* 55(12), 2017, pp. 4013–4041.
- C. W. Rowley, T. Colonius and R. M. Murray, "Model reduction for compressible flows using POD and Galerkin projection", *Physica D* 189(1–2), 2004, pp. 115–129.
- L. Sirovich, "Turbulence and the dynamics of coherent structures. Part I: Coherent structures", *Quarterly of Applied Mathematics* 45(3), 1987, pp. 561–571.
- S. L. Brunton and J. N. Kutz, *Data-Driven Science and Engineering: Machine Learning, Dynamical Systems, and Control*, 2nd ed., Cambridge University Press, 2022.
