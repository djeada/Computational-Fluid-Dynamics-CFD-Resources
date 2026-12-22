# POD and the Singular Value Decomposition

The textbook route to POD modes forms a covariance matrix and finds its eigenvectors. Hardly any code does that. For a mesh with a million points the matrix would fill 8 TB, and even when it fits in memory it destroys information: squaring the data squares the ratio between large and small numbers, and small modes sink below the rounding error.

The singular value decomposition (SVD) avoids both problems. It works on the snapshot matrix itself and returns, in one step, the modes, their energies and their time histories. This note shows why the two are the same thing, what is lost by squaring, and which algorithm to use for which size of problem. The notation is that of [POD for N Points](derivation_in_n_dim.md): $\mathbf{U}$ is the $N \times M$ matrix of fluctuations with one snapshot per column.

## One Factorization, Three Answers

Every matrix with $N \ge M$ can be written as

```math
\mathbf{U} = \mathbf{L}\boldsymbol{\Sigma}\mathbf{V}^T = \sum_{i=1}^{M}\sigma_i\,\boldsymbol{\ell}_i\mathbf{v}_i^T, \qquad \mathbf{L}^T\mathbf{L} = \mathbf{I}, \qquad \mathbf{V}^T\mathbf{V} = \mathbf{I}, \qquad \sigma_1 \ge \sigma_2 \ge \dots \ge 0
```

The $N$-vectors $\boldsymbol{\ell}_i$ live in space and the $M$-vectors $\mathbf{v}_i$ in time. The SVD splits the data into products of a unit spatial pattern, a unit time signal and a number $\sigma_i$ that says how large the product is. That already sounds like POD. To confirm it, insert the factorization into the covariance matrix. The time factors cancel, because $\mathbf{V}^T\mathbf{V} = \mathbf{I}$:

```math
\mathbf{C} = \frac{1}{M-1}\mathbf{U}\mathbf{U}^T = \mathbf{L}\,\frac{\boldsymbol{\Sigma}^2}{M-1}\,\mathbf{L}^T
```

This is the eigendecomposition of $\mathbf{C}$. The left singular vectors are the POD modes and $\sigma_i^2/(M-1)$ are the eigenvalues. Multiplying in the other order cancels the space factors instead:

```math
\mathbf{K} = \frac{1}{M-1}\mathbf{U}^T\mathbf{U} = \mathbf{V}\,\frac{\boldsymbol{\Sigma}^2}{M-1}\,\mathbf{V}^T
```

This $M \times M$ matrix is the one used by [the method of snapshots](snapshot_pod.md). The direct method and the method of snapshots are the two halves of one SVD, which is why they return the same modes.

| POD quantity | In the SVD | In `compute_pod` |
| --- | --- | --- |
| spatial modes $\boldsymbol{\phi}_i$ | $\boldsymbol{\ell}_i$ | `modes` |
| energies $\lambda_i$ | $\sigma_i^2/(M-1)$ | `eigenvalues` |
| share of mode $i$ | $`\sigma_i^2/\sum_k\sigma_k^2`$ | `energy_fractions` |
| amplitudes $\mathbf{a}_i^T$ | $\sigma_i\mathbf{v}_i^T$ | `coefficients` |

The function is in [scripts/_numerics.py](../../../scripts/_numerics.py). Some codes divide by $M$ instead of $M - 1$, or not at all. This rescales all energies by one factor and changes neither the modes nor the shares.

## A 2 × 3 Example

Two points and three snapshots, with the mean removed:

```math
\mathbf{U} = \begin{pmatrix} 1 & 1 & -2 \\ 1 & -1 & 0 \end{pmatrix}, \qquad \mathbf{U}\mathbf{U}^T = \begin{pmatrix} 6 & 0 \\ 0 & 2 \end{pmatrix}
```

The product is already diagonal, so the modes are $\boldsymbol{\ell}_1 = (1, 0)$ and $\boldsymbol{\ell}_2 = (0, 1)$, with $\sigma_1 = \sqrt{6} = 2.449$ and $\sigma_2 = \sqrt{2} = 1.414$. The energies are $\lambda_1 = 6/2 = 3$ and $\lambda_2 = 2/2 = 1$, shares of 75 and 25%. The time vectors follow from $\mathbf{v}_i = \mathbf{U}^T\boldsymbol{\ell}_i/\sigma_i$:

```math
\mathbf{v}_1 = \frac{1}{\sqrt{6}}\begin{pmatrix} 1 \\ 1 \\ -2 \end{pmatrix}, \qquad \mathbf{v}_2 = \frac{1}{\sqrt{2}}\begin{pmatrix} 1 \\ -1 \\ 0 \end{pmatrix}
```

Now go the other way around, starting from time:

```math
\mathbf{K} = \frac{1}{2}\mathbf{U}^T\mathbf{U} = \begin{pmatrix} 1 & 0 & -1 \\ 0 & 1 & -1 \\ -1 & -1 & 2 \end{pmatrix}, \qquad \mathbf{K}\begin{pmatrix} 1 \\ 1 \\ -2 \end{pmatrix} = \begin{pmatrix} 3 \\ 3 \\ -6 \end{pmatrix}
```

The same eigenvalue 3 appears, with $\mathbf{v}_1$ as its eigenvector. Likewise $\mathbf{K}$ maps $(1, -1, 0)$ to itself, which is the eigenvalue 1. The third eigenvalue is 0 with the eigenvector $(1, 1, 1)$, the trace left by subtracting the mean.

## Best Low-Rank Approximation

Cut the sum after $r$ terms and call the result $\mathbf{U}_r$. The Eckart–Young theorem says that no matrix of rank $r$ is closer to $\mathbf{U}$, whether distance is measured by all entries together (Frobenius norm) or by the worst direction (spectral norm):

```math
\min_{\mathrm{rank}\,\mathbf{X} \le r}\lVert \mathbf{U} - \mathbf{X} \rVert_F^2 = \sum_{i > r}\sigma_i^2, \qquad \min_{\mathrm{rank}\,\mathbf{X} \le r}\lVert \mathbf{U} - \mathbf{X} \rVert_2 = \sigma_{r+1}
```

The first statement is the optimality of POD in matrix language. The theorem does not care whether the columns are snapshots of a flow. They can be the columns of a photograph:

![A photograph rebuilt from 5, 25 and 100 singular values](../../../scripts/algorithms/image_compression_using_svd/reconstructed_images.png)

The original has $512^2 = 262{,}144$ numbers. Rank 25 needs $25 \times (512 + 512 + 1) = 25{,}625$, ten times fewer, and the man and the tripod are recognizable. The picture also shows how little an energy threshold can mean. In [this script](../../../scripts/algorithms/image_compression_using_svd/) 95% of the energy is reached with 3 terms and 99% with 21, yet even the rank-5 image is a blur. The energy sits in the broad areas of light and dark, while we recognize edges.

For periodic flow the compression is far better. The [cylinder wake](../../../scripts/algorithms/cylinder_wake_modes/) has $14{,}016 \times 98$ values on its limit cycle; four modes reproduce them with a relative error of 6.8% (Exercise 2).

## What Squaring Destroys

A computer in double precision keeps about 16 digits: the rounding unit is $\epsilon = 2.2 \times 10^{-16}$. Suppose the largest singular value is 1 and a small one is $10^{-9}$. In $\mathbf{U}$ this is no problem, since both fit easily within 16 digits. In $\mathbf{U}^T\mathbf{U}$ the small one appears as $10^{-18}$ beside 1, a hundred times below the rounding error of the matrix entries. It is gone before any eigenvalue solver starts.

An eigensolver finds the eigenvalues of $\mathbf{U}^T\mathbf{U}$ with an absolute error of about $\epsilon\sigma_1^2$. The singular value $\sigma_i$ survives only if its square is larger than that:

```math
\sigma_i \gg \sqrt{\epsilon}\,\sigma_1 \approx 1.5 \times 10^{-8}\,\sigma_1
```

The SVD computed from $\mathbf{U}$ itself has absolute errors of about $\epsilon\sigma_1$, eight orders of magnitude smaller. The [POD script](../../../scripts/algorithms/pod/) tests this on a random $1000 \times 33$ matrix whose singular values are known, half a decade apart from 1 down to $10^{-16}$.

![Computed against true singular values, and loss of orthogonality of the modes](../../../scripts/algorithms/pod/pod_accuracy.png)

On the left, the blue points of the SVD follow the exact line all the way down. The orange points from the snapshot matrix leave it near $10^{-8}$ and then run flat, reporting rounding noise as if it were energy. In single precision, common for stored simulation data, the same happens at $\sqrt{1.2 \times 10^{-7}} \approx 3 \times 10^{-4}$, a level at which real modes live.

The right panel shows the less familiar damage. Modes recovered from the snapshot matrix should be perpendicular to each other. Their overlap grows long before the singular value itself is lost, and at $10^{-8}$ a "new" mode is mostly a copy of an old one. A Galerkin model built on such a basis solves nearly singular equations.

For looking at the energetic structures of a flow none of this matters, since modes with $10^{-8}$ of the leading amplitude are noise anyway. It matters for reduced models with many modes. `compute_pod` discards every mode whose singular value (SVD route) or eigenvalue (snapshot route) is below $\epsilon\max(N, M)$ times the largest, so that it does not return amplified noise as modes.

## Which Algorithm for Which Size

| Method | Main work | Memory | When |
| --- | --- | --- | --- |
| eigenvectors of $\mathbf{C}$ | $N^2M + N^3$ | $N^2$ | few points, long records: probes |
| eigenvectors of $\mathbf{K}$ | $NM^2 + M^3$ | $M^2$ beyond the data | data on disk or spread over many processors |
| thin SVD of $\mathbf{U}$ | a few times $NM^2$ | $NM$ | the default if the data fit in memory |
| iterative SVD (Lanczos) | $NMr$ per iteration | $N(r + \text{few})$ | few modes of a large matrix |
| randomized SVD | $NM(r + p)$ per pass | $N(r + p)$ | few modes of a very large matrix |

For the wake data, one component of which is a tall thin matrix, both routes through the full data take less than a tenth of a second. For $N = 10^6$ and $M = 500$ they take some $10^{11}$ to $10^{12}$ operations, minutes on a workstation.

The randomized method (Halko, Martinsson and Tropp 2011) rests on a simple observation. If the columns of $\mathbf{U}$ lie near a space of $r$ dimensions, then $r$ random mixtures of the columns almost certainly span that space. In practice one takes $p = 5$ to $10$ extra mixtures for safety:

1. Draw a random $M \times (r + p)$ matrix $\boldsymbol{\Omega}$ and form $\mathbf{Y} = \mathbf{U}\boldsymbol{\Omega}$.
2. Orthonormalize the columns of $\mathbf{Y}$ into $\mathbf{Q}$.
3. Compute the SVD of the small matrix $`\mathbf{Q}^T\mathbf{U} = \tilde{\mathbf{L}}\boldsymbol{\Sigma}\mathbf{V}^T`$ and set $\mathbf{L} = \mathbf{Q}\tilde{\mathbf{L}}$.

On the wake data, 16 random mixtures return the first eight singular values to within 1%. Applying $\mathbf{U}\mathbf{U}^T$ once more to $\mathbf{Y}$ before step 2 brings the error below $10^{-5}$. Such power iterations are worth their cost when the spectrum falls slowly, as in turbulence. [Flow Feature Extraction](../../machine_learning/flow/feature_extraction.md#randomized-svd) has more on large data sets.

On a mesh with cells of different size, all of this applies to the scaled matrix $\mathbf{W}^{1/2}\mathbf{U}$ ([Cells of Different Size](derivation_in_n_dim.md#cells-of-different-size)).

## Related Scripts

- [Proper Orthogonal Decomposition (POD)](../../../scripts/algorithms/pod/): performs Proper Orthogonal Decomposition on a synthetic spatio-temporal field by taking the singular value decomposition of the mean-subtracted snapshot matrix, and compares the accuracy of the SVD with that of the snapshot correlation matrix.
- [Snapshot Proper Orthogonal Decomposition (Snapshot POD)](../../../scripts/algorithms/snapshot_pod/): computes POD modes of a synthetic spatio-temporal field with the snapshot method, which solves an eigenvalue problem for the $M \times M$ temporal correlation matrix instead of the much larger $N \times N$ spatial one.
- [Image Compression Using SVD](../../../scripts/algorithms/image_compression_using_svd/): compresses a grayscale image by keeping only its $r$ largest singular values and the matching singular vectors, then compares the rank-$`r`$ reconstructions with the original.
- [Airfoil Shape PCA](../../../scripts/algorithms/airfoil_shape_pca/): builds a linear shape space for NACA 4-digit airfoils by principal component analysis (PCA) of their surface coordinates and shows how few modes are needed to describe the family.
- [Cylinder Wake Modes](../../../scripts/algorithms/cylinder_wake_modes/): computes vortex shedding behind a cylinder at $Re = 100$ from the Navier–Stokes equations and analyses it with POD, DMD and a three-mode mean-field model.
- [Dynamic Mode Decomposition (DMD)](../../../scripts/algorithms/dynamic_mode_decomposition/): applies exact dynamic mode decomposition to a noisy synthetic 1D wave field built from three wave packets whose frequencies and growth rates are known, checks how well DMD recovers them, and shows how noise and slow sampling mislead it.
- [POD Analysis for Flow Fields](../../../scripts/plots/pod_analysis_for_flow_fields/): performs Proper Orthogonal Decomposition (POD) on a synthetic 100 × 50 snapshot matrix with and without removing the mean flow, and plots the share of the energy in each mode and the error of a truncated reconstruction.
- [POD Energy and Truncation](../../../scripts/plots/pod_energy_and_truncation/): computes the POD of a synthetic cylinder-wake velocity field on a stretched mesh and shows how the number of retained modes $r$ follows from the eigenvalue spectrum, with the 90% and 99% energy thresholds and reconstructions of one snapshot with $r = 1, 2, 5$ and $10$ modes.
- [POD Modes of a Two-Point Velocity Signal](../../../scripts/plots/pod_modes_2d/): applies Proper Orthogonal Decomposition to velocity signals measured at two points, a and b, and plots how much each of the two POD modes contributes to each signal.
- [POD Spatial Modes and Temporal Coefficients](../../../scripts/plots/pod_modes_and_temporal_coefficients/): extracts the first three POD spatial modes and their temporal coefficients from a synthetic two-dimensional, time-dependent field and plots them.

## Exercises

**Exercise 1.** A data set has $N = 10^6$ points and $M = 500$ snapshots. Compare the storage of $\mathbf{C}$ and $\mathbf{K}$ in double precision and the order of the work for (a) the direct method, (b) the method of snapshots and (c) the thin SVD.

<details>
<summary>Answer</summary>

$\mathbf{C}$ needs $10^{12} \times 8$ bytes $= 8$ TB; $\mathbf{K}$ needs $500^2 \times 8$ bytes $= 2$ MB.

- (a) $O(N^3) = 10^{18}$ operations.
- (b) Forming $\mathbf{K}$ costs $O(NM^2) = 2.5 \times 10^{11}$, its eigendecomposition $O(M^3) = 1.25 \times 10^8$, and the modes $O(NMr)$.
- (c) $O(NM^2) = 2.5 \times 10^{11}$, with a larger constant than (b).

(b) and (c) are of the same order; (c) is more accurate for small singular values.

</details>

**Exercise 2.** The wake data have $`N = 14\,016`$ values per snapshot and $M = 98$ snapshots. By what factor does storing the mean and four modes (patterns, time signals and singular values) reduce the amount of data?

<details>
<summary>Answer</summary>

The full matrix has $`14\,016 \times 98 = 1\,373\,568`$ numbers. Four modes need $`4 \times (14\,016 + 98 + 1) = 56\,460`$ and the mean $`14\,016`$, together $`70\,476`$. The factor is 19.5, at a relative error of 6.8% of the fluctuation. A longer record of the same periodic flow would add only 4 numbers per snapshot, so the factor grows with $M$ toward $N/4$.

</details>

**Exercise 3.** For the $2 \times 3$ example, write the rank-1 truncation $\mathbf{U}_1$ and verify the Eckart–Young error in both norms.

<details>
<summary>Answer</summary>

$`\mathbf{U}_1 = \sigma_1\boldsymbol{\ell}_1\mathbf{v}_1^T`$ has the rows $(1, 1, -2)$ and $(0, 0, 0)$. The error has the rows $(0, 0, 0)$ and $(1, -1, 0)$. Its squared Frobenius norm is $2 = \sigma_2^2$. It has rank one, so its spectral norm equals its Frobenius norm, $\sqrt{2} = \sigma_2$.

</details>

**Exercise 4.** A matrix $\mathbf{U} \in \mathbb{R}^{1000 \times 50}$ is built with exact singular values $1$, $10^{-4}$ and $\sigma_3$ (and zero otherwise). In double precision, which values of $\sigma_3$ can be recovered as $\sqrt{\mu_3}$ from the eigenvalues $\mu_i$ of $\mathbf{U}^T\mathbf{U}$, and which from the SVD? Check $\sigma_3 = 10^{-6}$ and $10^{-9}$.

<details>
<summary>Answer</summary>

The eigenvalues of $\mathbf{U}^T\mathbf{U}$ are $1$, $10^{-8}$ and $\sigma_3^2$, computed with absolute errors near $\epsilon \approx 2 \times 10^{-16}$. For $\sigma_3 = 10^{-6}$, $\mu_3 = 10^{-12}$ has a relative error of about $10^{-4}$ or less, and $\sqrt{\mu_3}$ is accurate to several digits: in a numerical test with random orthonormal factors the error is well below 1%. For $\sigma_3 = 10^{-9}$, $\mu_3 = 10^{-18}$ is below the rounding level, and $\sqrt{\mu_3}$ comes out somewhere near $10^{-8}$, a rounding artifact. The SVD of $\mathbf{U}$ returns $10^{-9}$ correctly in both cases. The threshold is $`\sigma_3 \approx \sqrt{\epsilon}\,\sigma_1 = 1.5 \times 10^{-8}`$.

</details>

## References

- C. Eckart and G. Young, "The approximation of one matrix by another of lower rank", *Psychometrika* 1(3), 1936, pp. 211–218.
- G. H. Golub and C. F. Van Loan, *Matrix Computations*, 4th ed., Johns Hopkins University Press, 2013.
- L. N. Trefethen and D. Bau, *Numerical Linear Algebra*, SIAM, 1997.
- N. Halko, P. G. Martinsson and J. A. Tropp, "Finding structure with randomness: Probabilistic algorithms for constructing approximate matrix decompositions", *SIAM Review* 53(2), 2011, pp. 217–288.
- L. Sirovich, "Turbulence and the dynamics of coherent structures. Part I: Coherent structures", *Quarterly of Applied Mathematics* 45(3), 1987, pp. 561–571.
- S. L. Brunton and J. N. Kutz, *Data-Driven Science and Engineering: Machine Learning, Dynamical Systems, and Control*, 2nd ed., Cambridge University Press, 2022.
- K. Taira, S. L. Brunton, S. T. M. Dawson, C. W. Rowley, T. Colonius, B. J. McKeon, O. T. Schmidt, S. Gordeyev, V. Theofilis and L. S. Ukeiley, "Modal analysis of fluid flows: An overview", *AIAA Journal* 55(12), 2017, pp. 4013–4041.
