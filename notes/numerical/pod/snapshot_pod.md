# The Method of Snapshots

A simulation with ten million cells saves five hundred snapshots. The covariance matrix that defines its POD modes has ten million rows and as many columns: $10^{14}$ entries, 800 TB. Yet five hundred snapshots can never produce more than 499 modes with any energy. All but 499 of its ten million eigenvalues are zero, and computing them would be work spent on nothing.

Sirovich (1987) found the way around it. Every mode is a combination of the snapshots, so instead of asking for ten million values of a mode we can ask for five hundred weights: how much of each snapshot goes into it. The eigenvalue problem for the weights is $500 \times 500$, and a laptop solves it in a fraction of a second.

## Comparing Snapshots with Snapshots

Let $\mathbf{U} \in \mathbb{R}^{N \times M}$ hold one fluctuation field $\mathbf{u}'_j$ per column, as in [POD for N Points](derivation_in_n_dim.md). A mode with $\lambda > 0$ satisfies $\mathbf{C}\boldsymbol{\phi} = \lambda\boldsymbol{\phi}$ with $\mathbf{C} = \mathbf{U}\mathbf{U}^T/(M-1)$. Divide by $\lambda$ and read the result from right to left:

```math
\boldsymbol{\phi} = \frac{1}{(M-1)\lambda}\,\mathbf{U}\,(\mathbf{U}^T\boldsymbol{\phi})
```

The bracket is a vector of $M$ numbers, and $\mathbf{U}$ times such a vector is a combination of the snapshots. So $\boldsymbol{\phi} = \mathbf{U}\mathbf{c}$ for some weights $\mathbf{c}$. Now look for an equation that the weights satisfy. Define the $M \times M$ matrix

```math
\mathbf{K} = \frac{1}{M-1}\mathbf{U}^T\mathbf{U}, \qquad K_{jl} = \frac{(\mathbf{u}'_j, \mathbf{u}'_l)}{M-1}
```

and suppose $\mathbf{K}\mathbf{v} = \lambda\mathbf{v}$. Multiplying by $\mathbf{U}$ and regrouping,

```math
\mathbf{C}\,(\mathbf{U}\mathbf{v}) = \frac{1}{M-1}\mathbf{U}\,(\mathbf{U}^T\mathbf{U}\mathbf{v}) = \mathbf{U}\,\mathbf{K}\mathbf{v} = \lambda\,(\mathbf{U}\mathbf{v})
```

Every eigenvector $\mathbf{v}$ of the small matrix gives an eigenvector $\mathbf{U}\mathbf{v}$ of the large one, with the same eigenvalue. The large matrix compares points with points, averaging over time. The small matrix compares instants with instants, summing over space.

One detail remains. The vector $\mathbf{U}\mathbf{v}$ does not have unit length:

```math
\lVert \mathbf{U}\mathbf{v} \rVert^2 = \mathbf{v}^T\mathbf{U}^T\mathbf{U}\mathbf{v} = (M-1)\lambda \quad \Longrightarrow \quad \boldsymbol{\phi}_i = \frac{\mathbf{U}\mathbf{v}_i}{\sqrt{(M-1)\lambda_i}}
```

Forgetting this factor, or using $\sqrt{\lambda_i}$ alone, is the most common bug in hand-written POD codes. It leaves the shapes right and all amplitudes wrong. The amplitudes themselves come for free:

```math
\mathbf{a}_i^T = \boldsymbol{\phi}_i^T\mathbf{U} = \sqrt{(M-1)\lambda_i}\;\mathbf{v}_i^T
```

So $\mathbf{v}_i$ is the time signal of mode $i$, scaled to unit length, and $\sqrt{(M-1)\lambda_i}$ is the singular value $\sigma_i$ of [POD and the SVD](pod_vs_svd.md).

## Three Snapshots by Hand

Take the three fluctuation fields of the [introductory example](pod_intro.md#three-snapshots-by-hand), $\mathbf{u}'_1 = (2, 1, -2)$, $\mathbf{u}'_2 = (-2, 1, 2)$ and $\mathbf{u}'_3 = (0, -2, 0)$. Their inner products are quickly found: $\mathbf{u}'_1 \cdot \mathbf{u}'_1 = 9$, $\mathbf{u}'_1 \cdot \mathbf{u}'_2 = -7$, $\mathbf{u}'_1 \cdot \mathbf{u}'_3 = -2$, and so on. With $M - 1 = 2$,

```math
\mathbf{K} = \begin{pmatrix} 4.5 & -3.5 & -1 \\ -3.5 & 4.5 & -1 \\ -1 & -1 & 2 \end{pmatrix}
```

The entries already tell a story. The first two snapshots are nearly opposite to each other, and the third is something else. The eigenvectors make this precise:

| Eigenvector $\mathbf{v}$ | Eigenvalue | $\mathbf{U}\mathbf{v}$ | Length | Mode |
| --- | --- | --- | --- | --- |
| $(1, -1, 0)/\sqrt{2}$ | 8 | $(4, 0, -4)/\sqrt{2}$ | $4 = \sqrt{2 \times 8}$ | $(1, 0, -1)/\sqrt{2}$ |
| $(1, 1, -2)/\sqrt{6}$ | 3 | $(0, 6, 0)/\sqrt{6}$ | $\sqrt{6} = \sqrt{2 \times 3}$ | $(0, 1, 0)$ |
| $(1, 1, 1)/\sqrt{3}$ | 0 | $(0, 0, 0)$ | 0 | none |

These are the modes and the shares, $`8/11 = 73\%`$ and $`3/11 = 27\%`$, that the competition of the introduction found. The last row appears in every calculation. The snapshots have their mean removed, so adding all of them gives zero, and dividing by its length would be a division by zero. A code has to throw this one away.

## The Algorithm

1. Subtract the temporal mean from every snapshot.
2. Form $\mathbf{K} = \mathbf{U}^T\mathbf{W}\mathbf{U}/(M-1)$, with the cell volumes on the diagonal of $\mathbf{W}$, or $\mathbf{W} = \mathbf{I}$ on a uniform grid.
3. Solve $\mathbf{K}\mathbf{v} = \lambda\mathbf{v}$ and sort the eigenvalues in descending order. Library routines return them ascending.
4. Discard eigenvalues below about $\epsilon\max(N, M)\lambda_1$. At least one always goes.
5. For the $r$ modes needed, compute $\boldsymbol{\phi}_i = \mathbf{U}\mathbf{v}_i/\sqrt{(M-1)\lambda_i}$ and $`a_i(t_j) = \sqrt{(M-1)\lambda_i}\,v_{ji}`$.

This is `compute_pod(snapshots, method="snapshot")` in [scripts/_numerics.py](../../../scripts/_numerics.py), for $\mathbf{W} = \mathbf{I}$. The [Snapshot POD script](../../../scripts/algorithms/snapshot_pod/) runs it on a synthetic field and finds the same shares as the SVD, 49.1, 39.2 and 11.7%. With $N = 10^6$ and $M = 500$, step 2 takes $NM^2 = 2.5 \times 10^{11}$ multiplications and dominates; step 3 takes about $M^3 = 1.25 \times 10^8$, two thousand times fewer.

For a computed flow, $\mathbf{K}$ is worth looking at before it is solved.

![Correlation matrix of 98 wake snapshots, and its first two eigenvectors](../../../scripts/algorithms/cylinder_wake_modes/wake_snapshot_correlation.png)

The left panel compares each of 98 snapshots of the [cylinder wake](../../../scripts/algorithms/cylinder_wake_modes/) with every other. Each row is a stripe pattern. A snapshot resembles the ones taken one shedding period later, 6.12 $D/U$ away (red), and is the opposite of those taken half a period later (blue). The stripes run parallel to the diagonal because only the time difference matters, not the time itself. The eigenvectors of such a matrix must be sines and cosines, and the right panel shows them: two waves of the same height, a quarter period apart. A transient would give stripes that change along the diagonal, and a single bad snapshot would show up as a pale cross.

## What the Method Offers Beyond Small Matrices

The entries of $\mathbf{K}$ are sums over the mesh. If the mesh is split over many processors, each computes the inner products of its own part and the results are added:

```math
\mathbf{K} = \frac{1}{M-1}\sum_{\text{blocks } b}\mathbf{U}_b^T\mathbf{W}_b\mathbf{U}_b
```

Nothing larger than $M \times M$ is ever exchanged. The same formula lets a small computer read the data from disk piece by piece. A new snapshot adds one row and one column.

The price is accuracy. Because $\mathbf{K}$ contains squares of the data, modes with less than about $10^{-8}$ of the leading amplitude are lost ([What Squaring Destroys](pod_vs_svd.md#what-squaring-destroys)). If the whole matrix fits into memory, use the SVD. If you have a few probes and a very long record, so that $N < M$, use the covariance matrix $\mathbf{C}$ itself.

## Choosing the Snapshots

The formula never asks when a snapshot was taken; shuffling the columns of $\mathbf{U}$ shuffles the entries of $\mathbf{v}$ and changes no mode. This is convenient and also dangerous, because POD cannot notice that the set is unrepresentative. The travelling wave $\cos(kx - \omega t)$ makes a clean test. Its exact POD has two modes with 50% each.

![Energy in mode 1 for records of different length, and for clustered snapshots](../../../scripts/algorithms/snapshot_pod/snapshot_sampling.png)

On the left, 200 snapshots are spread over records of different length. A record of a quarter period puts 95.9% into the first mode. That looks like a one-mode flow, and the mode is a standing pattern that cannot travel. Half a period still gives 84.1%. From one full period on, the share stays below 56% and settles toward 50%.

On the right the record covers exactly one period, but 80% of the snapshots were taken in its first tenth, as happens when a run saves densely around an interesting event. The shares come out as 67 and 33%. The cure is to let each snapshot count for the time it represents. Give snapshot $j$ the weight $w_j$, with $\sum_j w_j = 1$, use the weighted mean, and solve the eigenvalue problem of

```math
\tilde{K}_{jl} = \sqrt{w_j w_l}\;(\mathbf{u}'_j, \mathbf{u}'_l)
```

which restores 50 to 50. The rule for practice: cover several periods of the slowest motion that matters, space the snapshots evenly or weight them, and check that the leading modes do not change when half of the snapshots are left out.

## Related Scripts

- [Snapshot Proper Orthogonal Decomposition (Snapshot POD)](../../../scripts/algorithms/snapshot_pod/): computes POD modes of a synthetic spatio-temporal field with the snapshot method, which solves an eigenvalue problem for the $M \times M$ temporal correlation matrix instead of the much larger $N \times N$ spatial one.
- [Cylinder Wake Modes](../../../scripts/algorithms/cylinder_wake_modes/): computes vortex shedding behind a cylinder at $Re = 100$ from the Navier–Stokes equations and analyses it with POD, DMD and a three-mode mean-field model.
- [Proper Orthogonal Decomposition (POD)](../../../scripts/algorithms/pod/): performs Proper Orthogonal Decomposition on a synthetic spatio-temporal field by taking the singular value decomposition of the mean-subtracted snapshot matrix, and compares the accuracy of the SVD with that of the snapshot correlation matrix.
- [POD Analysis for Flow Fields](../../../scripts/plots/pod_analysis_for_flow_fields/): performs Proper Orthogonal Decomposition (POD) on a synthetic 100 × 50 snapshot matrix with and without removing the mean flow, and plots the share of the energy in each mode and the error of a truncated reconstruction.
- [POD Spatial Modes and Temporal Coefficients](../../../scripts/plots/pod_modes_and_temporal_coefficients/): extracts the first three POD spatial modes and their temporal coefficients from a synthetic two-dimensional, time-dependent field and plots them.

## Exercises

**Exercise 1.** By what factor is $\mathbf{K}$ smaller than $\mathbf{C}$ in storage for a PIV data set with $N = 5805$ points and $M = 3580$ snapshots, and for a simulation with $N = 10^6$ cells and $M = 1000$ snapshots?

<details>
<summary>Answer</summary>

The ratio is $(N/M)^2$. For the PIV data, $(5805/3580)^2 = 2.63$, a modest saving; here the direct method is also feasible. For the simulation, $(10^6/10^3)^2 = 10^6$: $\mathbf{C}$ would need 8 TB, $\mathbf{K}$ needs 8 MB.

</details>

**Exercise 2.** Three points and two snapshots, used without mean subtraction and with $M - 1 = 1$, give

```math
\mathbf{U} = \begin{pmatrix} 2 & 1 \\ 1 & 2 \\ 0 & 1 \end{pmatrix}
```

Compute $\mathbf{K}$, its eigenpairs, the unnormalized modes $\mathbf{U}\mathbf{v}_i$ and their norms, and the normalized modes. Compare with the eigendecomposition of $\mathbf{C} = \mathbf{U}\mathbf{U}^T$.

<details>
<summary>Answer</summary>

$`\mathbf{K} = \mathbf{U}^T\mathbf{U} = \begin{pmatrix} 5 & 4 \\ 4 & 6 \end{pmatrix}`$, with eigenvalues $(11 \pm \sqrt{65})/2$, i.e. $\lambda_1 = 9.5311$ and $\lambda_2 = 1.4689$, and eigenvectors $\mathbf{v}_1 = (0.6618, 0.7497)$ and $\mathbf{v}_2 = (-0.7497, 0.6618)$.

$\mathbf{U}\mathbf{v}_1 = (2.0733, 2.1612, 0.7497)$ has norm $3.0873 = \sqrt{\lambda_1}$, and $\mathbf{U}\mathbf{v}_2 = (-0.8376, 0.5739, 0.6618)$ has norm $1.2120 = \sqrt{\lambda_2}$. Dividing gives $\boldsymbol{\phi}_1 = (0.6716, 0.7000, 0.2428)$ and $\boldsymbol{\phi}_2 = (-0.6911, 0.4735, 0.5461)$.

$`\mathbf{C} = \begin{pmatrix} 5 & 4 & 1 \\ 4 & 5 & 2 \\ 1 & 2 & 1 \end{pmatrix}`$ has eigenvalues $9.5311$, $1.4689$ and $0$, and its first two eigenvectors equal $\boldsymbol{\phi}_1$ and $\boldsymbol{\phi}_2$ up to sign. The third has zero energy and no counterpart in $\mathbf{K}$.

</details>

**Exercise 3.** Show that if $\mathbf{K}\mathbf{v} = \lambda\mathbf{v}$ with $\lambda > 0$ and $\lVert \mathbf{v} \rVert = 1$, then $\mathbf{U}\mathbf{v} \ne \mathbf{0}$, and that two such modes with different eigenvalues are orthogonal.

<details>
<summary>Answer</summary>

$`\lVert \mathbf{U}\mathbf{v} \rVert^2 = \mathbf{v}^T\mathbf{U}^T\mathbf{U}\mathbf{v} = (M-1)\mathbf{v}^T\mathbf{K}\mathbf{v} = (M-1)\lambda > 0`$. For two eigenpairs,

```math
(\mathbf{U}\mathbf{v}_i)^T(\mathbf{U}\mathbf{v}_k) = (M-1)\mathbf{v}_i^T\mathbf{K}\mathbf{v}_k = (M-1)\lambda_k\,\mathbf{v}_i^T\mathbf{v}_k = 0
```

because eigenvectors of the symmetric $\mathbf{K}$ for different eigenvalues are orthogonal. The recovered modes inherit orthogonality from $\mathbf{V}$, and the normalization only rescales them.

</details>

**Exercise 4.** For Exercise 2, compute the coefficients $\mathbf{a}_1^T = \boldsymbol{\phi}_1^T\mathbf{U}$ directly and from $`\sqrt{(M-1)\lambda_1}\,\mathbf{v}_1^T`$, and check that $\mathbf{U} = \boldsymbol{\phi}_1\mathbf{a}_1^T + \boldsymbol{\phi}_2\mathbf{a}_2^T$ at one entry.

<details>
<summary>Answer</summary>

$\boldsymbol{\phi}_1^T\mathbf{U} = (2.0432, 2.3144)$ and $3.0873 \times (0.6618, 0.7497) = (2.0432, 2.3145)$, equal up to rounding. Similarly $`\mathbf{a}_2^T = 1.2120 \times (-0.7497, 0.6618) = (-0.9086, 0.8021)`$. At entry $`(1, 1)`$: $`0.6716 \times 2.0432 + (-0.6911)(-0.9086) = 1.3722 + 0.6279 = 2.000`$, the value of $`U_{11}`$.

</details>

## References

- L. Sirovich, "Turbulence and the dynamics of coherent structures. Part I: Coherent structures", *Quarterly of Applied Mathematics* 45(3), 1987, pp. 561–571.
- P. Holmes, J. L. Lumley, G. Berkooz and C. W. Rowley, *Turbulence, Coherent Structures, Dynamical Systems and Symmetry*, 2nd ed., Cambridge University Press, 2012.
- J. Weiss, "A tutorial on the proper orthogonal decomposition", AIAA Paper 2019-3333, *AIAA Aviation 2019 Forum*, Dallas, 2019.
- K. Taira, S. L. Brunton, S. T. M. Dawson, C. W. Rowley, T. Colonius, B. J. McKeon, O. T. Schmidt, S. Gordeyev, V. Theofilis and L. S. Ukeiley, "Modal analysis of fluid flows: An overview", *AIAA Journal* 55(12), 2017, pp. 4013–4041.
