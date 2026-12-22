# Flow Regime Clustering with POD and k-means

This script groups the snapshots of a synthetic wake that switches between three flow regimes into clusters, by projecting them onto their leading POD modes and running k-means on the POD coefficients. It also varies the number of clusters, and recovers the position of a moving vortex with a diffusion map. It plots the snapshots in the plane of the first two POD coefficients colored by cluster, the cluster sequence over time, a representative snapshot of each cluster and each cluster centroid reconstructed as a field.

## Overview

- Builds 660 vorticity-like snapshots on a $96 \times 48$ grid covering $0 \leq x/D \leq 12$, $|y/D| \leq 3$, with spacing $`\Delta t = 0.1\,D/U`$.
- Runs through seven stretches of time (six switches) with three regimes: an antisymmetric (staggered) vortex street, a symmetric (varicose) street with a shorter wavelength and narrower wake, and a nearly steady wake with strong, widely spaced shear layers.
- Blends the old and new regime over 8 snapshots at each switch, and adds Gaussian noise of standard deviation 0.05.
- Computes POD with `compute_pod` from `scripts/_numerics.py` and keeps the first 10 temporal coefficients, which hold 95.1% of the fluctuation energy.
- Runs k-means with $K = 3$ on the coefficients (Lloyd iteration, k-means++ seeding, 10 restarts, lowest objective kept).
- Repeats the clustering for $K = 1$ to $8$ and computes the mean silhouette.
- Moves a single Gaussian vortex over ten radii in 101 snapshots, and compares the POD error with the first diffusion coordinate.
- Prints the k-means objective, the agreement with the true regime and the one-step cluster transition matrix.

## Mathematical Background

### POD Coordinates

The snapshots form the columns of $\mathbf{X} \in \mathbb{R}^{n \times m}$. After subtracting the temporal mean $\bar{\mathbf{x}}$, the thin SVD $`\mathbf{X} - \bar{\mathbf{x}}\mathbf{1}^T = \mathbf{U}\boldsymbol{\Sigma}\mathbf{V}^T`$ gives the POD modes $\mathbf{U}$ and the coefficients $`\mathbf{a}_i = (\boldsymbol{\Sigma}\mathbf{V}^T)_{:, i}`$ of snapshot $i$. Clustering uses the first $r = 10$ coefficients, so each snapshot becomes a point in $\mathbb{R}^{10}$.

### k-means

k-means partitions the points into $K$ clusters $C_1, \dots, C_K$ with centroids $\mathbf{c}_j$ by minimizing

```math
J = \sum_{j=1}^{K} \sum_{i \in C_j} \lVert \mathbf{a}_i - \mathbf{c}_j \rVert^2
```

Lloyd's algorithm alternates two steps:

1. Assign each point to its nearest centroid.
2. Move each centroid to the mean of its members.

Each step minimizes $J$ over one set of unknowns with the other fixed, so $J$ never increases, and the iteration stops when the assignment stops changing. The result is a local minimum, which is why the script restarts from 10 k-means++ seeds.

### Centroids as Fields and Transitions

A centroid maps back to a flow field through $`\bar{\mathbf{x}} + \mathbf{U}_r\mathbf{c}_j`$. The one-step transition probabilities

```math
P_{jk} = \frac{\#\{i : i \in C_j,\ i + 1 \in C_k\}}{\#\{i : i \in C_j\}}
```

define the cluster-based Markov model of Kaiser et al. (2014).

### Silhouette

With $a_i$ the mean distance of point $i$ to the other members of its cluster and $b_i$ the smallest mean distance to another cluster, the silhouette is the average of $`(b_i - a_i)/\max(a_i, b_i)`$.

### Diffusion Map

With $`w_{ij} = \exp(-\|\mathbf{x}_i - \mathbf{x}_j\|^2/\epsilon)`$ and row sums $d_i$, the matrix $w_{ij}/d_i$ is a random walk on the snapshots. Its eigenvectors after the constant one are smooth coordinates along the data (Coifman and Lafon, 2006). The code solves the symmetric problem $`w_{ij}/\sqrt{d_id_j}`$ and divides its eigenvectors by $\sqrt{d_i}$. The length $\sqrt\epsilon$ is three median distances between nearest neighbours.

## Implementation

- `regime_field(X, Y, t, ...)` evaluates one regime: shear layers at $y = \pm$ `offset` with the given `strength`, plus a downstream-growing travelling wave whose upper and lower rows have opposite (`antisym=True`) or equal sign.
- `make_snapshots(seed)` follows `SCHEDULE`, blends regimes for `BLEND_STEPS` snapshots and returns the snapshot matrix, the true labels (with $-1$ for blended snapshots) and the times.
- `kmeans(points, k, rng)` runs Lloyd's algorithm from `kmeans_plus_plus` seeds and returns the labels, centroids and the objective after each assignment; `best_kmeans` keeps the best of `N_RESTARTS` runs.
- `relabel_by_majority` names each cluster after the true regime most of its members belong to, and `transition_matrix` counts one-step transitions.
- `silhouette` and `cluster_count_study` compare the values of $K$.
- `moving_vortex`, `diffusion_map` and `vortex_study` treat the single vortex.
- `REGIMES`, `SCHEDULE`, `N_POD` and `N_CLUSTERS` set the regimes, the switching sequence, the number of POD coefficients and $K$.

## Usage

```bash
python main.py                          # show the figures
python main.py --no-show --output .     # save the figures as PNGs in the current directory
```

## Output

![Snapshots in the plane of two POD amplitudes, recovered regimes, one snapshot and the average of each regime](flow_regime_clustering.png)

The three regimes form three compact groups in the $(a_1, a_2)$ plane, connected by the blended snapshots. k-means converges in 7 iterations and agrees with the true regime for all 612 snapshots outside the blends. The averages of the clusters lose the travelling waves seen in the snapshots, because the waves pass at every phase. The transition matrix has diagonal entries of 0.988 to 0.993.

![Spread and silhouette against the number of clusters, and the sequence of clusters for K = 6](cluster_count.png)

| $K$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| $J(K)/J(1)$ | 1.000 | 0.495 | 0.310 | 0.235 | 0.187 | 0.144 | 0.113 | 0.091 |
| silhouette |  | 0.524 | 0.513 | 0.521 | 0.521 | 0.538 | 0.553 | 0.559 |

Neither measure points to the true number, 3. With more clusters the regimes are cut into phases of the shedding cycle.

![A moving vortex, its reconstruction from 2 and 6 modes, the POD error and the diffusion coordinate](moving_vortex.png)

The POD error is 0.615 with 2 modes, 0.212 with 6 and 0.046 with 10, and 14 modes are needed for 1%. The first diffusion coordinate alone orders all snapshots by the position of the vortex.

## Related Notes

- [Flow Feature Extraction](../../../notes/machine_learning/flow/feature_extraction.md)
- [POD in CFD](../../../notes/numerical/pod/pod_intro.md)
