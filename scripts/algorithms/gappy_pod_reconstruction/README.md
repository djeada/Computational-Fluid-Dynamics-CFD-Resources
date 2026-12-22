# Gappy POD Reconstruction

This script reconstructs complete flow fields from incomplete data with gappy POD: a POD basis built from complete snapshots of a synthetic cylinder wake is fitted by least squares to held-out snapshots of which only 50% of the points, a few point sensors, or the part upstream of a hidden region are known. It compares random sensor locations with locations chosen by QR factorization with column pivoting of the basis, shows how the error depends on the number of sensors and modes, and runs the iterative Everson–Sirovich procedure that builds the basis itself from gappy snapshots.

## Overview

- Uses the wake model of [pod_energy_and_truncation](../../plots/pod_energy_and_truncation/README.md) (transverse velocity $v/U_\infty$ of a vortex street plus small-scale travelling structures and noise) on a uniform $120 \times 48$ grid, $1 \le x/D \le 11$, $-3 \le y/D \le 3$.
- Builds the POD basis from $M = 200$ complete snapshots over $0 \le tU_\infty/D < 40$ with `compute_pod` from [the shared POD code](../../_numerics.py), and keeps $r = 10$ modes (95.6% of the energy).
- Tests on 20 snapshots at random times in $40 \le tU_\infty/D \le 60$, after the training record, with independent noise.
- Reconstructs each test snapshot from a random 50% of its points, and from $p$ point sensors placed at random or by QR pivoting.
- Sweeps the number of sensors $p$ (50 random layouts per $p$) and the number of modes $r$.
- Hides 10 to 90% of each test snapshot, either as one region downstream of a line or as scattered points, and records the error and the smallest singular value of the masked basis.
- Removes 30% of the entries of the training snapshots at random and refills them with the Everson–Sirovich iteration.

## Mathematical Background

### Gappy Least Squares

A snapshot is approximated as $`\mathbf{u} \approx \bar{\mathbf{u}} + \boldsymbol{\Phi}_r\mathbf{a}`$. When only the entries in the set $\mathcal{S}$ are known, with selection matrix $\mathbf{P}$ ($`\mathbf{P}^T\mathbf{P} = \mathbf{D}`$, the diagonal 0/1 mask), the coefficients minimise the misfit at the known points,

```math
\hat{\mathbf{a}} = \arg\min_{\mathbf{a}} \lVert \mathbf{P}(\mathbf{u} - \bar{\mathbf{u}} - \boldsymbol{\Phi}_r\mathbf{a}) \rVert_2^2, \qquad (\boldsymbol{\Phi}_r^T\mathbf{D}\boldsymbol{\Phi}_r)\,\hat{\mathbf{a}} = \boldsymbol{\Phi}_r^T\mathbf{D}(\mathbf{u} - \bar{\mathbf{u}})
```

and the full field is estimated as $\bar{\mathbf{u}} + \boldsymbol{\Phi}_r\hat{\mathbf{a}}$. If $\mathbf{u} - \bar{\mathbf{u}}$ lies in the span of $\boldsymbol{\Phi}_r$ and $\mathbf{P}\boldsymbol{\Phi}_r$ has full column rank, the recovery is exact. Otherwise the part of the field outside the basis is aliased into $\hat{\mathbf{a}}$, amplified by up to $`\lVert(\mathbf{P}\boldsymbol{\Phi}_r)^{+}\rVert_2 = 1/\sigma_{\min}(\mathbf{P}\boldsymbol{\Phi}_r)`$.

### Sensor Placement

QR factorization with column pivoting of $\boldsymbol{\Phi}_r^T$, $`\boldsymbol{\Phi}_r^T\boldsymbol{\Pi} = \mathbf{Q}\mathbf{R}`$, picks at each step the point whose row of $\boldsymbol{\Phi}_r$ has the largest component orthogonal to the rows already chosen; the first $r$ pivots are a greedy approximation to the $r$ points that maximise $|\det(\mathbf{P}\boldsymbol{\Phi}_r)|$. For $p > r$ the script continues greedily: with $\boldsymbol{\Theta} = \mathbf{P}\boldsymbol{\Phi}_r$, adding the row $\boldsymbol{\phi}_i$ multiplies $\det(\boldsymbol{\Theta}^T\boldsymbol{\Theta})$ by $`1 + \boldsymbol{\phi}_i^T(\boldsymbol{\Theta}^T\boldsymbol{\Theta})^{-1}\boldsymbol{\phi}_i`$, so the point with the largest value of that quadratic form is added.

### Everson–Sirovich Iteration

1. Fill every missing entry with the mean of the known values at that point.
2. Compute the POD of the filled snapshot matrix.
3. Re-estimate each snapshot from its known entries with $r$ modes by gappy least squares, and overwrite only the missing entries.
4. Repeat from step 2.

### Error Measure

All errors are relative errors of the fluctuation over the test snapshots, $`\lVert \hat{\mathbf{U}} - \mathbf{U} \rVert_F / \lVert \mathbf{U} - \bar{\mathbf{u}}\mathbf{1}^T \rVert_F`$. The full-data projection $`\boldsymbol{\Phi}_r\boldsymbol{\Phi}_r^T(\mathbf{u} - \bar{\mathbf{u}})`$ is the best any method using $r$ modes can do.

## Implementation

- `wake_components(seed)` and `wake_snapshots(x, y, t, seed, noise_std, noise_seed)` build the data, points in rows and snapshots in columns.
- `gappy_coefficients(modes, mean, values, observed)` solves the masked least-squares problem with `numpy.linalg.lstsq` (minimum-norm solution when $p < r$); `gappy_reconstruct` returns the full-field estimate.
- `qr_sensors(modes, n_sensors)` takes the pivots of `scipy.linalg.qr(modes.T, pivoting=True)` and adds further sensors by the determinant rule; `random_sensors(n_points, n_sensors, rng)` draws distinct points uniformly.
- `reconstruct_all(modes, mean, truth, observed)` handles either one shared sensor set (many right-hand sides at once) or one mask per snapshot.
- `iterative_gappy_pod(data, observed, rank, n_iter, truth)` implements the Everson–Sirovich iteration and records the error of the filled entries.
- `downstream_mask(x, y, fraction)` hides the downstream part of the field; `hidden_region_study(modes, mean, test, x, y, rng)` compares it with scattered gaps.
- `run_experiments(seed)` performs all computations; `plot_fields`, `plot_errors` and `plot_hidden_region` draw the three figures. Constants such as `RANK`, `GAP_FRACTION`, `SENSOR_COUNTS`, `N_RANDOM_DRAWS` and `N_ITERATIONS` set the experiment.

## Usage

```bash
python main.py                      # open the figures
python main.py --no-show --output . # save the three figures
```

| Flag | Meaning |
| --- | --- |
| `--no-show` | Do not open a plot window |
| `--output DIR` | Create `DIR` and save the figures as PNGs |

## Output

The script prints a test-set error of 0.240 for the full-data projection with $r = 10$, and the same 0.240 from 50% random gaps: with 2880 known points for 10 unknowns, the gaps cost nothing measurable. With 20 sensors the condition number of $\mathbf{P}\boldsymbol{\Phi}_{10}$ is 2.0 for the QR layout and 29.9 for the random layout shown. Selected rows of the sensor sweep:

| $p$ | QR pivoting | random, median of 50 |
| --- | --- | --- |
| 10 | 0.325 | 4.380 |
| 14 | 0.304 | 1.015 |
| 20 | 0.292 | 0.566 |
| 40 | 0.284 | 0.343 |
| 80 | 0.282 | 0.281 |
| 120 | 0.281 | 0.266 |

With 30 QR sensors the error is lowest at $r = 30$ (0.177). The Everson–Sirovich iteration reduces the error of the filled entries from 1.006 for the mean fill to 0.225 after 10 iterations, and the basis it produces reconstructs the gappy test snapshots with error 0.242, against 0.240 for the basis from complete data.

![A test field and its reconstructions](gappy_pod_reconstruction.png)

The top row shows that a random half of the points is plenty. Below, the 20 QR sensors (black circles) lie in two short rows near the centerline, within $2 \le x/D \le 6$ where the fluctuations peak, while many of the random sensors (green triangles) fall where the field is nearly zero. The QR layout gives a smooth estimate with an error of 33%; the random layout overshoots, 46%.

![Error against sensors, modes and iterations](gappy_pod_errors.png)

QR placement is close to its asymptote already at $p = r$, while random placement needs several times more sensors. For $p \ge 80$ random layouts are slightly better, because the error is then dominated by the energy outside the basis, which spread-out sensors sample more evenly. With 30 fixed sensors the error falls until $r = p$ and rises sharply beyond, where the problem is underdetermined. The iterative filling converges in about three iterations.

![Error for a hidden region and for scattered gaps](gappy_pod_hidden_region.png)

| Hidden | error, one region | error, scattered | $\sigma_{\min}$, one region | $\sigma_{\min}$, scattered |
| --- | --- | --- | --- | --- |
| 50% | 0.250 | 0.240 | 0.645 | 0.661 |
| 70% | 0.277 | 0.241 | 0.338 | 0.502 |
| 80% | 0.310 | 0.242 | 0.214 | 0.396 |
| 90% | 0.624 | 0.242 | 0.029 | 0.285 |

The number of known points is the same in both columns. What matters is whether they can tell the modes apart, which $\sigma_{\min}$ measures.

## Related Notes

- [Gappy POD](../../../notes/numerical/pod/gappy_pod.md)
- [Flow Feature Extraction](../../../notes/machine_learning/flow/feature_extraction.md): sparse sensor placement by QR pivoting
- [Proper Orthogonal Decomposition](../../../notes/numerical/pod/pod_intro.md)
