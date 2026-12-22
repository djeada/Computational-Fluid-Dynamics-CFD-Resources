# Gappy POD

A PIV image has a hole where the model casts a shadow. A wing carries twenty pressure taps, and the engineer wants the pressure everywhere. Half of a data file has been lost. In each case we know part of a field and want all of it. Interpolation from the neighboring points works for small holes. It fails when the hole is larger than the eddies, or when the known points are few and far apart.

If we have seen the flow before, we know more than the neighbors do. Suppose earlier, complete snapshots gave ten POD modes that describe the flow well. A new field is then ten unknown amplitudes instead of thousands of unknown values, and twenty measurements are more than enough to find ten numbers. Gappy POD, introduced by Everson and Sirovich (1995) to repair pictures of faces, fits the amplitudes to the known values and lets the modes fill in the rest. The modes themselves come from [Proper Orthogonal Decomposition](pod_intro.md).

## Four Points, Two Known

Take four points and two orthonormal modes with zero mean:

```math
\boldsymbol{\phi}_1 = \tfrac{1}{2}(1, 1, 1, 1), \qquad \boldsymbol{\phi}_2 = \tfrac{1}{2}(1, 1, -1, -1)
```

The true field is $\mathbf{u} = (2, 2, 1, 1)$, but we only see point 1, with the value 2, and point 3, with the value 1. Write the field as $a_1\boldsymbol{\phi}_1 + a_2\boldsymbol{\phi}_2$ and demand agreement at the two known points:

```math
\frac{a_1 + a_2}{2} = 2, \qquad \frac{a_1 - a_2}{2} = 1 \quad \Longrightarrow \quad a_1 = 3, \quad a_2 = 1
```

The modes then supply the missing values: $(3 + 1)/2 = 2$ at point 2 and $(3 - 1)/2 = 1$ at point 4. Both are exact.

Now suppose points 1 and 2 are known instead. Both equations read $(a_1 + a_2)/2 = 2$. The sum of the amplitudes is known and the difference is not, so the field at points 3 and 4 could be anything. The number of measurements is the same as before. What failed is their location: at points 1 and 2 the two modes look alike.

Everything in this note is a larger version of these two cases.

## The Least-Squares Fit

Let $\boldsymbol{\Phi}_r \in \mathbb{R}^{N \times r}$ hold the modes and $\bar{\mathbf{u}}$ the mean. A new field is known at $p$ of its $N$ points. Collect the known values in $\mathbf{y}$, and let $\mathbf{P}$ be the $p \times N$ matrix that picks the known entries out of a full vector. The part of the basis we can compare with the data consists of the rows at the known points, $\boldsymbol{\Theta} = \mathbf{P}\boldsymbol{\Phi}_r$, a small $p \times r$ matrix.

With more measurements than modes the equations cannot all be satisfied. We take the amplitudes that miss the known values by as little as possible:

```math
\hat{\mathbf{a}} = \arg\min_{\mathbf{a}}\lVert \mathbf{y} - \mathbf{P}\bar{\mathbf{u}} - \boldsymbol{\Theta}\mathbf{a} \rVert^2, \qquad \hat{\mathbf{u}} = \bar{\mathbf{u}} + \boldsymbol{\Phi}_r\hat{\mathbf{a}}
```

Setting the derivative with respect to $\mathbf{a}$ to zero gives the normal equations

```math
\mathbf{G}\hat{\mathbf{a}} = \boldsymbol{\Theta}^T(\mathbf{y} - \mathbf{P}\bar{\mathbf{u}}), \qquad \mathbf{G} = \boldsymbol{\Theta}^T\boldsymbol{\Theta} = \boldsymbol{\Phi}_r^T\mathbf{D}\boldsymbol{\Phi}_r
```

where $\mathbf{D} = \mathbf{P}^T\mathbf{P}$ is the mask, a diagonal matrix with 1 at the known points and 0 elsewhere. The matrix $\mathbf{G}$ holds the overlaps of the modes, counted at the known points only. With complete data it is the identity and we are back at the ordinary projection $\hat{\mathbf{a}} = \boldsymbol{\Phi}_r^T(\mathbf{u} - \bar{\mathbf{u}})$. With gaps the modes are no longer perpendicular as far as the data can tell, and $\mathbf{G}$ corrects for it. Skipping that correction and simply projecting the gappy field with zeros in the holes is a common mistake: with half of the points missing it returns amplitudes about half as large as they should be.

In a program, solve the least-squares problem with $\boldsymbol{\Theta}$ directly (`numpy.linalg.lstsq`). Forming $\mathbf{G}$ squares the condition number. When repairing measured data, one keeps the known values and replaces only the missing ones. On a mesh with cells of different size, multiply the rows by the square roots of the cell volumes ([weights](derivation_in_n_dim.md#cells-of-different-size)).

## How Large Is the Error?

A real field is never exactly a combination of $r$ modes. Split it into the part the basis can represent and the rest:

```math
\mathbf{u} - \bar{\mathbf{u}} = \boldsymbol{\Phi}_r\mathbf{a}^* + \mathbf{e}, \qquad \boldsymbol{\Phi}_r^T\mathbf{e} = \mathbf{0}
```

Insert this into the fit. With the pseudo-inverse $`\boldsymbol{\Theta}^{+} = (\boldsymbol{\Theta}^T\boldsymbol{\Theta})^{-1}\boldsymbol{\Theta}^T`$, the first part is recovered exactly, and the rest disturbs the amplitudes:

```math
\hat{\mathbf{a}} = \mathbf{a}^* + \boldsymbol{\Theta}^{+}\mathbf{P}\mathbf{e}, \qquad \lVert \hat{\mathbf{u}} - \mathbf{u} \rVert^2 = \lVert \mathbf{e} \rVert^2 + \lVert \boldsymbol{\Theta}^{+}\mathbf{P}\mathbf{e} \rVert^2 \le \lVert \mathbf{e} \rVert^2\left(1 + \frac{1}{\sigma_{\min}(\boldsymbol{\Theta})^2}\right)
```

The first term is the price of using $r$ modes, and no method with this basis can avoid it. The second is the price of the gaps. What the modes cannot represent is still seen by the sensors, is mistaken for modes, and is amplified by up to $1/\sigma_{\min}(\boldsymbol{\Theta})$. Measurement noise enters the same way.

So one number judges a set of measurement points: the smallest singular value of $\boldsymbol{\Theta}$. It is 1 for complete data and 0 if some combination of modes is invisible at every sensor. In the small example it is $\sqrt{1/2} = 0.71$ for points 1 and 3, and 0 for points 1 and 2. It needs only the modes and the positions, so it can be computed before anything is measured.

## Random Gaps Cost Almost Nothing

The [Gappy POD Reconstruction](../../../scripts/algorithms/gappy_pod_reconstruction/) script uses a synthetic cylinder wake on $120 \times 48 = 5760$ points. Ten modes from 200 complete snapshots hold 95.6% of the energy. The test is made on 20 later snapshots. Rebuilt from all of their points, they have an error of 0.240, which is what the ten modes cannot represent.

![A test field, its reconstruction from half of the points, and from 20 well and badly placed sensors](../../../scripts/algorithms/gappy_pod_reconstruction/gappy_pod_reconstruction.png)

Follow the field with half of its points deleted at random. The error of the reconstruction is again 0.240: the gaps cost nothing visible. There are still 2880 values for 10 unknowns, and a random half sees every mode about equally well. Its $\sigma_{\min}$ is close to $\sqrt{1/2}$, so the bound is about $\sqrt{1 + 2}$ times $\lVert \mathbf{e} \rVert$, and the actual increase is much smaller because the unexplained part averages out over many points.

## Few Sensors Must Be Placed Well

With twenty sensors the position decides. The figure compares two sets, one chosen by an algorithm and one at random. The chosen set gives a smooth field with an error of 33% for the snapshot shown. The random set gives 46%, with vortices that are too strong. The condition number of $\boldsymbol{\Theta}$ is 2.0 for the first and 29.9 for the second.

The algorithm is a QR factorization with column pivoting of $\boldsymbol{\Phi}_r^T$ (Drmač and Gugercin 2016, Manohar et al. 2018). In words: take the point where the modes are largest. Remove from all other points what this one already tells us. Take the largest of what remains, and repeat. Each new sensor adds the most information the earlier ones do not have. The derivation is in [Flow Feature Extraction](../../machine_learning/flow/feature_extraction.md#sparse-sensor-placement). For more sensors than modes, further points are added to keep $\det(\boldsymbol{\Theta}^T\boldsymbol{\Theta})$ large.

![Error against the number of sensors, against the number of modes, and during the iteration for gappy training data](../../../scripts/algorithms/gappy_pod_reconstruction/gappy_pod_errors.png)

The first panel shows the effect of the number of sensors. With ten sensors for ten modes, the chosen set has an error of 0.325, while the median of 50 random sets is 4.4, larger than the field itself. Random placement needs about 60 sensors to come close. Beyond 80 it is slightly better, since the chosen sensors crowd into the region of strongest fluctuations and see the unexplained part of the field from one side only.

The second panel answers another practical question: with 30 sensors, how many modes? More modes lower the error as long as there are enough sensors, down to 0.177 at $r = 30$. Beyond that there are more unknowns than equations, and the error climbs. With noisy data one should stop well before $r = p$. A gentler alternative is to penalize amplitudes that are large compared with their usual size $\sqrt{\lambda_i}$:

```math
\min_{\mathbf{a}}\ \lVert \mathbf{y} - \mathbf{P}\bar{\mathbf{u}} - \boldsymbol{\Theta}\mathbf{a} \rVert^2 + \delta\sum_{i=1}^{r}\frac{a_i^2}{\lambda_i}
```

## When the Gap Is a Region

Random holes are the kind case. Real gaps are often connected: the shadow of the model, the laser reflection along a wall, a camera that does not see the far wake. The same script hides everything downstream of a certain line and compares with random holes of the same total size.

![Reconstruction error and smallest singular value for a hidden region and for scattered gaps](../../../scripts/algorithms/gappy_pod_reconstruction/gappy_pod_hidden_region.png)

| Points missing | Error, scattered | Error, one region | $\sigma_{\min}$, scattered | $\sigma_{\min}$, one region |
| --- | --- | --- | --- | --- |
| 50% | 0.240 | 0.250 | 0.661 | 0.645 |
| 70% | 0.241 | 0.277 | 0.502 | 0.338 |
| 80% | 0.242 | 0.310 | 0.396 | 0.214 |
| 90% | 0.242 | 0.624 | 0.285 | 0.029 |

With 90% missing there are 576 known values in both cases, still far more than ten. Scattered, they are as good as the full field. In one block they leave some combination of modes nearly invisible, $\sigma_{\min}$ drops to 0.029, and the error jumps to 62%. Nothing in the fit itself warns of this. The misfit at the known points stays small, because the modes agree with the data where there are data. Compute $\sigma_{\min}$ for the actual mask.

A second failure gives no warning at all. The fit always returns a field that looks like the training data. If the new flow contains something the training set never saw, such as a different angle of attack or a shock in another place, the answer is a plausible picture of the wrong flow. The misfit at the sensors is the only clue, and only if there are more sensors than modes.

## When Every Snapshot Has Holes

So far the modes came from complete data. Often there are none, as when each PIV field has lost some vectors. Everson and Sirovich compute the basis and the missing values together:

1. Fill each hole with the mean of the known values at that point.
2. Compute the POD of the filled data.
3. Fit $r$ modes to the known values of each snapshot and replace the filled values by the result.
4. Repeat steps 2 and 3 until the filled values stop changing.

The first pass gives poor modes, since the filled values are guesses. But the known values pull them in the right direction, the better modes give better guesses, and so on. With 30% of the training data missing, the error of the filled values falls from 1.006 (the mean contains no fluctuation, so it is 100% wrong) to 0.225, most of it in the first three rounds, as the last panel of the error figure shows. The basis obtained this way reconstructs the gappy test snapshots with an error of 0.242, against 0.240 for a basis from complete data. It helps to start with few modes and add more during the iteration (Venturi and Karniadakis 2004), because early weak modes mostly fit the filled-in guesses.

## Relation to Other Methods

Willcox (2006) used the condition number of $\mathbf{G}$ to place sensors for unsteady flows, and Bui-Thanh, Damodaran and Willcox (2004) filled in airfoil pressures. The discrete empirical interpolation method (Chaturantabut and Sorensen 2010) is the same calculation with $p = r$, applied to the nonlinear term of a [reduced-order model](../rom/rom.md#nonlinear-terms) instead of to a measurement. Peherstorfer, Drmač and Gugercin (2020) show that taking more points than modes there keeps noise from being amplified.

## Related Scripts

- [Gappy POD Reconstruction](../../../scripts/algorithms/gappy_pod_reconstruction/): reconstructs complete flow fields from incomplete data with gappy POD: a POD basis built from complete snapshots of a synthetic cylinder wake is fitted by least squares to held-out snapshots of which only 50% of the points, a few point sensors, or the part upstream of a hidden region are known.
- [Proper Orthogonal Decomposition (POD)](../../../scripts/algorithms/pod/): performs Proper Orthogonal Decomposition on a synthetic spatio-temporal field by taking the singular value decomposition of the mean-subtracted snapshot matrix, and compares the accuracy of the SVD with that of the snapshot correlation matrix.
- [Flow Super-Resolution](../../../scripts/algorithms/flow_superresolution/): reconstructs a $128 \times 128$ velocity field from its $4\times$ block average with cubic-spline (bicubic) interpolation and with a learned linear patch model, then denoises noisy vortex-street snapshots by truncating their proper orthogonal decomposition (POD).

## Exercises

The exercises use the four points, the two modes and the field $\mathbf{u} = (2, 2, 1, 1)$ of the worked example, with zero mean.

**Exercise 1.** Fill the holes at points 2 and 4 with zeros and project, $a_i = \boldsymbol{\phi}_i \cdot (2, 0, 1, 0)$, without the correction by $\mathbf{G}$. What amplitudes and what field come out?

<details>
<summary>Answer</summary>

$a_1 = (2 + 1)/2 = 1.5$ and $a_2 = (2 - 1)/2 = 0.5$, half of the true values 3 and 1. The field is $(1, 1, 0.5, 0.5)$. Here $\mathbf{G} = \mathrm{diag}(0.5, 0.5)$, and dividing by it restores the right amplitudes.

</details>

**Exercise 2.** Points 1, 2 and 3 are measured with noise, $\mathbf{y} = (2.1, 1.9, 1.0)$. Compute $\mathbf{G}$, the right-hand side $\boldsymbol{\Theta}^T\mathbf{y}$, the coefficients, the reconstruction and the residual at the sensors.

<details>
<summary>Answer</summary>

$\boldsymbol{\Theta}$ has rows $(1/2, 1/2)$, $(1/2, 1/2)$ and $(1/2, -1/2)$, so

```math
\mathbf{G} = \begin{pmatrix} 0.75 & 0.25 \\ 0.25 & 0.75 \end{pmatrix}, \qquad \boldsymbol{\Theta}^T\mathbf{y} = \begin{pmatrix} 2.5 \\ 1.5 \end{pmatrix}
```

Solving gives $\hat{\mathbf{a}} = (3, 1)$ and $\hat{\mathbf{u}} = (2, 2, 1, 1)$, the noise-free field. The residual at the sensors is $(0.1, -0.1, 0)$: the redundant sensors at points 1 and 2 average out their opposite errors. With more sensors than modes, least squares filters noise.

</details>

**Exercise 3.** Show that with $\mathbf{P}$ selecting the known points, the normal equations $`\mathbf{G}\hat{\mathbf{a}} = \boldsymbol{\Phi}_r^T\mathbf{D}\mathbf{u}`$ in mask form coincide with $`\boldsymbol{\Theta}^T\boldsymbol{\Theta}\hat{\mathbf{a}} = \boldsymbol{\Theta}^T\mathbf{y}`$, and compute $`\sigma_{\min}(\boldsymbol{\Theta})`$ for the sensor sets $`\{1, 3\}`$ and $`\{1, 2, 3\}`$. What does it imply for the amplification of an out-of-basis error?

<details>
<summary>Answer</summary>

$`\boldsymbol{\Theta}^T\boldsymbol{\Theta} = \boldsymbol{\Phi}_r^T\mathbf{P}^T\mathbf{P}\boldsymbol{\Phi}_r = \boldsymbol{\Phi}_r^T\mathbf{D}\boldsymbol{\Phi}_r = \mathbf{G}`$ and $`\boldsymbol{\Theta}^T\mathbf{y} = \boldsymbol{\Phi}_r^T\mathbf{P}^T\mathbf{P}\mathbf{u} = \boldsymbol{\Phi}_r^T\mathbf{D}\mathbf{u}`$, so the systems are identical.

For $`\{1, 3\}`$, $\mathbf{G} = \boldsymbol{\Theta}^T\boldsymbol{\Theta} = \mathrm{diag}(0.5, 0.5)$, so $\sigma_{\min} = \sqrt{0.5} = 0.707$. For $`\{1, 2, 3\}`$, $\mathbf{G}$ has eigenvalues $0.75 \pm 0.25$, i.e. $1$ and $0.5$, so again $\sigma_{\min} = 0.707$, with $\sigma_{\max} = 1$. An out-of-basis error $\mathbf{e}$ therefore adds at most $`\lVert \mathbf{P}\mathbf{e} \rVert/0.707 = 1.41\lVert \mathbf{P}\mathbf{e} \rVert`$ to the coefficient error. For the singular set $`\{1, 2\}`$, $\sigma_{\min} = 0$ and the amplification is unbounded.

</details>

**Exercise 4.** The true field is $`(2, 2, 1, 1) + 0.1\,(1, -1, 0, 0)`$, so a part $\mathbf{e}$ with $\lVert \mathbf{e} \rVert = 0.141$ lies outside the basis. Reconstruct it from points 1 and 3, compute the total error, and compare with the bound.

<details>
<summary>Answer</summary>

The known values are 2.1 and 1.0, so $a_1 = 3.1$ and $a_2 = 1.1$, and the reconstruction is $(2.1, 2.1, 1, 1)$. The true field is $(2.1, 1.9, 1, 1)$, so the error is $0.2$. The bound is $\lVert \mathbf{e} \rVert\sqrt{1 + 1/0.5} = 0.141 \times 1.732 = 0.245$. The projection of the complete field would have had the error 0.141.

</details>

## References

- R. Everson and L. Sirovich, "Karhunen–Loève procedure for gappy data", *Journal of the Optical Society of America A* 12(8), 1995, pp. 1657–1664.
- T. Bui-Thanh, M. Damodaran and K. Willcox, "Aerodynamic data reconstruction and inverse design using proper orthogonal decomposition", *AIAA Journal* 42(8), 2004, pp. 1505–1516.
- K. Willcox, "Unsteady flow sensing and estimation via the gappy proper orthogonal decomposition", *Computers & Fluids* 35(2), 2006, pp. 208–226.
- D. Venturi and G. E. Karniadakis, "Gappy data and reconstruction procedures for flow past a cylinder", *Journal of Fluid Mechanics* 519, 2004, pp. 315–336.
- S. Chaturantabut and D. C. Sorensen, "Nonlinear model reduction via discrete empirical interpolation", *SIAM Journal on Scientific Computing* 32(5), 2010, pp. 2737–2764.
- Z. Drmač and S. Gugercin, "A new selection operator for the discrete empirical interpolation method: improved a priori error bound and extensions", *SIAM Journal on Scientific Computing* 38(2), 2016, pp. A631–A648.
- K. Manohar, B. W. Brunton, J. N. Kutz and S. L. Brunton, "Data-driven sparse sensor placement for reconstruction: Demonstrating the benefits of exploiting known patterns", *IEEE Control Systems Magazine* 38(3), 2018, pp. 63–86.
- B. Peherstorfer, Z. Drmač and S. Gugercin, "Stability of discrete empirical interpolation and gappy proper orthogonal decomposition with randomized and deterministic sampling points", *SIAM Journal on Scientific Computing* 42(5), 2020, pp. A2837–A2864.
