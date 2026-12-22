# Flow Feature Extraction

A camera records the wake behind a bluff body, 660 images with 4608 values each. An engineer who watches the film says: for a while the vortices alternate, then they come in pairs, then the wake is calm, then they alternate again. Three million numbers have become a sentence with four words in it.

This note is about getting that sentence from a computer. It uses three tools in turn. A *reduction* describes each image by a few numbers. A *clustering* sorts the images into kinds. A *sensor choice* asks how few points would have been enough to tell them apart. The most common reduction, proper orthogonal decomposition (POD), has [its own notes](../../numerical/pod/pod_intro.md), and here it is only used. How the numbers change in time is the subject of [Modeling Flow Dynamics](flow_dynamics.md).

## A Snapshot Is a Point

Write every image as a column of $n$ numbers. It is then a point in a space with $n$ axes, and a film is a path through that space. Two similar images are close together. The distance is the root of the summed squared differences, which for a velocity field is, up to the cell size, the energy of the difference.

The space is huge, but a flow visits little of it. POD finds the best flat subspace: the $r$ directions along which the points spread most. Each image is then described by $r$ amplitudes, and the distances survive, because the directions are orthonormal:

```math
\|\mathbf{x}_i - \mathbf{x}_j\|^2 \approx \sum_{k=1}^{r}\left(a_{ki} - a_{kj}\right)^2
```

What is lost is the part of the difference outside the subspace. This is why one may cluster in ten amplitudes instead of 4608 pixels, and why it is hundreds of times cheaper and hardly changes the answer.

### Choosing the Rank

For a plain description, keep enough modes for a chosen share of the energy, and say which share. For noisy data there is a better rule. Independent noise of standard deviation $\sigma$ in an $m \times n$ matrix, $m \le n$, has singular values of its own, up to about $\sigma(\sqrt m + \sqrt n)$. A mode of the flow that is weaker than this drowns. Gavish and Donoho (2014) worked out which cut gives the smallest error when the noise is known:

```math
\tau = \lambda(\beta)\,\sqrt{n}\,\sigma,
\qquad
\lambda(\beta) = \sqrt{2(\beta + 1) + \frac{8\beta}{\beta + 1 + \sqrt{\beta^2 + 14\beta + 1}}},
\qquad \beta = \frac{m}{n}
```

For a square matrix, $\lambda = 4/\sqrt3 = 2.31$, a little above the edge of the noise at $2$. Keep the modes above $\tau$ and drop the rest. The rule assumes noise that is independent from point to point. Neighbouring PIV vectors share particles, their errors are correlated, and the true noise edge is higher. [The note on cleansing](superresolution_and_flow_cleansing.md#removing-noise) uses the rule on an example.

## When Flat Is Not Enough

Take a single round vortex, $\omega = e^{-r^2/r_0^2}$, that drifts ten radii to the right. One number describes every image: its position. How many POD modes are needed?

![One vortex, rebuilt from two and six POD modes, the error against the number of modes, and the diffusion coordinate against the true position](../../../scripts/plots/flow_regime_clustering/moving_vortex.png)

With two modes the vortex is a smear, with an error of 61%. With six it is recognizable, with 21%. It takes 14 modes to come within 1%. The reason can be seen from the distances. The images of two vortices a distance $d$ apart have a normalized inner product of

$$
c(d) = e^{-d^2/(2r_0^2)}
$$

which is $0.61$ for $d = r_0$ but only $0.011$ for $d = 3r_0$. Images more than three radii apart are practically perpendicular. So a path of length $`10\,r_0`$ keeps turning into new directions, and a flat subspace must hold them all. This is the general trouble with POD and anything that travels (shocks, fronts, vortices) and is known as a slowly falling [Kolmogorov width](../../numerical/rom/reduced_basis_approximation.md).

### Following the Curve Instead

The images lie on a *curve*. Large distances are useless on it, since all far pairs look equally far. Small distances are reliable. So connect only neighbours, and find the coordinate that varies as slowly as possible along the connections.

That is what a *diffusion map* does (Coifman and Lafon, 2006). Between images $i$ and $j$ put the weight

```math
w_{ij} = e^{-\|\mathbf{x}_i - \mathbf{x}_j\|^2/\epsilon}
```

and divide each row by its sum. The rows are now the probabilities of a random walk that hops from image to image, mostly to close ones. Its first eigenvector is constant and says nothing. The second changes sign once, in the middle of the longest path through the data, and orders the images along it.

On the lower right of the figure this second eigenvector is plotted against the true position. It never saw a position, only the images, and still it orders them without a mistake. It is not the position itself but a stretched version of it, close to $-\cos(\pi x_c/L)$, with the ends compressed. It was found with one choice, the reach $\sqrt\epsilon$, here three times the typical distance between nearest neighbours. With too short a reach the graph falls apart into islands; with too long a reach all images are neighbours and we are back at POD.

An *autoencoder* does the same job with networks. One network squeezes the image into $r$ numbers, another one restores it, and both are trained to make the round trip accurate. With linear layers the result is the POD subspace again (Baldi and Hornik, 1989). With nonlinear layers it can bend, as Milano and Koumoutsakos (2002) showed for near-wall turbulence. It also provides what the diffusion map lacks: a way back from the coordinate to the image, and a formula for images not in the data. The price is training, many more images, and a result that depends on the starting weights. The coordinates have no order and no units, so plot them against something known before giving them a name.

Try POD first. If a few modes reach the error you need, nothing is gained by bending.

## Sorting Images into Kinds

Now the wake from the beginning. It is synthetic, so that the truth is known: three regimes, seven stretches of time, and short blends in between. Ten POD modes hold 95.1% of the energy.

The simplest way to sort points is *$`k`$-means*. Choose $K$ centres. Give every point to its nearest centre. Move every centre to the mean of its points. Repeat. The quantity

```math
J = \sum_{j=1}^{K}\;\sum_{i \in \mathcal{C}_j}\left\|\mathbf{a}_i - \mathbf{c}_j\right\|^2
```

falls in both steps: the first picks the smallest distance for each point, the second uses that the mean minimizes a sum of squares. Since there are finitely many ways to sort, the loop ends.

**Example.** Four amplitudes $0, 1, 5, 6$, two centres starting at $0$ and $1$. The first round gives the groups $`\{0\}`$ and $`\{1, 5, 6\}`$, with centres $0$ and $4$ and $J = 9 + 1 + 4 = 14$. In the second round the point $1$ is closer to $0$ than to $4$ and changes sides. The centres become $0.5$ and $5.5$, and $J = 4 \times 0.25 = 1$. In the third round nothing changes.

It does not always go this well. If two starting centres land in the same group, they may split it for good and leave two other groups to share one centre. Run it from several random starts and keep the smallest $J$.

![Snapshots in the plane of the first two amplitudes, the regime found at each time, and one snapshot and the average of each cluster](../../../scripts/plots/flow_regime_clustering/flow_regime_clustering.png)

Each point on the upper left is one image. The three groups are the three regimes, and the points between them are the blends. All 612 images outside the blends are sorted correctly. The bottom row is a warning: the average of a cluster is not a typical member. The average of a street of vortices is two stripes, because the vortices pass at every phase.

### How Many Kinds?

Nobody tells the computer that $K = 3$. The spread $J$ is no help by itself, since it always falls when a centre is added.

![Spread and silhouette against the number of clusters, and the sequence of clusters for six clusters](../../../scripts/plots/flow_regime_clustering/cluster_count.png)

A common aid is the *silhouette*. For each point, let $a$ be the mean distance to its own cluster and $b$ the mean distance to the nearest other one. The score $(b - a)/\max(a, b)$ is near 1 for a well-placed point and negative for one that would fit better next door. One then takes the $K$ with the highest average.

Here it fails. The score is $0.51$ at $K = 3$, slightly *lower* than at $K = 2$, and it creeps up to $0.56$ at $K = 8$. The right panel shows what the extra clusters are: the alternating street is cut into three phases of its cycle, visited in turn. Nor is that wrong. A shedding cycle is a ring in the space of amplitudes, and phases are as real as regimes. The method answers "which images are alike", and only we can say which likeness we care about. To find regimes and not phases, cluster quantities without a phase: energies, averages over one period, or spectra.

Two more habits prevent trouble. If the inputs have different units, scale them, because a pressure in pascals will otherwise outvote a velocity in metres per second. And keep a few labelled images aside to check the names.

### A Map of the Transitions

Once every image has a label, count how often $j$ is followed by $k$ and divide by the number of departures from $j$. For the sequence $1,1,2,2,2,1,3,3,1,1$, state 1 is left four times: twice to itself, once to 2 and once to 3. The first row of the table is $(0.5, 0.25, 0.25)$.

This is a small model of the dynamics, called cluster-based reduced-order modelling (Kaiser et al., 2014). For the wake the diagonal entries are $0.988$ to $0.993$. An entry $P_{jj}$ means that the state lasts on average $1/(1 - P_{jj})$ steps, so $0.99$ stands for 100 images. But only six switches were seen. Whether calm follows the alternating street more often than the paired one cannot be learned from six events, however many images there are.

If the kinds are known beforehand and labelled examples exist, the task is *classification*, and it is easier. [Learning Paradigms](../intro.md) shows the difference.

## Fast Decompositions

### Randomized SVD

For large data the SVD itself becomes the obstacle. If only $r$ modes matter, a detour helps (Halko, Martinsson and Tropp, 2011). Multiply the $n \times m$ data matrix by a random matrix with $r + p$ columns, $p$ about 10. Each product is a random mixture of all images, and therefore almost surely contains the strong modes. Orthonormalize the mixtures into $\mathbf{Q}$, and take the SVD of the small matrix $\mathbf{Q}^T\mathbf{X}$.

The cost falls from about $nm^2$ to about $2nm(r + p)$ operations. With $m = 2000$ images and $r + p = 60$ the ratio is $17$, and the data need to be read only twice. If the singular values fall slowly, one or two extra multiplications by $\mathbf{X}\mathbf{X}^T$ sharpen the result. [POD and the SVD](../../numerical/pod/pod_vs_svd.md) shows how much on wake data.

## Sparse Sensor Placement

In an experiment we do not have the image, only a few probes. If the flow is known to lie near the span of $r$ modes, $\mathbf{x} \approx \boldsymbol\Phi_r\mathbf{a}$, then $p \ge r$ probes determine the amplitudes by least squares, as in [gappy POD](../../numerical/pod/gappy_pod.md). The question is where to put them.

A probe at point $i$ measures $\boldsymbol\phi_i^T\mathbf{a}$, where $\boldsymbol\phi_i$ is the $i$-th row of $\boldsymbol\Phi_r$. The error in the amplitudes is governed by the matrix of the chosen rows, $\mathbf{P}\boldsymbol\Phi_r$. If the probe noise has variance $\sigma^2$, the covariance of the amplitudes is

```math
\sigma^2\left[(\mathbf{P}\boldsymbol\Phi_r)^T\mathbf{P}\boldsymbol\Phi_r\right]^{-1}
```

Its determinant is the squared volume of the cloud of uncertainty. With $p = r$ it is smallest when $|\det\mathbf{P}\boldsymbol\Phi_r|$ is largest, that is, when the chosen rows span the largest box.

Trying all choices is hopeless, but there is a good greedy rule. The volume of a box is the product of heights: the length of the first row, times the length of the second row perpendicular to the first, and so on. So at each step take the row with the largest part perpendicular to those already chosen. That is exactly how a QR factorization with column pivoting of $\boldsymbol\Phi_r^T$ picks its pivots, so one library call does it (Manohar et al., 2018).

**Example.** Three points and two modes, with rows $\boldsymbol\phi_1 = (0.9, 0)$, $\boldsymbol\phi_2 = (0.8, 0.3)$ and $\boldsymbol\phi_3 = (0.1, 0.6)$. Point 1 is the longest and goes first. Perpendicular to it, point 2 has $0.3$ left and point 3 has $0.6$. So points 1 and 3 are chosen, with $\det = 0.54$, against $0.27$ for the two points with the largest amplitudes. Two probes at the two loudest places would largely have measured the same thing.

On a synthetic cylinder wake with ten modes, ten probes placed this way reconstruct the field with an error of 33%. The median of 50 random layouts has an error of 440%. With 20 probes it is 29% against 57%, and with 80 there is no difference left. Good placement matters when probes are scarce.

The rule knows only the modes it was given. If the flow does something the modes have never seen, the probes are in the wrong place and nothing will tell you, except a residual at one or two spare probes. Buy the spare ones.

## Related Scripts

- [Flow Regime Clustering with POD and k-means](../../../scripts/plots/flow_regime_clustering/): draws the figures of this note: the three regimes, the number of clusters and the moving vortex.
- [Gappy POD Reconstruction](../../../scripts/algorithms/gappy_pod_reconstruction/): compares sensors placed by pivoted QR with random ones.
- [Cylinder Wake Modes](../../../scripts/algorithms/cylinder_wake_modes/): computes a real wake at Reynolds number 100 and its POD modes.
- [Learning Paradigms on Flow Data](../../../scripts/plots/ml_learning_paradigms/): sets regression, classification and clustering side by side.
- [Dynamic Mode Decomposition (DMD)](../../../scripts/algorithms/dynamic_mode_decomposition/): applies exact dynamic mode decomposition to a noisy synthetic 1D wave field built from three wave packets whose frequencies and growth rates are known, checks how well DMD recovers them, and shows how noise and slow sampling mislead it.

## Exercises

1. Run two rounds of $k$-means by hand on the values $0, 2, 3, 9, 10$ with $K = 2$, starting from the centres $2$ and $3$. Give $J$ after each round.

   <details><summary>Answer</summary>

   Round one: $0$ and $2$ go to the first centre, $3, 9, 10$ to the second. The centres become $1$ and $7.33$, and $J = 2 + 28.67 = 30.67$. Round two: $3$ is $2$ away from the first centre and $4.33$ from the second, so it moves. The centres become $1.67$ and $9.5$, and $J = 4.67 + 0.5 = 5.17$. A third round changes nothing.

   </details>

2. A vortex drifts 40 radii instead of 10. Estimate from $c(d)$ how the number of POD modes for 1% error changes.

   <details><summary>Answer</summary>

   Positions more than about three radii apart are nearly perpendicular, so each stretch of the path needs its own directions, and the number grows in proportion to the length. From 14 modes for 10 radii one expects roughly $4 \times 14 \approx 55$, or a little fewer, since the ends of the path count only once. The diffusion map still needs one coordinate.

   </details>

3. Three candidate points have the mode rows $(0.7, 0.1)$, $(0.6, -0.5)$ and $(0.2, 0.6)$. Which two does the pivoting rule choose? Is this the best pair?

   <details><summary>Answer</summary>

   The squared lengths are $0.50$, $0.61$ and $0.40$, so point 2 goes first. The part of a row perpendicular to it is $|\det|$ divided by the length $0.781$. For point 1, $|0.7 \cdot (-0.5) - 0.1 \cdot 0.6| = 0.41$. For point 3, $|0.2 \cdot (-0.5) - 0.6 \cdot 0.6| = 0.46$. So point 3 is second. The third pair, 1 and 3, has $|0.7 \cdot 0.6 - 0.1 \cdot 0.2| = 0.40$. The greedy choice is the best here, though it need not always be.

   </details>

4. A cluster model of a flow recorded at 50 images per second has $P_{11} = 0.96$. How long does state 1 last on average? What changes in the table if the same film is sampled at 10 images per second?

   <details><summary>Answer</summary>

   $1/(1 - 0.96) = 25$ steps, or $0.5$ s. At 10 images per second one step covers five old ones. If returns within these steps are neglected, the state survives with probability $0.96^5 = 0.815$, which gives $5.4$ steps or $0.54$ s. The table depends on the sampling rate, the duration in seconds hardly.

   </details>

## References

- P. Baldi and K. Hornik, "Neural networks and principal component analysis: Learning from examples without local minima", *Neural Networks* 2(1), 53–58, 1989.
- S. L. Brunton, B. R. Noack and P. Koumoutsakos, "Machine learning for fluid mechanics", *Annual Review of Fluid Mechanics* 52, 477–508, 2020.
- R. R. Coifman and S. Lafon, "Diffusion maps", *Applied and Computational Harmonic Analysis* 21(1), 5–30, 2006.
- M. Gavish and D. L. Donoho, "The optimal hard threshold for singular values is $4/\sqrt{3}$", *IEEE Transactions on Information Theory* 60(8), 5040–5053, 2014.
- N. Halko, P.-G. Martinsson and J. A. Tropp, "Finding structure with randomness: Probabilistic algorithms for constructing approximate matrix decompositions", *SIAM Review* 53(2), 217–288, 2011.
- E. Kaiser et al., "Cluster-based reduced-order modelling of a mixing layer", *Journal of Fluid Mechanics* 754, 365–414, 2014.
- K. Manohar, B. W. Brunton, J. N. Kutz and S. L. Brunton, "Data-driven sparse sensor placement for reconstruction: Demonstrating the benefits of exploiting known patterns", *IEEE Control Systems Magazine* 38(3), 63–86, 2018.
- M. Milano and P. Koumoutsakos, "Neural network modeling for near wall turbulent flow", *Journal of Computational Physics* 182(1), 1–26, 2002.
- K. Taira et al., "Modal analysis of fluid flows: An overview", *AIAA Journal* 55(12), 4013–4041, 2017.
