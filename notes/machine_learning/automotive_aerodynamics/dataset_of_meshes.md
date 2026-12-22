# Building and Validating a Mesh Dataset

Meshing one car is a craft. An engineer looks at every corner, refines here, repairs there, and after a few days the mesh is good. Now there are 500 cars, and they must be meshed by tomorrow. Nobody will look at them.

This is a different task, and it has a different aim. A single mesh should be good. A dataset of meshes should above all be *equally* good. If car 317 has a coarser wake than car 316, their drags differ for a reason that has nothing to do with the cars, and the model will learn it. This note shows how to measure the quality of cells, how to move a mesh along with a changing shape, how to thin out surfaces, and how to find the bad meshes among 500 without looking at them all.

## What Makes a Cell Bad

The solver computes the flux through the face between two cells from the values at their centres. The gradient normal to the face is approximated by

$$
\frac{\partial\varphi}{\partial n} \approx \frac{\varphi_N - \varphi_P}{|\mathbf{d}|}
$$

where $\mathbf{d}$ joins the centres. This is right if $\mathbf{d}$ is perpendicular to the face. If the angle between $\mathbf{d}$ and the face normal is $\theta$, the difference measures the gradient in a slanted direction. A correction from neighbouring gradients repairs it, with the size of $\tan\theta$ relative to the main part. At $\theta = 20°$ that is 36%. At $70°$ it is 270%: the correction is then larger than what it corrects, and the solution begins to oscillate. This is why solvers warn above about $65$ to $70°$. The angle is called *non-orthogonality*.

*Skewness* asks for the shape. For a cell with a largest angle $\theta_{\max}$ and a smallest $\theta_{\min}$, with the ideal angle $\theta_e$ (60° for triangles, 90° for quadrilaterals),

```math
\mathrm{skewness} = \max\left(\frac{\theta_{\max} - \theta_e}{180^\circ - \theta_e},\ \frac{\theta_e - \theta_{\min}}{\theta_e}\right)
```

It is 0 for the ideal cell and 1 for a flat one.

**Example.** A triangle with angles $30°$, $30°$ and $120°$ has $(120 - 60)/120 = 0.5$ and $(60 - 30)/60 = 0.5$, so its skewness is $0.5$. A right triangle with $90°$, $60°$, $30°$ has $0.25$ and $0.5$, and also gets $0.5$. The number does not distinguish them.

The *aspect ratio*, long side to short side, is no defect in itself. Near a wall the velocity changes a thousand times faster across the flow than along it, and cells with a ratio of several hundred are right there. In the wake they would be wrong.

The *signed volume* is the one measure without tolerance. If a corner has been pushed through the opposite side, the volume becomes negative, and the equations for this cell are meaningless. Most solvers stop.

## Moving a Mesh

For cars that differ only by [morphing](deformation_parameters.md), one mesh can be moved along with the surface instead of being made anew. All cars then have the same cells with the same neighbours. This is a great advantage: the difference between two cars is not disturbed by a different arrangement of cells, and fields can be compared point by point.

What must not happen is seen on the left.

![A mesh with only the surface moved, and one carried along by radial basis functions; quality of the worst cell; deviation of a thinned profile](../../../scripts/algorithms/vehicle_profile_morphing/mesh_under_morphing.png)

The roof of an invented car profile was raised by $0.20$ m. If only the surface points move, they run through the first layer of cells, which is $0.07$ m thick. 33 cells are turned inside out, shown in red. On the right the displacement was continued into the surroundings with radial basis functions, equal to that of the roof at the roof and zero at the outer boundary. Not one cell is inverted, and the worst cell of the whole mesh is as good as before.

The colour shows the quality of a triangle, its area divided by the sum of the squared sides, scaled so that 1 is equilateral and negative is inverted. The lower left panel follows the worst cell while the roof rises. Without carrying the mesh along, the first cell flips when the control points have risen by about $0.1$ m, where the surface has moved by just the thickness of the layer. In a real mesh the first layer is not 7 cm but a fraction of a millimetre thick. There, moving only the surface is never an option.

Carrying the mesh along works as long as shapes are related. A new part, a gap that closes, or a roof that becomes an estate needs a new mesh.

## How Many Points on a Surface?

Meshes for training are often much coarser than those for simulation. A surface with 5 million faces is thinned to 50,000. What gets lost?

A chord of length $s$ across an arc of radius $R$ misses it by the height

$$
e \approx \frac{s^2}{8R}
$$

**Example.** On a roof with $R = 5$ m a deviation of 1 mm allows points $s = \sqrt{8 \cdot 5 \cdot 0.001} = 0.20$ m apart. On the edge of a boot lid with $R = 10$ mm it allows 9 mm. Even spacing must satisfy the edge everywhere, or lose it. Equal errors need spacings proportional to $\sqrt R$.

The lower right panel tests this on the profile. With 50 points the largest deviation is 22 mm if they are evenly spaced and $3.4$ mm if they follow the curvature. Both curves fall with the square of the number of points. To halve the error takes 1.4 times as many points on a curve, and twice as many on a surface. Tools for thinning surfaces, such as the method of Garland and Heckbert (1997), distribute the points in this spirit.

For the drag the edges count twice, because there the flow separates. A tail with a rounded edge has a different wake from one with a sharp edge. If the network sees a thinned surface on which both look the same, it cannot tell them apart, however long it is trained.

## Finding the Bad One Among 500

For every mesh write one line into a table: number of cells, number of surface faces, layers achieved, largest non-orthogonality, largest skewness, smallest volume, surface area, frontal area. Then search the table and not the pictures.

There are two kinds of tests. *Absolute* limits hold for every mesh: no negative volume, non-orthogonality below 70°. *Relative* ones ask whether a mesh is like the others. For this the mean and standard deviation are unsuitable, because the outliers inflate them. Use the median $m$ and the median absolute deviation, and call a value suspicious if

```math
z = \frac{|x - m|}{1.4826\;\mathrm{median}\,|x_i - m|} > 3.5
```

The factor $1.4826$ makes the denominator equal to the standard deviation for normally distributed values.

**Example.** Seven meshes have $20.1, 20.4, 19.8, 20.0, 20.3, 13.2, 20.2$ million cells. The median is $20.1$. The deviations are $0, 0.3, 0.3, 0.1, 0.2, 6.9, 0.1$ with the median $0.2$, and the sixth mesh has $z = 6.9/0.297 = 23$. It is certainly wrong; perhaps a refinement box was missed. With the mean, $19.14$, and the standard deviation, $2.63$, the same mesh would have had $5.94/2.63 = 2.3$ and would have passed a limit of 3.

A smooth trend is not an outlier. A longer car has more cells. Plot the number of cells against each design parameter. A line is fine. A jump means that a rule in the mesher has switched, for instance from six wall layers to five, and that the drag has a jump at the same place.

And if a mesh fails, do not just leave it out. Failures cluster: at the steepest windows, the lowest ground clearance. The dataset then has a hole exactly where the flow is interesting ([Datasets](datasets.md#the-runs-that-failed) shows the damage). Repair, or at least record.

## After the First Runs

Some properties of a mesh show only in the solution.

*Distance of the first cell.* Wall functions want $y^+$ of about 30 to 300 at the first cell centre, and resolved walls want about 1. The value depends on the wall shear stress and thus on the car. Draw the distribution over the surface for each car, and not only its mean. A mean of 50 can hide a roof at 100 and a wake region at 5. How to estimate it beforehand is in [Turbulence Modeling in CFD](../../numerical/cfd/turbulence_modeling.md#the-first-cell).

*Dependence on the mesh.* A [grid study](generating_cfd_datasets.md#grid-convergence-study) on the baseline says how large the error is there. What the dataset needs to know is whether the error is *the same* on other cars. Take five to ten cars from the corners of the design space and compute them on a finer mesh too. If the finer mesh shifts all of them by $+4$ to $+5$ counts, fine. If it shifts them by $-3$ to $+9$, then these 12 counts are noise in the labels that no training can remove. Refine where the shift varies.

*The empty test.* Mesh the baseline twice, with a slightly shifted starting point of the mesher, and compute both. The difference in drag is what the mesh alone does. No difference between two cars smaller than this means anything. It costs one extra run and is worth more than most quality measures.

## What to Store

Raw meshes are large. A hundred million cells with seven fields in single precision take $100 \times 10^6 \times 7 \times 4 = 2.8$ GB, without coordinates and connections, and 500 cars take $1.4$ TB. If all cars share one topology, the connections need to be stored only once. Keep in any case the surface with its fields, the parameter values, the table of measures, the versions and settings of all programs, and enough to make the rest again.

## Related Scripts

- [Vehicle Profile Morphing](../../../scripts/algorithms/vehicle_profile_morphing/): moves the mesh, measures its cells and thins out the profile.
- [Grid Convergence Index](../../../scripts/algorithms/grid_convergence_index/): estimates the discretization error from three meshes.
- [Design Space Distribution via Sobol Sequences](../../../scripts/plots/design_space_distribution/): checks that the planned designs cover the parameter space.
- [Sampling Strategies Comparison](../../../scripts/plots/sampling_strategies_comparison/): compares sampling plans.

## Exercises

1. Compute the skewness and the quality $4\sqrt3A/\sum s^2$ of a right triangle with legs 1 and 1, and with legs 1 and 10.

   <details><summary>Answer</summary>

   Legs 1 and 1: angles 90°, 45°, 45°, skewness $\max(0.25, 0.25) = 0.25$. The quality is $4\sqrt3 \cdot 0.5/(1 + 1 + 2) = 0.866$. Legs 1 and 10: the smallest angle is 5.71°, skewness $0.905$, quality $4\sqrt3 \cdot 5/202 = 0.171$.

   </details>

2. The edge of a mirror has a radius of 5 mm and turns by 90°. How many flat pieces are needed for a deviation of at most $0.1$ mm? How large is the largest angle between neighbouring pieces?

   <details><summary>Answer</summary>

   $s = \sqrt{8 \cdot 5 \cdot 0.1} = 2$ mm. The arc has the length $5\pi/2 = 7.85$ mm, so 4 pieces. The angle between neighbours is $90°/4 = 22.5°$. For a smooth pressure on the edge one would take more. The deviation alone is not the whole criterion.

   </details>

3. Eight meshes have maximum non-orthogonalities of $61, 63, 62, 64, 62, 63, 69, 62$ degrees. Is the seventh an outlier by the median rule? Does it violate a limit of 70°? What do you do?

   <details><summary>Answer</summary>

   The median is $62.5$, the deviations are $1.5, 0.5, 0.5, 1.5, 0.5, 0.5, 6.5, 0.5$ with the median $0.5$. So $z = 6.5/0.741 = 8.8$. It is an outlier although it is permitted. Look at where the worst cell is. One cell far from the car is harmless; a wedge behind the wheel is not.

   </details>

4. On a finer mesh the drag of six cars changes by $+4.1, +3.8, +4.4, +4.0, +9.7, +3.9$ counts. What do you conclude for the dataset?

   <details><summary>Answer</summary>

   Five cars share a bias of about 4 counts, which is harmless for comparisons and could even be added as a correction. The fifth is different by 6 counts. It probably has a feature, such as a separation, that the coarse mesh does not resolve. Find out what sets it apart, refine there for *all* cars, and repeat the test.

   </details>

## References

- A. de Boer, M. S. van der Schoot and H. Bijl, "Mesh deformation based on radial basis function interpolation", *Computers & Structures* 85(11–14), 784–795, 2007.
- J. H. Ferziger, M. Perić and R. L. Street, *Computational Methods for Fluid Dynamics*, 4th ed., Springer, 2020.
- M. Garland and P. S. Heckbert, "Surface simplification using quadric error metrics", *Proceedings of SIGGRAPH 97*, 209–216, 1997.
- F. R. Hampel, "The influence curve and its role in robust estimation", *Journal of the American Statistical Association* 69(346), 383–393, 1974.
- H. Jasak, *Error Analysis and Estimation for the Finite Volume Method with Applications to Fluid Flows*, PhD thesis, Imperial College London, 1996.
- P. M. Knupp, "Algebraic mesh quality metrics", *SIAM Journal on Scientific Computing* 23(1), 193–218, 2001.
