# Deformation Parameters and Shape Morphing

Take a rubber model of a car and press on the roof above the rear window. The roof sinks there, the window becomes flatter, and the boot follows a little. One push, described by one number, has made a new car that is still smooth and closed.

Datasets of car shapes are made this way. A single baseline is meshed or scanned with care, and then a few numbers push it around. This note shows two ways of pushing, how to choose the numbers, and how to notice that two of them do the same thing. Then it asks which of them matter for the drag. Other descriptions of shapes, from splines to learned ones, are compared in [Machine Learning on CAD Geometry](../geometry/ml_on_cad.md).

## Pushing on a Lattice

Embed the car in a transparent box and mark a lattice of control points in it. When control points move, the material follows. This is *free-form deformation* (Sederberg and Parry, 1986).

In one dimension, let $s$ run from 0 to 1 along the box. With $l + 1$ control points, equally spaced, the point $s$ takes part in the motion of control point $i$ with the weight

$$
B_i(s) = \binom{l}{i}s^i(1 - s)^{l - i}
$$

These weights add up to one, by the binomial theorem. So if all control points move by the same amount, so does everything else. In two or three dimensions the weights of the directions are multiplied:

```math
\Delta\mathbf{x} = \sum_{i,j}B_i(s)\,B_j(t)\,\Delta\mathbf{P}_{ij}
```

**Example.** A roof lies at three quarters of the box height, $t = 0.75$. The lattice has three points along the length and three over the height. The upper middle one is lowered by $0.10$ m. A roof point in the middle, $s = 0.5$, follows with the weight $`B_1(0.5)\,B_2(0.75) = 2 \cdot 0.5 \cdot 0.5 \times 0.75^2 = 0.281`$, and sinks by 28 mm. At a quarter of the length the first factor is $2 \cdot 0.25 \cdot 0.75 = 0.375$, and the roof sinks by 21 mm.

![Side profile before and after lowering two control points, cosines between six parameters, and singular values](../../../scripts/algorithms/vehicle_profile_morphing/profile_parameters.png)

The upper figure does the same with an invented profile and two control points. They were lowered by $0.25$ m, and the roof by at most $0.12$ m. Control points are not on the surface, and the number on the slider is not the change of the car. So report parameters in terms of something measurable: the height of the roof at a marked point, the angle of the rear window.

The result depends linearly on the slider. Twice the push gives twice the displacement, and pushes add. It is smooth, cheap, and works for any mesh. But it is also blind. The wheels in the box are deformed with the rest, and a circle becomes an ellipse. Parts that must keep their shape have to be excluded, or moved as rigid bodies.

## Pushing on the Surface

Often one wants to prescribe the surface itself: this edge moves by 10 mm, that one stays. *Radial basis functions* do this. Choose control points $\mathbf{x}_j$ on the surface, with their displacements given, and interpolate:

```math
\Delta\mathbf{x}(\mathbf{x}) = \sum_jw_j\,\phi\left(|\mathbf{x} - \mathbf{x}_j|\right)
```

The weights follow from a linear system that says that every control point goes where it should. [Radial Basis Functions](../../numerical/surrogates/radial_basis_functions.md) treats the method and the choice of $\phi$.

**Example.** On a line, point 1 at $x = 0$ moves by 10 mm and point 2 at $x = 1$ stays. With $\phi(r) = e^{-r^2}$ and $\phi(1) = 0.368$ the system is $w_1 + 0.368w_2 = 10$, $0.368w_1 + w_2 = 0$. So $w_1 = 11.57$ and $w_2 = -4.25$. Halfway between them, $\phi = 0.779$ and the displacement is $0.779 \times 7.31 = 5.7$ mm. The fixed point needs a weight of its own to cancel the pull of the other one. Leave the fixed points out, and they move by $3.7$ mm.

The second use of the same formula is to carry the volume mesh along with the surface, so that it need not be made anew (de Boer, van der Schoot and Bijl, 2007). [The note on meshes](dataset_of_meshes.md#moving-a-mesh) shows it.

## Choosing the Parameters

A parameter should be something a designer can change, that can be measured on the real car, and that affects the flow. A plausible set for a sedan:

| Region | Parameters | What they act on |
| --- | --- | --- |
| Front | height of the bonnet edge, inlet openings, angle of the windscreen | stagnation, cooling flow, vortices at the A-pillars |
| Attitude | ground clearance, pitch | flow under the car, lift |
| Rear | angle and length of the rear window, height and length of the boot | separation, size of the wake |
| Underbody | angle of the diffuser, height of the battery | pressure recovery under the rear |

DrivAerML varies 16 such parameters, the first DrivAerNet 50, DrivAerNet++ 26 (see the [overview](ml_process.md#public-datasets)). The effort does not lie in having many. The volume to be explored grows with every one, and a parameter without effect costs as much as one that matters.

The *range* deserves as much thought as the choice. If it is too narrow, the changes in drag vanish in the noise of the simulations. Too wide, and it contains cars that nobody would build, and different flows. On the Ahmed body the flow changes its character at a slant angle of about 30°. If the range contains such a jump, either restrict it or prepare for it: with a separate model on each side, and a second output that says which side it is.

Combinations matter too. A long boot and a steep window may each be fine and intersect together. Collect such conditions as inequalities, for example a minimum headroom, and reject samples that break them *before* they are meshed. Note how many were rejected. The accepted designs no longer fill a box, and a sampling plan that was balanced is not any more.

### Two Sliders, One Effect

Some parameters are nearly the same thing under different names. To find out, compare what they do to the surface. For each parameter $j$ compute the displacement of the surface points per unit of the parameter, and take only the component normal to the surface, because sliding along the surface changes nothing. Scale each to length one. These are the columns of a matrix $\mathbf{D}$. The cosine between two columns is $\pm1$ for parameters that do the same and $0$ for independent ones.

In the figure above, on the lower left, the roof height and the drop of the rear roof have the cosine $-0.87$. One undoes most of the other. The singular values of $\mathbf{D}$ on the right sum it up. Six independent parameters would give six times 1. The largest here is $1.54$, the smallest $0.26$. So there is a combination of slider positions that changes the car six times less than another one of the same size. It is mainly "roof up and rear roof down again".

This has consequences. A model can hardly tell apart which of the two sliders caused a change in drag, so their individual effects are unreliable, though the prediction may be fine. The cure is to redefine: replace the pair by the roof height, and the drop *relative to* the roof. This check needs no simulation at all. Do it first.

## Which Parameters Matter?

Some parameters could be dropped if we knew that they do nothing. The simplest test changes one at a time. For a drag model

$$
C_d = 0.30 + 0.02x_1 + 0.01x_1x_2,
\qquad 0 \le x_1, x_2 \le 1
$$

start at $(0, 0)$ and change $x_2$. Nothing happens. One would drop $x_2$, and be wrong: at $x_1 = 1$ it changes the drag by 10 counts. Tests at a single starting point do not see such *interactions*.

*Sobol indices* look at the whole box. Let the parameters vary at random and split the variance of the output into parts. The first-order index $S_i$ is the share that disappears on average if $x_i$ becomes known. The total index $S_{Ti}$ is the share that would remain if all *others* became known. The first counts $x_i$ alone, the second includes everything in which it takes part.

**Example.** For the function above with uniform $x_1$, $x_2$, the average over $x_2$ is $0.30 + 0.025x_1$, with the variance $0.025^2/12 = 5.21 \times 10^{-5}$. The average over $x_1$ is $0.31 + 0.005x_2$, with $0.21 \times 10^{-5}$. The interaction $0.01(x_1 - \tfrac12)(x_2 - \tfrac12)$ has the variance $10^{-4}/144 = 0.07 \times 10^{-5}$. The sum is $5.49 \times 10^{-5}$, and

$$
S_1 = 0.949, \quad S_2 = 0.038, \quad S_{T1} = 0.962, \quad S_{T2} = 0.051
$$

The second parameter contributes 5% of the variance. That is little but not nothing.

For real models the averages are computed by sampling. The scheme needs $N(d + 2)$ evaluations, for 13 parameters and $N = 1000$ already 15,000. This is done with the surrogate and not with the solver.

![Estimated and exact Sobol indices of a synthetic drag model, and their error against the number of evaluations](../../../scripts/algorithms/sobol_sensitivity_analysis/sobol_sensitivity_analysis.png)

In this synthetic model with five parameters the first, called rear window angle, has $S_1 = 0.475$ but $S_{T1} = 0.585$. The difference is an interaction with the third. The fifth has a total index of zero, and only a total index of zero permits dropping a parameter. Well-spread samples reach an error of $0.003$ with 7168 evaluations, where random ones need far more than $10^5$.

Two cautions. The indices depend on the ranges: halve the range of a parameter with a linear effect, and its variance falls to a quarter. "The window angle is the most important parameter" is a statement about the box as much as about the car. And they assume independent parameters. If constraints have cut corners off the box, the split is no longer unique.

## From Slider to Surface: Checks

Before a morphed surface goes to the mesher, test automatically that

- it is closed and does not intersect itself,
- wheels, wheel arches and the road have their minimum distances,
- frontal area, wheelbase and volume lie in the expected range,
- the largest curvature has not grown much, which would point to a fold.

The frontal area needs a decision. If it varies, $C_d$ and the force $C_dA$ rank the cars differently. Store both, and always use the area of the morphed car, or always that of the baseline, but write down which.

Look at the extreme corners of the design space yourself. Ten pictures find more mistakes than a hundred lines of tests.

## Related Scripts

- [Vehicle Profile Morphing](../../../scripts/algorithms/vehicle_profile_morphing/): morphs the profile, compares the six parameters and moves the mesh.
- [Sobol Sensitivity Analysis](../../../scripts/algorithms/sobol_sensitivity_analysis/): estimates the indices of the five-parameter model.
- [Design Space Distribution via Sobol Sequences](../../../scripts/plots/design_space_distribution/): draws 512 designs with four parameters.
- [Airfoil Shape PCA](../../../scripts/algorithms/airfoil_shape_pca/): finds a small set of shape parameters from existing shapes.
- [ML-CFD Surrogate Workflow](../../../scripts/plots/ml_cfd_workflow/): draws a schematic of the workflow for building a machine-learning surrogate of CFD results, from the design of experiments to its use in an optimisation loop.

## Exercises

1. In the first example, by how much must the control point be lowered so that the middle of the roof sinks by 40 mm? How far does the roof then sink at $s = 0.9$?

   <details><summary>Answer</summary>

   $40/0.281 = 142$ mm. At $s = 0.9$ the factor is $2 \cdot 0.9 \cdot 0.1 = 0.18$, with the height factor $0.5625$ the weight is $0.101$, and the roof sinks by $14.4$ mm.

   </details>

2. Two parameters have unit displacement fields with the cosine $c$. Show that the singular values of $\mathbf{D}$ are $\sqrt{1 \pm c}$. For which $c$ is their ratio 10?

   <details><summary>Answer</summary>

   $\mathbf{D}^T\mathbf{D}$ has ones on the diagonal and $c$ beside them, with the eigenvalues $1 \pm c$. The singular values are the roots. $(1 + c)/(1 - c) = 100$ gives $c = 99/101 = 0.980$.

   </details>

3. For $f = 3x_1 + 2x_2$ with $x_1, x_2$ uniform on $[0, 1]$, compute $S_1$. What happens if the range of $x_1$ is reduced to $[0, 0.5]$?

   <details><summary>Answer</summary>

   The variances are $9/12$ and $4/12$, so $S_1 = 9/13 = 0.69$. With half the range the first becomes $9/48$, and $S_1 = 0.1875/(0.1875 + 0.3333) = 0.36$. The other parameter is now the more important one.

   </details>

4. An RBF moves three points on a line: $x = 0$ by 5 mm, $x = 1$ by 5 mm, and $x = 2$ by 0. With $\phi = e^{-r^2}$, what does the surface do at $x = 5$, and is this what one wants?

   <details><summary>Answer</summary>

   There $\phi$ is at most $e^{-9} = 0.00012$, so nothing moves. For a local change that is right. If the whole car was to be shifted by 5 mm, it is wrong. The usual remedy is to add a linear polynomial to the sum, which reproduces shifts and rotations of small angle exactly.

   </details>

## References

- S. R. Ahmed, G. Ramm and G. Faltin, "Some salient features of the time-averaged ground vehicle wake", SAE Technical Paper 840300, 1984.
- A. de Boer, M. S. van der Schoot and H. Bijl, "Mesh deformation based on radial basis function interpolation", *Computers & Structures* 85(11–14), 784–795, 2007.
- W.-H. Hucho (ed.), *Aerodynamics of Road Vehicles*, 4th ed., SAE International, 1998.
- M. D. Morris, "Factorial sampling plans for preliminary computational experiments", *Technometrics* 33(2), 161–174, 1991.
- A. Saltelli, P. Annoni, I. Azzini, F. Campolongo, M. Ratto and S. Tarantola, "Variance based sensitivity analysis of model output. Design and estimator for the total sensitivity index", *Computer Physics Communications* 181(2), 259–270, 2010.
- T. W. Sederberg and S. R. Parry, "Free-form deformation of solid geometric models", *Computer Graphics (SIGGRAPH '86)* 20(4), 151–160, 1986.
- I. M. Sobol', "Global sensitivity indices for nonlinear mathematical models and their Monte Carlo estimates", *Mathematics and Computers in Simulation* 55(1–3), 271–280, 2001.
