# Design of Experiments and Dataset Construction

A model of car drag was tested on data it had not seen and was right to a tenth of a count. The first new car was off by three. Nobody had cheated. The table had 660 rows, one per car and yaw angle, and a fifth of them had been set aside at random. So for almost every row in the test the same car was also in the training data, turned by one degree. The test had asked whether the model could interpolate between 4° and 6°.

A dataset is more than a pile of results. How the designs were chosen, which ones are missing and how it is split decide what a model can learn and whether we notice when it has not. How to spread points over a box is explained in [One-Stage Sampling Plans](../../numerical/surrogates/one_stage_sampling.md), and how to add points later in [Adaptive Sampling](../../numerical/surrogates/adaptive_sampling.md). This note is about what comes before and after.

## Choosing the Designs

Suppose each parameter shall take three values. Two parameters give 9 cars, four give 81, and thirteen give $3^{13} = 1.6$ million. A complete grid is out of the question, and it would be wasteful as well: if only one parameter matters, 1.6 million runs show only three different values of it.

Space-filling plans avoid this. With 512 points of a Sobol sequence every parameter takes 512 different values, and still no region is left empty.

![Scatter plots of 512 designs in four parameters for a Sobol sequence, with the distribution of each parameter](../../../scripts/plots/design_space_distribution/design_space_distribution.png)

Before anything is simulated, look at this picture. Every histogram should be flat: here each of the 16 bins holds exactly 32 designs, while random points give between 21 and 43. Every small square should be evenly filled. Holes and stripes are visible at once, and at this stage they cost nothing.

But the box itself is an assumption. Real designs do not fill it evenly, since long cars tend to have long bonnets. If the model will be used on cars from a studio, sample where such cars are, and spread a smaller part over the rest.

## How Many?

A common rule for smooth functions is ten runs per parameter (Loeppky, Sacks and Welch, 2009). It is a start and not a guarantee. A better answer comes from the data. Train on a quarter, on half, and on all of the runs, and plot the error on the same test set. This is the *learning curve*.

![Errors with random rows and with whole designs held out, learning curves with noisy and exact test labels, and errors after losing the high-drag runs](../../../scripts/algorithms/dataset_split_leakage/dataset_split_leakage.png)

The middle panel shows one for a synthetic drag function of eight parameters. The labels carry a random error of 2 counts, as simulations do. Look at the blue curve first. The error falls from $4.5$ counts with 25 designs to $1.3$ with 1600. On logarithmic axes it is nearly a straight line, with the slope $-0.30$. This helps with planning:

$$
\frac{e_2}{e_1} = \left(\frac{N_2}{N_1}\right)^{-0.30}
$$

To halve the error, one needs $2^{1/0.30} = 10$ times as many runs. For 200 designs with $2.1$ counts that would be 2000. If that is unaffordable, more data are not the solution, and one should look for better inputs, fewer parameters or a cheaper solver as a helper.

The orange curve is the same model, tested against labels that have the noise too. This is what one sees in practice. The two errors add as squares, $\sqrt{e^2 + 2^2}$, so the measured error can never fall below 2. With 1600 designs it is $2.35$ and seems to have stopped improving, while the true error is $1.27$ and still falling. The model is by now better than its labels. Averaging over many runs does that.

So know the noise of the labels ([Output Data](output_data.md#the-error-bar) shows how) and subtract it before judging: $\sqrt{2.35^2 - 2^2} = 1.23$.

## Splitting by Geometry Family

Now the story from the beginning. The left panel shows it with numbers: 60 synthetic cars at 11 yaw angles. With rows held out at random the error is $0.09$ counts. With whole cars held out, all angles together, it is $2.84$. On 200 entirely new cars it is $3.12$. The random split was wrong by a factor of thirty, and the grouped split nearly right.

The rule is simple: *whatever belongs together must stay together*. Rows belong together if knowing one makes the other easy. That is the case for

- one car at several speeds, yaw angles or ride heights,
- points of one surface or cells of one flow field,
- snapshots of one simulation,
- a car and its mirror image, made to enlarge the dataset,
- variants from one morphing study around the same base car.

The last item depends on the question. If the model will serve this one base car, variants may be split at random. If it is to serve a new car, a whole base car must be held out.

![Predictions of three models on two families of designs](../../../scripts/plots/cross_design_generalization/cross_design_generalization.png)

In this synthetic example two families of designs overlap only in a corner of the parameter space. A model trained on X errs by $1.7$ counts on new designs from X and by $26.8$ on Y. Trained on both, it reaches $1.8$ and $3.4$. The first number is what one reports if one does not think of the second.

A good dataset therefore has not one test set but several, in rising order of difficulty: new variants of known cars, a car that was left out, and corners of the design space beyond the training range. Fix them once, before the first model is trained, and use them only at the end. Everything that is computed from data, such as means for scaling or a POD basis, is computed from the training part alone. [Training and Validation](../fundamentals/training_and_validation.md) explains why.

## The Runs That Failed

On the right, the 20% of designs with the highest drag were taken out of a training set of 200 runs, as if the solver had not converged for them. High drag goes with large separation, and that is where solvers fail. In use, the error for such cars rises from $1.4$ to $2.3$ counts on average, and to $2.7$ at the far end. The others get a little worse as well.

The loss itself is bad enough. The real danger is that the test set has the same hole, for the same reason. The reported error is then small, and nothing points to the missing cars. So keep a list of all *planned* designs with the fate of each: done, not meshed, not converged, rejected, and why. Plot the failures in the parameter space. If they form a cluster, repair the process there. If this is impossible, exclude the region openly and say so in the description of the model.

## Old Data and New

Companies have thousands of old simulations. They cost nothing and are tempting. But they were made over years, with different meshes, turbulence models, ground conditions and reference areas. Each of these shifts the drag by some counts.

Recompute ten of the old cars with the new process and compare. If the difference is constant, subtract it. If it scatters by, say, 8 counts, treat the old data as a second, less accurate source, with its own noise in the fit or as the cheap level of a [two-level model](../../numerical/surrogates/hierarchical_kriging.md). Do not throw both into one table. And look at the selection. The archive of a company contains designs somebody believed in, so good ones are overrepresented and the bad ones, from which a model learns the boundaries, are missing.

## Data Decimation

A field on 100 million cells is more than a network can take in. Three things are done about it, each with a cost.

*Thin out the surface.* Points should be dense where the surface is curved ([how many are needed](dataset_of_meshes.md#how-many-points-on-a-surface)).

*Transfer fields to other points.* Interpolation keeps values, not sums. If pressures are carried to a coarse surface, the drag integrated there is not the drag of the simulation. Average over areas instead of picking values, and compute the integral again. The difference belongs into the documentation.

*Pick points at random.* A network may see 10,000 of 5 million points per step. Mesh points crowd at edges, so a random choice of points weights the edges heavily and a smooth door hardly at all. That may be wanted, but then the loss must carry the area of each point, or the model will be judged by the mesh density.

**Example.** A flat region has 100 points of 1 cm² and an edge 900 points of $0.01$ cm². A plain average over the points gives the edge 90% of the weight. By area it has $`9/109 = 8\%`$.

## What Goes into the Box

A dataset should be usable by someone who was not there. For every design: the parameters, the surface actually simulated, the coefficients with their uncertainty and their reference area and length, the surface fields, and the state of the run. For the whole: solver, version, settings, mesh rules, boundary conditions, units, signs of the axes, the lists for training and test, known faults, and the licence. The [public datasets](ml_process.md#public-datasets) are good models to follow.

Give it a version number. Sooner or later an error is found, thirty labels change, and somebody has to know which model was trained on which state.

## Related Scripts

- [Dataset Split Leakage](../../../scripts/algorithms/dataset_split_leakage/): compares the splits, draws the learning curves and removes the high-drag runs.
- [Design Space Distribution via Sobol Sequences](../../../scripts/plots/design_space_distribution/): draws the plan with 512 designs.
- [Cross-Design Generalization](../../../scripts/plots/cross_design_generalization/): trains on one family of designs and tests on another.
- [Sampling Strategies Comparison](../../../scripts/plots/sampling_strategies_comparison/): compares sampling plans of the same size.

## Exercises

1. A learning curve shows 6 counts at 100 designs and 4 counts at 400, against test labels with a noise of 2 counts. What are the true errors, and how many designs are needed for a true error of 2 counts?

   <details><summary>Answer</summary>

   $\sqrt{36 - 4} = 5.66$ and $\sqrt{16 - 4} = 3.46$. The exponent is $\ln(5.66/3.46)/\ln4 = 0.354$. For 2 counts, $`N = 400\,(3.46/2)^{1/0.354} = 400 \cdot 4.71 \approx 1890`$. Without subtracting the noise one would have found the exponent $0.292$ and expected a *measured* error of 2 at 4300, where it can never arrive.

   </details>

2. Drag was simulated for 80 cars at 5 speeds, 400 rows. How do you make five folds for cross-validation? How many independent designs does each fold hold?

   <details><summary>Answer</summary>

   Shuffle the 80 cars, not the rows, and cut them into five groups of 16. Each fold holds 80 rows, but only 16 independent designs. The estimated error is accordingly uncertain: with 16 independent errors the RMS value itself scatters by about $`1/\sqrt{32} = 18\%`$.

   </details>

3. Your plan had 256 designs, and 230 gave results. All 26 failures have a diffuser angle in the upper fifth of the range, where 51 designs were planned. What do you report, and what do you do?

   <details><summary>Answer</summary>

   Half of the designs with steep diffusers are missing, and the others show no failures. Probably the flow there separates and does not settle to a steady state. Rerun some of them as unsteady simulations with averaging. If they behave differently, the whole upper fifth needs the unsteady method, because otherwise the labels of the 25 survivors are of a different kind too. Until then limit the model to the lower four fifths.

   </details>

4. A surface is transferred from 1 million to 10,000 points. The integrated drag changes by 6 counts for the baseline, and by 5 to 14 counts across the dataset. May the network be trained on the coarse fields to predict differences of 5 counts?

   <details><summary>Answer</summary>

   Not for drag obtained by integrating its fields. The part of the change that varies, 9 counts, is larger than the differences of interest. Either transfer the fields so that the integral is preserved, or train a separate output directly on the drag of the simulation.

   </details>

## References

- A. I. J. Forrester, A. Sóbester and A. J. Keane, *Engineering Design via Surrogate Modelling: A Practical Guide*, Wiley, 2008.
- M. Garland and P. S. Heckbert, "Surface simplification using quadric error metrics", *Proceedings of SIGGRAPH 97*, 209–216, 1997.
- J. L. Loeppky, J. Sacks and W. J. Welch, "Choosing the sample size of a computer experiment: A practical guide", *Technometrics* 51(4), 366–376, 2009.
- M. D. McKay, R. J. Beckman and W. J. Conover, "A comparison of three methods for selecting values of input variables in the analysis of output from a computer code", *Technometrics* 21(2), 239–245, 1979.
- I. M. Sobol', "On the distribution of points in a cube and the approximate evaluation of integrals", *USSR Computational Mathematics and Mathematical Physics* 7(4), 86–112, 1967.
