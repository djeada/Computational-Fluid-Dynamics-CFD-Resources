# Generating CFD Training Data

For a single simulation one asks: is the drag right? For 500 simulations that will train a model, the question changes: is the error the *same* in all of them?

Suppose every label is 10 counts too low. The model learns drags that are 10 counts too low, and ranks all cars correctly. Suppose instead that the errors scatter by 10 counts, some up and some down. Then the model learns the scatter along with the physics, and differences of 5 counts are lost for good. The second dataset has the smaller mean error and is worthless. This note goes through the choices of a simulation with this in mind: turbulence model, mesh, iteration and averaging.

## Which Kind of Simulation

The options are the same as for any [turbulent flow](../../fluid_mechanics/turbulence/modeling.md#choosing-a-model). What counts here is how their errors vary across a set of cars.

*Steady RANS* models all turbulence. Attached flow over the front and the roof is predicted well, and the error there is similar from car to car. The wake is another matter. Where the flow separates from a curved surface, such as a sloping rear window, the model may place the separation too late for one car and rightly for the next. Such errors do not cancel.

*Hybrid methods* model the boundary layer and resolve the large eddies of the wake. The wake is then much better, at a far higher price. They also bring a new error, since the result is an average over a finite time.

*Wall-modelled LES* resolves the large eddies everywhere except next to the wall.

The published datasets show the span: 88 CPU-hours per car for the steady simulations of DrivAerNet, about 61,000 core-hours for the hybrid ones of DrivAerML ([overview](ml_process.md#what-the-data-cost)).

Decide by a test. Choose about eight cars, including the extremes, and compute them with the cheap and the expensive method. Plot one against the other. If the points lie on a line with a small scatter, the cheap method will do, whatever its bias. If two cars change places, look at their wakes. The scatter about the line is the error that the model will inherit.

## The First Cell

The wall shear stress sets the scale on which the near-wall mesh must be judged. Estimate it from a flat plate. At $U = 38.9$ m/s and a length of 4 m in air with $\nu = 1.5 \times 10^{-5}$ m²/s, $Re = 1.04 \times 10^7$. A common formula for the turbulent friction coefficient gives

$$
c_f \approx \frac{0.026}{Re^{1/7}} = 0.00259,
\qquad u_\tau = U \sqrt{c_f/2} = 1.40\ \mathrm{m/s}
$$

One wall unit is $\nu/u_\tau = 0.0107$ mm. To resolve the viscous layer, the first cell centre must be at about that distance, and a layer of 5 cm then takes some 35 cells at a growth of 1.2. With wall functions, 30 to 300 wall units are permitted.

**Example.** DrivAerML was computed at this speed with a first layer $0.75$ mm high. That is 70 wall units, with the cell centre at 35, just above the lower limit for wall functions. In regions of low friction, where $u_\tau$ is half as large, the centre is at 17, below the limit. No fixed layer height fits the whole car. Use a wall function that is valid at every distance, and [check afterwards](dataset_of_meshes.md#after-the-first-runs).

## Grid Convergence Study

How large is the error due to the mesh? The method is described in [Verification and Validation](../../numerical/cfd/verification_and_validation.md#how-large-is-the-error-of-this-result): compute on three meshes, find the observed order from the ratio of the differences, and extrapolate. For a case with a known answer it looks like this.

![Velocity profile in a square duct on several grids, and errors against grid spacing](../../../scripts/plots/comparing_grid_convergence/comparing_grid_convergence.png)

This is laminar flow in a square duct. The flow rate is off by 18% with 4 cells across, $`4.9\%`$ with 8 and $`1.3\%`$ with 16. Every doubling divides the error by four, as a second-order scheme should. On the left all profiles look plausible. No profile tells by itself how wrong it is.

**Example.** For an illustrative car on 3.0, 7.5 and 20 million cells, the procedure gives an observed order of $1.66$, an extrapolated drag coefficient of $0.3159$, and an uncertainty of $`1.8\%`$ on the finest mesh. This is 6 counts. The mesh spacings differ by the cube root of the cell ratio: $(20/7.5)^{1/3} = 1.39$. A mesh with 2.7 times the cells is only 1.4 times finer. This is why grid studies on cars are expensive, and often inconclusive.

Real cases are worse. The published tests of the Ahmed body gave $0.303$, $0.293$, $0.285$ and $0.280$ on 3.5, 10.1, 21.3 and 31.5 million cells (Ashton et al., 2024a). Relative to the finer spacing, the changes do not shrink as they should: $-10$, $-8$ and $-5$ counts, the last for a refinement by only 14%. The series has not converged, and nobody can say where it will end. The authors say so and chose the third mesh as a compromise.

For a dataset this can be acceptable, on one condition: do the study on *several* cars. If the step from the working mesh to the finer one is $-5 \pm 1$ counts for all of them, the ranking is safe.

## Stopping Too Early

An iterative solver is stopped when its residual falls below a tolerance. The remaining error is easily underestimated, because it depends on the mesh.

![Error of the flow rate in the duct against the number of cells for three tolerances](../../../scripts/plots/comparing_grid_convergence/loose_tolerance.png)

For the duct with a tolerance of $10^{-3}$ the error falls to $`3.3\%`$ on the grid with 16 cells and then *rises*, to 55% with 128. On fine grids the iteration converges slowly, and a small change per step does not mean that the end is near. One would have blamed the fine mesh. [Iterative Convergence](../../numerical/cfd/iterative_convergence.md) treats the remedies.

In a dataset, a fixed number of iterations is the same trap in another form. The easy cars are converged, the difficult ones are not, and the error depends on the car. Stop on the quantity of interest: the drag, averaged over the last 500 iterations, should have changed by less than a chosen fraction of a count since the 500 before. Cars that do not get there are marked.

Some never will. If a steady solver keeps oscillating, the flow may be telling that it is not steady. The mean of the oscillation is not a time average of anything, because the steps of the iteration are not steps in time. Compute such cars with an unsteady method.

## Averaging Long Enough

With resolved eddies the drag fluctuates by many counts, and the label is its average. Two errors enter. The first is the start, during which the flow settles from an artificial initial state. The second is that any finite average is itself random.

![A synthetic drag signal with a starting transient, and its running mean from two starting times](../../../scripts/algorithms/force_signal_averaging/drag_signal.png)

The signal is synthetic, with a true mean of 300 counts. Averaged from the beginning, the result after 100 time units (the time in which the flow passes the car once) is still $2.2$ counts too high. An early excess is diluted only in proportion to the time. Averaged from 20 on, it is $300.8$, with an uncertainty of $1.5$.

For the random part, let $\sigma$ be the standard deviation of the signal and $T_i$ the time over which it remembers itself, its *integral time scale*. In a long record of length $T$ there are about $T/(2T_i)$ independent values, so the standard error of the mean is

$$
\sigma_{\bar C} = \sigma \sqrt{\frac{2T_i}{T}}
$$

**Example.** With $\sigma = 4$ counts and $T_i = 1$ convective time, a 95% interval of $\pm1.5$ counts requires $T = 2T_i(1.96\sigma/1.5)^2 = 55$ convective times. For $\pm0.75$ it takes 219.

DrivAerML uses just this criterion. A run ends when the drag is known to $\pm1.5$ counts with 95% confidence, or after 60 convective times at the latest. This is better than the same length for all: every label gets the same error bar. How to compute the interval from a single signal, and how it goes wrong, is in [Output Data](output_data.md#the-error-bar).

## The Same for All

Everything else should be fixed in a script and not touched. Domain size, boundary conditions, moving ground, rotating wheels, turbulence at the inlet, versions of the programs. If something has to change in the middle, recompute some of the old cars.

Two choices deserve a thought beforehand, because they are often made differently for different cars without anyone noticing.

*Blockage.* The car displaces the air in the domain. A frontal area of $2.2$ m² in a domain of $20 \times 10$ m² blocks $`1.1\%`$ of it. The air must pass faster beside it, by about the same fraction, and the dynamic pressure is about $`2.2\%`$ too high, or 7 counts at $C_d = 0.30$. In a domain that is scaled with the car, this is constant. In a fixed domain it grows with the car.

*Symmetry.* Half a car saves half the cells. It also forbids the wake to swing from side to side. DrivAerNet++ used it, for steady simulations. For a resolved wake it is wrong.

Finally, plan three checks of the dataset as a whole. Recompute ten random cars from scratch, with a new mesh: the scatter is the *repeatability*, and no model can be better than this on single labels. Compare the baseline and at least two more cars with experiments. And let somebody who did not run the simulations look at the twenty cars with the highest and lowest drag. Mistakes like to collect there.

## Related Scripts

- [Grid Convergence Comparison](../../../scripts/plots/comparing_grid_convergence/): solves the laminar flow in a square duct on grids from 2 to 128 cells, with tight and with loose tolerances.
- [Grid Convergence Index](../../../scripts/algorithms/grid_convergence_index/): applies the three-mesh procedure to a known case and to the illustrative car.
- [Force Signal Averaging](../../../scripts/algorithms/force_signal_averaging/): makes the drag signal and its error bars.
- [Mean Pressure Coefficient Along Vehicle Centreline](../../../scripts/plots/mean_pressure_coefficient/): plots a mock validation figure of mean pressure coefficient $C_P$ against streamwise position, comparing "experimental" data with a "CFD SRS" (scale-resolving simulation) curve that under-predicts a separation plateau.

## Exercises

1. A car is simulated at 30 m/s with a first cell height of $1.0$ mm. Estimate $y^+$ of the cell centre with $L = 4$ m. Is it suitable for wall functions? What about a slow region where the friction velocity is a third?

   <details><summary>Answer</summary>

   $Re = 8.0 \times 10^6$, $c_f = 0.026/9.69 = 0.00268$, $u_\tau = 30\sqrt{0.00134} = 1.10$ m/s. The centre at $0.5$ mm has $y^+ = 0.0005 \cdot 1.10/1.5 \times 10^{-5} = 37$, which is suitable. In the slow region it is 12, in the buffer layer, where neither the linear nor the logarithmic law holds.

   </details>

2. A drag signal has $\sigma = 6$ counts and $T_i = 0.8$ convective times. The transient takes 15 convective times. How long must the run be for a 95% interval of $\pm2$ counts? Two cars are compared. What is the interval of their difference?

   <details><summary>Answer</summary>

   $`T = 1.6\,(1.96 \cdot 6/2)^2 = 55`$, plus 15, makes 70 convective times. The errors of the two cars are independent, so the difference has $\pm2\sqrt2 = \pm2.8$ counts.

   </details>

3. Eight cars were computed with RANS and with a hybrid method. The differences are $12, 11, 13, 12, 10, 12, 27, 13$ counts. What do you recommend?

   <details><summary>Answer</summary>

   Seven cars share an offset of $11.9$ counts with a standard deviation of $1.1$, which is excellent for ranking. The seventh is off by another 15. RANS probably misses a separation there. Use RANS for the kind of cars represented by the seven, find out which parameter puts a car into the class of the seventh, and compute that part of the design space with the hybrid method.

   </details>

4. Two meshes of a car have 10 and 40 million cells and give 312 and 306 counts. The scheme is of second order. Estimate the value for an infinitely fine mesh. Why should one not rely on it?

   <details><summary>Answer</summary>

   The ratio of the spacings is $4^{1/3} = 1.587$, squared $2.52$. The extrapolated value is $306 - 6/1.52 = 302.1$. With two meshes the order is assumed and not observed. For the illustrative car above it was $1.66$, and the Ahmed series shows none at all. With order 1 the same data give $306 - 6/0.587 = 295.8$.

   </details>

## References

- N. Ashton, D. C. Maddix, S. Gundry and P. M. Shabestari, "AhmedML: High-fidelity computational fluid dynamics dataset for incompressible, low-speed bluff body aerodynamics", arXiv:2407.20801, 2024a.
- N. Ashton et al., "DrivAerML: High-fidelity computational fluid dynamics dataset for road-car external aerodynamics", arXiv:2408.11969, 2024b.
- I. B. Celik, U. Ghia, P. J. Roache, C. J. Freitas, H. Coleman and P. E. Raad, "Procedure for estimation and reporting of uncertainty due to discretization in CFD applications", *Journal of Fluids Engineering* 130(7), 078001, 2008.
- F. R. Menter, "Two-equation eddy-viscosity turbulence models for engineering applications", *AIAA Journal* 32(8), 1598–1605, 1994.
- P. J. Roache, "Perspective: A method for uniform reporting of grid refinement studies", *Journal of Fluids Engineering* 116(3), 405–413, 1994.
- P. R. Spalart, S. Deck, M. L. Shur, K. D. Squires, M. K. Strelets and A. Travin, "A new version of detached-eddy simulation, resistant to ambiguous grid densities", *Theoretical and Computational Fluid Dynamics* 20(3), 181–195, 2006.
