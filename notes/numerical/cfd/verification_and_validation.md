# Verification and Validation

A simulation agrees with the experiment to within 1%. Is it a good simulation?

Here is one that is not. The flow of heat in a moving fluid is computed with the wrong diffusivity, 8.5% too low. On a grid of 256 cells the heat flux at the wall is 9% off, as it should be with a wrong input. On 12 cells it is off by only 1.4%, and somewhere between 12 and 16 cells it is exactly right.

![Deviation of the wall flux from the true value against the number of cells, for the right and for a wrong diffusivity](../../../scripts/algorithms/grid_convergence_index/error_cancellation.png)

Compare the two curves. The coarse grid makes the flux too small, the wrong diffusivity makes it too large, and on the right number of cells the two mistakes cancel. A person who has only one grid and one measurement would be delighted, and would then use the same setup for the next design, where the errors no longer cancel.

This is why the errors have to be taken apart and examined one at a time, in a fixed order. **Verification** asks whether the equations are solved correctly. It is mathematics, and no experiment is needed. **Validation** asks whether they are the correct equations. It is physics, and there is no way around an experiment. Verification comes first, because a comparison with an experiment says something about the model only when the numerical error is known to be small.

## Is the Code Right?

A program with a mistake usually does not crash. It produces a plausible flow field that is slightly wrong. How could one find out?

Comparing with an exact solution on one grid is not enough. There will be a difference, since every discretization has an error, and who can tell whether it has the right size? The better test uses what theory predicts. For a scheme of order $p$ the error on a grid with spacing $h$ is

$$
e_h \approx Ch^p
$$

Nobody knows $C$, but it drops out if two grids are compared. If the coarser one has the spacing $rh$,

$$
p = \frac{\ln(e_{rh}/e_h)}{\ln r}
$$

A second-order scheme must reduce the error by a factor of 4 when $h$ is halved. A wrong sign, a wrong index or a sloppy boundary formula almost always destroys this.

### Inventing the Answer

The test requires an exact solution, and for the Navier–Stokes equations in an interesting geometry there is none. The way out is delightfully simple. Choose the solution first and then find the problem that belongs to it.

Take $-u'' = f$ on $0 < x < 1$ and decide that the solution shall be $u_m = \sin\pi x$. Differentiate: $-u_m'' = \pi^2\sin\pi x$. So with the source $f = \pi^2\sin\pi x$ and $u = 0$ at both ends, $\sin\pi x$ is the exact solution. This is the **method of manufactured solutions** (MMS).

Now test the difference scheme $-u_{i-1} + 2u_i - u_{i+1} = h^2f_i$ by hand.

*Two intervals.* There is one unknown, in the middle: $2u = 0.25\times9.8696$, so $u = 1.2337$. The error is $0.2337$.

*Four intervals.* By symmetry $u_1 = u_3$, and two equations remain, $2u_1 - u_2 = 0.0625\times9.8696\times0.7071 = 0.4362$ and $2u_2 - 2u_1 = 0.6169$. Their sum gives $u_2 = 1.0530$. The error in the middle is $0.0530$.

The observed order is $\ln(0.2337/0.0530)/\ln2 = 2.14$. With eight intervals the error is $0.01295$ and the order 2.03. It approaches 2, and the scheme passes.

For real equations the procedure is the same, and a computer algebra system does the differentiation. Four rules make the test sharp (Salari and Knupp, 2000; Roache, 2002). The solution has to be smooth, so that the order is reached early. It must not be so simple that the scheme represents it exactly, as it would a quadratic. Every term of the equations and every type of boundary condition must take part, on the kinds of cells used in practice. And the iteration must be converged to round-off, or its error mixes in. The solution need not look like a flow, but densities and temperatures should stay positive.

### A Mistake That Looks Fine

The script [Method of Manufactured Solutions](../../../scripts/algorithms/method_of_manufactured_solutions/) solves $-\nabla^2\varphi = f$ on a square in two versions. They differ in one line. At the right wall the *derivative* is prescribed. One version uses a ghost node there, which is second order. The other takes the obvious one-sided difference between the wall and its neighbour.

![The chosen solution and the error fields of the correct and the careless version](../../../scripts/algorithms/method_of_manufactured_solutions/mms_error_maps.png)

A plot of the solution itself would look the same for both. The error of the careless version is 16 times larger on this grid (mind the scales). It peaks at the right wall, where the mistake was made, but has leaked into most of the domain.

![Error against grid spacing, and observed order against the number of intervals](../../../scripts/algorithms/method_of_manufactured_solutions/method_of_manufactured_solutions.png)

The errors of both versions fall when the grid is refined, so "it gets better on finer grids" proves nothing. The order does. The correct version stays between 1.98 and 2.00. The other begins at 1.33 and sinks to 1.03: a first-order error at one wall has pulled the whole solution down to first order. Note also that 1.33 on coarse grids might have passed as "not quite converged yet". An order test needs four grids or more.

The method finds mistakes in the solution of the equations. It cannot tell whether they are the right equations, and it says nothing about any option that was not switched on during the test.

## How Large Is the Error of This Result?

The code is correct. Now it computes something whose answer nobody knows. The error consists of three parts, and two of them must be made negligible in order to measure the third. **Round-off** is rarely a problem in double precision. The **iterative error** has to be a hundred times smaller than the differences between the grids ([Iterative Convergence](./iterative_convergence.md)). What remains is the **discretization error**.

If the result $\varphi$ behaves like $\varphi_h = \varphi_{ext} + Ch^p$, there are three unknowns: $\varphi_{ext}$, $C$ and $p$. So compute it on three grids. Number them from fine to coarse, 1, 2, 3, with a constant refinement ratio $r$. The differences are

$$
\varphi_2 - \varphi_1 = Ch^p(r^p - 1),
\qquad \varphi_3 - \varphi_2 = Ch^pr^p(r^p - 1)
$$

Their ratio is $r^p$, which gives the order. The first one then gives the error of the fine grid, and with it an estimate of the limit $h \to 0$:

$$
p = \frac{1}{\ln r}\ln \frac{\varphi_3 - \varphi_2}{\varphi_2 - \varphi_1},
\qquad \varphi_{ext} = \varphi_1 + \frac{\varphi_1 - \varphi_2}{r^p - 1}
$$

This is **Richardson extrapolation**. Since an estimate of an error is itself uncertain, Roache (1994) proposed to widen it by a safety factor and to quote it as a band, the **grid convergence index**:

```math
GCI = F_s\, \frac{1}{r^p - 1}\left\lvert
\frac{\varphi_1 - \varphi_2}{\varphi_1}\right\rvert
```

with $F_s = 1.25$ for three grids. If there are only two and the order has to be assumed, $F_s = 3$. The band is meant to contain the answer in about 95 of 100 cases.

### An Example with a Known Answer

The [Grid Convergence Index](../../../scripts/algorithms/grid_convergence_index/) script computes a gradient at a wall for a problem whose exact answer is $10.0005$. On 16, 32 and 64 cells it finds $9.4334$, $9.8178$ and $9.9479$. Pretend not to know the answer.

- Differences: $9.4334 - 9.8178 = -0.3844$ and $9.8178 - 9.9479 = -0.1301$. The ratio is $2.954$.
- Order: $\ln2.954/\ln2 = 1.56$.
- Extrapolated value: $9.9479 + 0.1301/1.954 = 10.0145$.
- Band: $`1.25\times(0.1301/9.9479)/1.954 = 0.84\%`$.

The true error of the fine grid is 0.53%, inside the band. The extrapolated value is off by 0.14% and thus almost four times better than the best computed one.

![Three grids and the extrapolated value, the error on many grids, the observed order, and an example with drag coefficients](../../../scripts/algorithms/grid_convergence_index/grid_convergence_index.png)

But the scheme is of order 2 and the observed order is 1.56. Panels (b) and (c) explain it. On coarse grids the thin layer at the wall is poorly resolved, and the simple power law does not hold yet. The order creeps up to 1.97 on 1024 cells. The region in which it holds is called the **asymptotic range**, and every formula in this section presupposes it.

### When the Grids Differ Irregularly

With unstructured meshes the refinement ratio follows from the number of cells, $h = (V/N)^{1/3}$ in three dimensions. Panel (d) shows drag coefficients of $0.3205$, $0.3238$ and $0.3290$ on 20, 7.5 and 3 million cells (illustrative values). The ratios are $r_{21} = (20/7.5)^{1/3} = 1.39$ and $r_{32} = 1.36$. As they differ, the order appears on both sides of its equation and is found by iteration (Celik et al., 2008):

$$
p = \frac{1}{\ln r_{21}}\left\lvert\ln
\frac{\varphi_3 - \varphi_2}{\varphi_2 - \varphi_1} + \ln
\frac{r_{21}^p - 1}{r_{32}^p - 1}\right\rvert
$$

The result is $p = 1.66$, an extrapolated value of $0.3159$ and a band of 1.8%. The finest mesh has nearly seven times as many cells as the coarsest, and the drag coefficient is still uncertain by $0.006$.

### When It Does Not Work

Look at the two differences before using any formula. If they have opposite signs, the values oscillate, and a power law does not describe them. If the second is not smaller than the first, the values run away from each other and there is nothing to extrapolate. The formulas may still return a number. For $1.03$, $1.02$, $1.00$ from coarse to fine the logarithm is negative, and taking its absolute value produces a respectable order of 1. The script marks such triples as diverging and refuses to give a band.

Typical reasons are flux limiters that switch on some grids and not on others, wall functions whose first cell moves through the layers near the wall, separation points that jump from cell to cell, and local refinement where the whole mesh should have been refined. In large-eddy simulation the filter usually is the grid, so refining changes the model too, and there may be no limit short of a direct simulation. In unsteady calculations the time step has an error of its own and needs its own study.

## Are the Equations Right?

Now, and only now, the experiment. Let $S$ be the simulated and $D$ the measured value. The **comparison error** $E = S - D$ is known. It contains the error of the model, which we are after, but also what is left of the numerical error, the effect of inputs that are not known exactly, and the error of the measurement.

The standard ASME V\&V 20 (2009) treats the last three as independent uncertainties. Each is expressed as a standard uncertainty, comparable to a standard deviation, and they add as squares:

$$
u_{val} = \sqrt{u_{num}^2 + u_{input}^2 + u_D^2}
$$

The model error then lies within $E \pm 2u_{val}$ with about 95% confidence.

**A pipe.** The computed pressure drop is $S = 1240$ Pa, the measured one $D = 1180$ Pa, so $E = 60$ Pa or 5%. Should the turbulence model be blamed?

- The grid study gives a band of 24 Pa. As this is meant to cover 95%, the standard uncertainty is half of it, $u_{num} = 12$ Pa.
- The pressure transducer has $u_D = 15$ Pa.
- The diameter of the pipe is known to 0.4%. That seems harmless, but the pressure drop varies almost with its fifth power, so 0.4% becomes 2%, $u_{input} = 25$ Pa.

Together $u_{val} = \sqrt{144 + 625 + 225} = 31.5$ Pa. The model error lies between $60 - 63 = -3$ Pa and $60 + 63 = 123$ Pa. Zero is not excluded. A different turbulence model may bring the result closer to 1180 Pa, but the comparison cannot tell whether that would be an improvement. The next step is to measure the pipe.

Two cases are possible in general. If $\lvert E\rvert$ is much larger than $u_{val}$, the model is at fault, and by about $E$. If it is not, the model error is hidden in the noise, and what needs improvement is the experiment or the numerics.

### What Makes a Good Comparison

Many experiments cannot be used, not because they are bad but because nobody wrote down the inflow profile, the turbulence level or the wall temperature. An experiment for validation is planned together with the simulation and records exactly these inputs, with uncertainties (Oberkampf and Roy, 2010). For a complicated machine one starts with small experiments that isolate a single phenomenon, a flat plate or a step, and works up.

It is best to compare several quantities. A pressure drop can be right because two regions are wrong in opposite ways, as at the beginning of this note. Profiles of velocity and wall friction are harder to get right by accident. For repeated measurements, Oberkampf and Barone (2006) show how to turn the scatter into a confidence interval for the model error.

Finally, validation is not a certificate for a code. It holds for this kind of flow, in this range of conditions, and for these quantities. A model validated for attached flow over a wing says nothing about the stalled wing.

## The Order of Things

Everything in this note is a chain, and each link needs the ones before it:

1. The software is under version control and tested, so that a result can be reproduced.
2. The code shows its theoretical order for all terms and boundary conditions in use.
3. The numerical error of each important result is estimated.
4. The model error is found by comparison with experiments, with $u_{val}$ stated.
5. The result is applied to a new case, with an honest allowance for the step beyond what was tested.

The usual shortcut is to begin at step 4: adjust a constant until the curve fits. What has been calibrated then is the sum of all errors on one particular mesh. The figure at the top shows how good that can look.

## Related Scripts

- [Method of Manufactured Solutions](../../../scripts/algorithms/method_of_manufactured_solutions/): verifies a second-order finite-difference Poisson solver with the method of manufactured solutions (MMS) and shows how the same test exposes a first-order boundary treatment.
- [Grid Convergence Index](../../../scripts/algorithms/grid_convergence_index/): estimates discretization error from three meshes with Richardson extrapolation and the grid convergence index (GCI), following the procedure of Celik et al. (2008).
- [Ghost-Cell Boundary Conditions](../../../scripts/algorithms/ghost_cell_boundary_conditions/): compares first-order and second-order ways of imposing Neumann and Robin boundary conditions in finite-difference and finite-volume discretizations of a 1D diffusion problem.
- [Continuous vs Discrete Domain](../../../scripts/plots/continuous_vs_discrete_domain/): illustrates the central step of CFD, replacing a field defined at every point of a continuous domain by values stored at a finite set of grid points, and measures the error this introduces for the model problem $du/dx + u = 0$, $u(0) = 1$.
- [Grid Convergence Comparison](../../../scripts/plots/comparing_grid_convergence/): solves the laminar flow through a square duct on successively finer grids and compares velocity and flow rate with the exact series solution.

## Exercises

**Exercise 1.** A solver of formal order 2 is tested with a manufactured solution. The errors on $h = 1/16$, $1/32$, $1/64$ and $1/128$ are $1.42\times10^{-2}$, $6.21\times10^{-3}$, $2.89\times10^{-3}$ and $1.39\times10^{-3}$. What are the observed orders? How would you hunt for the mistake?

<details>
<summary>Answer</summary>

$\log_2$ of the ratios $2.29$, $2.15$ and $2.08$: $1.19$, $1.10$ and $1.06$. The order tends to 1.

The solution converges, so the equations are consistent, and some part is only first order. Prescribe values instead of derivatives on all sides. If the order returns to 2, one of the derivative conditions is at fault, and switching them on one by one finds it. If not, choose manufactured solutions that make individual terms vanish.

</details>

**Exercise 2.** Three meshes with $r = 2$ give pressure drops of $105.2$, $101.6$ and $100.7$ Pa. Compute the order, the extrapolated value and the band.

<details>
<summary>Answer</summary>

$p = \ln(3.6/0.9)/\ln2 = 2.00$. $`\Delta p_{ext} = 100.7 - 0.9/3 = 100.4`$ Pa.

$`GCI = 1.25\times(0.9/100.7)/3 = 0.37\%`$, so the result is $100.7 \pm 0.4$ Pa.

</details>

**Exercise 3.** Drag coefficients on a coarse, a medium and a fine mesh are $0.330$, $0.322$ and $0.325$. What can be said about the numerical error?

<details>
<summary>Answer</summary>

The differences are $-0.008$ and $+0.003$. The values oscillate, and the extrapolation formula does not apply.

Check first whether the iterations were converged, since an iterative error of $0.002$ would be enough to cause this. Then look for something that changes between the meshes, such as the separation point. If a finer mesh is out of reach, quote the spread of all values, $0.008$, as uncertainty.

</details>

**Exercise 4.** A simulation gives $C_d = 0.320$, a wind tunnel $0.310$. The standard uncertainties are $u_{num} = 0.003$, $u_{input} = 0.002$ and $u_D = 0.003$. Where does the model error lie? What changes if $u_{num}$ and $u_D$ are both reduced to $0.001$ and $E$ stays the same?

<details>
<summary>Answer</summary>

$E = 0.010$ and $u_{val} = 0.0047$, so the interval is $0.010 \pm 0.0094$, from $0.0006$ to $0.0194$. It barely excludes zero.

With better data $u_{val} = 0.0024$, and the interval runs from $0.005$ to $0.015$. Now the model clearly overpredicts, by 2% to 5%.

</details>

**Exercise 5.** In the pipe example, how accurately must the diameter be known for $u_{val}$ to fall below 20 Pa? Which contribution dominates then?

<details>
<summary>Answer</summary>

$u_{input}^2 < 400 - 144 - 225 = 31$, so $u_{input} < 5.6$ Pa. In relation to 1240 Pa this is 0.45%, or 0.09% of the diameter, five hundredths of a millimetre for a 50 mm pipe.

The transducer then dominates with 15 Pa. A better diameter alone will not do, and one would rather improve all three a little.

</details>

## References

- ASME, *Standard for Verification and Validation in Computational Fluid Dynamics and Heat Transfer*, ASME V\&V 20-2009, American Society of Mechanical Engineers, 2009.
- Roache, P. J., "Perspective: a method for uniform reporting of grid refinement studies," *Journal of Fluids Engineering*, 116(3), 405–413, 1994.
- Roache, P. J., *Verification and Validation in Computational Science and Engineering*, Hermosa Publishers, 1998.
- Roache, P. J., "Code verification by the method of manufactured solutions," *Journal of Fluids Engineering*, 124(1), 4–10, 2002.
- Salari, K., & Knupp, P., *Code Verification by the Method of Manufactured Solutions*, Sandia National Laboratories Report SAND2000-1444, 2000.
- Celik, I. B., Ghia, U., Roache, P. J., Freitas, C. J., Coleman, H., & Raad, P. E., "Procedure for estimation and reporting of uncertainty due to discretization in CFD applications," *Journal of Fluids Engineering*, 130(7), 078001, 2008.
- Oberkampf, W. L., & Roy, C. J., *Verification and Validation in Scientific Computing*, Cambridge University Press, 2010.
- Oberkampf, W. L., & Barone, M. F., "Measures of agreement between computation and experiment: validation metrics," *Journal of Computational Physics*, 217(1), 5–36, 2006.
- AIAA, *Guide for the Verification and Validation of Computational Fluid Dynamics Simulations*, AIAA G-077-1998, American Institute of Aeronautics and Astronautics, 1998.
