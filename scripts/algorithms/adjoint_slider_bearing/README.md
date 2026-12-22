# Adjoint Optimization of a Slider Bearing

This script maximizes the load of a slider bearing over 100 independent gap heights with an adjoint gradient, and recovers the stepped pad found by Rayleigh in 1918. It compares the adjoint gradient with finite differences and runs the optimized pad at gaps for which it was not designed.

## Overview

- Solves the one-dimensional lubrication equation on 100 cells, each with its own gap.
- Computes the load and its 100 derivatives with two tridiagonal solves.
- Measures the error of one-sided differences against the step, with an exact solver and with a relative noise of $10^{-6}$ in the load.
- Starts from the best straight taper and optimizes with L-BFGS-B, gaps limited to between 1 and 4.
- Compares both pads at other minimum gaps.

## Mathematical Background

Lengths are divided by the pad length $L$, gaps by the smallest gap $h_0$, and pressures by $6\mu UL/h_0^2$. The pressure obeys

```math
(H^3P')' = H',
\qquad P(0) = P(1) = 0,
\qquad W = \int_0^1P\, dx
```

With a constant gap in each cell the flow $H - H^3P'$ is constant within the cell, and continuity at the $n - 1$ inner edges gives $\mathbf{A}\mathbf{P} = \mathbf{b}$ with a symmetric tridiagonal $\mathbf{A}$. The adjoint is $`\mathbf{A}\boldsymbol\lambda = \Delta x\,\mathbf{1}`$, and

```math
\frac{\partial W}{\partial H_i} = (\lambda_{i+1} - \lambda_i)\left(1 - 3H_i^2\,
\frac{P_{i+1} - P_i}{\Delta x}\right)
```

For a single step with the gap $r$ over the fraction $s$ of the length, $`W = \tfrac12(r - 1)/(r^3/s + 1/(1 - s))`$. It is largest for $r = 1 + \sqrt3/2 = 1.866$ and $`s = r^{3/2}/(1 + r^{3/2}) = 0.718`$, with $W = 0.03438$.

## Implementation

- `pressure(gap)`, `load(gap)` and `load_and_gradient(gap)` solve the flow and the adjoint problem.
- `best_taper()` and `rayleigh_load()` give the reference designs.
- `optimize(start)` runs `scipy.optimize.minimize` and keeps all iterates.
- `difference_errors(gap, cell, steps, noise)` tests finite differences, and `off_design(shape, gaps)` the other gaps.

## Usage

```bash
python main.py                          # show the figures
python main.py --no-show --output .     # save the figures as PNGs in the current directory
```

## Output

![Adjoint gradient and finite differences, and the error of differences against the step](adjoint_gradient.png)

With an exact solver the smallest error of the differences is about $10^{-6}$ at a step of $10^{-6}$. With a load known to $10^{-6}$ it is 1.2% at a step of 0.0056.

![Gap, pressure and load during the optimization](bearing_optimization.png)

The best taper has an entry gap of 2.188 and a load of 0.02670. The optimum has 72 open cells with a gap of 1.868 and a load of 0.03438. It takes 77 evaluations, or 154 linear solves; one-sided differences would need 7777.

![Load of both pads at other gaps, relative to the best load at that gap](bearing_off_design.png)

At half the design gap the step reaches 79% of the best possible load and the taper 67%. Below about 0.32 design gaps the taper is better.

## Related Notes

- [Optimization with CFD and Machine Learning](../../../notes/machine_learning/flow/optimization.md)
