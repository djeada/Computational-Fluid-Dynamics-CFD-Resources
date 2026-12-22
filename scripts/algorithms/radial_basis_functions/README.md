# Radial Basis Functions

This script interpolates eight samples of the Forrester function $y(x) = (6x-2)^2 \sin(12x-4)$ with six radial basis function (RBF) kernels, written directly in numpy, and compares their errors. RBF interpolation needs no mesh, which is why it is used for scattered-data interpolation, mesh deformation and surrogate modelling in CFD, and the comparison shows how much the choice of kernel matters for the same data.

## Overview

- Samples the test function at eight equally spaced points on $[0, 1]$ (spacing $1/7$).
- Interpolates with four kernels without a polynomial tail (Gaussian, multiquadric and inverse multiquadric with shape parameter $\varepsilon = 5$, Wendland $C^2$ with support radius 0.4) and two kernels with a linear tail (thin-plate spline and cubic).
- Evaluates every interpolant at 1001 points and prints its RMS and maximum error.
- Compares a quadratic, a polynomial of degree 7 and a Gaussian RBF on the same samples.
- Interpolates and smooths 30 noisy samples and chooses the smoothing by the leave-one-out error.
- Measures the error for 1, 2, 4 and 8 inputs and 16 to 512 samples, averaged over five designs.

## Mathematical Background

### Interpolant

```math
s(x) = \sum_{j=1}^{N} w_j\,\varphi(|x - x_j|) + \sum_{k=0}^{m} c_k x^k
```

The interpolation conditions $s(x_i) = y_i$ and, when a tail of degree $m$ is present, the side conditions $\sum_j w_j x_j^k = 0$ for $k = 0, \dots, m$ give

```math
\begin{pmatrix} A & P \\ P^T & 0 \end{pmatrix}\begin{pmatrix} \mathbf{w} \\ \mathbf{c} \end{pmatrix} = \begin{pmatrix} \mathbf{y} \\ \mathbf{0} \end{pmatrix},
\qquad A_{ij} = \varphi(|x_i - x_j|),
\qquad P_{ik} = x_i^k
```

Without a tail the system is $A\mathbf{w} = \mathbf{y}$.

### Kernels

| Kernel | $\varphi(r)$ | Type | Tail used |
| --- | --- | --- | --- |
| Gaussian | $e^{-(\varepsilon r)^2}$ | positive definite | none |
| Multiquadric | $\sqrt{1 + (\varepsilon r)^2}$ | $-\varphi$ conditionally positive definite of order 1 | none (nonsingular by Micchelli's theorem) |
| Inverse multiquadric | $1/\sqrt{1 + (\varepsilon r)^2}$ | positive definite | none |
| Wendland $C^2$ | $(1 - r/\rho)_+^4 (4r/\rho + 1)$ | positive definite in up to 3 dimensions, compact support $\rho$ | none |
| Thin-plate spline | $r^2 \ln r$ | conditionally positive definite of order 2 | linear |
| Cubic | $r^3$ | conditionally positive definite of order 2 | linear |

## Implementation

- `test_function(x)` evaluates the Forrester function.
- `KERNELS` maps each name to the pair (function $\varphi(r)$, tail degree), with $-1$ meaning no tail. `thin_plate(r)` handles $\varphi(0) = 0$.
- `fit_rbf(x, y, phi, degree)` assembles and solves the (augmented) system with `numpy.linalg.solve`, and `evaluate_rbf(...)` evaluates $s(x)$.
- `interpolate_all(x, y, x_new)` runs every kernel, and `plot_interpolants(...)` draws the first figure.
- `compare_families`, `smooth_noisy_data` with `noisy_errors`, and `dimension_study` compute the other three studies. `leave_one_out(matrix, rhs)` implements Rippa's formula.
- `N_SAMPLES`, `N_PREDICT`, `EPSILON` and `WENDLAND_SUPPORT` set the experiment.

## Usage

```bash
python main.py                          # show the figures
python main.py --no-show --output .     # save the figures as PNGs in the current directory
```

## Output

![Six RBF interpolants of the Forrester function and their errors](radial_basis_functions.png)

| Kernel | RMS error | Max error |
| --- | --- | --- |
| Gaussian | 0.299 | 0.852 |
| Multiquadric | 0.634 | 2.145 |
| Inverse multiquadric | 0.444 | 1.185 |
| Wendland $C^2$ | 0.367 | 0.988 |
| Thin-plate spline + linear | 0.751 | 2.128 |
| Cubic + linear | 0.797 | 2.619 |

All six interpolants pass through the samples. Three of them are drawn on the left, and the bars on the right show that the errors of the six differ by a factor of almost three. The ranking depends on $\varepsilon$ and $\rho$; the [RBF Shape Parameter Trade-Off](../../plots/rbf_shape_parameter_tradeoff/) script shows how to choose $\varepsilon$.

![A quadratic, a polynomial of degree 7 and a Gaussian RBF fitted to the same samples](surrogate_families.png)

On the same eight samples a quadratic has an RMS error of 3.70, the polynomial of degree 7 through all samples 1.18, and the Gaussian RBF 0.30.

![Noisy samples interpolated and smoothed, and the leave-one-out error against the smoothing](rbf_noisy_data.png)

Thirty samples with artificial noise of standard deviation 1 are fitted with the Wendland kernel. The leave-one-out error is smallest at $\lambda = 0.056$. Against the noise-free function the smoothed fit has an error of 0.74 and the interpolant 0.96. The medians over 50 noise draws are 0.68 and 1.18.

![RMS error divided by the standard deviation of the function against the number of samples for 1, 2, 4 and 8 inputs](curse_of_dimensionality.png)

The test function is a sum of sine waves, one per input, fitted with the cubic kernel and a linear tail. With 512 random samples the relative error is $10^{-8}$ for one input, $7.7 \times 10^{-4}$ for two, 0.042 for four and 0.35 for eight.

## Related Notes

- [Radial Basis Functions](../../../notes/numerical/surrogates/radial_basis_functions.md)
- [Surrogate Models in CFD](../../../notes/numerical/surrogates/intro.md)
