# Fourier Neural Operator Layer in 1D

This script learns the solution operator $G: f \mapsto u$ of the periodic problem $-\nu u'' + u = f$ from 200 random forcing–solution pairs with a single spectral convolution, the linear part of a Fourier neural operator (FNO) layer, fitted by least squares. The learned weights match the exact Fourier multiplier, and the error is the same on all grids from 128 to 2048 points. A complete nonlinear operator, with gradients written out by hand, then learns Burgers' equation and is compared with a coarse solver.

## Overview

- Draws 200 random real forcings with Fourier modes $k \le 31$ and spectrum $|f_k| \propto (1 + (k/8)^2)^{-1}$, samples them on a 64-point grid, and computes the exact solutions.
- Adds Gaussian noise with standard deviation $`10^{-3}\,\mathrm{std}(u)`$ to the training solutions.
- Fits one complex weight $R_k$ per retained mode $0 \le k \le K$ by linear least squares, for $`K \in \{4, 8, 16, 31\}`$.
- Draws one unseen forcing with modes up to $k = 48$, above the Nyquist mode of the training grid, and evaluates the learned layer on grids of 128 to 2048 points without retraining.
- Prints the maximum relative error of the learned weights and the zero-shot relative $L^2$ error on each grid, and draws three panels.
- Trains a Fourier neural operator (3 layers, 12 channels, 16 waves, 15 180 real weights) on 400 solutions $u(0) \mapsto u(0.3)$ of Burgers' equation with $\nu = 0.01$.
- Tests it on 100 new initial states, on three grids, and with amplitudes from 0.25 to 3 times those of the training, against the best linear layer and the solver on the same 64 points.
- Computes how many fixed functions are needed to represent fronts of three widths at random positions.

## Mathematical Background

### Solution Operator

On the periodic unit interval, write $f(x) = \sum_k \hat f_k e^{2\pi i k x}$. Since the second derivative of $e^{2\pi i k x}$ is $-(2\pi k)^2 e^{2\pi i k x}$, the solution of $-\nu u'' + u = f$ is

```math
\hat u_k = m(k)\, \hat f_k,
\qquad m(k) = \frac{1}{1 + \nu (2\pi k)^2}
```

The operator is linear and translation invariant, so it is a convolution, diagonal in Fourier space, with symbol $m(k)$.

### Spectral Convolution Layer

An FNO layer maps a function $v$ to $\sigma\left(W v + \mathcal{F}^{-1}[R \cdot \mathcal{F} v]\right)$, where $\mathcal{F}$ is the discrete Fourier transform, $R_k$ are learned complex weights for the lowest $K$ modes and are zero above them, $W$ is a pointwise linear map and $\sigma$ is a nonlinearity. With one channel, no $W$ and no $\sigma$ the layer is

$$
(\mathcal{K}_R f)(x) = \sum_{|k| \le K} R_k \hat f_k e^{2\pi i k x}
$$

and the exact operator truncated to $K$ modes is the case $R_k = m(k)$.

### Least-Squares Fit

Given pairs $`\{(f_i, u_i)\}_{i=1}^{n}`$ with Fourier coefficients $`\hat f_{ik}`$ and $\hat u_{ik}$, the loss $\sum_i \sum_{k \le K} |\hat u_{ik} - R_k \hat f_{ik}|^2$ decouples over modes, and each weight has the closed form

```math
R_k = \frac{\sum_i \overline{\hat f_{ik}}\, \hat u_{ik}}{\sum_i |\hat f_{ik}|^2}
```

In a full FNO the layer is followed by a nonlinearity and stacked, so the weights are found by gradient descent instead; the linear case isolates the spectral part.

### Discretization Invariance

The weights $R_k$ are attached to wavenumbers, not to grid points. Evaluating the layer on a grid of $N > 2K$ points uses the same $R_k$, and for a forcing defined as a function (not as a vector on one grid) the prediction is the same function on every grid fine enough to represent the forcing.

### Nonlinear Operator

For Burgers' equation $u_t + uu_x = \nu u_{xx}$ the input is multiplied by a vector $P$ to give the channels $\mathbf{v}$, each layer computes

```math
\mathbf{v} \leftarrow \tanh\left(\mathcal{F}^{-1}\left[R_k\, \mathcal{F}\mathbf{v}\right] + W\mathbf{v} + \mathbf{b}\right)
```

and a vector $Q$ combines the channels into the output. The gradient with respect to $R_k$ needs a factor 2 for all modes $0 < k < n/2$, because each stands for a pair of conjugate modes.

### Fixed Functions

If the outputs are combinations of $p$ fixed functions, the smallest mean squared error is the sum of the squared singular values beyond the $p$-th, divided by their total.

## Implementation

- `exact_multiplier(k)` returns $m(k)$ with `NU = 0.01`.
- `random_coefficients(rng, n_samples, k_max)` draws the complex Fourier coefficients of real random forcings.
- `synthesize(coef, n)` samples the corresponding function on $n$ points with an inverse real FFT, and refuses grids that would alias mode `k_max`.
- `solve_exact(coef)` multiplies the coefficients by $m(k)$.
- `fit_spectral_weights(f, u, n_modes)` computes $R_k$ in closed form; `spectral_convolution(weights, f)` applies the layer on any grid.
- `make_training_set(rng)` builds the noisy training pairs; `zero_shot_errors(weights, test_coef)` returns the relative $L^2$ error on every grid in `EVAL_GRIDS`.
- `solve_burgers` is a pseudo-spectral solver with the two-thirds rule and fourth-order Runge–Kutta steps; `burgers_initial` and `burgers_pairs` make the data.
- `init_fno`, `fno_forward`, `fno_gradient` and `train_fno` are the nonlinear operator, its gradient and its training with Adam; `burgers_study` runs the tests.
- `basis_errors(ranks)` gets the best possible error with $p$ fixed functions from singular values.
- [`tests/test_neural_operator_pinn_ml.py`](../../../tests/test_neural_operator_pinn_ml.py) checks that a noise-free fit recovers $m(k)$ to $10^{-10}$, that the noisy fit matches the first 17 modes to 1 %, and that the zero-shot error is below $10^{-2}$ and identical on every grid. [`tests/test_neural_operators_note.py`](../../../tests/test_neural_operators_note.py) compares `fno_gradient` with central differences for every weight.

## Usage

```bash
python main.py                          # show the figure
python main.py --no-show --output .     # save the figure as a PNG in the current directory
```

## Output

![Learned multiplier, a prediction on a finer grid, and errors on several grids](fourier_neural_operator_1d.png)

| $K$ | max relative weight error | relative $L^2$ error (all grids) |
| --- | --- | --- |
| 4 | $9.6 \times 10^{-5}$ | $8.5 \times 10^{-2}$ |
| 8 | $9.5 \times 10^{-4}$ | $1.8 \times 10^{-2}$ |
| 16 | $6.7 \times 10^{-3}$ | $1.5 \times 10^{-3}$ |
| 31 | $9.6 \times 10^{-2}$ | $3.4 \times 10^{-4}$ |

The error depends on the number of retained modes and not on the grid. The weights of the high modes are learned poorly, since little of these modes survives in $u$, and for the same reason this matters little.

`fno_burgers.png` shows the nonlinear operator. On new cases its mean relative error is 0.032, on 64, 128 and 256 points alike. The linear layer has 0.53. For waves three times stronger than in training the error of the operator grows to 0.29, while the solver on 64 points stays below 0.02.

![A steep case and the errors against the amplitude of the initial state](fno_burgers.png)

`fno_fixed_basis.png` shows the limit of any method that adds up fixed functions. An error of 1 % takes 4 functions for a front of width 0.2, 12 for 0.05 and 35 for 0.0125.

![Best error with a given number of fixed functions for three front widths](fno_fixed_basis.png)

## Related Notes

- [Neural Operators](../../../notes/machine_learning/neural_networks/neural_operators.md)
