# Checkerboard Pressure on a Collocated Grid

This script shows why a collocated finite-volume grid with linearly interpolated face pressures cannot see a checkerboard pressure field: the cell pressure gradient and the pressure equation built from it both vanish for $p_i = (-1)^i$. It applies the interpolated gradient, the wide-stencil Laplacian that results from it, and the compact Laplacian obtained with Rhie–Chow interpolation to a checkerboard, and compares the eigenvalue spectra of the two Laplacians on periodic 1D and 2D grids. The extra zero eigenvalues of the wide Laplacian are the spurious pressure modes that the momentum equations cannot control.

## Overview

- Builds the operators as dense matrices on periodic grids: 16 cells in 1D and 12 × 12 cells in 2D on a unit domain.
- Applies the interpolated gradient, the wide Laplacian and the compact Laplacian to the 1D checkerboard $p_i = (-1)^i$.
- Computes the eigenvalues of both 1D Laplacians from the discrete Fourier transform of their first row (they are circulant matrices) and compares them with the analytical Fourier symbols.
- Builds the 2D Laplacians as Kronecker sums, computes their eigenvalues with `numpy.linalg.eigvalsh` and counts the zero eigenvalues.
- Prints the norms and the zero-eigenvalue counts.
- Solves creeping flow in a lid-driven cavity on $16 \times 16$ and $32 \times 32$ collocated cells, once with interpolated and once with Rhie–Chow face velocities, and prints the return velocity and the size of the pressure zigzag.

## Mathematical Background

### Interpolated Gradient

With pressures stored at cell centres and face values interpolated linearly, $p_{i+1/2} = \tfrac12(p_i + p_{i+1})$, the pressure force on cell $i$ per unit volume is

```math
\left(\frac{\partial p}{\partial x}\right)_i \approx \frac{p_{i+1/2} - p_{i-1/2}}{\Delta x} = \frac{p_{i+1} - p_{i-1}}{2\Delta x}
```

It skips the cell's own value, so it is zero for the checkerboard $p_i = (-1)^i$, and in 2D for $p_{ij} = (-1)^{i+j}$: the momentum equations feel no force from it.

### Wide and Compact Laplacians

The pressure equation of an incompressible solver comes from the divergence of the velocity correction, which is proportional to the pressure gradient. If the face velocities are interpolated linearly from cell velocities that carry the cell gradient above, the discrete divergence of the gradient is the wide Laplacian

```math
(L_w\, p)_i = \frac{p_{i+2} - 2p_i + p_{i-2}}{4\Delta x^2}
```

which couples only every second cell. Rhie–Chow interpolation instead uses the pressure difference across each face, which gives the compact Laplacian

```math
(L_c\, p)_i = \frac{p_{i+1} - 2p_i + p_{i-1}}{\Delta x^2}
```

### Fourier Symbols

For the Fourier mode $p_j = e^{\mathrm{i}\theta j}$ with $\theta = k\Delta x$,

```math
\lambda_w(\theta) = -\frac{\sin^2\theta}{\Delta x^2},
\qquad
\lambda_c(\theta) = -\frac{4\sin^2(\theta/2)}{\Delta x^2}
```

Both vanish for the constant mode $\theta = 0$, which reflects the fact that pressure is defined only up to a constant in incompressible flow. The wide Laplacian also vanishes at $\theta = \pi$, the checkerboard. On a periodic 2D grid it has four zero eigenvalues, for the modes $(0, 0)$, $(\pi, 0)$, $(0, \pi)$ and $(\pi, \pi)$, while the compact Laplacian has only the constant mode. Both symbols agree to second order for small $\theta$, so the compact operator is an equally accurate Laplacian for smooth fields.

### Cavity Flow

The Stokes equations $\nabla p = \mu\nabla^2\mathbf{u}$, $\nabla\cdot\mathbf{u} = 0$ with $\mu = 1$ and lid speed $1$ are linear and are solved as one sparse system for $u$, $v$ and $p$. Pressures at the walls equal those of the wall cells. The face velocity is

```math
u_f = \overline{u}_f - \beta\,\overline{\left(\frac{h^2}{a_P}\right)}_f\left[\frac{p_N - p_P}{h} - \overline{(\nabla p)}_f\right]
```

with $\beta = 0$ (interpolated) or $\beta = 1$ (Rhie–Chow). The zigzag is measured by the RMS of $(p_{i-1} - 2p_i + p_{i+1})/4$ along a row, which for a checkerboard is its amplitude.

## Implementation

- `periodic_shift(n, k)` returns the cyclic shift matrix; `central_gradient`, `wide_laplacian` (the square of the central gradient) and `compact_laplacian` are built from it.
- `laplacian_2d` forms $L \otimes I + I \otimes L$, and `checkerboard(n, dims)` returns $(-1)^i$ or $(-1)^{i+j}$.
- `symbol_wide` and `symbol_compact` are the analytical eigenvalues, `circulant_eigenvalues` takes the FFT of a circulant matrix's first row, and `count_zero_eigenvalues` counts eigenvalues with $|\lambda|\Delta x^2 < 10^{-9}$.
- `solve_cavity(n, rhie_chow)` returns $u$, $v$ and $p$ of the cavity, and `roughness(p)` the size of the zigzag.
- `plot_checkerboard` and `plot_cavity` draw the figures; `N_1D`, `N_2D` and `LENGTH` set the grids.

The tests in `tests/test_compressible_pv_numerics.py` check that the checkerboard lies in the null space of the gradient and the wide Laplacian, that the compact Laplacian returns $-4p/\Delta x^2$, the zero-eigenvalue counts, and that the FFT eigenvalues match both the symbols and `eigvalsh`.

## Usage

```bash
python main.py                      # show the figures
python main.py --no-show --output . # save both figures
```

## Output

![Operators applied to a checkerboard and their eigenvalues](checkerboard_pressure.png)

On the left, the wide Laplacian (red) of the checkerboard is zero in every cell, while the compact one (blue) returns $-4p_i/\Delta x^2$. On the right, the curves are the Fourier symbols and the dots the computed eigenvalues. The compact symbol rises to $4/\Delta x^2$ at $\theta = \pi$. The wide one rises to $1/\Delta x^2$ at $\pi/2$ and falls back to zero. In 2D the script counts four zero eigenvalues for the wide Laplacian and one for the compact.

![Pressure in a lid-driven cavity](checkerboard_cavity.png)

With interpolated face velocities the pressure is striped. The zigzag is 0.422 on 16 cells per side and 0.420 on 32, so refinement does not remove it. With Rhie–Chow interpolation it is 0.039 and 0.010. The largest return velocity on the centre line, -0.1992 against -0.2005 on the coarse grid, hardly shows the difference.

## Related Notes

- [Pressure–Velocity Coupling](../../../notes/numerical/fvm/pressure_velocity_coupling.md)
- [Finite Volume Discretization](../../../notes/numerical/fvm/discretization.md)
