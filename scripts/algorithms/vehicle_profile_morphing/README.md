# Vehicle Profile Morphing

This script morphs the side profile of a car by free-form deformation, checks six design parameters for redundancy, carries a surrounding mesh along with radial basis functions, and thins out the profile. The profile is invented and has no wheels.

## Overview

- Smooths 16 corner points into a closed profile and embeds it in a lattice of $7 \times 4$ control points.
- Compares the normal displacements of six parameters by their cosines and singular values.
- Builds a triangular mesh of 691 points and 1192 cells around the profile and raises the roof control points by up to 1 m, moving either the surface points only or the whole mesh.
- Keeps 12 to 200 points on the profile, evenly spaced or denser where it is curved.

## Mathematical Background

Free-form deformation adds $`\Delta\mathbf{x} = \sum_{i,j}B_i(s)B_j(t)\,\Delta\mathbf{P}_{ij}`$ with Bernstein polynomials $B_i(s) = \binom{l}{i}s^i(1 - s)^{l-i}$.

The mesh follows a thin-plate spline interpolant that equals the given displacement on the profile and zero on the outer boundary. The quality of a triangle with signed area $A$ and sides $s_k$ is $`4\sqrt3A/\sum s_k^2`$: 1 for an equilateral triangle, negative for an inverted one.

A chord $s$ across an arc of radius $R$ deviates from it by $s^2/(8R)$, so equal deviations need a point density proportional to the square root of the curvature.

## Implementation

- `profile`, `morph` and `control_shifts` make the shapes; `PARAMETERS` lists the control points of each parameter.
- `parameter_directions` returns the scaled normal displacements.
- `build_mesh`, `move_mesh` and `quality` handle the mesh, using `scipy.spatial.Delaunay` and `scipy.interpolate.RBFInterpolator`.
- `thin_out` and `deviation` choose points and measure the deviation.

## Usage

```bash
python main.py                          # show the figures
python main.py --no-show --output .     # save the figures as PNGs in the current directory
```

## Output

![Morphed profile, cosines between the parameters and singular values](profile_parameters.png)

Lowering two control points by 0.25 m lowers the profile by at most 0.12 m. Roof height and rear roof drop have the cosine $-0.87$. The singular values run from 1.54 to 0.26.

![Mesh with and without mesh motion, quality of the worst cell, and deviation of the thinned profile](mesh_under_morphing.png)

With the roof points raised by 0.3 m the surface rises by 0.20 m. If only the surface moves, 33 cells are inverted; if the mesh is carried along, none. With 50 points the largest deviation is 22 mm for even spacing and 3.4 mm for spacing by curvature.

## Related Notes

- [Deformation Parameters and Shape Morphing](../../../notes/machine_learning/automotive_aerodynamics/deformation_parameters.md)
- [Building and Validating a Mesh Dataset](../../../notes/machine_learning/automotive_aerodynamics/dataset_of_meshes.md)
- [Machine Learning on CAD Geometry](../../../notes/machine_learning/geometry/ml_on_cad.md)
