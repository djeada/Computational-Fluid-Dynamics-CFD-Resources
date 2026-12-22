# Coordinate Rotation of a Force Vector

Splits a towing force into components, builds a cable force from two points, and transforms the components of a force between rotated frames. The examples show that the components depend on the frame while the force does not, and that the order of two rotations in space matters.

## Overview

- Resolves a 500 N pull at $20^\circ$ to a canal into 469.8 N forward and 171.0 N sideways.
- Turns two points and a tension into a force vector, with its direction angles.
- Expresses $(300, 400)$ N in a frame rotated by $30^\circ$, and in all frames through a full turn.
- Turns a book by $90^\circ$ about two fixed axes, in both orders.

## Mathematical Background

If the axes $x'y'$ are the axes $xy$ rotated counterclockwise by $\theta$, the new unit vectors are $`\hat{\mathbf{e}}_{x'} = (\cos\theta, \sin\theta)`$ and $`\hat{\mathbf{e}}_{y'} = (-\sin\theta, \cos\theta)`$. A component in the new frame is the projection of the vector on a new unit vector, $F_{x'} = \mathbf{F}\cdot\hat{\mathbf{e}}_{x'}$, so

```math
\begin{bmatrix} F_{x'} \\ F_{y'} \end{bmatrix} =
\begin{bmatrix} \cos\theta & \sin\theta \\ -\sin\theta & \cos\theta \end{bmatrix}
\begin{bmatrix} F_x \\ F_y \end{bmatrix}
```

The matrix is orthogonal ($QQ^{\mathsf{T}} = I$, $\det Q = 1$), so lengths and dot products are the same in both frames, the inverse transformation is $Q^{\mathsf{T}}$, and two successive rotations by $\alpha$ and $\beta$ equal one rotation by $\alpha + \beta$. In 3D the entries of $Q$ are the direction cosines of the new axes in the old frame.

A force of magnitude $T$ from $A$ towards $B$ is $`T\,\mathbf{r}_{AB}/|\mathbf{r}_{AB}|`$, and the cosines of its angles with the axes are the components of the unit vector.

## Implementation

- `rotation_matrix`, `rotation_matrix_x` and `rotation_matrix_z` return $Q$ for a frame turned by an angle in degrees; `transform(vector, theta_deg)` applies the plane one.
- `force_along(start, end, magnitude)` returns the force along a line through two points and rejects coincident points.
- `direction_angles(vector)` returns the angles with the three axes in degrees.
- `book_corners` and the transposed matrices (which turn the body instead of the frame) draw the rotation order.

## Usage

```bash
python main.py                          # print the results and show the figures
python main.py --no-show --output .     # save the figures in the current directory
```

| Flag | Meaning |
| --- | --- |
| `--no-show` | Do not open a plot window |
| `--output DIR` | Create `DIR` and save the figures as PNGs |

## Output

![A barge on a tow rope and the two components of the pull](barge_tow.png)

![A cable from a mast to the ground with its components](cable_vector.png)

![Force components in two rotated frames](fundamentals_coordinate_rotation.png)

![A book turned about two axes in both orders](rotation_order.png)

The cable force is $(256.1, 384.1, -192.1)$ N at $59.2^\circ$, $39.8^\circ$ and $112.6^\circ$ to the axes. In the frame turned by $30^\circ$ the plane force becomes $(459.81, 196.41)$ N, still 500 N long.

## Related Notes

- [Vector Analysis in Mechanics](../../../notes/applied_mechanics/fundamentals/vector_analysis.md)
