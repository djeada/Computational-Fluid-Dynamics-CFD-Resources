# Composite Centroid

Computes the centroids of a T-section and of a plate with a hole and a notch from a table of parts, and checks them against the polygon formula for the exact boundary. It also finds the centroid of a curved shape from strips, and the slope at which a loaded bus tips.

## Overview

- T-section of a $120 \times 20$ mm flange on a $20 \times 80$ mm web: area, centroid and second moment of area by the parallel-axis theorem.
- Plate of $200 \times 120$ mm with a semicircular end, a hole and a notch: parts table with negative areas, compared with the centroid of the boundary polygon, whose arcs have 4000 segments.
- Area under a parabola: strips with the height of the curve at their middle, and the error against their number.
- Double-decker bus with illustrative dimensions: height of the centre of mass and tipping slope against the number of passengers.

## Mathematical Background

For parts with signed areas $A_i$ and centroids $(\bar{x}_i, \bar{y}_i)$:

```math
\bar{x} = \frac{\sum_i A_i\bar{x}_i}{\sum_i A_i}, \qquad \bar{y} = \frac{\sum_i A_i\bar{y}_i}{\sum_i A_i}, \qquad
I_x = \sum_i \left[I_{c,i} + A_i(\bar{y}_i - \bar{y})^2\right]
```

For a polygon with vertices $(x_k, y_k)$ listed counter-clockwise and $a_k = x_k y_{k+1} - x_{k+1}y_k$, Green's theorem gives

```math
A = \frac{1}{2}\sum_k a_k, \qquad
\bar{x} = \frac{1}{6A}\sum_k (x_k + x_{k+1})\,a_k, \qquad
\bar{y} = \frac{1}{6A}\sum_k (y_k + y_{k+1})\,a_k
```

The plate's centroid is the area-weighted combination of the outer polygon and the hole polygon, with the hole subtracted.

A rigid vehicle with the track $t$ and its centre of mass at the height $h$ tips on a side slope of $\tan^{-1}(t/(2h))$.

## Implementation

- `composite_centroid(parts)` returns $(A, \bar{x}, \bar{y})$ from rows whose first three entries are area and centroid; `second_moment(parts, y_bar)` applies the parallel-axis theorem.
- `t_section_parts()` and `plate_parts()` return the tables.
- `polygon_centroid(vertices)`, `plate_boundary()` and `plate_centroid_exact()` do the independent check.
- `spandrel_strips(n)` returns area and centroid from `n` strips.
- `bus_centre(lower, upper)` and `tipping_angle(height)` treat the bus.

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

![T-section and plate with the centroids of the parts and the whole](statics_composite_centroid.png)

![Strips under a parabola and the error of their centroid](strip_centroid.png)

![A bus on its tipping slope and that slope against the load](bus_tilt.png)

The T-section has $A = 4000$ mm², its centroid 70 mm above the bottom and $`I_x = 3\,333\,333`$ mm⁴. The plate has $`A = 26\,598.2`$ mm² and its centroid at $(127.364, 62.707)$ mm by both methods. Four strips give $(2.952, 0.867)$ m instead of $(3, 0.9)$ m. The bus tips at $41.2^\circ$ empty and at $33.4^\circ$ with 40 people upstairs.

## Related Notes

- [Center of Mass and Centroids](../../../notes/applied_mechanics/statics/center_of_mass.md)
