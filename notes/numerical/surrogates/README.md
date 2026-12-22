# Surrogate Models

A few dozen simulations are affordable, and thousands of answers are needed. A surrogate is a cheap function fitted to the few, and these notes are about building one that deserves trust.

1. [Surrogate Models in CFD](intro.md): the kinds of surrogate, how to find their error without knowing the truth, and why many inputs are a curse.
2. [One-Stage Sampling Plans](one_stage_sampling.md): where to put the runs when nothing is known yet.
3. [Radial Basis Function Interpolation](radial_basis_functions.md): a sum of bumps through the data, how wide to make them, and what to do about noise.
4. [Kriging](kriging.md): a prediction that comes with its own error estimate, and when that estimate is wrong.
5. [Hierarchical Kriging and Variable-Fidelity Modelling](hierarchical_kriging.md): many cheap runs for the shape, a few expensive ones for the level.
6. [Adaptive Sampling](adaptive_sampling.md): letting the model choose the next run.

Start with 1. Notes 2 and 3 can be read in either order. Notes 5 and 6 both need 4.
