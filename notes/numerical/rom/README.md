# Reduced-Order Modeling

How can a flow model with millions of unknowns be replaced by one with ten or fifty, and when can the small model be trusted? These notes answer for models that keep the governing equations and project them onto a few patterns, and for one that is fitted to data alone. The patterns usually come from [proper orthogonal decomposition](../pod/README.md); learned alternatives are in the [machine-learning notes](../../machine_learning/README.md).

Start with the first note. It contains the ideas and the main limitation, the slow compression of moving fronts. Then choose a path. Notes 2 to 4 belong together and lead to models with guaranteed error bounds for steady linear problems. Notes 5 and 6 deal with unsteady flow and can be read directly after the first.

1. [Reduced-Order Modeling](rom.md) explains projection on a three-unknown example, how the cost becomes independent of the mesh, and which problems can be compressed at all.
2. [Parametrized Variational Problems](parameterized_variational_problems.md) describes families of solutions through two constants that measure how sensitive they are, for a layered wall and for advection with weak diffusion.
3. [Truth Discretization](discretization_techniques.md) treats the finite element solution behind the reduced model and shows how its mesh error survives the reduction.
4. [Reduced Basis Approximation](reduced_basis_approximation.md) bounds the error of each answer without knowing the true one and uses the bound to choose the basis.
5. [POD-Galerkin Projection](pod_galerkin_projection.md) turns the Navier–Stokes equations into a few ordinary differential equations and traces their failures to missing dissipation, missing patterns or a frozen mean flow.
6. [Dynamic Mode Decomposition as a Reduced-Order Model](dmd.md) fits a linear rule to snapshots, reads off growth rates and frequencies, and shows how noise and sampling distort them.
