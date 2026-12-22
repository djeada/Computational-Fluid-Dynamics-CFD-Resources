# Finite Volume Method

The finite volume method keeps an account for every cell of a mesh: what flows in, minus what flows out, is what stays. These notes start with that balance in one dimension and end with the two kinds of flow solver built on it, one for incompressible and one for compressible flow.

1. [The Finite Volume Method](intro.md): the balance, convection and diffusion in a duct, and why conservation decides where a shock goes.
2. [Finite Volume Discretization on General Meshes](discretization.md): faces, gradients and corrections on cells of any shape, sources, time, and the matrix.
3. [Convection Schemes](convection_schemes.md): numerical diffusion, Godunov's barrier and limiters.
4. [Pressure–Velocity Coupling](pressure_velocity_coupling.md): the checkerboard, Rhie–Chow interpolation and the SIMPLE family.
5. [Riemann Solvers and Godunov Methods](riemann_solvers.md): the flux between two gases, exact and approximate, and second-order reconstruction.

Notes 4 and 5 are independent of each other. Both need 1 to 3.
