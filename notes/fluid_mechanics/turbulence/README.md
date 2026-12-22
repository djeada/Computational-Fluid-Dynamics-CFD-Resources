# Turbulence Theory

Most flows around us are turbulent: the air behind a car, the water in a main, the plume above a chimney. Their velocity fluctuates in space and time over a wide range of scales, and no two runs of the same experiment agree in detail. The Navier–Stokes equations still hold, but solving them for every eddy is usually out of reach. These notes explain what can be predicted instead, and at what price.

They answer four questions. How do we separate the repeatable part of the flow from the unrepeatable part? What do the fluctuations do to the mean flow? How is energy passed from large eddies to small ones and finally to heat? And how do engineering models replace the eddies they do not compute?

## Reading Order

1. [Reynolds Decomposition](./reynolds_decomposition.md) splits the velocity into a mean and a fluctuation and shows why products of fluctuations act like a stress.
2. [Turbulence Statistics](./statistics.md) measures how large the fluctuations are, how long and how far they stay correlated, and how long a record must be before its average can be trusted.
3. [Energy Cascade](./energy_cascade.md) follows the energy from the largest eddies to the Kolmogorov scale and derives the cost of simulating all of them.
4. [RANS Equations](./rans_equations.md) averages the momentum equation, meets the closure problem, and works out the mean flow near a wall, including the log law and $y^+$.
5. [Turbulence Modeling](./modeling.md) presents the common closures, tests four of them against a direct simulation, and explains LES, hybrid methods and the choice between them.

The first note is needed for all the others. A reader who mainly wants to set up a RANS calculation can go from there to notes 4 and 5.

## Before and After

The starting point is the [Navier–Stokes equations](../governing_equations/navier_stokes.md). Laminar layers and the onset of turbulence on a plate are treated in [Boundary Layers](../viscous_flow/boundary_layers.md), and friction in turbulent pipes in [Pipe Flow](../internal_flow/pipes.md). For the use of turbulence models inside a CFD workflow, continue with [Turbulence Modeling in CFD](../../numerical/cfd/turbulence_modeling.md).
