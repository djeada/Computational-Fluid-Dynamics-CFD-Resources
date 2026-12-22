# Governing Equations of Fluid Mechanics

How does a fluid move, and what does one have to know to predict it? This section derives the laws that every flow obeys: mass is conserved, momentum changes only through forces, energy is conserved, and each substance has its own relation between pressure, density and temperature. Everything else in these notes, and every CFD code, starts from here.

Read them in this order.

1. [Continuity Equation](./continuity.md) turns conservation of mass into an equation, first for a pipe and then at a point, and gives the divergence of the velocity a meaning you can picture.
2. [Navier–Stokes Equations](./navier_stokes.md) apply Newton's second law to a parcel of fluid, solve a handful of flows exactly, and introduce the Reynolds number.
3. [Energy Equation](./energy.md) follows heat and the work of friction, and shows when temperature affects the flow and when it can be computed afterwards.
4. [Equation of State](./equation_of_state.md) closes the system with the properties of the substance, from the ideal gas to carbon dioxide close to condensing.

For slow flow of a liquid the first two are enough: density is constant and the pressure adjusts itself to keep the flow divergence-free. For gas at more than about a third of the speed of sound, all four are coupled.

| Flow | Unknowns | Equations needed |
| --- | --- | --- |
| water in a pipe | velocity, pressure | continuity, momentum |
| the same with heat transfer | and temperature | and energy, solved afterwards |
| natural convection | the same | the same, solved together |
| gas at high speed | and density | all four |

All of the conservation laws have the same shape, which is why one numerical method can treat them all. If $\phi$ is the amount of something per unit mass, carried by the flow, spread by diffusion with coefficient $\Gamma$ and produced at the rate $S$,

$$
\frac{\partial(\rho\phi)}{\partial t} +
\nabla\cdot(\rho\mathbf{v}\phi) = \nabla\cdot(\Gamma\nabla\phi) + S
$$

With $\phi = 1$ this is continuity, with $\phi = u$ the $x$ momentum, with the pressure gradient counted in $S$, and with $\phi$ the enthalpy it is the energy equation. The [finite volume notes](../../numerical/fvm/intro.md) take it from there.

Next: [inviscid flow](../inviscid_flow/README.md) leaves friction out, [viscous flow](../viscous_flow/README.md) and [internal flow](../internal_flow/README.md) keep it, and [compressible flow](../compressible_flow/README.md) lets the density change.
