# Inviscid Flow Theory

What does a flow look like if friction is left out? For air and water that is a very good description everywhere except in thin layers at walls and in the wakes behind bodies. It gives the pressure on a wing, the lift, and the reading of a flow meter with little more than algebra.

Leaving friction out of the [Navier–Stokes equations](../governing_equations/navier_stokes.md) gives the Euler equations,

$$
\frac{\partial\mathbf{v}}{\partial t} +
(\mathbf{v}\cdot\nabla)\mathbf{v} = -\frac{1}{\rho}\nabla p + \mathbf{g}
$$

and the fluid may now slide along walls. The two notes integrate them, one along a streamline, the other over the whole flow.

1. [Bernoulli's Equation](./bernoulli.md) relates speed to pressure along a streamline and uses it for Pitot tubes, Venturi meters, tanks and siphons. It also says exactly when it may not be used.
2. [Potential Flow Theory](./potential_flow.md) builds the flow around cylinders and airfoils out of simple pieces, and finds the lift from the circulation.

The theory predicts no drag at all, and it cannot say where a flow separates. Both answers come from [boundary layers](../viscous_flow/boundary_layers.md), which are the natural next step. The computer version of the second note is the panel method in [airplane aerodynamics](../../../scripts/algorithms/airplane_thin_airfoil_and_polar/).
