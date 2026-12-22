# CFD Fundamentals

How does a flow become a set of numbers, and when can the numbers be trusted? These notes follow a calculation from the first decision to the final check. They apply to every method; the methods themselves are described in the folders [`fdm/`](../fdm/README.md), [`fvm/`](../fvm/README.md) and [`fem/`](../fem/README.md), and all numerical notes are listed in [Numerical Methods for CFD](../README.md).

A first reading in the given order works well. If a calculation refuses to run, go straight to 6 to 9. If it runs and you doubt the result, go to 10 and 11.

## The Problem

1. [Why CFD](./intro.md) computes the flow through a square duct on a grid you can work out by hand, shows what a numerical solution is, and estimates why the turbulence of a car cannot simply be computed.
2. [The Strategy of CFD](./cfd_process.md) carries one problem through all steps, from the question to the grid study, and shows how a careless stopping criterion spoils it.
3. [Governing Equations for CFD](./governing_equations.md) puts the equations into the form a solver works with, shows a shock that moves at the wrong speed when conservation is lost, and explains how the type of an equation dictates the method.
4. [Boundary Conditions](./boundary_conditions.md) counts how many values may be prescribed where, and lets sound waves bounce off a badly chosen outlet.

## The Solution

5. [Time Integration](./time_integration.md) compares time-stepping schemes by the orbits and decays they get right or wrong, and explains stiffness.
6. [Numerical Stability](./numerical_stability.md) finds out why round-off can grow into an explosion, and derives the limits on the time step.
7. [Dealing with Nonlinearity](./dealing_with_nonlinearity.md) solves the same quadratic equation slowly and safely with Picard and fast and dangerously with Newton, then does it for a flow.
8. [Direct and Iterative Solvers](./direct_and_iterative_solvers.md) explains why elimination runs out of memory, why simple relaxation runs out of time, and how multigrid avoids both.

## The Trust

9. [Iterative Convergence](./iterative_convergence.md) relates the residual on the screen to the error in the answer, and reads the shapes of residual curves.
10. [Verification and Validation](./verification_and_validation.md) separates mistakes in the code, errors of the grid and errors of the model, which can cancel each other and look perfect.
11. [Turbulence Modeling in CFD](./turbulence_modeling.md) turns the choice of a model into numbers: first-cell height, number of layers, inlet values and the price of computing eddies.
