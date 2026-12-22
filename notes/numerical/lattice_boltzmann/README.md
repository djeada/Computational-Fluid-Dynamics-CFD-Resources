# Lattice Boltzmann Method

Nine numbers per node, mixed and passed to the neighbours, behave like a viscous fluid. These notes explain why, starting from the molecules of a gas, and end with a working program and an honest account of its errors.

1. [Introduction to the Lattice Boltzmann Method](intro.md): what the method does, which equations it solves, and when it is a good choice.
2. [From Newton to Navier–Stokes](from_newton_to_nse.md): how the motion of molecules is reduced to a distribution function, and that to density, velocity and pressure.
3. [The Boltzmann Equation](boltzmann_equation.md): why collisions lead to a bell curve, and how a sheared gas gets its viscosity.
4. [From Boltzmann to Lattice Boltzmann](from_boltzmann_to_lattice_boltzmann.md): where the nine velocities, their weights and the number $c_s^2 = 1/3$ come from.
5. [The Lattice Boltzmann Algorithm](lattice_boltzmann_algorithm.md): steps by hand, walls, inlets, forces, and collision rules that survive small viscosity.
6. [The Lattice Boltzmann Method in Practice](practical_lbm.md): unit conversion, choice of parameters, a complete cavity program tested against a benchmark, and cost.

To write or run a program, read 1, 5 and 6. Notes 2 to 4 contain the theory and build on each other.
