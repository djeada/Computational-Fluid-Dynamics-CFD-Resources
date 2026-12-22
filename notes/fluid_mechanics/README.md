# Fluid Mechanics

Why does honey pour slowly, a wing lift, a pipe need a pump, and a jet boom? These notes answer such questions from a small number of laws: mass, momentum and energy are conserved, and a fluid resists being sheared. Each note starts from a physical question, derives what is needed step by step, puts realistic numbers in, and shows the result in figures computed by the scripts of this repository. The numbers are checked by tests.

You need calculus, vectors and basic mechanics. Partial derivatives appear early, differential equations from the governing equations onward.

## The Notes

### Ideas and Properties

1. [Introduction](./intro.md): what makes a fluid a fluid, and why it can be treated as continuous although it consists of molecules.
2. [Viscosity](./fluid_properties/viscosity.md): friction between layers, where it comes from, and how fast it spreads motion.
3. [Pressure, Density and Compressibility](./fluid_properties/pressure_and_compressibility.md): what pressure is, and when a density change may be ignored.
4. [Surface Tension](./fluid_properties/surface_tension.md): drops, bubbles and water climbing in thin tubes.
5. [Hydrostatics](./fluid_statics/hydrostatics.md): fluids at rest, forces on walls, floating and stability.
6. [Dimensional Analysis](./dimensions.md): how a few dimensionless numbers replace many experiments.

### Motion and Its Laws

7. [Flow Kinematics](./flow_kinematics/flow_kinematics.md): describing motion by strain, rotation and the lines that show it.
8. [Eulerian and Lagrangian Descriptions](./flow_kinematics/eulerian_lagrangian_flows.md): watching a place or following a particle.
9. [Continuity](./governing_equations/continuity.md): conservation of mass.
10. [Navier–Stokes Equations](./governing_equations/navier_stokes.md): conservation of momentum, with flows that can be solved exactly.
11. [Energy Equation](./governing_equations/energy.md): how work and heat change the temperature.
12. [Equation of State](./governing_equations/equation_of_state.md): the link between pressure, density and temperature.

### Classical Flows

13. [Bernoulli's Equation](./inviscid_flow/bernoulli.md): energy along a streamline, and the limits of its use.
14. [Potential Flow](./inviscid_flow/potential_flow.md): flow without friction, from a source to a lifting airfoil.
15. [Boundary Layers](./viscous_flow/boundary_layers.md): the thin layer in which friction matters after all, and why it separates.
16. [Drag](./viscous_flow/drag.md): friction, pressure and the shape of bodies.
17. [Pipe Flow](./internal_flow/pipes.md): pressure losses, and the power needed to overcome them.

### Fast Flow

18. [Thermodynamics of Compressible Flow](./compressible_flow/thermodynamics.md): stagnation properties and entropy.
19. [Speed of Sound and Mach Number](./compressible_flow/speed_of_sound.md): how news travels through a gas.
20. [Isentropic Flow](./compressible_flow/isentropic_flow.md): nozzles, choking and supersonic speed.
21. [Shock Waves](./compressible_flow/shock_waves.md): sudden compression, and expansion around corners.
22. [Rayleigh and Fanno Flow](./compressible_flow/rayleigh_fanno.md): gas in a duct with heating or friction.

### Turbulence

23. [Reynolds Decomposition](./turbulence/reynolds_decomposition.md): separating the mean from the fluctuations.
24. [Turbulence Statistics](./turbulence/statistics.md): measuring something that never repeats.
25. [Energy Cascade](./turbulence/energy_cascade.md): from large eddies to heat, and why computing all of them is so expensive.
26. [RANS Equations](./turbulence/rans_equations.md): the averaged equations and the flow near a wall.
27. [Turbulence Modeling](./turbulence/modeling.md): what replaces the eddies that are not computed.

### Fluids and Structures

28. [Fluid–Structure Interaction](./specialized_topics/fluid_structure_interaction.md): added mass, vortex-induced vibration and flutter.

## Where to Start

New to the subject: read 1 to 6 in order, then 9, 13 and 17. These need the least mathematics and already explain a great deal.

Preparing for CFD: read 7 to 12 for the equations a solver works on, 15 for what the mesh must resolve near a wall, and 23, 26 and 27 for turbulence. Then go on to the [numerical notes](../numerical/).

Interested in aerodynamics: 13 to 16, then 18 to 21.

For forces on structures in engineering practice, see [Fluid Loading](../applied_mechanics/fluid_loading/). Topics planned but not yet written are in the [roadmap](../../ROADMAP.md).
