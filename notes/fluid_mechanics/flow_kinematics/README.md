# Flow Kinematics

Kinematics describes how a fluid moves without asking which forces make it do so. The questions are geometrical: where does a parcel go, how quickly does it speed up, how is it stretched and turned on the way? The answers are needed before any law of motion can be written down, because Newton's law speaks of the acceleration of a parcel, while instruments and computer codes usually report the velocity at fixed points.

Read the two notes in this order:

1. [Eulerian and Lagrangian Descriptions](eulerian_lagrangian_flows.md): watching a fixed point or following a parcel, and the material derivative that translates between the two.
2. [Flow Kinematics](flow_kinematics.md): streamlines, pathlines and streaklines, and how a small piece of fluid is stretched, sheared and rotated, which leads to the strain rate and the vorticity.

The [continuity](../governing_equations/continuity.md) and [Navier–Stokes](../governing_equations/navier_stokes.md) equations build directly on both. The simulation of [steady and unsteady pathlines around a cylinder](../../../scripts/simulations/steady_and_unsteady_pathlines_with_vortex_shedding/) shows the same ideas in motion.
