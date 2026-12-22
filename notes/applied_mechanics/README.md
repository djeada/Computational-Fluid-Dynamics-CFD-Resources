# Applied Mechanics

What holds a crane up, why does a chimney sway in a light wind, when does a shaft break after a million turns, and how does an airplane fly level with nobody touching the controls? These notes begin with the forces on a plank and end with complete vehicles. Each starts from a physical question, derives what is needed, puts realistic numbers in, and shows the result in figures computed by the scripts of this repository. The numbers are checked by tests.

You need calculus, and linear algebra up to eigenvalues. Differential equations appear with dynamics. The notes on fluid loading and vehicles also assume some [fluid mechanics](../fluid_mechanics/README.md).

## The Parts

Each part has a guide that says what its notes contain and in which order to read them.

| Part | The question it answers |
| --- | --- |
| [Fundamentals](./fundamentals/README.md) | Which forces act on a body, and how do they add up? |
| [Statics](./statics/README.md) | What keeps a structure at rest, and what does each member carry? |
| [Strength of Materials](./strength_materials/README.md) | Will it hold, and how much will it give? |
| [Dynamics](./dynamics/README.md) | How do bodies move, turn, collide and vibrate? |
| [Fluid Loading on Structures](./fluid_loading/README.md) | How hard do wind and water push, and what if the structure moves? |
| [Control Systems](./control_systems/README.md) | How does a machine correct itself, and why can that go wrong? |
| [Mechanical Systems](./mechanical_systems/README.md) | How do linkages, gears, bearings, pumps and cylinders do their work? |
| [Transportation](./transportation/README.md) | How do airplanes and cars work, and how are they designed? |

## Where to Begin

Read *Fundamentals* and *Statics* first. After that there are three ways to go:

- **Structures:** *Strength of Materials*, then [vibrations](./dynamics/vibrations.md), then *Fluid Loading*.
- **Machines:** *Dynamics*, then *Control Systems* and *Mechanical Systems* in either order.
- **Vehicles:** *Dynamics*, then *Transportation*, with [drag](../fluid_mechanics/viscous_flow/drag.md) and [boundary layers](../fluid_mechanics/viscous_flow/boundary_layers.md) from fluid mechanics.

## From a Flow Solution to a Structure

A flow solver returns pressure and friction on every face of a wall. If that is why you are here, this is the shortest way through:

1. [Pressure Forces on Structures](./fluid_loading/pressure_forces.md) adds the faces up to forces and moments.
2. [Shear Force and Bending Moment Diagrams](./strength_materials/shear_moment.md) and [Combined Loading](./strength_materials/combined_loading.md) turn these into stresses.
3. [Flow-Induced Vibrations](./fluid_loading/flow_induced_vibrations.md) and [Fatigue](./strength_materials/fatigue.md) ask what happens when the load repeats.
4. [Coupling Methods](./fluid_loading/fluid_structure_interaction.md) is needed when the motion of the structure changes the flow.

Topics that are planned but not written yet are listed in the [roadmap](../../ROADMAP.md#applied-mechanics-notesapplied_mechanics).
