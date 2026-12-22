# Fluid Loading on Structures

How hard do wind and water push on a structure, how does it move under the push, and when does its motion change the push? These notes answer in the language of the structural engineer: loads to be calculated, checks to be made, and programs to be coupled. The physics behind them is in [Fluid Mechanics](../../fluid_mechanics/README.md), above all in the notes on [hydrostatics](../../fluid_mechanics/fluid_statics/hydrostatics.md), [drag](../../fluid_mechanics/viscous_flow/drag.md) and [fluid–structure interaction](../../fluid_mechanics/specialized_topics/fluid_structure_interaction.md). The answers of the structure rest on [Mechanical Vibrations](../dynamics/vibrations.md).

1. [Fluid Loading on Structures](./intro.md) adds up the forces on an offshore wind turbine, compares their frequencies with its own, and shows how to decide how much interaction a calculation must contain.
2. [Pressure Forces on Structures](./pressure_forces.md) finds the force on flat and curved gates and its line of action, and sums the pressure and friction of a CFD solution into drag, lift and moment.
3. [Wind Loading on Structures](./wind_loading.md) follows a storm from the terrain to a tower: mean wind, gusts, pressure on walls and roofs, sway and comfort.
4. [Wave Loading on Offshore Structures](./wave_loading.md) computes the motion under a wave, the force on a pile with Morison's equation, its limits, and the largest wave of a storm.
5. [Flow-Induced Vibrations](./flow_induced_vibrations.md) checks a steel chimney from its critical wind speeds to its fatigue life, and explains galloping, which has no upper speed limit.
6. [Hydroelastic Applications](./hydroelastic_applications.md) shows what water does to the vibration of ships, pipes, rods in narrow gaps and half-filled tanks.
7. [Fluid–Structure Interaction: Coupling Methods](./fluid_structure_interaction.md) couples a flow solver to a structural solver, explains why the simplest way explodes in water, and how loads and motion cross a boundary between two meshes.

The first note is meant to be read first. Notes 2 to 4 can be read in any order; note 5 builds on the third, and note 7 on the sixth.
