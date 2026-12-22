# Transportation

An airplane and a car have the same problem: to keep moving, they must pay for every newton that holds them back. These notes find out what the newtons are, how a vehicle supplies them, how it stays under control, and how people design and build it. They use ordinary numbers for one light aircraft, one airliner and one family car, so that the results can be compared from note to note.

## Airplanes

The [airplane notes](./airplanes/README.md) follow the airplane from the wing section to the factory.

1. [How Airplanes Fly](./airplanes/how_airplanes_work.md) balances the four forces and finds the speeds for the longest flight, the greatest range and the best climb.
2. [Airfoil Design](./airplanes/airfoil_design.md) explains what camber, thickness and flaps do to the pressure on a wing section.
3. [Reading Airfoil Polars with Airfoil Tools](./airplanes/airfoil_tools_walkthrough.md) uses an online database to choose a section, and shows how much of its quality a real wing keeps.
4. [The Reynolds Number in Flight](./airplanes/reynolds_number.md) compares flyers from the fruit fly to the airliner and explains why small wings are poor wings.
5. [Airplane Stability and Control](./airplanes/airplane_stability.md) shows why the centre of gravity must lie ahead of the neutral point, and how an airplane oscillates.
6. [Static and Dynamic Stability of Oscillating Systems](./airplanes/pecking.md) shows how a pilot or a slow elevator can turn a stable airplane into an unstable one.
7. [Inertial Navigation Systems](./airplanes/inertial_navigation_systems.md) navigates by feeling alone and follows the errors that this collects.
8. [Aircraft Design and Manufacturing](./airplanes/manufacturing_and_design_process.md) finds the weight, wing and thrust of a new airplane and describes how it is tested and built.

## Cars

The [car notes](./cars/README.md) treat one car on the road and its development.

1. [How Cars Work](./cars/how_cars_work.md) starts from the forces that hold a car back and derives the energy, the gears, the brakes and the suspension.
2. [Car Design and Manufacturing](./cars/manufacturing_and_design_process.md) follows the contest for space, drag and crash length, and the body through the factory.

## Connection to CFD

Most industrial flow simulations are made for these two kinds of vehicle, but they ask for different things:

| Aspect | Airliner wing in cruise | Passenger car at motorway speed |
| --- | --- | --- |
| Reynolds number | a few times $10^7$, on the mean chord | about $10^7$, on the length |
| Mach number | 0.75–0.85, with shocks on the wing | about 0.1, incompressible |
| Flow | attached boundary layers and a thin wake; friction and induced drag dominate | separation at the rear; the wake dominates |
| Main difficulty | shocks meeting boundary layers, transition, buffet and maximum lift | the unsteady wake, turning wheels, moving ground, flow through the radiator |
| Wanted accuracy | a drag count, 0.0001 in $C_D$ | a few counts of 0.001 in $C_d$ |

[Drag](../../fluid_mechanics/viscous_flow/drag.md) explains the physics behind the table, and [Turbulence Modeling in CFD](../../numerical/cfd/turbulence_modeling.md) the models used. The [case study on automotive aerodynamics](../../machine_learning/automotive_aerodynamics/ml_process.md) follows a whole workflow, from thousands of car shapes and their simulations to a model that predicts the drag.

## Not Yet Covered

Ships, railways and spacecraft are planned but not written. They are tracked in the [roadmap](../../../ROADMAP.md).
