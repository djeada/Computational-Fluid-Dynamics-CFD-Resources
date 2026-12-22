# Car Design and Manufacturing

A car hits a concrete wall at 56 km/h. In less than a tenth of a second its 182 kJ have to go somewhere, and where they go was decided four years earlier, when somebody drew two hollow steel rails to the left and right of the engine and agreed with a stylist on the length of the bonnet.

This is typical of car development. A thousand properties are wanted at once, they compete for the same few centimetres, and the choices are made long before anyone can test them on a real car. This note looks at three of these contests, for space, for air and for the crash, with numbers. Then it follows the body through the factory.

## A Budget of Everything

A project starts from targets for the whole car: mass, energy consumption, crash ratings, noise, cost and date. No engineer can design "consumption", so the targets are divided, like a budget. If the car is to have a drag area $C_dA$ of 0.60 m², the front, the wheels, the underbody, the mirrors and the cooling air each get a share. The mass is divided among body, chassis, interior and drive. At fixed dates every team has to show, by simulation or test, where it stands.

It typically takes three to five years from the first targets to the first car sold. In the first year styling themes compete, and the main dimensions are settled. Then comes the detailed design, mostly in the computer. Prototypes are crashed, frozen, overheated and driven for thousands of kilometres. Meanwhile the press tools and robots for the factory are ordered, long before the last test. A late change is expensive because metal has already been cut for it.

## The Contest for Space

Before the shape comes the **package**, a plan of what has to fit inside. It starts from the people. The hip point of the driver, the eye, the head, and the angles of view fix the roof and the windscreen. Around the people come engine or motor, battery or tank, wheels with room to steer, luggage, and the empty space for the crash.

The package decides more about the drag than most stylists like to admit, because it sets the frontal area. Take an electric car with its battery under the floor. For the same headroom the roof goes up by perhaps 100 mm. With a width of 1.8 m that adds about 0.15 m² to 2.2 m², or 7%. The same battery gives the car a smooth, closed underside, there is no exhaust, and the radiator needs less air. If this lowers $C_d$ from 0.30 to 0.28, $C_dA$ stays at 0.66 m². The battery has paid for its own height.

## The Contest for Air

Styling and aerodynamics work on the same surface at the same time. The studio proposes shapes. Simulations of the flow follow within days, with turning wheels, a moving road and air passing through the radiator, on meshes of up to hundreds of millions of cells. Models, and later full-size cars, go into the wind tunnel. There a belt runs under the car at the speed of the wind. Without it a [boundary layer](../../../fluid_mechanics/viscous_flow/boundary_layers.md) would grow on the tunnel floor, right where the underbody is to be measured.

Progress is counted in thousandths of $C_d$, called **counts**. A better edge at the rear, a flap in front of a wheel or a shutter behind the grille brings from a few to some tens of them. For the car of [How Cars Work](how_cars_work.md), with $A = 2.2$ m², one count at 120 km/h is 1.5 N. Ten counts save 0.4 kWh per 100 km of the 16.6 at the wheels. No single measure is worth a discussion with the stylist, but thirty of them make the difference between two classes of car.

This is also what limits the methods. To choose between two mirrors that differ by two counts in 300, one needs a computation that is repeatable to better than one percent ([Verification and Validation](../../../numerical/cfd/verification_and_validation.md)). A newer way is to train a model on thousands of simulated shapes and to ask it in seconds. The [case study on automotive aerodynamics](../../../machine_learning/automotive_aerodynamics/ml_process.md) describes how, including how the [shapes are varied](../../../machine_learning/automotive_aerodynamics/deformation_parameters.md) and the [data produced](../../../machine_learning/automotive_aerodynamics/generating_cfd_datasets.md).

### Asking the Road

In the end the car itself is asked. It is driven to 120 km/h on a straight track, put in neutral and left to roll. Its speed obeys

```math
-m_{e} \frac{dU}{dt} = F_0 + F_2U^2,
\qquad F_2 = \tfrac12\rho\, C_dA
```

where $m_e = 1550$ kg includes the rotating wheels. (A real test adds a term $F_1U$.) This can be solved exactly. With $\tan\beta = U\sqrt{F_2/F_0}$ the angle $\beta$ decreases at the constant rate $\sqrt{F_0F_2}/m_e$. Fit the solution to the record, and out come rolling resistance and drag area, without any force having been measured.

![Coastdown records of the same car under five conditions, and the drag area fitted to each](../../../../scripts/algorithms/car_road_load_and_quarter_car/car_coastdown.png)

The figure shows five simulated coastdowns of one car, with a little noise added to the speed. In calm air on a level track the fit returns the true 0.660 m². Now look at the wind. A breeze of 2 m/s from the front, hardly enough to move leaves, gives 0.736, and from behind 0.585. The error is 11%, or 34 counts. A slope of 0.2% does not touch the drag area. It hides in the other coefficient instead: $F_0$ becomes 177 or 118 N instead of 147.

The cure is simple. Drive in both directions and take the mean. Here the two wind results average to 0.660 again. In a crosswind it is not so simple, and tests are allowed only in weak wind.

## The Contest in the Crash

Now the wall. The kinetic energy is $\frac12mv^2 = \frac12 \times 1500 \times 15.56^2 = 182$ kJ, and the structure has to absorb it over the length $s$ by which the front is crushed. The mean force is $182/s$, and the mean deceleration

$$
\bar a = \frac{v^2}{2s}
$$

which is $202$ m/s², or $21g$, for $s = 0.6$ m. Mass has dropped out. A small car and a large one that are crushed by the same length treat their passengers the same way.

But the mean is not enough. How the force is distributed over the length matters as much.

![Force against crush for a staged and a weak front structure, and the decelerations of car and occupant](../../../../scripts/algorithms/car_road_load_and_quarter_car/car_crash_pulse.png)

The two fronts in this simple model absorb the same energy, so the areas on the left are equal. The blue one is staged. First the bumper and the crash boxes fold, then the long rails, then the stiffer parts near the cabin. It stops after 0.61 m with a peak of $33g$. The red one is too soft. After 0.55 m, all that could be crushed easily, it has absorbed only 51 of the 182 kJ. The rest must be taken by the engine block and the cabin, in 14 cm, at almost $150g$. In a real car the footwell would be gone.

What does the passenger feel? Without a belt nothing at first, for the body keeps its speed while the car stops around it, and then the windscreen. A belt couples the body to the car early, so that it uses the crumple zone as well. The green curve is a restraint that lets the body move and never pulls harder than 18 kN, about $24g$ for 75 kg. It needs 0.45 m of room in the cabin. Airbags and belts with **pretensioners**, which take up the slack in the first milliseconds, are there to use this room well.

From the side there is no such length. Between door and hip lie perhaps 20 or 30 cm. So the side is not built to crush but to resist, and to pass the force on: through the pillar between the doors, the sill, the roof and beams in the floor. In the cabin itself much of the steel is of the strongest kind. The car thus consists of a hard cell with soft ends.

These structures are developed almost entirely by simulation, but the proof is a real crash. The speed used here is close to the 56.3 km/h of the American full-width test, in which the car hits a rigid wall. In another common test only 40% of the front meets a deformable barrier, at 64 km/h, and just one of the two rails has to do most of the work.

## Through the Factory

A body consists of several hundred pieces of sheet, mostly steel. In the **press shop** they are cut from coils and drawn into shape between dies, in several steps. Sheet metal springs back when the press opens, so the dies are made deliberately wrong, by an amount that a simulation has predicted. The strongest parts are pressed hot. At about 900 °C the steel is soft, and the cooled die quenches it to a strength of about 1500 MPa, two or three times that of ordinary body steel. Where thickness is needed at only one end of a part, blanks are welded together from sheets of different gauge before pressing.

In the **body shop** robots join the pieces with several thousand spot welds, each made by a current through two sheets squeezed together. Adhesive between them makes the body stiffer. Aluminium and steel cannot be welded to each other this way, so mixed bodies are riveted, screwed and glued. Some makers now cast large parts of the rear or front in one piece, which replaces dozens of stampings and their joints.

The **paint shop** first cleans the body and gives it a thin conversion layer on which paint will hold. Then the whole body is dipped in a bath and connected to a voltage, which draws paint particles into every hollow. This layer is what protects a car from rust. Sealant, colour and clear coat follow, with an oven after each main step. The ovens and the conditioned air make this the shop with the highest energy consumption.

In **final assembly** the doors come off again to make room for the workers. Cables, dashboard, glass and seats go in, and at the "marriage" the drive and the axles are lifted into the body from below. A new car then rolls onto a test stand, brakes and accelerates for the first time, is sprayed with water to find leaks, and leaves the line about a day after its sheets were pressed together.

## Related Scripts

- [Car Road Load and Quarter-Car Ride](../../../../scripts/algorithms/car_road_load_and_quarter_car/): simulates the coastdowns and their evaluation, and the two crashes.
- [Grid Convergence Index](../../../../scripts/algorithms/grid_convergence_index/): estimates how far a computed drag coefficient can be trusted.
- [Drag Coefficient Prediction](../../../../scripts/plots/drag_coefficient_prediction/): shows how a surrogate with an excellent correlation can still be wrong by ten counts.

## Exercises

**Exercise 1.** A coastdown gives $F_0 = 150$ N and $F_2 = 0.40$ N/(m/s)² for a car with $m_e = 1550$ kg. Find $C_dA$ and the time from 100 to 90 km/h.

<details>
<summary>Answer</summary>

$C_dA = 0.80/1.225 = 0.653$ m². With $\sqrt{F_2/F_0} = 0.05164$, $\beta$ falls from $\arctan1.434$ to $\arctan1.291$, by 0.0502 rad. The rate is $\sqrt{60}/1550 = 0.0050$ rad/s, so it takes 10.0 s. The deceleration is only 0.3 m/s². To know the drag to 1%, this small number must be known to 1%.

</details>

**Exercise 2.** A new shape lowers $C_d$ from 0.30 to 0.25 at $A = 2.2$ m². How much energy does this save at the wheels per 100 km at a steady 120 km/h? How much battery does it replace, if a car should go 400 km and the efficiency from battery to wheel is 0.88?

<details>
<summary>Answer</summary>

The drag falls from 449 to 374 N, and 75 N over 100 km are 2.1 kWh. For 400 km that is 8.3 kWh at the wheels and 9.5 kWh of battery, some 50 kg of it. Shape is cheaper than battery.

</details>

**Exercise 3.** A model of a 4.5 m car at 1:4 shall have the same Reynolds number as the car at 100 km/h. Which wind speed is needed, and what is wrong with it?

<details>
<summary>Answer</summary>

Four times 27.8 m/s, 111 m/s. The Mach number would be 0.33 instead of 0.08, and the air near the car begins to behave like a compressible gas. The fan power, proportional to the third power of the speed, becomes enormous. Models are therefore tested at lower Reynolds numbers, to compare shapes, and the final values come from full-size tunnels.

</details>

**Exercise 4.** A rear wing has $C_L = -0.30$ and adds $\Delta C_d = 0.03$, both referred to 2.0 m². What does it do at 200 km/h, and what at 50?

<details>
<summary>Answer</summary>

At 55.6 m/s the dynamic pressure is 1890 Pa. The downforce is 1134 N, as if 116 kg were sitting on the axle but without their inertia. The added drag is 113 N and costs 6.3 kW. At 50 km/h everything is sixteen times smaller, and 71 N of downforce are of no use to anyone. In town the wing is an ornament.

</details>

**Exercise 5.** The crash speed rises from 56 to 64 km/h. How much more energy is there? If the force is already at the limit the cabin can bear, how much longer must the crumple zone be?

<details>
<summary>Answer</summary>

$(64/56)^2 = 1.31$, so 31% more. With the same force the length grows in proportion, from 0.61 to 0.80 m. These 19 cm must come from the luggage, the engine or the bonnet, which brings us back to the package.

</details>

## References

- Hucho, W.-H. (ed.), *Aerodynamics of Road Vehicles*, 4th ed., SAE International, 1998.
- Barnard, R. H., *Road Vehicle Aerodynamic Design*, 3rd ed., MechAero Publishing, 2009.
- Katz, J., *Race Car Aerodynamics: Designing for Speed*, Bentley Publishers, 1995.
- Happian-Smith, J. (ed.), *An Introduction to Modern Vehicle Design*, Butterworth-Heinemann, 2002.
- Omar, M. A., *The Automotive Body Manufacturing Systems and Processes*, Wiley, 2011.
- Huang, M., *Vehicle Crash Mechanics*, CRC Press, 2002.
- Ferziger, J. H., Perić, M., and Street, R. L., *Computational Methods for Fluid Dynamics*, 4th ed., Springer, 2020.
