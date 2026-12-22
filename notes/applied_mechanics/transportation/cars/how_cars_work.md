# How Cars Work

Take a car up to 120 km/h on a level motorway, put it in neutral and let it roll. It slows down, at first by about 1.4 km/h every second, later ever more gently, and it takes two and a half minutes to fall to 20 km/h. Nobody touched the brakes. Something was holding the car back all the time, and while the engine was running, it was working against that something.

If we know this force, we know the power a car needs, the fuel or battery it empties and how fast it can go. The rest of the car follows from two more questions: how an engine can supply the force, and how four patches of rubber, each the size of a hand, can pass it on to the road. All numbers below belong to one ordinary car of 1500 kg.

## What Holds a Car Back

Four things ask for force at the wheels:

```math
F = mg\, C_{rr} + \tfrac12\rho\, C_dA\, U^2 + mg\sin\theta + ma
```

The first is **rolling resistance**. A loaded tyre is flattened where it touches the road, and as it turns, every piece of rubber is bent and released. Not all the work comes back. The coefficient $C_{rr}$ is about 0.007 to 0.012 for modern tyres on asphalt, and we take 0.010. The second is the drag of the air at the speed $U$, with the frontal area $A = 2.2$ m² and $C_d = 0.30$. The third is the slope and the fourth the acceleration. (Rolling resistance on a slope should be multiplied by $\cos\theta$, but on any normal road that is 0.99 or more.)

![Rolling and air resistance against speed, the power at the wheels during a synthetic trip, and the energy needed per 100 km](../../../../scripts/algorithms/car_road_load_and_quarter_car/car_road_load.png)

Rolling costs 147 N at any speed. The air costs 78 N at 50 km/h and 449 N at 120. The two are equal at

```math
U_c = \sqrt{\frac{2mg\,C_{rr}}{\rho\,C_dA}} = 19.1\ \text{m/s} = 69\ \text{km/h}
```

Below this speed a car is mostly a weight on rubber wheels, above it mostly a body in a wind tunnel. In town, low mass and good tyres save energy. On the motorway it is the shape.

A force has a direct translation into energy: 1 N along 100 km is $10^5$ J, or 0.028 kWh. At a steady 120 km/h the car needs 596 N, hence 16.6 kWh per 100 km at the wheels, and a power of $596 \times 33.3 = 19.9$ kW. At 50 km/h it is 6.3 kWh and only 3.1 kW. Compare this with the 100 kW of an ordinary engine. Most of it is there for hills and overtaking. A slope of 5% adds 735 N, more than everything else at 120.

In town a car gives its kinetic energy to the brakes again and again. The middle panel shows a synthetic trip with eight stops. Over this trip the wheels need 14.8 kWh per 100 km, and 2.3 of them end as heat in the brakes. If an electric car recovers 60% of that, 13.4 remain.

## The Engine

A petrol engine turns the crankshaft twice for each working stroke. The piston draws in air and fuel, compresses them, is driven down by the burning gas, and pushes the exhaust out. (How piston and crank move is the subject of [Mechanisms and Linkages](../../mechanical_systems/mechanisms.md).)

Why compress first? In the ideal version of this cycle, named after Otto, the gas is heated at constant volume and then expands by the compression ratio $r$. It leaves with less heat the further it has expanded, and a short calculation gives the efficiency

$$
\eta = 1 - r^{1-\gamma}
$$

With $\gamma = 1.4$ for air and $r = 10$ this is 60%. Real engines give 30 to 40% at their best. The gas loses heat to the walls, burns in finite time, and the engine has friction. A higher $r$ would help, but then the mixture ignites by itself and the engine knocks. The limit is about 10 to 13 for petrol. A diesel compresses pure air, can go to 15 to 20, and is more efficient.

Torque and size are linked by the **mean effective pressure** $p$, the constant pressure that would do the same work. In two turns, an angle of $4\pi$, it does the work $pV_d$ on the displaced volume $V_d$, so $T = pV_d/4\pi$. With 1.2 MPa, a good value without a turbocharger, two litres give 191 N m. To get more, use a larger engine, or force more air into it.

## Why There Are Gears

An engine pushes only while it turns, from perhaps 1000 to 6500 revolutions per minute. The wheels turn 860 times a minute at 100 km/h. A gear with the ratio $i$ between them multiplies the torque and divides the speed:

```math
F = \frac{T\,i\,\eta}{r_w},
\qquad U = \frac{\omega r_w}{i}
```

with the wheel radius $r_w = 0.31$ m and the efficiency $\eta$ of the driveline. The product $FU$ does not contain $i$. A gearbox makes no power. It trades speed for force.

![Force at the wheels in five gears and from an electric motor, with the road load and the grip of the tyres](../../../../scripts/algorithms/car_road_load_and_quarter_car/car_tractive_force.png)

The left panel shows the force in five gears for a synthetic engine with 190 N m and 104 kW. (Its shape is invented, but typical for two litres.) The dotted curve is what the car could do if the engine always gave its full power. Each gear touches it at one point. More gears follow it more closely.

First gear pulls with up to 8.1 kN. The front tyres on a dry road can pass on only 6.2 kN, so a heavy foot makes them spin. In fifth gear at 100 km/h there are 1.8 kN left, which is why one shifts down to overtake. The top speed is where the last gear crosses the road load, 214 km/h. In this car the maximum of power lies just there, as the designer intended.

An electric motor gives its full torque from standstill, up to the speed at which the battery voltage is used up. From then on its power is constant. That is the ideal curve, without any gears. The motor on the right, with almost the same power, reaches 100 km/h in 8.5 s, against 9.4 s with the engine and instantaneous shifts. It is also more efficient, by a wide margin: a motor with its electronics converts around 90% of the energy or more, and an engine in everyday traffic 20 to 30%. The battery spoils the picture. It stores 0.15 to 0.25 kWh per kilogram, petrol 12.

## Four Patches of Rubber

Whatever engine and brakes can do, the tyres have to pass on. When a car brakes, a tyre does not roll quite as fast as the car moves. The **slip** is the missing part of the speed, zero for free rolling and one for a locked wheel.

![Deceleration at which the first axle locks against the brake balance, tyre friction against slip, and a wheel with and without anti-lock control on a wet road](../../../../scripts/algorithms/car_road_load_and_quarter_car/car_braking.png)

The middle panel shows how grip depends on slip. (The curves follow Pacejka's "magic formula" with illustrative coefficients.) At first the rubber stretches, and the force grows in proportion. It peaks at about 10 to 20% slip on dry and wet roads. Beyond that the tyre begins to slide, and the force *falls*.

That falling part is a trap. Suppose the driver brakes a little harder than the peak allows. The wheel slows, its slip grows, the road holds it less, and it slows even more. On the right you see the red wheel stop dead after 0.4 s, while the car slides on. It needs 62 m from 100 km/h on the wet road of this model. The blue wheel has an **anti-lock system**: the pressure is released when the slip grows beyond 18% and applied again below 8%. It stops the car in 55 m. More important is what the figure does not show. A locked tyre has no force left for the sideways direction. The friction of a tyre is one budget for both, and the car with locked front wheels goes straight on, wherever the wheels point. With ABS it can still steer.

On dry road with a friction coefficient $\mu = 0.9$ and a reaction time of one second the whole stopping distance from 100 km/h is

$$
s = U t_r + \frac{U^2}{2\mu g} = 27.8 + 43.7 = 71.5\ \text{m}
$$

More than a third of it goes by before the brakes are touched. The brakes turn 579 kJ into heat, enough to bring a litre and a half of cold water to the boil.

### Front and Rear

Braking pushes the nose of the car down. The braking force acts at the road, the inertia at the height $h$ of the centre of gravity, and this pair of forces must be balanced by a shift of load from the rear to the front. With the wheelbase $L$ and the centre of gravity a distance $b$ in front of the rear axle, moments about the rear contact patch give the front load at the deceleration $a$

$$
F_{f} = mg \frac bL + ma \frac hL
$$

For $L = 2.7$ m, $b = 1.5$ m and $h = 0.55$ m the front axle carries 56% of the weight at rest and 74% at $a = 0.9g$. So the front brakes should do 74% of the work. But on snow, where only $0.3g$ is possible, the right share would be 62%.

The left panel shows what happens with a fixed share. Choose 60%, and the rear wheels lock first on a dry road, at $0.69g$. This is dangerous. The rear axle then has no side force, and the car turns around. If the front locks first, it merely goes straight. So brakes are set toward the front, to the safe side of the peak, and electronics fine-tune the rest.

## Riding on Springs

The road is not flat, and the wheels have to follow it while the body should not. The simplest model that shows the conflict is a **quarter car**: a body mass $m_s = 400$ kg on a spring $k_s = 22$ kN/m and a damper $c_s$, resting on a wheel of mass $m_u = 40$ kg, which rests on the tyre, a stiff spring $k_t = 200$ kN/m:

```math
m_s\ddot z_s = -k_s(z_s - z_u) - c_s(\dot z_s - \dot z_u)
```

```math
m_u\ddot z_u = k_s(z_s - z_u) + c_s(\dot z_s - \dot z_u) - k_t(z_u - z_r)
```

where $z_s$, $z_u$ and $z_r$ are the heights of body, wheel and road. There are two natural frequencies, so far apart that each can be found by itself. The body swings on both springs in series, at about $`\frac{1}{2\pi}\sqrt{19\,820/400} = 1.12`$ Hz. The wheel bounces between both, at about $`\frac{1}{2\pi}\sqrt{222\,000/40} = 11.9`$ Hz.

![Body acceleration and tyre deflection of a quarter car against the frequency of the road, for two dampers](../../../../scripts/algorithms/car_road_load_and_quarter_car/car_quarter_car.png)

Both frequencies stand out as peaks. The left panel tells how much of the road the passenger feels, the right how much the load on the tyre varies, and with it the grip. Compare the two dampers, given by $\zeta = c_s/(2\sqrt{k_sm_s})$. The strong one flattens the peaks. But between them, at 3 Hz, it passes on twice as much of the road as the weak one, because a stiff damper ties the body to the wheel.

A real road contains all frequencies. The next figure uses the standard spectrum of a good road (ISO 8608, class B) at 80 km/h and adds everything up.

![Body acceleration against tyre-load variation for all damper settings and two springs](../../../../scripts/algorithms/car_road_load_and_quarter_car/car_ride_tradeoff.png)

Follow the blue curve from the right. More damping at first improves both comfort and grip. The most comfortable setting is $\zeta = 0.17$, with 0.60 m/s². The best grip comes at $\zeta = 0.42$, but the ride is then 19% rougher. Between the two lies the honest range of compromise, and it is where family cars and sports cars take different places. Beyond it more damping makes everything worse. The stiffer spring is less comfortable throughout. Its merits, less roll and less sinking under load, do not appear in this model.

## The Air Around a Car

A car is a blunt body. Its Reynolds number is about $10^7$, friction makes up only a small part of its drag, and most comes from the low pressure in the wake behind it ([Understanding Drag](../../../fluid_mechanics/viscous_flow/drag.md)). What counts on the road is the product $C_dA$, the **drag area**. Typical ranges, not data of particular models, are

| Vehicle | $C_d$ | $A$ (m²) | $C_dA$ (m²) |
| --- | --- | --- | --- |
| very streamlined saloon | 0.22–0.26 | 2.2–2.3 | 0.50–0.60 |
| hatchback or saloon | 0.28–0.33 | 2.1–2.3 | 0.60–0.75 |
| SUV | 0.32–0.40 | 2.6–2.9 | 0.85–1.15 |
| van or pickup | 0.38–0.45 | 3.0–3.5 | 1.15–1.55 |

The coefficient alone deceives. A tall car with a good $C_d$ of 0.32 and 2.8 m² has more drag than an ordinary one with 0.36 and 2.2 m². Besides the wake, the wheels, the rough underbody, the mirrors and the air that is led through the radiator all take their share.

Many cars also have some lift, which takes load off the tyres at high speed. If it acts at the rear, the car becomes nervous. Spoilers and diffusers reduce it, and racing cars turn it around: at speed, the downforce presses them onto the road, which gives grip without mass. How shapes are developed and measured is told in [Car Design and Manufacturing](manufacturing_and_design_process.md), and the prediction of drag for many shapes at once is the subject of a [case study](../../../machine_learning/automotive_aerodynamics/ml_process.md) in the machine-learning section.

## Related Scripts

- [Car Road Load and Quarter-Car Ride](../../../../scripts/algorithms/car_road_load_and_quarter_car/): computes the forces, the gears, the braking, the ride and every figure of this note.

## Exercises

**Exercise 1.** An engine gives 200 N m. First gear has the ratio 3.5, the final drive 4.1, and the driveline an efficiency of 0.90. The wheel radius is 0.31 m, the car has 1400 kg and front drive, with 60% of the weight on the front axle. Find the force and the acceleration. Can the tyres do it, with $\mu = 0.9$?

<details>
<summary>Answer</summary>

$F = 200 \times 3.5 \times 4.1 \times 0.90/0.31 = 8330$ N, or 5.95 m/s². The front tyres can carry at most $0.9 \times 0.6 \times 1400 \times 9.81 = 7420$ N, and less in fact, because the acceleration shifts load to the rear. The wheels spin.

</details>

**Exercise 2.** The driver presses the pedal with 300 N, and the pedal is a 4:1 lever. The master cylinder has a diameter of 20 mm and each brake piston 50 mm. Find the pressure and the force of one piston, without a booster.

<details>
<summary>Answer</summary>

1200 N act on $3.14\times10^{-4}$ m², which gives 3.8 MPa. One piston presses with $3.82\times10^6 \times 1.96\times10^{-3} = 7.5$ kN. The foot has been multiplied by 25, and has to move 25 times as far as the pads.

</details>

**Exercise 3.** The car becomes electric, with a battery of 60 kWh and an efficiency of 0.88 from battery to wheel. It needs 6.3, 11.1 and 16.6 kWh per 100 km at 50, 90 and 120 km/h. Find the ranges. What does 10% less drag area bring at 120?

<details>
<summary>Answer</summary>

There are 52.8 kWh for the wheels, so 840, 475 and 319 km. At 120 km/h the air takes 75% of the road load. A tenth less saves 7.5% and adds 26 km. Heating and accessories shorten all these figures, most of all the one at low speed, because they run for longer.

</details>

**Exercise 4.** On which slope would the car hold 90 km/h with 40 kW at the wheels?

<details>
<summary>Answer</summary>

At 25 m/s, 40 kW give 1600 N. Rolling and air take 400 N, so 1200 N are left: $`\sin\theta = 1200/14\,715 = 0.0816`$, a slope of 8.2%.

</details>

**Exercise 5.** On loose gravel a locked wheel can stop a car in a shorter distance than ABS. Why? Would you want to switch ABS off?

<details>
<summary>Answer</summary>

A locked wheel digs in and pushes a wedge of gravel ahead of it, which resists more than the rolling tyre. The curve of force against slip then has no falling part, and the largest force is at 100% slip. Still, the locked wheels do not steer. Keeping control is usually worth more than the last metres.

</details>

## References

- Gillespie, T. D., *Fundamentals of Vehicle Dynamics*, Society of Automotive Engineers, 1992.
- Heywood, J. B., *Internal Combustion Engine Fundamentals*, 2nd ed., McGraw-Hill, 2018.
- Wong, J. Y., *Theory of Ground Vehicles*, 4th ed., Wiley, 2008.
- Pacejka, H. B., *Tire and Vehicle Dynamics*, 3rd ed., Butterworth-Heinemann, 2012.
- Ehsani, M., Gao, Y., Longo, S., and Ebrahimi, K., *Modern Electric, Hybrid Electric, and Fuel Cell Vehicles*, 3rd ed., CRC Press, 2018.
- Hucho, W.-H. (ed.), *Aerodynamics of Road Vehicles*, 4th ed., SAE International, 1998.
- Stone, R., and Ball, J. K., *Automotive Engineering Fundamentals*, SAE International, 2004.
