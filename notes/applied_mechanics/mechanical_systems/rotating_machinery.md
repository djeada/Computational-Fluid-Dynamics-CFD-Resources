# Rotating Machinery

Start a washing machine with a wet towel lying on one side of the drum. As the drum speeds up, the machine begins to shake, worse and worse, until it walks across the floor. And then, a little faster still, it calms down. At full speed it runs almost quietly, with the towel exactly where it was.

Every rotor has such a speed. A turbine passes through it each time it is started, and a designer has to know where it lies and how rough the passage will be. The first half of this note follows a rotor through it and shows how to take the towel out, so to speak, by balancing. The second half asks what the rotor is there for: its blades press energy into a flow, or take it out, and what comes of it depends on the pipe as much as on the pump.

## One Disk on a Shaft

A disk of mass $m$ sits in the middle of an elastic shaft that holds it with the stiffness $k$. However carefully it was made, its centre of mass lies a small distance $e$ beside the shaft. When it turns at $\Omega$, that offset goes round, and the disk bends the shaft. With $z = x + iy$ the position of the shaft at the disk and $c$ some damping, Newton's law reads

```math
m\ddot{z} + c\dot{z} + kz = m\, e\, \Omega^2 e^{i\Omega t}
```

This is the shaken oscillator of [Vibrations](../dynamics/vibrations.md), except that the shaft does not swing to and fro. It runs around in a circle, bent, like a skipping rope. With $s = \Omega/\omega_n$, $\omega_n = \sqrt{k/m}$ and the damping ratio $\zeta$, the radius of the circle is

$$
\frac{|z|}{e} = \frac{s^2}{\sqrt{(1 - s^2)^2 + (2\zeta s)^2}}
$$

![Whirl radius and phase of the disk against its speed for four damping ratios](../../../scripts/algorithms/rotor_jeffcott_campbell/rotor_jeffcott_campbell.png)

Read the left panel from left to right. At low speed the shaft hardly bends. At the **critical speed**, $\Omega = \omega_n$, the radius grows to $e/(2\zeta)$, ten times the offset for $\zeta = 0.05$. Beyond it the curves fall, and all of them end at 1, not at zero.

The reason is in the right panel, the angle by which the bend lags behind the heavy side.

![Position of the shaft and the mass centre below, at and above the critical speed](../../../scripts/algorithms/rotor_jeffcott_campbell/heavy_spot.png)

The cross marks where the shaft would be if it were straight. The blue line is the bend, the red one the offset of the mass centre. Slowly turning, the heavy side hangs outwards, as one would expect. At the critical speed it is a quarter of a turn ahead, pulling the shaft along its circle and feeding it energy. Far above, it is on the inside. The disk now turns about its own centre of mass, which lies nearly at rest, and the shaft follows it around at the distance $e$. This is why the washing machine calms down.

In a test the quarter turn is the best mark of the critical speed. It is exact for every damping, while the peak is a little late.

### A Worked Example

A steel shaft of 25 mm diameter rests on two bearings 0.6 m apart and carries a 15 kg disk in the middle. The stiffness of such a [beam](../strength_materials/beam_bending.md) is $48EI/L^3$. With $I = \pi d^4/64 = 1.917 \times 10^{-8}$ m⁴,

```math
k = \frac{48 \times 200 \times 10^9 \times 1.917 \times 10^{-8}}{0.6^3} = 8.52 \times 10^5\ \text{N/m}, \qquad \omega_n = \sqrt{\frac{k}{15}} = 238\ \text{rad/s}
```

or 2276 rpm. A check: at rest the shaft sags by $mg/k = 0.173$ mm, and $\sqrt{g/0.000173}$ gives the same 238 rad/s.

Let the mass centre be off by 20 µm and the damping ratio 0.02. At 3000 rpm, $s = 1.32$ and the radius is $2.35 \times 20 = 47$ µm. That is acceptable. But on the way there the rotor must pass 2276 rpm, where the formula says $20/0.04 = 500$ µm.

![Whirl radius during a slow and a fast run-up through the critical speed](../../../scripts/algorithms/rotor_jeffcott_campbell/run_up.png)

It says so for a speed that is *held*. A large whirl needs time to build up. If the rotor climbs to twice its critical speed within 400 vibrations (about ten seconds), it reaches 21 offsets, or 420 µm. In one second it gets no further than 12, or 240 µm, and rings for a while afterwards. So one passes the critical speed briskly, and never lingers. (A motor too weak for its rotor may get stuck there, because the whirl eats up its power.)

As a rule, a stiff rotor runs below some 70% of its first critical speed. A flexible one runs between two critical speeds, and 15 to 20% away from either. These are common design values, not laws.

### Several Disks

A real shaft has mass of its own and carries several disks. Two old estimates enclose the first critical speed. Dunkerley's adds the inverse squares of the speeds that each part would have alone and comes out too low:

$$
\frac{1}{\omega^2} \approx \frac{1}{\omega_1^2} + \frac{1}{\omega_2^2} + \dots
$$

Rayleigh's compares the energy of the bent shaft with that of the motion, using the sag $\delta_i$ of each mass $m_i$ at rest, and comes out too high:

$$
\omega^2 \approx \frac{g\sum m_i\delta_i}{\sum m_i\delta_i^2}
$$

Soft bearings lower the critical speed, often by a lot. For the final design one uses finite elements with measured bearing data.

## A Disk That Resists Tilting

Hold a spinning bicycle wheel by its axle and try to tilt it. It pushes back at right angles. A disk at the free end of a shaft tilts whenever the shaft bends, so it does the same, and the faster it spins the stiffer the shaft seems.

A steel disk of 300 mm diameter and 30 mm thickness sits at the end of a 20 mm shaft, 100 mm outside its bearing. At rest it would vibrate at 53 Hz.

![Whirl frequencies of an overhung disk against its speed, with the once-per-turn line](../../../scripts/algorithms/rotor_jeffcott_campbell/campbell_diagram.png)

This is a **Campbell diagram**. When the shaft spins, each frequency splits in two. In the solid curves the bend runs round with the spin, and the disk stiffens it. In the dashed ones it runs against it, and the effect is reversed. The black line is once per turn, the rhythm of an unbalance. Critical speeds are where it crosses a curve.

The red dot is at 8101 rpm. Someone who had taken the frequency at rest would have expected $53 \times 60 = 3186$ rpm, and been wrong by a factor of 2.5. The upper solid curve is never crossed at all: this disk is thin, and it stiffens faster than the line climbs. An unbalance turns with the shaft and cannot drive a whirl that runs backwards, so the gray circles are harmless, as long as the bearings are equally stiff in all directions.

Some whirls need no unbalance. In a lightly loaded [oil-film bearing](./bearings.md) the oil runs round at about half the speed of the shaft and tries to take the shaft with it. When the shaft turns at more than twice its first critical speed, that half speed can hit the natural frequency, and the whirl feeds itself. Balancing does not help against this **oil whip**. Bearings made of tilting pads do.

## Balancing

A thin wheel is balanced by one mass opposite its heavy side. A long rotor can be balanced on a knife edge and still shake, if it is heavy at the top at one end and at the bottom at the other. It needs two masses, in two planes, so that both the sum of the forces and the sum of their moments vanish. Two always suffice, as long as the rotor does not bend.

But how does one find the heavy side of a closed machine? By asking the machine. The vibration at a given speed is an arrow: a size, and an angle against a mark on the shaft. In a linear system each gram has an effect in proportion.

![The vibration before and with a trial mass, and the correction that cancels it](../../../scripts/algorithms/rotor_jeffcott_campbell/balancing_vectors.png)

The machine vibrates with 80 µm at $30^\circ$. Fix 10 g at $0^\circ$, run again, and measure 50 µm at $120^\circ$. The blue arrow in the left panel is what the 10 g did: 94.3 µm at $178^\circ$, or 9.43 µm per gram. What we want is an arrow that cancels the red one, 80 µm at $210^\circ$. That takes $80/9.43 = 8.48$ g, turned by $210^\circ - 178^\circ = 32^\circ$. Take the trial mass off, put this one on, done. Two planes need two trials and a $2 \times 2$ matrix instead of one number.

How good is good enough? ISO 21940-11 gives grades as the product of the permitted offset and the speed, in mm/s. Grade 6.3 is for pumps and fans, 2.5 for turbines. A turbine rotor at 3000 rpm may then be off by $2.5/314 = 0.008$ mm. For one of 50 kg, that is 0.40 kg·mm.

A wheel can also be heavy on purpose. A **flywheel** stores $\tfrac{1}{2}I\Omega^2$ and evens out a jerky load. If a press takes 5 kJ out of it with each stroke, at a mean of 300 rpm ($31.4$ rad/s) and with a permitted speed variation of 15%, it needs $I = 5000/(0.15 \times 31.4^2) = 33.8$ kg·m².

## What the Blades Do

Now the fluid. A pump takes water in at the middle of a wheel and throws it out at the rim. The torque on the wheel is the rate at which it gives angular momentum to the water. For water that comes in without swirl and leaves at the rim with the speed $c_u$ along the rim, a flow $Q$ needs the torque $\rho Q r_2 c_u$. Multiply by $\Omega$ and divide by the weight $\rho g Q$ that passes per second. This is the energy per weight, the **head**:

$$
H = \frac{u_2 c_u}{g}
$$

with $u_2 = \Omega r_2$ the speed of the rim. This is Euler's turbomachine equation, from the 1750s. (If the water already swirls at the inlet, $u_1 c_{u1}$ is subtracted. For a turbine the result is negative.) Nothing in it asks how the blades look inside. Only what enters and what leaves counts.

![An impeller with its blades, and the velocities at its rim](../../../scripts/plots/hydraulics_pump_system_curve/impeller_triangle.png)

This impeller has 300 mm diameter and is 15 mm wide at the rim. At 1450 rpm the rim moves at 22.8 m/s. To let 25 L/s out, the water must move outwards at $Q/(\pi D b) = 1.77$ m/s. A traveller on the blade sees it leave along the blade, at $25^\circ$ to the rim and backwards. Seen from the ground, the two speeds add up to the blue arrow. Its part along the rim is

$$
c_u = 22.8 - \frac{1.77}{\tan 25^\circ} = 19.0\ \text{m/s}
$$

and the head $22.8 \times 19.0/9.81 = 44$ m. The more water flows, the larger the backward part, and so the head falls with the flow. This is what makes the blades lean back. A pump whose head rises with the flow can hunt to and fro in its pipe.

The real pump gives 30 m. The water does not follow the blades exactly, which costs some 15%, and friction takes a similar share.

## The Pump and Its Pipe

A pump does not decide how much it delivers. The pipe has a say. Lifting water by 15 m and pushing it through 120 m of pipe of 100 mm diameter takes a head that rises with the square of the flow, by the [Darcy–Weisbach equation](../../fluid_mechanics/internal_flow/pipes.md):

```math
H_{\text{pipe}} = 15 + 23\,962\, Q^2
```

in metres, with $Q$ in m³/s. The pump at 1450 rpm offers $`H = 40 - 16\,000\, Q^2`$. It runs where the two agree, at 25 L/s and 30 m.

![Pump curves at four speeds with the curve of the pipe, and the power for a reduced flow](../../../scripts/plots/hydraulics_pump_system_curve/hydraulics_pump_system_curve.png)

The shaft power there is $\rho g Q H/\eta = 9.4$ kW at an efficiency of 78%. The gray lines mark equal efficiency, and a well-chosen pump works near the best.

Suppose that 70% of the flow is enough. One way is to close a valve. The pump then runs further up its curve, at a higher head, and the valve destroys the surplus: 8.5 kW, for 30% less water. The other way is to slow the pump to 1197 rpm. That takes 5.0 kW.

For similar flows in a slower pump all velocities shrink together, so the flow goes with $n$, the head with $n^2$ and the power with $n^3$. These **affinity laws** promise a power of $`0.7^3 = 34\%`$, the dotted line. The blue line is well above it, 53%. The laws compare points of similar flow, and those would need a pipe whose head starts from zero. Fifteen metres of height do not shrink with the speed. Below about 890 rpm this pump cannot lift the water at all and just stirs it.

### Which Kind of Wheel

A task is a flow, a head and a speed. The one combination of them that is free of dimensions and of the size of the machine is the **specific speed**

$$
\Omega_s = \frac{\Omega\sqrt{Q}}{(gH)^{3/4}}
$$

Here $152 \times \sqrt{0.025}/294^{0.75} = 0.34$. Below about 1 one builds wheels that throw the water outwards, like this one. Above about 3 one builds propellers, and mixed shapes in between. Much water and little head need a propeller, whatever the size.

## When Water Boils in the Cold

Where the blades take hold of the water its pressure drops. If it falls to the vapour pressure, the water boils, cold as it is. The bubbles collapse a little further on, where the pressure is higher, with such violence that they eat holes into steel. It sounds as if gravel ran through the pump. This is **cavitation**.

What counts is the pressure at the inlet above the vapour pressure, expressed as a head. With the pump a height $z$ above an open tank and a loss $h_s$ in the suction pipe, there is

$$
\text{NPSH} = \frac{p_{\text{atm}} - p_v}{\rho g} - z - h_s
$$

(net positive suction head). The maker of the pump states how much it needs, and the plant has to offer more, by half a metre or a metre at least.

![Suction head available for cold and hot water, and required, against the flow](../../../scripts/plots/hydraulics_pump_system_curve/pump_npsh.png)

Our pump stands 3 m above the water. With cold water there are 6.1 m against the 3.0 m required. With water of $`80^\circ`$C the vapour pressure is 47 kPa, half an atmosphere, and only 1.7 m remain. The same pump in the same place now cavitates. No stronger motor will help; a pump can push as hard as you like, but the atmosphere has to do the lifting on the suction side. The cure is to put the pump below the tank.

## Related Scripts

- [Jeffcott Rotor and Campbell Diagram](../../../scripts/algorithms/rotor_jeffcott_campbell/): computes the whirl, the run-up, the overhung disk and the balancing of this note.
- [Pump and System Curves](../../../scripts/plots/hydraulics_pump_system_curve/): computes the impeller, the operating points, the power and the suction head.

## Exercises

**Exercise 1.** The bare shaft of the worked example has a first critical speed of 600 rad/s. Estimate the critical speed with the disk including the mass of the shaft.

<details>
<summary>Answer</summary>

$1/\omega^2 = 1/238.4^2 + 1/600^2$ gives 221.5 rad/s, or 2115 rpm. Dunkerley's estimate is low, so the true value is between 2115 and 2276 rpm.

</details>

**Exercise 2.** A wheel carries 0.20 kg·m at $0^\circ$, 0.24 kg·m at $90^\circ$ and 0.18 kg·m at $210^\circ$. Which mass at a radius of 100 mm balances it, and where?

<details>
<summary>Answer</summary>

The sums are $0.20 + 0.18\cos 210^\circ = 0.0441$ and $0.24 + 0.18\sin 210^\circ = 0.150$ kg·m, an arrow of 0.156 kg·m at $73.6^\circ$. So 1.56 kg at $253.6^\circ$.

</details>

**Exercise 3.** Show that the thin overhung disk has only one forward critical speed. The condition for a whirl at the speed of rotation is $m(I_d - I_p)\Omega^4 - [mk_{22} + (I_d - I_p)k_{11}]\Omega^2 + \det\mathbf{K} = 0$, with $I_p$ the moment of inertia about the axis, $I_d$ about a diameter, and $\mathbf{K}$ the stiffness of the shaft end.

<details>
<summary>Answer</summary>

For a thin disk $I_p = 2I_d$, so the first coefficient is negative. The last one is positive for any stable shaft. The product of the two solutions for $\Omega^2$ is their ratio, hence negative: one solution is positive and one is not. A long drum has $I_d > I_p$ and gets two.

</details>

**Exercise 4.** The pump of this note is driven at 1750 rpm. Find the new operating point, and compare the available and the required suction head for cold water. (Required: $`1.5 + 2400\, Q^2`$ at 1450 rpm; suction loss $`1600\, Q^2`$.)

<details>
<summary>Answer</summary>

The speed ratio is 1.207, so the pump offers $`40 \times 1.457 - 16\,000Q^2 = 58.3 - 16\,000Q^2`$. It meets the pipe at $`Q = \sqrt{43.3/39\,962} = 32.9`$ L/s and 41 m. The requirement becomes $1.5 \times 1.457 + 2400Q^2 = 4.8$ m, and $10.1 - 3 - 1.7 = 5.4$ m are offered. The reserve has shrunk from 3.1 to 0.6 m, too little for comfort.

</details>

**Exercise 5.** How does the head of the impeller at 25 L/s change if its blades point straight out at the rim, $\beta = 90^\circ$? Why is it not built that way?

<details>
<summary>Answer</summary>

Then $c_u = u_2$ and $H = 22.8^2/9.81 = 53$ m, a fifth more, at every flow. The power $\rho g Q H$ grows without limit as the valve is opened, and the motor may be overloaded. The water also leaves faster, and its kinetic energy has to be turned into pressure afterwards, which loses much of the gain.

</details>

## References

- Childs, D., *Turbomachinery Rotordynamics: Phenomena, Modeling, and Analysis*, Wiley, 1993.
- Friswell, M. I., Penny, J. E. T., Garvey, S. D., and Lees, A. W., *Dynamics of Rotating Machines*, Cambridge University Press, 2010.
- Vance, J. M., *Rotordynamics of Turbomachinery*, Wiley, 1988.
- Den Hartog, J. P., *Mechanical Vibrations*, 4th ed., McGraw-Hill, 1956.
- Rao, S. S., *Mechanical Vibrations*, 6th ed., Pearson, 2017.
- Dixon, S. L., and Hall, C. A., *Fluid Mechanics and Thermodynamics of Turbomachinery*, 7th ed., Butterworth-Heinemann, 2014.
- Gülich, J. F., *Centrifugal Pumps*, 3rd ed., Springer, 2014.
- ISO 21940-11:2016, *Mechanical vibration — Rotor balancing — Part 11: Procedures and tolerances for rotors with rigid behaviour*, International Organization for Standardization, 2016.
