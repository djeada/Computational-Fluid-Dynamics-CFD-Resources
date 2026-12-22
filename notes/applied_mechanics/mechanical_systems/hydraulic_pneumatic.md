# Hydraulic and Pneumatic Systems

In a garage a mechanic pumps a small lever, up and down, and beside him a car rises. In a factory next door, a row of cylinders hisses, and each pushes a box off a belt in a fifth of a second. Both machines move things with a fluid under pressure. The first uses oil and could hold the car at any height to a hair. The second uses air, and its pistons know only two places where they stop reliably: one end and the other.

This note explains both. It follows the pressure through a press and a cylinder, finds out who decides on the pressure and who on the speed, and shows where the power goes. At the end it presses on a column of oil and on one of air, and the difference explains the rest.

## One Pressure, Two Areas

Press on a fluid at rest and the pressure rises everywhere by the same amount. (The weight of the fluid adds $\rho g h$, a hundredth of a megapascal per metre, which is nothing here; see [Hydrostatics](../../fluid_mechanics/fluid_statics/hydrostatics.md).) So a large piston gets a large force from the same pressure that a small one makes with a small force.

![A hydraulic press with its two pistons and forces](../../../scripts/plots/hydraulics_pump_system_curve/hydraulic_press.png)

The small piston has 20 mm diameter and is pushed with 500 N. That makes $500/(\pi \times 0.010^2) = 1.59$ MPa. On the ram of 200 mm this pressure pushes with 50 kN, a hundred times more, because the area is a hundred times larger.

Nothing is gained for free. A stroke of 50 mm of the small piston moves a certain volume of oil, and spread under the ram it lifts by half a millimetre. The work is the same, 25 J on either side. Forty strokes raise the ram by 20 mm.

## The Cylinder

A cylinder that works in both directions has a rod on one side of the piston. There the oil has less area to push on, and less volume to fill. For the bore $D$ and the rod $d$,

$$
A_1 = \frac{\pi D^2}{4},
\qquad A_2 = \frac{\pi (D^2 - d^2)}{4}
$$

A bore of 100 mm and a rod of 50 mm, fed with 15 MPa and 30 L/min, pushes out with $15 \times 10^6 \times 0.00785 = 118$ kN at $0.0005/0.00785 = 64$ mm/s. It pulls back with 88 kN at 85 mm/s, weaker and faster. (Pressure in the return line and friction of the seals take off some of this.)

Force is pressure times area, speed is flow times one over area, and their product is the power:

```math
F v = p\, Q
```

Here it is $15 \times 10^6 \times 0.0005 = 7.5$ kW either way. A rotating oil motor obeys the same rule. If it swallows the volume $V_m$ per turn, its torque is $`\Delta p\, V_m/(2\pi)`$ and its speed $Q/V_m$, less some percent for friction and leakage.

## Who Decides What

A hydraulic pump has gears or pistons that carry a fixed volume from the inlet to the outlet with each turn. It delivers this volume whatever stands in its way. So **the pump sets the flow, and the load sets the pressure**. An unloaded cylinder moves at nearly no pressure. As the load grows, the pressure rises just as far as needed.

And if the cylinder reaches its end? The pump goes on. The pressure rises until something gives way. Every hydraulic circuit therefore has a **relief valve**, which opens to the tank at a set pressure. (A centrifugal pump is different: its head has an upper limit, as [Rotating Machinery](./rotating_machinery.md) shows.)

| Pump | usual limit of the pressure |  |
| --- | --- | --- |
| external gears | about 25 MPa | cheap, bears dirt |
| vanes | about 20 MPa | quiet |
| axial pistons on a tilted plate | 35 to 45 MPa | the tilt changes the flow while running |
| radial pistons | up to 70 MPa | for presses |

(Typical values.)

## Valves, and Where the Power Goes

A valve that meters flow is a narrow opening. The oil speeds up in it and the speed is lost in swirls behind it. With Bernoulli's equation and a factor $C_d$ of about 0.6 to 0.7 for the contraction of the jet,

```math
Q = C_d A \sqrt{\frac{2\,\Delta p}{\rho}}
```

A cylinder of 63 mm bore is fed from 15 MPa through a hole of 2 mm. How fast does it move? The pressure at the piston is $F/A_1$, set by the load, and the rest drops at the hole.

![Stiffness of trapped oil and air, and the speed of a cylinder behind a throttle and behind a compensated valve](../../../scripts/plots/hydraulics_pump_system_curve/oil_and_air.png)

The red curve on the right shows it: 116 mm/s without a load, 88 with 20 kN, 44 with 40 kN. A crane driven like this would race when empty and crawl when full. The remedy is a second valve in series that keeps the pressure drop at the hole constant, whatever the load. This pressure-compensated valve gives the blue line. It works as long as the supply has a few bars to spare, and that is why the line ends before the red curve does.

Every pressure drop at a flow $Q$ turns $`\Delta p\, Q`$ into heat. With 20 kN on the piston, 6.4 of the 15 MPa do work and 8.6 are burnt at the hole. A fixed pump whose surplus runs over the relief valve wastes that part completely. This is why hydraulic machines have oil coolers, and why modern ones let the pump deliver only the flow and the pressure that are asked for.

Lines cost less, if they are wide enough. Oil of 32 mm²/s flowing with 30 L/min through 12 mm has 4.4 m/s and a Reynolds number of 1660, so it is [laminar](../../fluid_mechanics/internal_flow/pipes.md). Then $f = 64/1660 = 0.039$, and 5 m of hose lose 0.14 MPa, about 1% of the 15 MPa. On a cold morning the oil is ten times thicker, and so is the loss. In suction lines one stays near 1 m/s, or the oil gives off gas and foams.

The other valves switch or protect. A directional valve connects pump and tank to the two sides of the cylinder and swaps them. A check valve lets oil pass one way. A counterbalance valve holds a boom that would otherwise fall with its load.

## Storing Oil

A press needs much oil for one second and none for the next ten. Instead of a big pump, one takes a small one and an **accumulator**, a bottle with nitrogen behind a rubber bladder. Oil is pumped in against the gas, and the gas pushes it out when it is wanted.

![Pressure against the oil delivered by an accumulator, for a slow and a fast discharge](../../../scripts/plots/hydraulics_pump_system_curve/accumulator.png)

A bottle of 10 L is filled with gas at 9 MPa, then slowly charged with oil to 20 MPa (absolute pressures). The gas shrinks to $10 \times 9/20 = 4.5$ L. How much oil comes back until the pressure has fallen to 10 MPa? Slowly, with the gas at constant temperature, its volume doubles and 4.5 L come out. Quickly, it has no time to take up heat. It cools as it expands, its pressure falls faster, and with $pV^{1.4}$ constant the volume grows only by $2^{1/1.4} = 1.64$. Now it is 2.9 L. Someone who sized the bottle with the first number is short of a third just when the press needs it.

Accumulators keep their pressure when the pump is switched off. They have to be emptied before anyone opens a line.

## Oil Is a Wall, Air Is a Cushion

Close the valves on both sides of a cylinder and push on the rod. The trapped fluid is a spring. Its stiffness follows from the bulk modulus $\beta$, the pressure needed per relative change of volume. For a piston of area $A$ on a column of volume $V$,

$$
k = \frac{\beta A^2}{V}
$$

Mineral oil has $\beta$ of about 1.5 GPa (less if there are bubbles in it). For a gas compressed quickly, $\beta = \gamma p$, that is $1.4 \times 0.6 = 0.84$ MPa at an absolute pressure of 0.6 MPa.

Take a bore of 50 mm and a column of 200 mm. Oil gives $k = 1.5 \times 10^7$ N/m, air 8200 N/m, softer by a factor of 1800. The left panel of the figure before last shows what 500 N do. The oil gives way by 0.03 mm. The air yields by 45 mm.

This is why one does not simply stop an air cylinder half-way. With a mass of 20 kg it swings at 3.2 Hz and needs seconds to come to rest, while the same mass on oil swings at 137 Hz. A controller cannot be much faster than the plant it holds (see [Frequency Response](../control_systems/frequency_response.md)). Then there is friction: the seal sticks, pressure builds up slowly, the piston breaks loose and jumps too far. So air cylinders run from stop to stop, where they are cheap, fast and clean, and where softness is even welcome, since nothing breaks when a hand gets in the way.

Even oil has its limit here. For a long cylinder with a heavy load the oil spring gives a frequency of a few hertz, and this resonance sets the speed of the best servo valve.

### The Price of Compressed Air

Compress one cubic metre of air from 101 to 700 kPa. If it stayed cold, this would take $p_1 V_1\ln(p_2/p_1) = 196$ kJ. A real compressor is too quick for that, and the air gets hot. Without any cooling the work is

```math
W = \frac{\gamma}{\gamma - 1}\, p_1 V_1
\left[\left(\frac{p_2}{p_1}\right)^{(\gamma - 1)/\gamma} - 1\right] = 261\ \text{kJ}
```

a third more, and the air comes out at $`236^\circ`$C. In the pipe it cools to room temperature again, and the extra work is gone. Large compressors work in stages and cool in between. After leaks, throttles and exhaust that still has pressure, 10 to 20% of the electricity is usually left at the piston (a typical figure). Compressed air is convenient, not cheap.

## Reading a Circuit Diagram

The symbols are standardized in ISO 1219-1 and quickly learned. A circle is a pump, with a triangle pointing outwards, or a motor, with one pointing inwards; the triangle is filled for oil and open for air. An arrow across a symbol means that it can be adjusted. A directional valve is a row of squares, one for each position, with arrows for the paths that are open. One reads it by sliding the squares in the mind until the wanted one meets the lines.

## Related Scripts

- [Pump and System Curves](../../../scripts/plots/hydraulics_pump_system_curve/): computes the press, the throttled cylinder, the fluid springs and the accumulator of this note, besides the centrifugal pump.

## Exercises

**Exercise 1.** A cylinder must push 40 kN with a supply of 12 MPa. Which bore does it need at least? With a bore of 70 mm, which flow moves it at 0.1 m/s, and what pressure does the load itself require?

<details>
<summary>Answer</summary>

$`D = \sqrt{4 \times 40\,000/(\pi \times 12 \times 10^6)} = 65`$ mm. With 70 mm the area is 3848 mm², so the flow is $3.85 \times 10^{-4}$ m³/s or 23.1 L/min, and the load requires 10.4 MPa. The rest is reserve for seals and valves.

</details>

**Exercise 2.** The cylinder of 100 mm bore and 50 mm rod gets a valve that leads the oil from the rod side back to the other side of the piston. What happens to its speed and its force on the way out?

<details>
<summary>Answer</summary>

Both sides have the same pressure, so it pushes only on the area of the rod, 1963 mm²: 29.5 kN at 15 MPa. The pump has to fill only the volume of the rod, so the speed is $0.0005/0.001963 = 255$ mm/s. Four times as fast and four times as weak, useful for the way to the workpiece.

</details>

**Exercise 3.** An oil motor takes 40 cm³ per turn, at 18 MPa and 50 L/min. Leakage costs 6% of the flow and friction 10% of the torque. Find torque, speed and power.

<details>
<summary>Answer</summary>

$T = 0.90 \times 18 \times 10^6 \times 40 \times 10^{-6}/(2\pi) = 103$ N·m, $`n = 0.94 \times 50\,000/40 = 1175`$ rpm, and $P = 103.1 \times 123.0 = 12.7$ kW. The oil brought 15 kW, so the efficiency is $`0.94 \times 0.90 = 85\%`$.

</details>

**Exercise 4.** An orifice of 2.5 mm with $C_d = 0.62$ passes oil of 870 kg/m³ at a pressure drop of 4 MPa. Find the flow and the heat. At which pressure drop does half as much flow?

<details>
<summary>Answer</summary>

$Q = 0.62 \times 4.909 \times 10^{-6} \times \sqrt{8 \times 10^6/870} = 2.92 \times 10^{-4}$ m³/s, or 17.5 L/min, and $4 \times 10^6 \times 2.92 \times 10^{-4} = 1.17$ kW of heat. Half the flow needs a quarter of the drop, 1 MPa.

</details>

**Exercise 5.** The 200 mm column of oil contains 1% of air by volume, at 0.6 MPa. How stiff is it now?

<details>
<summary>Answer</summary>

The two parts are springs in series, so the relative volume changes add:

```math
\frac{1}{\beta} = \frac{0.99}{1500} + \frac{0.01}{0.84} = 0.0126\ \text{MPa}^{-1}
```

or $\beta = 80$ MPa, a twentieth of the value for clean oil. At a working pressure of 20 MPa the bubbles shrink and stiffen and do much less harm. This is why a brake with air in its lines feels like a sponge.

</details>

## References

- Esposito, A., *Fluid Power with Applications*, 7th ed., Pearson Prentice Hall, 2009.
- Merritt, H. E., *Hydraulic Control Systems*, Wiley, 1967.
- Manring, N. D., *Hydraulic Control Systems*, Wiley, 2005.
- Beater, P., *Pneumatic Drives: System Design, Modelling and Control*, Springer, 2007.
- Parr, A., *Hydraulics and Pneumatics: A Technician's and Engineer's Guide*, 3rd ed., Butterworth-Heinemann, 2011.
- ISO 1219-1:2012, *Fluid power systems and components — Graphical symbols and circuit diagrams — Part 1: Graphical symbols for conventional use and data-processing applications*, International Organization for Standardization, 2012.
