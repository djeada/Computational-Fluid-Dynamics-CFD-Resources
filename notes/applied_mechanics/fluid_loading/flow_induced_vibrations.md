# Flow-Induced Vibrations

A steel chimney is 78 m high, 3 m wide and has a wall of 8 mm. It was designed for the storm of the century, and it would survive it. It is in danger on a fresh spring day, in a steady breeze of $8\ \text{m/s}$ that hardly moves the trees. In such a wind it begins to swing, not with the wind but across it, and it keeps swinging for as long as the breeze lasts. If nothing is done, a weld at its foot may crack within a year.

The [theory note](../../fluid_mechanics/specialized_topics/fluid_structure_interaction.md) explains why flowing air can feed a vibration. This note is about finding out in advance whether it will. We take the chimney through the complete check, from the critical wind speed to the fatigue life. Then we look at a second kind of vibration, galloping, which has no upper end.

## Pushed, Locked or Self-Made

Three questions sort the mechanisms. Does the force also exist when the body is held still? Does the motion change its rhythm? Does the motion create it in the first place?

| Mechanism | At rest the force is | Speeds | Typical victims |
| --- | --- | --- | --- |
| buffeting | there, from gusts | all, grows with $U$ | tall buildings, long bridges |
| vortex-induced vibration | there, alternating | a band around $U = f_nD/St$ | chimneys, cables, risers |
| galloping | absent | all above an onset speed | iced cables, square masts |
| flutter | absent | all above an onset speed | wings, bridge decks |
| tube-bundle instability | absent | all above an onset speed | heat exchangers |

Buffeting is treated in the note on [wind](./wind_loading.md), and flutter in the theory note. The practical difference between the others is in the third column. A band of speeds can be passed through. An onset speed must never be reached.

## The Chimney, Step by Step

**Critical speeds.** Vortices leave a cylinder with the frequency $`f_s = St\,U/D`$, with $St \approx 0.2$. The chimney is a cantilever with $m = 600\ \text{kg/m}$, and its first two natural frequencies are $f_1 = 0.505$ and $f_2 = 3.16\ \text{Hz}$. Setting $f_s = f_n$,

$$
U_{cr} = \frac{f_nD}{St}:
\qquad \frac{0.505 \times 3}{0.2} = 7.6\ \text{m/s},
\qquad \frac{3.16 \times 3}{0.2} = 47.4\ \text{m/s}
$$

![Shedding frequency of the chimney and its two critical speeds, hours of wind per year, and sway against wind speed with and without a damper](../../../scripts/algorithms/fluid_loading_viv_wake_oscillator/chimney_screening.png)

The second speed is rare. The first is not. The middle panel shows how the hours of a year are distributed over the wind speeds, for an illustrative site with a mean wind of about $7\ \text{m/s}$ at the top. The critical speed lies near the maximum.

(At these speeds the Reynolds number is $1.5\times10^6$, where the boundary layer is turbulent and the shedding less regular than in small experiments. Values of $St$ from 0.2 to 0.3 are found there. Codes have rules for this.)

**Is it light enough to be moved?** The force of the vortices is small, a fraction of $\frac12\rho U^2 = 35\ \text{Pa}$. It can only build up a motion over many cycles, and damping works against it. What counts is damping times mass, compared with the mass of the air. This is the **Scruton number**

$$
Sc = \frac{2m\delta}{\rho D^2},
\qquad \delta \approx 2\pi\zeta
$$

With $\zeta = 0.01$, $Sc = 2 \times 600 \times 0.0628/(1.225 \times 9) = 6.8$. As a rough guide, values above about 20 mean little motion, and values below 10 call for a closer look. (Other definitions of the number differ by factors such as $\pi/2$. Check which one a table uses.)

**How far does it swing?** For this one needs measured amplitudes or a model. The model of the next section gives the orange curve in the right panel. The chimney sways by up to $227\ \text{mm}$ to either side, and by more than half of that between 7.1 and $8.4\ \text{m/s}$.

**What does this do to the steel?** The first mode of a cantilever has the curvature $`3.516\,y/H^2`$ at its foot when its top is displaced by $y$. The bending stress in the wall is that times $ED/2$:

```math
\sigma = E\, \frac{D}{2}\, \frac{3.516\,y}{H^2} = 210\times10^9 \times 1.5 \times
\frac{3.516 \times 0.227}{78^2} = 41\ \text{MPa}
```

The steel would stand several times that once. But the stress swings from $-41$ to $+41$, a range of $83\ \text{MPa}$, and the wind blows in the critical band for 1076 hours a year. That makes $0.505 \times 3600 \times 1076 = 1.96\times10^6$ cycles.

Suppose the weld at the foot belongs to the detail category 71, which was used in the note on [fatigue](../strength_materials/fatigue.md): it survives $2\times10^6$ cycles of $71\ \text{MPa}$ with a slope of 3. Then

$$
N = 2\times10^6\left(\frac{71}{82.6}\right)^3 = 1.27\times10^6\ \text{cycles}
$$

which is reached after about eight months. (We counted the whole band with the largest amplitude, which is pessimistic; the model, on the other hand, tends to underestimate it.)

**What helps?** A damper that raises $\zeta$ to 0.03 gives the blue curve. The sway falls to $87\ \text{mm}$ and the stress range to $32\ \text{MPa}$. That is below the fatigue limit of $52\ \text{MPa}$ for this detail, and cycles of this size no longer count.

## A Wake with a Will of Its Own

Where did the amplitude come from? Solving the flow around a 78 m chimney is a large computation. Facchinetti, de Langre and Biolley proposed a model with only two oscillators. One is the cylinder. The other is its wake.

Let $q$ stand for the fluctuating lift, scaled so that the wake of a fixed cylinder has $q$ swinging between $-2$ and $2$. A wake left to itself settles into a steady rhythm from any start: small oscillations grow, large ones shrink. The simplest equation with this behaviour is van der Pol's, in which the damping is negative as long as $q$ is small. The two are coupled in both directions. The lift pushes the cylinder, and the acceleration of the cylinder shakes the wake. With lengths in units of $D$ and time in units of $1/(2\pi f_s)$,

```math
\ddot y + \left(2\zeta\Delta + \frac{\gamma}{\mu}\right)\dot y + \Delta^2y = Mq,
\qquad \ddot q + \varepsilon\,(q^2 - 1)\,\dot q + q = A\,\ddot y
```

Here $`\Delta = f_n/f_s = 1/(St\,U_r)`$ with the reduced velocity $U_r = U/(f_nD)$, $\mu = (m^* + 1)\pi/4$ is the mass including the added mass, $\gamma/\mu$ the damping by the drag of the moving cylinder, and $M = C_{L0}/(16\pi^2St^2\mu)$ the strength of the lift. The constants $\varepsilon = 0.3$, $A = 12$ and $C_{L0} = 0.3$ were fitted to experiments with cylinders forced to oscillate.

![Amplitude and frequency of a cylinder against reduced velocity, and largest amplitude against mass-damping](../../../scripts/algorithms/fluid_loading_viv_wake_oscillator/fluid_loading_viv_wake_oscillator.png)

In the middle panel follow the orange dots of the heavy cylinder, with 20 times the mass of the fluid it displaces. At first they rise along the dashed line, as for a fixed cylinder. At $U_r = 4.4$ they leave it and stay within 5% of the natural frequency until 6.0. The wake has given up its own rhythm and follows the cylinder. This is **lock-in**. In this band the push comes in step with the motion, cycle after cycle, and the amplitude is large. Beyond it, contact is lost suddenly.

A light cylinder, as in water, has a wider band without sharp ends, and its frequency drifts upward through $f_n$. The added mass that sets this frequency is itself changed by the wake.

The right panel gives the design rule. The largest amplitude depends on mass and damping through their product, $`(m^* + C_a)\zeta`$, whatever the two are separately. Experiments collapse in the same way; the plot is named after Griffin. At the left end of the curve, more damping is useless until it becomes the main thing that limits the motion. In water $`m^*`$ is small, so a riser sits at the left end, and dampers do not save it. It gets strakes or streamlined fairings. A chimney in air has $(69.3 + 1) \times 0.01 = 0.70$ and lies on the steep part, where a damper pays.

How far can one trust it? The model shows lock-in and the role of mass and damping. Its amplitudes for light, lightly damped cylinders reach 0.24 diameters. Experiments in water find 0.6 to 1.0 (Williamson and Govardhan). It is a tool for understanding and for comparing designs, and the amplitude of a real riser should come from measurements.

## Galloping

Ice on a power line can turn its round section into something like a wing. On a windy winter day such lines sometimes begin to jump by several metres, about once per second or slower, until they touch and short-circuit. The vortices are shed a hundred times too fast to be the cause.

Let a body move upward with the speed $\dot y$ in a wind $U$. Seen from the body, the wind now comes from slightly above. Its angle of attack is $\alpha = -\dot y/U$, counted positive for wind from below. Lift stands at right angles to this relative wind and drag points along it, so the force across the original wind is, for a small angle and per unit of $\frac12\rho U^2D$,

$$
C_y = C_L - C_D \frac{\dot y}{U} = C_L(0) +
\left(\frac{dC_L}{d\alpha} + C_D\right)\alpha = C_L(0) -
\left(\frac{dC_L}{d\alpha} + C_D\right) \frac{\dot y}{U}
$$

The force is proportional to the velocity. It is a damper, with the constant $\frac12\rho UD(dC_L/d\alpha + C_D)$. For a round section the lift does not depend on the angle, the drag remains, and the wind damps the motion. But if

$$
\frac{dC_L}{d\alpha} + C_D < 0
$$

the wind pushes in the direction of motion. This is the criterion of Den Hartog, who worked on power lines. The lift must fall with the angle of attack, faster than the drag can make up for. Behind a sharp edge this is possible, because the flow separates and the shear layer on one side comes closer to the wall.

The structure's own damping, $4\pi m\zeta f_n$ per metre, holds the motion down until the wind outweighs it. That happens at

```math
U_g = \frac{4m\zeta\omega_n}{\rho D\,|dC_L/d\alpha + C_D|}
```

**Example.** An iced conductor has $D = 0.05\ \text{m}$, $m = 2.5\ \text{kg/m}$, $f_n = 1\ \text{Hz}$, $\zeta = 0.005$, $dC_L/d\alpha = -3.0$ and $C_D = 1.2$. Then

$$
U_g = \frac{4 \times 2.5 \times 0.005 \times 6.28}{1.225 \times 0.05 \times 1.8} = 2.8\ \text{m/s}
$$

A light breeze is enough.

### And Then?

Above $U_g$ the linear theory says only that the motion grows. How far? For that one needs the force at large angles. Parkinson and Smith measured it on a square section and fitted a polynomial of seventh degree, with the slope 2.69 at the origin.

![Side force on a square section against the angle of the wind, and the galloping amplitude against wind speed](../../../scripts/algorithms/fluid_loading_viv_wake_oscillator/square_galloping.png)

The force in the left panel first grows with the angle, then flattens, grows once more and turns negative beyond $15^\circ$. The motion reaches a steady size when, over a full cycle, the wind does as much work as the damper takes out. For a motion with the velocity amplitude $rU$ this balance reads

$$
\frac{U}{U_g}\left(1 - \frac{3}{4} \frac{A_3}{A_1}r^2 + \frac58 \frac{A_5}{A_1}r^4 -
\frac{35}{64} \frac{A_7}{A_1}r^6\right) = 1
$$

with $C_y = A_1a - A_3a^3 + A_5a^5 - A_7a^7$, $a = \dot y/U$. The fractions are averages of powers of a sine. The result is the curve on the right, and the symbols are solutions of the full equation of motion.

Two things are remarkable. The amplitude grows with the wind without limit, nearly in proportion to it. And between $1.24$ and $`1.84\,U_g`$ there are two possible answers. At $`1.5\,U_g`$ a small push leads to a small steady motion of $`0.15\,U_g/\omega_n`$, and a strong push to one of 0.40. A mast may tremble harmlessly for years, until one gust lifts it to the upper branch.

**Example.** A square steel bar with $D = 0.5\ \text{m}$, $m = 100\ \text{kg/m}$, $f_n = 2\ \text{Hz}$ and $\zeta = 0.005$ begins to gallop at $15.3\ \text{m/s}$. At twice this speed the amplitude is $0.55 \times 15.3/12.57 = 0.67\ \text{m}$, more than its own width.

The theory uses forces measured on a body at rest. This is permitted if the air passes the body quickly compared with the vibration, so if $U/(f_nD)$ is well above $1/St$. The bar has $U_g/(f_nD) = 15$, against $1/St = 8$ for a square. That is not "well above", and in such cases vortices and galloping work together and can start earlier than either alone.

## Tubes in a Bundle

In a heat exchanger, water flows across hundreds of thin tubes that stand close together. When one tube moves, the gaps next to it change, and its neighbours feel it. Above a critical speed in the gaps the tubes start to move together and hammer against their supports. The rule used in design goes back to Connors:

$$
\frac{U_c}{f_nD} = K \sqrt{\frac{m\delta}{\rho D^2}}
$$

with $K$ around 3, depending on the arrangement. A tube of 25 mm with $m = 1.5\ \text{kg/m}$ including the water, $f_n = 40\ \text{Hz}$ and $\zeta = 0.01$ gives $U_c = 1.2\ \text{m/s}$. Supports at shorter distances raise $f_n$, and it is done with a margin, because $K$ scatters.

## What Can Be Done

There are three ways, and they are best tried in this order.

1. **Move the critical speed.** Shorter spans, a stiffer section, a stay cable. If $U_{cr}$ lies above every wind that occurs, the problem is gone.
2. **Take energy out.** Dampers in the supports, or a [tuned mass damper](../dynamics/vibrations.md), a mass of a few percent of the modal mass on a spring. This works in air, where fluid forces are small. In water it hardly does.
3. **Disturb the wake.** Three helical strakes of about $0.1D$ height on the upper third of a chimney make the vortices leave at different times at different heights. They cost drag. On drilling risers one uses fairings that turn with the current. Against galloping the shape itself must change, for example with rounded corners.

## Computing It

A CFD simulation of a vibrating cylinder needs a moving mesh and [two-way coupling](./fluid_structure_interaction.md). In water, where the added mass is as large as the body's own, the coupling needs care. Expect the amplitude to be sensitive to the method. Real vortices are not aligned along the whole span, and a two-dimensional computation, which makes them so, gives wrong forces. The point of separation on a round body depends on the turbulence of the boundary layer, so the [turbulence model](../../numerical/cfd/turbulence_modeling.md) and the mesh at the wall matter. A sensible first test is the cylinder at rest: does it have the right Strouhal number and mean drag?

## Related Scripts

- [Vortex-Induced Vibration with a Wake Oscillator](../../../scripts/algorithms/fluid_loading_viv_wake_oscillator/): models vortex-induced vibration of an elastically mounted cylinder with the coupled structure and van der Pol wake oscillators of Facchinetti, de Langre and Biolley (2004).
- [Lattice Boltzmann Cylinder Flow Simulation](../../../scripts/simulations/lattice_boltzmann_cylinder_flow/): simulates 2D flow past a circular cylinder with the lattice Boltzmann method (D2Q9 lattice, BGK collision operator) and animates the velocity magnitude and the vorticity with Matplotlib.
- [Steady and Unsteady Pathlines Around a Cylinder with Vortex Shedding](../../../scripts/simulations/steady_and_unsteady_pathlines_with_vortex_shedding/): compares streamlines and particle pathlines for steady potential flow past a cylinder with circulation and for an unsteady version of the same flow with a kinematic vortex-shedding model.
- [Eulerian Cylinder Flow](../../../scripts/simulations/eulerian_cylinder_flow/): simulates 2D incompressible, inviscid flow past a circular cylinder on a fixed Eulerian grid and animates a dye tracer with Matplotlib.
- [Fatigue: S–N Curve, Haigh Diagram and Miner's Rule](../../../scripts/plots/fatigue_sn_and_goodman/): builds the S–N curve of a machined steel shaft from Marin factors, draws the Goodman, Gerber and Soderberg lines with an operating point, and sums the Miner damage of a rainflow-counted random stress history.

## Exercises

**Exercise 1.** A cable of 30 mm diameter has natural frequencies at every multiple of 1.5 Hz. The wind blows at 3 m/s. Which mode do the vortices excite?

<details>
<summary>Answer</summary>

$f_s = 0.2 \times 3/0.03 = 20$ Hz, between the 13th mode (19.5 Hz) and the 14th (21 Hz). In a long cable there is always a mode close by, so it hums in almost any wind. The amplitudes are a fraction of 30 mm, but there are 70 000 cycles an hour, and the wires break at the clamps.

</details>

**Exercise 2.** A riser has $D = 0.3$ m, $m = 150$ kg/m and $\zeta = 0.01$. Find its Scruton number in sea water (1025 kg/m³) and in air (1.225 kg/m³). What follows for the use of dampers?

<details>
<summary>Answer</summary>

$2m\delta = 2 \times 150 \times 0.0628 = 18.85$ kg/m. Water: $18.85/(1025 \times 0.09) = 0.20$. Air: 171. In air the riser would not move. In water even ten times the damping would leave it far in the flat part of the Griffin plot. Strakes or fairings are used.

</details>

**Exercise 3.** The square tower of the [wind note](./wind_loading.md) has $D = 30$ m, $m = 180$ t/m, $f_1 = 0.2$ Hz and $\zeta = 0.015$. When would it gallop, with a slope of 2.69? Compare with its critical speed for vortices, 50 m/s.

<details>
<summary>Answer</summary>

$`U_g = 4 \times 180\,000 \times 0.015 \times 1.257/(1.225 \times 30 \times 2.69) = 137`$ m/s. No wind at the site comes near it. For a heavy building vortices are the concern, for light masts and cables galloping.

</details>

**Exercise 4.** Design a tuned mass damper for a chimney with a modal mass of 20 000 kg at 0.5 Hz. Take 2% of the mass and Den Hartog's rules $f_d = f_n/(1 + \mu)$ and $\zeta_d = \sqrt{3\mu/(8(1 + \mu)^3)}$.

<details>
<summary>Answer</summary>

The mass is 400 kg, $f_d = 0.490$ Hz and $\omega_d = 3.08$ rad/s. The spring needs $400 \times 3.08^2 = 3.79$ kN/m. With $\zeta_d = 0.084$ the damper constant is $2 \times 400 \times 3.08 \times 0.084 = 207$ N s/m.

</details>

**Exercise 5.** Vortices cause a stress range of 60 MPa in a riser, at 0.5 Hz for 50 hours a year. The weld survives $10^{12}/\Delta\sigma^3$ cycles ($\Delta\sigma$ in MPa). Find the life. What does it become if strakes reduce the stress by 20%?

<details>
<summary>Answer</summary>

There are 90 000 cycles a year and $10^{12}/60^3 = 4.63\times10^6$ to failure, so 51 years. Designers would divide this by a safety factor, often three to ten for welds that cannot be inspected. With 20% less stress the life is multiplied by $1/0.8^3 = 1.95$ and becomes 100 years.

</details>

## References

- Blevins, R. D., *Flow-Induced Vibration*, 2nd ed., Van Nostrand Reinhold, 1990.
- Williamson, C. H. K., and Govardhan, R., "Vortex-induced vibrations", *Annual Review of Fluid Mechanics* 36, 413–455, 2004.
- Khalak, A., and Williamson, C. H. K., "Motions, forces and mode transitions in vortex-induced vibrations at low mass-damping", *Journal of Fluids and Structures* 13(7–8), 813–851, 1999.
- Facchinetti, M. L., de Langre, E., and Biolley, F., "Coupling of structure and wake oscillators in vortex-induced vibrations", *Journal of Fluids and Structures* 19(2), 123–140, 2004.
- Parkinson, G. V., and Smith, J. D., "The square prism as an aeroelastic non-linear oscillator", *Quarterly Journal of Mechanics and Applied Mathematics* 17(2), 225–239, 1964.
- Païdoussis, M. P., Price, S. J., and de Langre, E., *Fluid-Structure Interactions: Cross-Flow-Induced Instabilities*, Cambridge University Press, 2011.
- Den Hartog, J. P., *Mechanical Vibrations*, 4th ed., McGraw-Hill, 1956.
- Bisplinghoff, R. L., Ashley, H., and Halfman, R. L., *Aeroelasticity*, Addison-Wesley, 1955.
- Simiu, E., and Yeo, D., *Wind Effects on Structures: Modern Structural Design for Wind*, 4th ed., Wiley-Blackwell, 2019.
- Billah, K. Y., and Scanlan, R. H., "Resonance, Tacoma Narrows bridge failure, and undergraduate physics textbooks", *American Journal of Physics* 59(2), 118–124, 1991.
- Connors, H. J., "Fluidelastic vibration of tube arrays excited by cross flow", in *Flow-Induced Vibration in Heat Exchangers*, ASME, 42–56, 1970.
