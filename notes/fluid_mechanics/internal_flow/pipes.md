# Pipe Flow

A pump keeps water moving through a level pipe at a steady speed. The water is not accelerating, and it is not being lifted. So where does the pump's energy go? Into friction at the wall. How much friction there is, and therefore how large a pump and how wide a pipe one needs, is the central question of pipe flow.

It has a simple answer for slow, smooth flow and a very different one for fast, turbulent flow. Osborne Reynolds showed in 1883 what decides between the two. A thread of dye in a glass tube stays a thread at low speed and breaks up into eddies at high speed, and the change depends on a single number,

$$
Re = \frac{\rho VD}{\mu}
$$

where $V$ is the mean velocity, that is, the [flow rate](../governing_equations/continuity.md) divided by the area, $D$ the diameter, $\rho$ the density and $\mu$ the viscosity. Below $Re \approx 2300$ the flow is **laminar**: neighbouring layers slide past each other without mixing. Above about $4000$ it is normally **turbulent**. In between it can switch back and forth. Water in household pipes almost always runs turbulent. In a $20\ \text{mm}$ pipe the limit of $2300$ is reached at $12\ \text{cm/s}$.

## Pressure Pays for Friction

Consider the water in a length $L$ of level pipe. It enters and leaves with the same velocity profile, so its momentum does not change, and the forces on it cancel. The pressure pushes with $`\Delta p\,\pi R^2`$. The wall holds back with the shear stress $\tau_w$ on the area $2\pi RL$. Hence

```math
\Delta p = \frac{2L}{R}\,\tau_w = \frac{4L}{D}\,\tau_w
```

Nothing about the kind of flow was used, so this is true for laminar and turbulent flow alike. Apply the same balance to a thinner cylinder of radius $r$ inside the pipe, and it says that the shear stress grows in proportion to the radius, $`\tau = \tau_w\,r/R`$. It is zero on the axis and largest at the wall.

## Laminar Flow

In laminar flow the stress comes from viscosity alone, $`\tau = -\mu\,du/dr`$. Set this equal to $\tau_wr/R$ and integrate from the wall, where the fluid sticks and $u = 0$:

```math
u(r) = u_{max}\left(1 - \frac{r^2}{R^2}\right),
\qquad u_{max} = \frac{\tau_wR}{2\mu} = \frac{\Delta p\,R^2}{4\mu L}
```

![Velocity arrows across a pipe, and the shear stress growing from the axis to the wall](../../../scripts/plots/wall_shear_pipe_cross_section/wall_shear_pipe_cross_section.png)

The figure is a cut along a pipe of $20\ \text{mm}$ diameter with oil of $0.1\ \text{Pa s}$ moving at $1\ \text{m/s}$ on the axis. On the left is the parabola, on the right its slope times the viscosity. The stress at the wall is $2\mu u_{max}/R = 2 \times 0.1 \times 1/0.01 = 20\ \text{Pa}$, and every metre of pipe costs a pressure of $4\tau_w/D = 4000\ \text{Pa}$.

Average the parabola over the cross-section and you get exactly half the maximum, $V = u_{max}/2$. This leads to the **Hagen–Poiseuille law**

$$
\Delta p = \frac{32\mu LV}{D^2} = \frac{128\mu LQ}{\pi D^4}
$$

The pressure needed is proportional to the flow rate, and for a given flow rate it goes with the *fourth* power of the diameter. Halving the diameter costs sixteen times the pressure. Clogged arteries and hypodermic needles are governed by that exponent.

## Turbulent Flow

Turbulent eddies carry fast fluid toward the wall and slow fluid to the middle. They even out the velocity over most of the pipe and leave a very steep drop close to the wall. The mean profile is roughly

$$
\frac{u}{u_{max}} = \left(1 - \frac{r}{R}\right)^{1/7}
$$

for $Re$ around $10^5$. It is an empirical fit, and its infinite slope at $r = R$ shows that it cannot be used at the wall itself. A better description there is the **logarithmic law**, $u/u_\tau = \frac{1}{0.41}\ln\frac{yu_\tau}{\nu} + 5.0$, with $u_\tau = \sqrt{\tau_w/\rho}$ and $y$ the distance from the wall. The note on the [Reynolds-averaged equations](../turbulence/rans_equations.md) treats it in detail.

![Laminar and turbulent profiles with the same flow rate, and the share of the flow within each radius](../../../scripts/plots/laminar_vs_turbulent_pipe/laminar_vs_turbulent_pipe.png)

Both pipes carry the same flow. On the axis the laminar flow runs at twice the mean speed, the turbulent one at only $60/49 = 1.22$ times. The slopes at the wall are what matter for the pump: the turbulent profile falls to zero over a much shorter distance, so its friction is far larger. The right panel shows that the inner half of the radius carries $`44\%`$ of a laminar flow but only $`29\%`$ of a turbulent one. There is a practical use for the left panel as well. The turbulent curve crosses the mean velocity at $r = 0.76R$, so a single probe placed there measures the mean.

### The Friction Factor

There is no formula from first principles for turbulent friction. But dimensional analysis tells us how to arrange the measurements. The stress $\tau_w$ depends on $\rho$, $V$, $D$, $\mu$ and the height $\epsilon$ of the wall's roughness. Six quantities in three units leave three dimensionless numbers, one of which must be a function of the other two:

$$
f = \frac{8\tau_w}{\rho V^2} = f\left(Re, \frac{\epsilon}{D}\right)
$$

With the force balance above this gives the **Darcy–Weisbach equation**, for the pressure loss or, divided by $\rho g$, for the head loss:

```math
\Delta p = f\, \frac{L}{D}\, \frac{\rho V^2}{2},
\qquad h_f = f\, \frac{L}{D}\, \frac{V^2}{2g}
```

In words, a length $D/f$ of pipe, typically some fifty diameters, uses up one dynamic pressure. (Some books use the *Fanning* factor, which is a quarter of $f$. Check before reading a chart.)

For laminar flow, comparison with Hagen–Poiseuille gives $f = 64/Re$. For turbulent flow the measurements are summarized by the **Colebrook equation**

$$
\frac{1}{\sqrt f} = -2\log_{10}\left(\frac{\epsilon/D}{3.7} +
\frac{2.51}{Re\sqrt f}\right)
$$

$f$ appears on both sides, but a few rounds of substitution settle it. Haaland's explicit form,

$$
\frac{1}{\sqrt f} \approx -
1.8\log_{10}\left[\left(\frac{\epsilon/D}{3.7}\right)^{1.11} + \frac{6.9}{Re}\right]
$$

agrees within about $`2\%`$. For smooth pipes below $Re = 10^5$ one can simply use Blasius's $f = 0.316/Re^{1/4}$.

![Friction factor against Reynolds number for laminar flow and four wall roughnesses](../../../scripts/algorithms/moody_chart/moody_chart.png)

This is the **Moody chart**, computed from these equations. Follow the line for $\epsilon/D = 0.001$. At first it runs with the smooth pipe: the roughness is buried in the thin viscous layer at the wall. Then the layer becomes thinner than the bumps, the curve leaves the smooth one and turns horizontal. From there on the fluid pushes against the bumps themselves, viscosity plays no part, and the pressure loss is exactly proportional to $V^2$. In the grey band there is no reliable value.

Typical roughness heights are $0.0015\ \text{mm}$ for plastic and drawn tubes, $0.045\ \text{mm}$ for commercial steel, $0.26\ \text{mm}$ for cast iron, and up to several millimetres for concrete or old corroded pipes. They are good to perhaps fifty percent, and Colebrook's equation itself to about ten.

## Worked Example: Sizing a Pump

Water at $20\ ^\circ\text{C}$ ($\rho = 998\ \text{kg/m}^3$, $\mu = 1.002\times10^{-3}\ \text{Pa s}$) is to flow at $V = 2\ \text{m/s}$ through $100\ \text{m}$ of new steel pipe with $D = 0.1\ \text{m}$.

$$
Re = \frac{998 \times 2 \times 0.1}{1.002\times10^{-3}} = 1.99\times10^5,
\qquad \frac{\epsilon}{D} = \frac{0.045}{100} = 4.5\times10^{-4}
$$

The flow is turbulent. Start Colebrook's iteration with $f = 0.02$; it gives $0.01848$, then $0.01858$, and stays at $0.0186$. Then

$$
\Delta p = 0.0186 \times \frac{100}{0.1} \times
\frac{998 \times 2^2}{2} = 37\ \text{kPa}
$$

The flow rate is $Q = 0.0157\ \text{m}^3/\text{s}$ and the power $`Q\,\Delta p = 580\ \text{W}`$. With a pump of $`70\%`$ efficiency that is $830\ \text{W}$ at the shaft. A perfectly smooth pipe would have $f = 0.0157$ and save $`16\%`$. As a check, the wall stress is $`\Delta p\,D/(4L) = 9.3\ \text{Pa}`$, tiny compared with the atmosphere, but it acts on $31\ \text{m}^2$ of wall.

![Pressure loss against speed in a 20 mm pipe, and pumping power against pipe diameter](../../../scripts/algorithms/moody_chart/moody_pipe_sizing.png)

On the left, the price of turbulence. In a $20\ \text{mm}$ pipe the loss is proportional to $V$ below the transition; above it jumps up and then grows almost like $V^2$. On the right, the same $15.7\ \text{L/s}$ is sent through pipes of different width. Since $V \propto D^{-2}$, the loss $V^2/D$ falls like $D^{-5}$. Going from $100$ to $125\ \text{mm}$ cuts the power to a third, from $580$ to $190\ \text{W}$. A wider pipe costs more to buy and less to run, and the designer looks for the minimum of the sum. For water it usually lies at speeds of $1$ to $3\ \text{m/s}$.

## Entrances, Bends and Valves

The profiles above need some distance to form. At the entrance the velocity is nearly uniform, and boundary layers grow from the wall until they meet. In laminar flow this takes about $`0.06\,Re\,D`$, up to $140$ diameters just below transition. In turbulent flow it takes some $20$ to $40$ diameters. Friction is higher in this region.

Every bend, valve and change of section adds a loss, mostly because the flow separates and makes eddies. It is written as $`h_L = K\,V^2/(2g)`$ with a measured coefficient:

| Component | $K$ |
| --- | --: |
| sharp-edged entrance from a tank | $0.5$ |
| well-rounded entrance | $0.04$ |
| exit into a tank | $1.0$ |
| $90^\circ$ elbow | $0.9$ |
| $45^\circ$ elbow | $0.4$ |
| gate valve, open | $0.15$ |
| globe valve, open | $10$ |
| check valve | $2.5$ |

Values vary with make and size, so for a design use the manufacturer's. Two can be estimated: a sudden widening from $A_1$ to $A_2$ has $K = (1 - A_1/A_2)^2$, which follows from the momentum balance, and a sudden contraction about $0.5(1 - A_2/A_1)$, both with the speed in the narrower pipe. These losses are traditionally called "minor". In a long pipeline they are. In a house they are not: one open globe valve equals $K/f \approx 540$ diameters of the steel pipe above, or $54\ \text{m}$.

In a system the losses of parts in series add up at the same $Q$. For branches in parallel the loss is the same and the flow rates add up. The point where the total matches what the pump can deliver is the operating point, treated with [pump curves](../../applied_mechanics/mechanical_systems/hydraulic_pneumatic.md) elsewhere.

## Other Shapes and Other Fluids

For a duct that is not round, use the **hydraulic diameter** $D_h = 4A/P$, with $P$ the wetted perimeter, in both $Re$ and Darcy–Weisbach. For turbulent flow this works to about ten percent, since most of the resistance sits in the thin layer at the wall. For laminar flow it does not. There $`f\,Re`$ depends on the shape: $64$ for a circle, $56.9$ for a square, $96$ for a wide slot.

A pipe often has to transfer heat as well. In fully developed laminar flow with a constant wall temperature the Nusselt number, $Nu = h_cD/k$ with $h_c$ the heat-transfer coefficient, is $3.66$, after a thermal entrance length of about $`0.05\,Re\,Pr\,D`$. In turbulent flow the usual estimate is the Dittus–Boelter formula $`Nu = 0.023\,Re^{0.8}Pr^n`$, with $n = 0.4$ if the fluid is heated and $0.3$ if it is cooled. For the water pipe above ($Pr = 7$, heated) it gives $Nu = 870$: turbulence costs pumping power but moves heat hundreds of times better.

The theory assumed constant density. Gas in a long pipeline expands as the pressure falls and speeds up; once the loss exceeds some ten percent of the absolute pressure, use the [Fanno equations](../compressible_flow/rayleigh_fanno.md). It also assumed steady flow. Closing a valve quickly sends a pressure wave through the pipe with $`\Delta p = \rho c\,\Delta V`$. With $c \approx 1300\ \text{m/s}$ in a steel pipe, stopping water at $2\ \text{m/s}$ gives $2.6\ \text{MPa}$, seventy times the friction loss. That is why large valves close slowly. Slurries, paints and polymer solutions, finally, have a viscosity that depends on the shear rate, and need their own version of $64/Re$.

## Related Scripts

- [Moody Chart and Pipe Sizing](../../../scripts/algorithms/moody_chart/): Computes the friction factor of pipes from the Colebrook equation, draws the Moody chart, and shows how pressure loss and pumping power depend on speed and pipe diameter.
- [Flow Rate Through a Circular Pipe](../../../scripts/plots/flow_rate_pipe/): computes the volumetric flow rate $Q = \pi r^2 v$ of a circular pipe and draws the slug of fluid that passes a section in a quarter of a second.
- [Pump and System Curves](../../../scripts/plots/hydraulics_pump_system_curve/): plots the head–flow curves of a centrifugal pump at four speeds from the affinity laws, the curve of the pipe system it feeds, and the operating points where they meet.
- [Laminar vs Turbulent Pipe Flow](../../../scripts/plots/laminar_vs_turbulent_pipe/): plots laminar and turbulent velocity profiles of pipe flow at the same flow rate to show how much flatter the turbulent profile is, and the share of the flow that each carries inside a given radius.
- [Wall Shear in Pipe Cross-Section](../../../scripts/plots/wall_shear_pipe_cross_section/): plots fully developed laminar (Hagen-Poiseuille) flow in a circular pipe, with velocity arrows that follow the parabolic profile $u(r) = u_{max}(1 - (r/R)^2)$ next to the shear stress, which grows linearly from the axis to the wall.
- [Exact Solutions of the Navier–Stokes Equations](../../../scripts/algorithms/exact_navier_stokes_solutions/): Evaluates four exact solutions of the incompressible Navier–Stokes equations: Couette and Poiseuille flow between plates, the wall set suddenly in motion, and the start-up of channel flow.

## Exercises

**Exercise 1.** Oil ($\rho = 900$ kg/m³, $\mu = 0.1$ Pa s) flows at 0.5 m/s through 10 m of pipe with $D = 20$ mm. Find $Re$, $f$, the pressure loss and the wall shear stress. What happens to the loss if the oil is warmed until its viscosity halves?

<details>
<summary>Answer</summary>

$Re = 90$, laminar, so $f = 64/90 = 0.711$ and $\Delta p = 0.711 \times 500 \times 112.5 = 40$ kPa. Hagen–Poiseuille gives the same: $32 \times 0.1 \times 10 \times 0.5/0.02^2 = 40$ kPa. $`\tau_w = \Delta p\,D/(4L) = 20`$ Pa. At half the viscosity $Re = 180$, still laminar, and the loss halves to 20 kPa. Heating heavy oil often pays for itself.

</details>

**Exercise 2.** Water runs from an open tank through 20 m of smooth plastic pipe ($D = 25$ mm, sharp entrance, two $90^\circ$ elbows) that ends 5 m below the surface. Find the flow rate.

<details>
<summary>Answer</summary>

Bernoulli with losses: $5 = \frac{V^2}{2g}\left(1 + 0.5 + 2 \times 0.9 + f\frac{20}{0.025}\right)$. Guess $f = 0.02$: $V = \sqrt{98.1/19.3} = 2.25$ m/s, $Re = 5.6\times10^4$, and Colebrook with $\epsilon = 0$ gives $f = 0.0203$. Repeating gives $V = 2.24$ m/s and $Q = 1.10$ L/s. Without friction it would have been 9.9 m/s.

</details>

**Exercise 3.** A fire hose of 38 mm diameter and 60 m length delivers 6 L/s. By how much would the friction loss change with a 52 mm hose at the same flow rate and the same $f$?

<details>
<summary>Answer</summary>

The loss is proportional to $D^{-5}$: $(38/52)^5 = 0.208$, so it falls to a fifth. With $f = 0.02$ it goes from $V = 5.29$ m/s and $0.02 \times 1579 \times 13970 = 441$ kPa to 92 kPa.

</details>

**Exercise 4.** Air ($\rho = 1.2$ kg/m³, $\nu = 1.5\times10^{-5}$ m²/s) flows at 5 m/s through a smooth ventilation duct of 0.6 m by 0.3 m. Find the pressure loss over 30 m and the fan power for an efficiency of 60%.

<details>
<summary>Answer</summary>

$D_h = 4 \times 0.18/1.8 = 0.4$ m, $Re = 1.33\times10^5$, and Colebrook gives $f = 0.0170$. $\Delta p = 0.0170 \times 75 \times 15 = 19.1$ Pa. With $Q = 0.9$ m³/s the air receives 17 W and the fan needs 29 W. The bends of such a duct, with $K \approx 1$ each, cost 15 Pa apiece and matter as much as its length.

</details>

## References

- F. M. White, *Fluid Mechanics*, 8th ed., McGraw-Hill Education, 2016.
- L. F. Moody, "Friction factors for pipe flow", *Transactions of the ASME* 66, 671–684, 1944.
- C. F. Colebrook, "Turbulent flow in pipes, with particular reference to the transition region between the smooth and rough pipe laws", *Journal of the Institution of Civil Engineers* 11, 1939.
- B. R. Munson, D. F. Young, T. H. Okiishi, W. W. Huebsch, *Fundamentals of Fluid Mechanics*, 6th ed., Wiley, 2009.
