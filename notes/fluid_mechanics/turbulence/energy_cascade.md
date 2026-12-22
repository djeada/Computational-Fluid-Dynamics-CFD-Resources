# Energy Cascade

Stir a cup of coffee and stop. Within seconds the swirl breaks up, and within a minute the liquid is nearly still. The energy of the spoon has become heat. Viscosity did that, yet viscosity acting on a swirl the size of the cup would need about a quarter of an hour. Something must have carried the energy to much smaller motions, where viscosity works fast.

That something is the **energy cascade**. Large eddies are unstable and break into smaller ones, which break into smaller ones still, until the eddies are so small that viscosity smears them out. L. F. Richardson put it in a rhyme in 1922: "Big whorls have little whorls that feed on their velocity, and little whorls have lesser whorls and so on to viscosity." This note finds how small the smallest eddies are, how the energy is spread over the sizes in between, and what it costs to compute them all.

## The Rate Is Set at the Top

A large eddy of size $\ell_0$ and velocity $u_0$ carries kinetic energy of order $u_0^2$ per unit mass. Experiments show that it breaks up in about one turnover time, $\tau_0 = \ell_0/u_0$. It therefore passes on energy at the rate $u_0^2/\tau_0$. In a steady state everything that enters the cascade must be turned into heat at the bottom, so the **dissipation rate** is

$$
\varepsilon \sim \frac{u_0^3}{\ell_0}
$$

in watts per kilogram, or $\text{m}^2/\text{s}^3$. Viscosity does not appear. Measurements and simulations confirm that $`\varepsilon\,\ell_0/u_0^3`$ settles to a constant of order one at high Reynolds number.

This looks odd beside the exact definition $\varepsilon = 2\nu\langle s_{ij}s_{ij}\rangle$, where $s_{ij}$ is the strain rate of the fluctuations, because that contains $\nu$ explicitly. There is no contradiction. If the fluid is made less viscous, the cascade runs on to smaller eddies with steeper gradients, until the product is the same as before. Viscosity decides where the cascade ends, not how much energy flows through it.

For the coffee, take $\ell_0 = 3\ \text{cm}$, $u_0 = 0.1\ \text{m/s}$ and the viscosity of water, $\nu = 10^{-6}\ \text{m}^2/\text{s}$. The turnover time is $0.3\ \text{s}$. Viscous diffusion across the same distance would take $\ell_0^2/\nu = 900\ \text{s}$. The ratio of the two times is the Reynolds number $Re = u_0\ell_0/\nu = 3000$.

## The Smallest Eddies

In 1941 A. N. Kolmogorov turned the picture into a theory, on the basis of three assumptions that hold at high Reynolds number.

1. The small eddies are isotropic. After many steps down the cascade they have forgotten the direction of the mean flow and the shape of the walls.
2. Their statistics depend only on the energy supply $\varepsilon$ and the viscosity $\nu$, in the same way in every flow.
3. For eddies much smaller than $\ell_0$ but still too large to feel viscosity, only $\varepsilon$ matters.

The second assumption settles the smallest scales by dimensions alone. From $\nu$ ($\text{m}^2/\text{s}$) and $\varepsilon$ ($\text{m}^2/\text{s}^3$) one can form exactly one length, one velocity and one time:

$$
\eta = \left(\frac{\nu^3}{\varepsilon}\right)^{1/4},
\qquad u_\eta = (\nu\varepsilon)^{1/4},
\qquad \tau_\eta = \left(\frac{\nu}{\varepsilon}\right)^{1/2}
$$

These are the **Kolmogorov scales**. Their Reynolds number $`u_\eta\,\eta/\nu`$ is exactly one: at this size viscosity and inertia are equally strong, and the cascade has to stop. Insert $\varepsilon = u_0^3/\ell_0$ to compare them with the large eddies:

$$
\frac{\ell_0}{\eta} = Re^{3/4},
\qquad \frac{u_0}{u_\eta} = Re^{1/4},
\qquad \frac{\tau_0}{\tau_\eta} = Re^{1/2}
$$

| $Re$ | $\ell_0/\eta$ | $u_0/u_\eta$ | $\tau_0/\tau_\eta$ |
| --: | --: | --: | --: |
| $10^3$ | 178 | 5.6 | 32 |
| $10^4$ | 1,000 | 10 | 100 |
| $10^5$ | 5,620 | 17.8 | 316 |
| $10^6$ | 31,600 | 31.6 | 1,000 |

The smallest eddies are weak, but they turn over quickly, and their velocity gradient $1/\tau_\eta$ is larger than that of the big eddies by $Re^{1/2}$. Energy lives in the large eddies; gradients live in the small ones. In the coffee, $\varepsilon = 0.033\ \text{W/kg}$, $\eta = 74\ \mu\text{m}$, the width of a hair, and $\tau_\eta = 5.5\ \text{ms}$.

For an eddy of size $\ell$ in between, the third assumption leaves only one possible velocity and one time:

$$
u(\ell) \sim (\varepsilon\ell)^{1/3},
\qquad \tau(\ell) \sim \left(\frac{\ell^2}{\varepsilon}\right)^{1/3}
$$

Small eddies turn over faster than the large ones that feed them. They adjust to the supply almost at once, which is why they can be universal.

## The Five-Thirds Law

Let $E(\kappa)$ be the energy spectrum, the energy per unit mass and unit wavenumber, so that its integral is the turbulent kinetic energy $k$. Between the largest and the smallest eddies it can depend only on $\varepsilon$ and $\kappa$. Try $`E = C\,\varepsilon^a\kappa^b`$. The units of $E$ are $\text{m}^3/\text{s}^2$. Matching seconds gives $2 = 3a$, matching metres gives $3 = 2a - b$, and therefore

```math
E(\kappa) = C\,\varepsilon^{2/3}\kappa^{-5/3},
\qquad C \approx 1.5
```

This is the **Kolmogorov spectrum**, and the range where it holds is the **inertial subrange**. Dimensions give the exponent; the constant comes from experiment. A probe measures the one-dimensional spectrum along a line, which has the same slope with the constant $\frac{18}{55}C \approx 0.49$ (see [Turbulence Statistics](./statistics.md)).

Pope (2000) extends the law to all eddies with two factors, one that bends it down at the energy-containing eddies and one that cuts it off at the viscous ones:

```math
E(\kappa) = C\,\varepsilon^{2/3}\kappa^{-5/3}
\left(\frac{\kappa L}{\sqrt{(\kappa L)^2 + c_L}}\right)^{11/3}
\exp\left(-5.2\left[\left((\kappa\eta)^4 + c_\eta^4\right)^{1/4} - c_\eta\right]\right),
\qquad L = \frac{k^{3/2}}{\varepsilon}
```

The constants $c_L$ and $c_\eta$ are not free. They follow from the two requirements that $E$ integrates to $k$ and $2\nu\kappa^2E$ to $\varepsilon$; at high Reynolds number they approach $6.78$ and $0.40$. This is a fit to many experiments, not a theory, but it lets us put numbers on the cascade.

![Model spectra at three Reynolds numbers in Kolmogorov units, and the distribution of energy and dissipation over the scales](../../../scripts/plots/turbulence_model_spectrum/model_spectrum.png)

On the left, spectra for three Reynolds numbers are plotted in Kolmogorov units. The small eddies fall on one curve, as the second assumption demands. A higher Reynolds number adds nothing at the small end; it lengthens the straight part and pushes the large eddies away. The label is $R_\lambda$, the Reynolds number usually quoted for homogeneous turbulence, with $Re_L = k^2/(\varepsilon\nu) = 3R_\lambda^2/20$.

On the right, the spectra at $R_\lambda = 1000$ are multiplied by $\kappa$, so that equal areas mean equal shares. The two humps hardly overlap. Half the dissipation comes from $\kappa\eta < 0.34$, and 80% of it from between $0.10$ and $0.72$, which means wavelengths $2\pi/\kappa$ from about $9$ to $65$ Kolmogorov lengths. The dissipation spectrum itself peaks at $\kappa\eta = 0.26$. So $\eta$ is the scale of the dissipating eddies, but most of them are ten or more times larger.

How much Reynolds number does a clear five-thirds range take? In the model, $E$ stays within 10% of the pure law over a factor of 2 in wavenumber at $R_\lambda = 40$, 19 at $R_\lambda = 200$ and 200 at $R_\lambda = 1000$. Many laboratory flows have no proper inertial range.

### The Same Law in Physical Space

The energy law has a counterpart for the velocity difference $\Delta u = u_1(\mathbf{x} + r\mathbf{e}_1) - u_1(\mathbf{x})$ between two points. In the inertial range

```math
\langle (\Delta u)^2 \rangle = C_2\,(\varepsilon r)^{2/3},
\quad C_2 \approx 2.0,
\qquad\qquad
\langle (\Delta u)^3 \rangle = -\frac{4}{5}\,\varepsilon\, r
```

The second relation, **Kolmogorov's four-fifths law**, needs no dimensional guess. It follows from the Navier–Stokes equations for isotropic turbulence at high Reynolds number. Its minus sign gives the cascade a direction: on average the energy flows toward small scales.

## Worked Example: Eddies in a Water Main

Water, $\nu = 10^{-6}\ \text{m}^2/\text{s}$, flows at $U_b = 2\ \text{m/s}$ through a smooth pipe of diameter $D = 0.1\ \text{m}$. How small are its eddies?

**Dissipation from the pressure drop.** The Reynolds number is $2\times10^5$, and Prandtl's smooth-pipe law gives a friction factor $f = 0.0156$ (see [Pipe Flow](../internal_flow/pipes.md)). In steady flow all the pumping power becomes heat. Per unit mass that is

```math
\varepsilon = \frac{\Delta p}{L}\,\frac{U_b}{\rho} = \frac{f\,U_b^3}{2D} = \frac{0.0156 \times 8}{0.2} = 0.63\ \text{W/kg}
```

**Kolmogorov scales.**

```math
\eta = \left(\frac{10^{-18}}{0.63}\right)^{1/4} = 36\ \mu\text{m},
\qquad u_\eta = 0.028\ \text{m/s},
\qquad \tau_\eta = 1.3\ \text{ms}
```

Most of the dissipation then happens at wavelengths from $9\eta$ to $65\eta$, about $0.3$ to $2.3\ \text{mm}$.

**Large eddies.** The fluctuations are roughly a tenth of the bulk velocity, $u_0 \approx 0.2\ \text{m/s}$, so $\ell_0 \sim u_0^3/\varepsilon = 13\ \text{mm}$. Their Reynolds number is $u_0\ell_0/\nu = 2600$, far below that of the pipe, and $\ell_0/\eta = 2600^{3/4} = 360$. Taking $D$ and $U_b$ instead would have given $9500$. The separation of scales depends on the eddies, not on the pipe. In terms of the spectrum above, $k = \frac32u_0^2 = 0.06\ \text{m}^2/\text{s}^2$ gives $R_\lambda \approx 200$, the middle curve.

**How good is the average?** Not all the power passes through the cascade. Close to the wall the mean velocity gradient is so steep that viscosity turns mean-flow energy into heat directly, and for this pipe that takes about 40% of the total ([RANS Equations](./rans_equations.md) shows why). What remains is concentrated near the wall too. Halfway to the centre the local rate is only of order $0.03\ \text{W/kg}$. Fortunately $\eta$ depends on the fourth root: a rate almost twenty times smaller gives $\eta \approx 74\ \mu\text{m}$, twice the value above. A rough $\varepsilon$ is good enough for a fair $\eta$.

## The Cost of Resolving Everything

A direct numerical simulation (DNS) computes every eddy without a model. Its grid must span several large eddies and resolve the small ones, so the number of points per direction grows like $\ell_0/\eta \sim Re^{3/4}$ and the total like $Re^{9/4}$. The time step is limited as well: a grid cell must not be crossed in one step, so $\Delta t \sim \eta/u_0$, and a run over a few turnover times takes another $\ell_0/\eta \sim Re^{3/4}$ steps. Altogether,

$$
\text{cost} \sim Re^{9/4} \times Re^{3/4} = Re^3
$$

The model spectrum supplies the constants. Following Pope, take a cubic box of eight integral scales $L_{11}$, resolve wavenumbers up to $\kappa_{max}\eta = 1.5$ (a grid spacing of about $2\eta$), run for four times $k/\varepsilon$, and limit the time step so that an eddy crosses a twentieth of a cell. With 1000 arithmetic operations per point and step:

![Grid points and run time of a direct simulation of isotropic turbulence against Reynolds number](../../../scripts/plots/turbulence_model_spectrum/dns_cost.png)

| $R_\lambda$ | $Re_L$ | points per side | time steps | time at $10^{15}$ operations per second |
| --: | --: | --: | --: | --: |
| 40 | 240 | 169 | 2,300 | 11 ms |
| 200 | 6,000 | 1,263 | 26,000 | 52 s |
| 1000 | 150,000 | 12,836 | 291,000 | 7.1 days |

The dashed line, $`4.4\,Re_L^{9/4}`$, is the limit for high Reynolds number. The assumed operation count is a round number, and real codes reach only a part of the nominal speed of a machine, so read the times as orders of magnitude. The slope is what matters. Twice the Reynolds number costs eight times as much, and ten times the Reynolds number a thousand times.

These figures are for a box of turbulence without walls. For the pipe above, a rectangular block of $D \times D \times 5D$ with a spacing of $2\eta = 71\ \mu\text{m}$ would need $1.4\times10^{10}$ points, for a flow that is modest by engineering standards. Flows along walls need extra resolution there. This is the reason for the models in [Turbulence Modeling](./modeling.md).

## Limits of the Theory

Kolmogorov's argument uses a single mean value of $\varepsilon$, but dissipation is not spread evenly. It is concentrated in thin, intense structures, and more so at higher Reynolds number. This intermittency barely changes the five-thirds law, but it changes the statistics of rare events. The theory predicts $\langle (\Delta u)^p\rangle \propto r^{p/3}$, and measured exponents fall clearly below $p/3$ for large $p$.

Two-dimensional turbulence is a different subject. The breakup of eddies relies on vortices being stretched, and in two dimensions they cannot be. Energy then flows to *larger* scales, while the squared vorticity flows to smaller ones with $E \propto \kappa^{-3}$ (Kraichnan, 1967). A two-dimensional simulation shows vortices merging, not breaking up, so it is not a cheap substitute for a three-dimensional one.

## Related Scripts

- [Model Spectrum of Turbulence](../../../scripts/plots/turbulence_model_spectrum/): evaluates the spectrum of this note, the shares of energy and dissipation, and the cost of DNS.
- [kelvin_helmholtz_instability](../../../scripts/simulations/kelvin_helmholtz_instability/): a shear layer that rolls up into vortices, the way mean shear creates large eddies. The simulation is two-dimensional, so it shows vortices merging, not the cascade described here.
- [Decaying 2D Turbulence](../../../scripts/simulations/decaying_2d_turbulence/): simulates freely decaying two-dimensional turbulence in a periodic box, with energy moving to larger scales.
- [laminar_vs_turbulent_pipe](../../../scripts/plots/laminar_vs_turbulent_pipe/): laminar and turbulent mean velocity profiles in a pipe, the setting of the worked example.

## Exercises

**Exercise 1.** In the atmosphere near the ground $\varepsilon$ ranges from $10^{-3}$ to $10^{-2}\ \text{W/kg}$, and $\nu = 1.5\times10^{-5}\ \text{m}^2/\text{s}$. Compute $\eta$ and $\tau_\eta$ at both ends. In a wind of $5\ \text{m/s}$, how fast does the smallest eddy pass a fixed sensor?

<details>
<summary>Answer</summary>

For $10^{-3}$: $\eta = (3.375\times10^{-15}/10^{-3})^{1/4} = 1.36$ mm and $\tau_\eta = 0.12$ s. For $10^{-2}$: $\eta = 0.76$ mm and $\tau_\eta = 0.039$ s. An eddy of size $\eta$ is carried past the sensor in $\eta/U = 0.27$ or $0.15$ ms, hundreds of times faster than it turns over. The sensor needs a bandwidth of kilohertz because of the wind, not because of the eddies.

</details>

**Exercise 2.** A hot wire in a flow at $10\ \text{m/s}$ measures the one-dimensional spectrum $E_{11} = 2.0\times10^{-4}\ \text{m}^3/\text{s}^2$ at $\kappa_1 = 100\ \text{rad/m}$, inside the inertial range. Estimate $\varepsilon$. At what frequency was this measured?

<details>
<summary>Answer</summary>

Invert $`E_{11} = 0.49\,\varepsilon^{2/3}\kappa_1^{-5/3}`$:

```math
\varepsilon = \left(\frac{2.0\times10^{-4} \times 100^{5/3}}{0.49}\right)^{3/2} = 0.82\ \text{W/kg}
```

The frequency is $f = \kappa_1U/(2\pi) = 159$ Hz. In practice one plots $\kappa_1^{5/3}E_{11}$ and reads off the height of the plateau.

</details>

**Exercise 3.** A DNS at one Reynolds number takes a week. How long would it take, on the same machine, at twice and at ten times the Reynolds number? By what factor does the memory grow?

<details>
<summary>Answer</summary>

The cost grows by $2^3 = 8$, to 8 weeks, and by $10^3$, to about 19 years. Memory follows the number of points: factors of $2^{9/4} = 4.8$ and $10^{9/4} = 178$.

</details>

**Exercise 4.** Show that the five-thirds spectrum agrees with $u(\ell) \sim (\varepsilon\ell)^{1/3}$: compute the energy in all wavenumbers above $\kappa = 1/\ell$.

<details>
<summary>Answer</summary>

```math
\int_\kappa^\infty C\varepsilon^{2/3}\kappa'^{-5/3}\,
d\kappa' = \frac{3}{2}C\,\varepsilon^{2/3}\kappa^{-2/3} = 2.25\,(\varepsilon\ell)^{2/3}
```

This is $u(\ell)^2$ up to a factor of order one. (The integral continues the inertial range to infinity, which is harmless because little energy lies beyond it.)

</details>

## References

- S. B. Pope, *Turbulent Flows*, Cambridge University Press, 2000. Chapter 6 for the scales and the model spectrum, chapter 9 for the cost of DNS.
- U. Frisch, *Turbulence: The Legacy of A. N. Kolmogorov*, Cambridge University Press, 1995.
- H. Tennekes, J. L. Lumley, *A First Course in Turbulence*, MIT Press, 1972.
- A. N. Kolmogorov, "The local structure of turbulence in incompressible viscous fluid for very large Reynolds numbers", *Doklady Akademii Nauk SSSR* 30, 1941. English translation reprinted in *Proceedings of the Royal Society of London A* 434, 1991.
- L. F. Richardson, *Weather Prediction by Numerical Process*, Cambridge University Press, 1922.
