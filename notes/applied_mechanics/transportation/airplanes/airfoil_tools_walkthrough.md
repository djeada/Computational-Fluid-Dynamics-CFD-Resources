# Reading Airfoil Polars with Airfoil Tools

You are building a model glider with a wing chord of 20 cm, to fly at 10 m/s, and you need an airfoil. You could derive one. You could also open [airfoiltools.com](http://airfoiltools.com), where some 1600 sections are stored together with computed curves of their lift, drag and moment, and pick one before lunch.

The site is free, quick and very useful. It is also easy to misread. The section with the best numbers on the screen may be a poor choice for your wing, because the numbers belong to a different size of wing, or to no wing at all. This note walks through one selection and points at the traps along the way. What the shapes themselves do is explained in [Airfoil Design](airfoil_design.md).

## First the Reynolds Number

Before looking at any curve, we must know which curve to look at. The behaviour of a section depends on its [Reynolds number](reynolds_number.md), $Re = Vc/\nu$. With $\nu = 1.48\times10^{-5}$ m²/s for air at ordinary temperature,

$$
Re = \frac{10 \times 0.20}{1.48\times10^{-5}} = 1.35\times10^5
$$

The site offers ready-made curves for $Re$ = 50 000, 100 000, 200 000, 500 000 and 1 000 000. Our glider lies between the second and the third, so we shall have to look at both. A light aircraft at 5 million is beyond the last one, and an airliner at 30 million far beyond. For them the wind-tunnel data of Abbott and von Doenhoff, or one's own calculation, are the better source.

## Five Plots of One Section

On the site, the search page filters the sections by name, thickness and camber. Behind each name there is a page with the shape, its coordinates as a text file, and the polars. The name of the file ends in `-il` for sections that come from the collection of the University of Illinois.

Let us take NACA 2412 as an example. The solid lines below are the values published on the site for two Reynolds numbers. The dashed ones are a cruder estimate by the script of this repository.

![Drag polar, lift curve and lift-to-drag ratio of NACA 2412 at Reynolds numbers of 200 000 and one million](../../../../scripts/algorithms/airplane_thin_airfoil_and_polar/airplane_section_polars.png)

The left plot is the **drag polar**, lift upward and drag to the right. Read it by choosing the lift you need and going across to the drag you must pay. At $c_l = 0.71$ (an angle of $4^\circ$) the section pays 0.0071 at a million, but 0.0114 at 200 000. A line from the origin that just touches the curve finds the best ratio of the two.

The middle plot is the **lift curve**. In attached flow it rises by about 0.1 per degree. It crosses zero at about $-2^\circ$, bends, and has its maximum at the stall: 1.33 at $14.3^\circ$ for the lower Reynolds number, 1.58 at $16.5^\circ$ for the higher. Small kinks and bumps in such curves are usually signs of a laminar separation bubble.

The right plot shows $c_l/c_d$. Its peak is the number everyone looks at: 67 at one Reynolds number and 101 at the other. Look at the width of the peak too. A glider flies slowly in rising air and fast between, and a broad hill serves it better than a sharp summit.

Two more plots appear on the site. Drag against angle holds nothing new, but it shows clearly where the drag starts to climb. The **moment** about the quarter chord should be a nearly horizontal line, at about $-0.05$ for this section and at zero for a symmetric one. Where it suddenly bends, the flow has separated.

## What the Numbers Are

Nobody measured these curves. They come from the program **XFOIL** (Drela, 1989), which couples a panel method for the outer flow with a calculation of the boundary layer and repeats both until they agree. It was run for incompressible flow, in two dimensions.

XFOIL also has to decide where the boundary layer turns turbulent. It follows the growth of small waves in the layer, and declares it turbulent when they have been amplified by a factor $e^{N}$, with $N$ called $N_{crit}$. The site has two settings. $N_{crit} = 9$ stands for a smooth wing in quiet air. $N_{crit} = 5$ stands for disturbed air, and serves as a stand-in for a surface that is not quite clean.

![Best lift-to-drag ratio of NACA 2412 against Reynolds number for two transition settings, and the ratio left over for a finite wing](../../../../scripts/algorithms/airplane_thin_airfoil_and_polar/airplane_polar_to_wing.png)

In the left panel the two settings part company at high Reynolds numbers. At a million the smooth wing reaches 101 and the disturbed one 87, because early transition means more turbulent friction. At 50 000 the order is reversed, 32.5 against 34.6. There the laminar layer is about to separate, and turbulence helps it to hold on. This is the reason why model builders glue strips of zigzag tape on a wing.

So the comparison of the two settings is a test of character. If a section loses half its advantage between $N_{crit} = 9$ and 5, it will lose it to the first swarm of flies.

## From the Section to the Wing

The right panel shows the most common misreading. The gray line is the section at a million, with its proud 101 at $c_l = 0.75$. Put the same section on a real wing, and the induced drag must be added ([How Airplanes Fly](how_airplanes_work.md#what-the-air-gets-in-return)):

```math
C_D = c_d + \frac{C_L^2}{\pi e\,AR}
```

For a glider wing with an aspect ratio of 20 the best ratio is 48. For a wing with 7.5 it is 30, and fuselage and tail are still missing. The best lift coefficient has moved too, from 0.75 to 0.50 and 0.34. Whoever chooses a section by the height of its peak, and designs the wing to fly at that lift, ends up at the wrong place on every curve.

What counts is the drag at the lift coefficients where the wing will really work. For the model glider, with a mass of 0.6 kg and a wing area of 0.36 m², that is

$$
C_L = \frac{2W}{\rho V^2S} = \frac{2 \times 5.89}{1.225 \times 10^2 \times 0.36} = 0.27
$$

at 10 m/s, and 0.74 at 6 m/s, where $Re$ is only 81 000. A good section has low drag at the first value and has not yet stalled at the second.

## Making a Shortlist

With the range of $Re$ and of $C_L$ in hand, the rest is orderly. Filter by thickness, for the spar has to fit in, and by camber, about 2 to 4% for a machine that spends its life at moderate lift. Lay four or five candidates over each other on the comparison page. Compare the drag at your own lift coefficients, then the behaviour near the stall, then the moment (the tail has to balance it, and pays drag for it), and finally the two values of $N_{crit}$. Some old acquaintances to start from:

| Section | Character | Often used for |
| --- | --- | --- |
| NACA 0012 | symmetric | tails, aerobatic aircraft, testing of CFD codes |
| NACA 2412 | mild camber, gentle stall | light aircraft |
| NACA 4412 | more camber, more lift and moment | slow aircraft, test case |
| NACA 23012 | camber far forward, small moment, abrupt stall | light aircraft, older transports |
| Clark Y | 11.7% thick with 3.4% camber, almost flat below | historic aircraft, models built on a flat board |
| NACA $63_2$-415 | laminar over a long front part | smooth wings, wind turbines |
| Eppler, Selig and Wortmann sections | made for low Reynolds numbers | models, sailplanes, small drones |

The Clark Y is a nice example of size. Its best $c_l/c_d$ on the site is 30 at a Reynolds number of 50 000 and 115 at a million.

## Where Not to Believe the Curves

The numbers are best for attached flow at moderate Reynolds numbers, where XFOIL agrees with good wind-tunnel tests to within several percent. Confidence should fade in four directions.

Near and beyond the stall the method is outside its assumptions, and it usually promises too much lift. Below about 100 000 everything hangs on the separation bubble, and it is wise to look for measurements such as those of Selig and his colleagues. Above a Mach number of about 0.3 the air is compressible, which these curves ignore. And a section is not a wing. Twist, taper, tips and joints are all missing.

A shortlist from the site is therefore a beginning. The next step is to download the coordinates and run XFOIL, or a two-dimensional CFD calculation, at the exact Reynolds number.

## Related Scripts

- [Thin-Airfoil Theory, Panel Method and Drag Polar](../../../../scripts/algorithms/airplane_thin_airfoil_and_polar/): makes both figures, and estimates polars for any four-digit section.
- [NACA 4-Digit Airfoil Profile](../../../../scripts/plots/airfoil_profile/): draws the shapes behind the numbers.
- [Reynolds Numbers of Flyers](../../../../scripts/plots/airplane_reynolds_number_scale/): helps to find the right column.

## Exercises

**Exercise 1.** Which of the site's Reynolds numbers would you use for a full-size glider with a chord of 0.9 m at 25 m/s? In which direction will the real values differ from what you read? Use $\nu = 1.48\times10^{-5}$ m²/s.

<details>
<summary>Answer</summary>

$Re = 25 \times 0.9/1.48\times10^{-5} = 1.52\times10^6$. The nearest is 1 000 000. At the real value the drag will be a little lower and the largest lift a little higher.

</details>

**Exercise 2.** A section shows $c_l = 0.8$ with $c_d = 0.008$. It is used on a wing with $AR = 20$ and $e = 0.9$. Find the ratio of lift to drag of the wing. How much would a section with 10% less drag improve it?

<details>
<summary>Answer</summary>

$C_{Di} = 0.64/(\pi \times 0.9 \times 20) = 0.0113$, so $C_D = 0.0193$ and $L/D = 41$, not 100. With $c_d = 0.0072$ it becomes $0.8/0.0185 = 43$. Ten percent on the section is worth four on the wing at this lift.

</details>

**Exercise 3.** From the values in the text, what is the best $c_l/c_d$ of NACA 2412 at $Re = 1.35\times10^5$? Interpolate on a logarithmic scale between 50 at 100 000 and 66.6 at 200 000, and say why the result is uncertain.

<details>
<summary>Answer</summary>

$\ln 1.35/\ln 2 = 0.433$, so the estimate is $50 + 0.433 \times 16.6 = 57$. In this range the bubble shrinks quickly as the Reynolds number grows, and the curves need not follow a simple law between two of them. It would be better to run XFOIL once at the right value.

</details>

**Exercise 4.** Why would NACA 0012 be a poor choice for a supersonic aircraft, although it is symmetric and well tested?

<details>
<summary>Answer</summary>

In supersonic flow a body makes [shock waves](../../../fluid_mechanics/compressible_flow/shock_waves.md), and the wave drag of a thin section grows with the square of its thickness. A 12% section has 9 times the wave drag of a 4% one. Its round nose also pushes a strong, detached shock ahead of it. Nothing on the site warns of this, because all its curves are for incompressible flow.

</details>

## References

- Drela, M., "XFOIL: An analysis and design system for low Reynolds number airfoils", in Mueller, T. J. (ed.), *Low Reynolds Number Aerodynamics*, Lecture Notes in Engineering, vol. 54, Springer, 1989, pp. 1–12.
- Drela, M., and Youngren, H., *XFOIL 6.9 User Primer*, MIT Department of Aeronautics and Astronautics, 2001.
- Selig, M. S., Guglielmo, J. J., Broeren, A. P., and Giguère, P., *Summary of Low-Speed Airfoil Data*, Vol. 1, SoarTech Publications, 1995.
- Abbott, I. H., and von Doenhoff, A. E., *Theory of Wing Sections: Including a Summary of Airfoil Data*, Dover, 1959.
- Anderson, J. D., Jr., *Fundamentals of Aerodynamics*, 6th ed., McGraw-Hill Education, 2017.
