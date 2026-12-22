# Compressible Flow

When does it matter that air can be squeezed? As long as it moves at less than about a third of the speed of sound, hardly at all. Beyond that, speed, pressure, density and temperature all change together, and effects appear that have no counterpart in water: a nozzle that must widen to go faster, waves that turn into shocks, pipes that refuse to carry more air however hard one pulls.

These notes develop the theory for one-dimensional flow and for the simplest two-dimensional waves. The gas is air with constant specific heats, and each note says where that model fails.

## Reading Order

1. [Thermodynamics of Compressible Flow](thermodynamics.md) introduces enthalpy, entropy, and the total temperature and pressure that are used to keep account of energy and losses in all later notes.
2. [Speed of Sound and Mach Number](speed_of_sound.md) derives $a = \sqrt{\gamma R T}$, explains the Mach cone and the sonic boom, and shows where the rule "incompressible below $M = 0.3$" comes from.
3. [Isentropic Flow](isentropic_flow.md) follows gas through a nozzle, explains choking, and shows what happens when the back pressure does not suit the nozzle.
4. [Shock Waves and Expansion Fans](shock_waves.md) derives the jump across normal and oblique shocks, what it costs in total pressure, and the gentle turning of a stream around a corner.
5. [Fanno and Rayleigh Flow](rayleigh_fanno.md) replaces the changing area by wall friction or heat, both of which drive the flow to Mach 1 and can choke it.

The first two are needed for everything else. The third and fourth belong together, because a nozzle running off its design point contains shocks.

## Connections

- The equations behind these notes are in [Continuity](../governing_equations/continuity.md), [Energy](../governing_equations/energy.md) and [Equation of State](../governing_equations/equation_of_state.md).
- [Bernoulli's Equation](../inviscid_flow/bernoulli.md) is the low-speed limit, and [Pipe Flow](../internal_flow/pipes.md) the source of the friction factor.
- [Riemann Solvers and Godunov Methods](../../numerical/fvm/riemann_solvers.md) shows how finite-volume codes capture shocks. The [Sod shock tube](../../../scripts/simulations/sod_shock_tube/), the [forward-facing step](../../../scripts/simulations/supersonic_forward_facing_step/) and the [Mach cone](../../../scripts/simulations/mach_cone_moving_source/) can be run as animations.

## References

- Anderson, J. D., *Modern Compressible Flow: With Historical Perspective*, 3rd ed., McGraw-Hill, 2003.
- Liepmann, H. W., and Roshko, A., *Elements of Gasdynamics*, Wiley, 1957 (reprinted by Dover).
- Ames Research Staff, *Equations, Tables, and Charts for Compressible Flow*, NACA Report 1135, 1953.
