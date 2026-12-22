"""Variable-mass dynamics of a vertically launched rocket: Tsiolkovsky, gravity and drag losses.

The momentum balance of a body that ejects mass at speed v_e relative to
itself, m dv/dt = mdot v_e - m g - D, is integrated with scipy's RK45 for a
1000 kg single-stage rocket burning 700 kg of propellant at 10 kg/s
(v_e = 2500 m/s, thrust 25 kN). The ideal velocity v_e ln(m0/m) of the rocket
equation, the closed-form solution with constant gravity and the numerical
solution with quadratic drag in an exponential atmosphere are compared, and
the burnout speed is split into the ideal increment, the gravity loss and the
drag loss. The same rocket is then flown with other burn rates: a slow burn
loses more to gravity, a fast one more to drag.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

GRAVITY = 9.81  # g, taken constant (m/s^2)
INITIAL_MASS = 1000.0  # m0 (kg)
PROPELLANT_MASS = 700.0  # (kg)
MASS_FLOW = 10.0  # mdot (kg/s)
EXHAUST_SPEED = 2500.0  # v_e relative to the rocket (m/s)
DRAG_COEFFICIENT = 0.4  # C_d based on the frontal area
DIAMETER = 0.5  # (m)
SEA_LEVEL_DENSITY = 1.225  # rho_0 (kg/m^3)
SCALE_HEIGHT = 8500.0  # H of the exponential atmosphere rho = rho_0 exp(-h/H) (m)
BURN_TIME = PROPELLANT_MASS / MASS_FLOW  # t_b (s)


def mass(t, flow=MASS_FLOW):
    """Rocket mass (kg) during the burn."""
    return INITIAL_MASS - flow * np.asarray(t)


def ideal_speed(t):
    """Rocket equation without gravity or drag, v = v_e ln(m0/m)."""
    return EXHAUST_SPEED * np.log(INITIAL_MASS / mass(t))


def gravity_only(t, g=GRAVITY):
    """Closed-form speed and altitude with constant gravity and no drag."""
    t = np.asarray(t, dtype=float)
    m = mass(t)
    v = EXHAUST_SPEED * np.log(INITIAL_MASS / m) - g * t
    h = (
        EXHAUST_SPEED / MASS_FLOW * (INITIAL_MASS - m - m * np.log(INITIAL_MASS / m))
        - 0.5 * g * t**2
    )
    return v, h


def rhs(t, state, g, drag, flow=MASS_FLOW):
    """State (h, v, gravity loss, drag loss); mass is known in closed form."""
    h, v, _, _ = state
    m = mass(t, flow)
    area = np.pi * DIAMETER**2 / 4.0
    rho = SEA_LEVEL_DENSITY * np.exp(-max(h, 0.0) / SCALE_HEIGHT)
    d = 0.5 * rho * DRAG_COEFFICIENT * area * v * abs(v) if drag else 0.0
    thrust = flow * EXHAUST_SPEED
    return [v, (thrust - d) / m - g, g, d / m]


def burn(g=GRAVITY, drag=True, n=141, flow=MASS_FLOW):
    """Integrate from lift-off to burnout; return times and the state history."""
    if flow * EXHAUST_SPEED < INITIAL_MASS * g:
        raise ValueError("the thrust is below the weight: the rocket does not lift off")
    end = PROPELLANT_MASS / flow
    t = np.linspace(0.0, end, n)
    sol = solve_ivp(
        rhs,
        (0.0, end),
        [0.0, 0.0, 0.0, 0.0],
        args=(g, drag, flow),
        t_eval=t,
        rtol=1e-10,
        atol=1e-8,
    )
    return sol.t, sol.y


def loss_study(ratios=None):
    """Gravity and drag loss (m/s) at burnout against the lift-off thrust-to-weight ratio."""
    ratios = np.linspace(1.2, 6.0, 49) if ratios is None else np.asarray(ratios)
    losses = [
        burn(n=2, flow=r * INITIAL_MASS * GRAVITY / EXHAUST_SPEED)[1][2:, -1]
        for r in ratios
    ]
    return ratios, *np.array(losses).T


def make_figure():
    """Draw the speed history and the burnout speed budget."""
    fig, (left, right) = plt.subplots(
        1, 2, figsize=(11.5, 4.7), gridspec_kw={"width_ratios": [1.2, 1.0]}
    )
    t = np.linspace(0.0, BURN_TIME, 400)
    t_n, s_g = burn(drag=False, n=15)
    t_d, s_d = burn(drag=True)
    left.plot(t, ideal_speed(t), color=C.blue, label="free space")
    left.plot(t, gravity_only(t)[0], color=C.orange, label="with gravity")
    left.plot(t_n, s_g[1], "o", color=C.orange, ms=5)
    left.plot(t_d, s_d[1], color=C.red, label="with gravity and air")
    left.legend(loc="upper left", fontsize=11)
    left.set(
        xlabel="time (s)",
        ylabel="speed (m/s)",
        title=f"Speed during the {BURN_TIME:.0f} s burn",
        xlim=(0.0, BURN_TIME),
        ylim=(0.0, None),
    )

    ideal = ideal_speed(BURN_TIME)
    g_loss, d_loss, final = s_d[2, -1], s_d[3, -1], s_d[1, -1]
    names = ["free space", "gravity", "air", "left"]
    values = [ideal, -g_loss, -d_loss, final]
    bottoms = [0.0, ideal - g_loss, final, 0.0]
    colors = [C.blue, C.orange, C.red, C.gray]
    right.bar(names, np.abs(values), bottom=bottoms, color=colors, width=0.6)
    for i, value in enumerate(values):
        top = bottoms[i] + abs(value) + 50.0
        right.text(i, top, f"{value:+.0f}".replace("-", "\u2212"), ha="center")
    right.set(
        ylabel="speed (m/s)",
        title="What is left at burnout",
        ylim=(0.0, 1.12 * ideal),
    )
    right.grid(axis="x", visible=False)
    fig.tight_layout()
    return fig


def plot_burn_rate():
    """Losses against the lift-off thrust-to-weight ratio."""
    ratios, g_loss, d_loss = loss_study()
    total = g_loss + d_loss
    fig, ax = plt.subplots(figsize=(8.5, 4.6))
    ax.plot(ratios, total, color=C.ink)
    ax.plot(ratios, g_loss, color=C.orange)
    ax.plot(ratios, d_loss, color=C.red)
    ax.text(1.95, 1220.0, "both", color=C.ink)
    ax.text(5.2, 380.0, "gravity", color=C.orange)
    ax.text(5.2, 760.0, "air", color=C.red)
    ax.set(
        xlabel="thrust at lift-off / weight",
        ylabel="speed lost (m/s)",
        title="Slow burns lose to gravity, fast ones to the air",
        xlim=(1.0, 6.0),
        ylim=(0.0, 1800.0),
    )
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    use_note_style()

    thrust = MASS_FLOW * EXHAUST_SPEED
    print(
        f"thrust = {thrust / 1e3:.1f} kN, lift-off T/W = "
        f"{thrust / (INITIAL_MASS * GRAVITY):.2f}, burn time = {BURN_TIME:.0f} s"
    )
    v_g, h_g = gravity_only(BURN_TIME)
    t, s_g = burn(drag=False)
    print(f"ideal burnout speed = {ideal_speed(BURN_TIME):.1f} m/s")
    print(
        f"gravity only: closed form v = {v_g:.2f} m/s, h = {h_g:.1f} m; "
        f"RK45 v = {s_g[1, -1]:.2f} m/s, h = {s_g[0, -1]:.1f} m"
    )
    t, s_d = burn(drag=True)
    print(
        f"gravity and drag: v = {s_d[1, -1]:.1f} m/s, h = {s_d[0, -1]:.0f} m, "
        f"gravity loss = {s_d[2, -1]:.1f} m/s, drag loss = {s_d[3, -1]:.1f} m/s"
    )
    ratios, g_loss, d_loss = loss_study()
    best = np.argmin(g_loss + d_loss)
    print(
        f"smallest loss at T/W = {ratios[best]:.1f}: gravity {g_loss[best]:.0f} m/s, "
        f"drag {d_loss[best]:.0f} m/s"
    )
    finish_figures(
        {
            "dynamics_variable_mass_rocket.png": make_figure(),
            "burn_rate.png": plot_burn_rate(),
        },
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
