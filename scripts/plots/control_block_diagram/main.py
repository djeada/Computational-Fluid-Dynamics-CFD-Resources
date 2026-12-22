"""Block diagram of a feedback loop, and a simulation of the car cruise control it describes.

The diagram shows the reference r, the error e, the controller C(s), the
actuator, the input disturbance d, the plant G(s), the output y, and the sensor
H(s) whose reading is corrupted by noise n before it is compared with the
reference. Below each block, the matching element of a cruise control is named.

The simulation follows the car as it meets a 2 % slope at 25 m/s, with
quadratic air drag: with the throttle fixed, with proportional control, with
proportional-integral control, and with an engine that answers one second late.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch
from scipy.optimize import brentq

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

BLOCK_W, BLOCK_H = 1.9, 1.0  # block size (axis units)
SUM_R = 0.22  # radius of a summing junction
Y_MAIN, Y_FEEDBACK = 2.3, 0.2  # heights of the forward and feedback paths
FONT = 14

CAR_MASS = 1200.0  # m (kg)
CRUISE_SPEED = 25.0  # v0 (m/s)
AIR_DENSITY = 1.2  # rho (kg/m^3)
DRAG_AREA = 0.66  # Cd A (m^2)
GRAVITY = 9.81  # g (m/s^2)
SLOPE = 0.02  # grade of the hill
P_GAIN = 600.0  # Kp of the proportional controller (N per m/s)
PI_GAINS = (940.2, 300.0)  # Kp (N per m/s) and Ki (N/m): zeta = 0.8, wn = 0.5 rad/s
ENGINE_DELAY = 1.0  # delay of the late engine (s)
DT = 0.005  # time step (s)


def linear_damping():
    """b = rho Cd A v0 (N s/m), the slope of the drag curve at the cruising speed."""
    return AIR_DENSITY * DRAG_AREA * CRUISE_SPEED


def hill_force(slope=SLOPE):
    """Force along the road from the weight on the slope (N), negative uphill."""
    return -CAR_MASS * GRAVITY * slope


def simulate_car(kp=0.0, ki=0.0, delay=0.0, t_end=200.0, slope=SLOPE):
    """Speed (m/s) and extra drive force (N) after the car meets the hill at t = 0.

    m dv/dt = F0 + F - rho Cd A v^2 / 2 + d, where F0 balances the drag on the
    level road. The controller sets F = Kp e + Ki int(e) with e = v0 - v, and
    the engine delivers it `delay` seconds later. RK2 (midpoint) with F held
    over a step.
    """
    n, lag = int(round(t_end / DT)), int(round(delay / DT))
    half = 0.5 * AIR_DENSITY * DRAG_AREA
    v = np.full(n + 1, CRUISE_SPEED)
    force = np.zeros(n + 1)
    integral = 0.0

    def rate(speed, f):
        drag = half * (CRUISE_SPEED**2 - speed**2)
        return (f + drag + hill_force(slope)) / CAR_MASS

    for i in range(n):
        source = i - lag
        error = CRUISE_SPEED - v[source] if source >= 0 else 0.0
        integral += ki * error * DT
        force[i] = kp * error + integral
        middle = v[i] + 0.5 * DT * rate(v[i], force[i])
        v[i + 1] = v[i] + DT * rate(middle, force[i])
    force[n] = force[n - 1]
    return np.arange(n + 1) * DT, v, force


def terminal_speed(slope=SLOPE):
    """Speed (m/s) at which the unchanged drive force balances drag and hill."""
    lost = -hill_force(slope) / (0.5 * AIR_DENSITY * DRAG_AREA)
    return np.sqrt(max(CRUISE_SPEED**2 - lost, 0.0))


def critical_gain(delay=ENGINE_DELAY):
    """Proportional gain and frequency at which the late loop oscillates for ever.

    The phase lag atan(w m / b) + w T of Kp exp(-sT) / (m s + b) reaches 180 degrees.
    """
    b = linear_damping()
    w = brentq(
        lambda x: np.arctan(x * CAR_MASS / b) + x * delay - np.pi, 1e-6, np.pi / delay
    )
    return np.hypot(b, CAR_MASS * w), w


def block(ax, x, y, text, color):
    """Rounded box centred at (x, y); returns its left and right edge x."""
    patch = FancyBboxPatch(
        (x - BLOCK_W / 2, y - BLOCK_H / 2),
        BLOCK_W,
        BLOCK_H,
        boxstyle="round,pad=0.02,rounding_size=0.12",
        fc="white",
        ec=color,
        lw=2.4,
    )
    ax.add_patch(patch)
    ax.text(x, y, text, ha="center", va="center", fontsize=FONT)
    return x - BLOCK_W / 2, x + BLOCK_W / 2


def summing_junction(ax, x, y, signs):
    """Circle with the given signs placed at (dx, dy) offsets."""
    ax.add_patch(Circle((x, y), SUM_R, fc="white", ec=C.ink, lw=1.8))
    for sign, (dx, dy) in signs:
        ax.text(x + dx, y + dy, sign, ha="center", va="center", fontsize=FONT + 1)


def arrow(ax, points, label=None, label_at=0, offset=(0.0, 0.15), color=C.ink):
    """Polyline arrow through points; optional label near segment label_at."""
    for (x0, y0), (x1, y1) in zip(points[:-2], points[1:-1]):
        ax.plot([x0, x1], [y0, y1], color=color, lw=1.8)
    ax.add_patch(
        FancyArrowPatch(
            points[-2],
            points[-1],
            arrowstyle="-|>",
            mutation_scale=16,
            lw=1.8,
            color=color,
            shrinkA=0,
            shrinkB=0,
        )
    )
    if label:
        (x0, y0), (x1, y1) = points[label_at], points[label_at + 1]
        ax.text(
            (x0 + x1) / 2 + offset[0],
            (y0 + y1) / 2 + offset[1],
            label,
            ha="center",
            va="bottom",
            fontsize=FONT,
            color=color,
        )


def make_figure():
    """The block diagram."""
    fig, ax = plt.subplots(figsize=(13, 4.9))
    x_sum1, x_c, x_a, x_sum2, x_g, x_out = 1.0, 3.6, 7.2, 9.4, 11.6, 14.6
    summing_junction(ax, x_sum1, Y_MAIN, [("+", (0.05, 0.42)), ("−", (0.32, -0.4))])
    c_l, c_r = block(ax, x_c, Y_MAIN, "Controller\n$C(s)$", C.blue)
    a_l, a_r = block(ax, x_a, Y_MAIN, "Actuator", C.gray)
    summing_junction(ax, x_sum2, Y_MAIN, [("+", (-0.36, 0.3)), ("+", (0.32, 0.36))])
    g_l, g_r = block(ax, x_g, Y_MAIN, "Plant\n$G(s)$", C.gray)
    x_h, x_tap, x_sum3 = 8.3, 13.3, 3.6
    h_l, h_r = block(ax, x_h, Y_FEEDBACK, "Sensor\n$H(s)$", C.gray)
    summing_junction(ax, x_sum3, Y_FEEDBACK, [("+", (0.34, 0.3)), ("+", (0.3, -0.38))])

    arrow(
        ax, [(-1.1, Y_MAIN), (x_sum1 - SUM_R, Y_MAIN)], "reference $r$", 0, (-0.1, 0.15)
    )
    arrow(ax, [(x_sum1 + SUM_R, Y_MAIN), (c_l, Y_MAIN)], "error $e$")
    arrow(ax, [(c_r, Y_MAIN), (a_l, Y_MAIN)], "command $u$")
    arrow(ax, [(a_r, Y_MAIN), (x_sum2 - SUM_R, Y_MAIN)])
    arrow(
        ax,
        [(x_sum2, Y_MAIN + 1.2), (x_sum2, Y_MAIN + SUM_R)],
        "disturbance $d$",
        offset=(0.0, 0.55),
        color=C.orange,
    )
    arrow(ax, [(x_sum2 + SUM_R, Y_MAIN), (g_l, Y_MAIN)])
    arrow(ax, [(g_r, Y_MAIN), (x_out, Y_MAIN)], "output $y$", 0, (0.1, 0.15))
    ax.plot(x_tap, Y_MAIN, "o", color=C.ink, ms=6)
    arrow(ax, [(x_tap, Y_MAIN), (x_tap, Y_FEEDBACK), (h_r, Y_FEEDBACK)])
    arrow(ax, [(h_l, Y_FEEDBACK), (x_sum3 + SUM_R, Y_FEEDBACK)])
    arrow(
        ax,
        [(x_sum3, Y_FEEDBACK - 1.0), (x_sum3, Y_FEEDBACK - SUM_R)],
        color=C.orange,
    )
    ax.text(x_sum3 + 0.2, -0.95, "noise $n$", color=C.orange, fontsize=FONT)
    arrow(
        ax,
        [(x_sum3 - SUM_R, Y_FEEDBACK), (x_sum1, Y_FEEDBACK), (x_sum1, Y_MAIN - SUM_R)],
    )
    ax.text(x_sum1 - 0.15, 1.1, "measurement $y_m$", ha="right", fontsize=FONT)

    # the matching parts of a cruise control
    for x, y, ha, text in (
        (-0.2, Y_MAIN - 0.35, "center", "set speed"),
        (x_c, Y_MAIN - 0.82, "center", "engine computer"),
        (x_a, Y_MAIN - 0.82, "center", "throttle, engine"),
        (x_sum2 + 0.2, Y_MAIN + 0.85, "left", "hill, headwind"),
        (x_g, Y_MAIN - 0.82, "center", "mass and drag"),
        (x_out - 0.6, Y_MAIN - 0.35, "center", "speed"),
        (x_h, Y_FEEDBACK - 0.82, "center", "wheel-speed sensor"),
    ):
        ax.text(x, y, text, ha=ha, va="center", fontsize=FONT - 1, color=C.gray)

    ax.set_xlim(-2.0, 14.9)
    ax.set_ylim(-1.1, 4.0)
    ax.set_aspect("equal")
    ax.axis("off")
    fig.tight_layout()
    return fig


def plot_hill():
    """The car on the hill with a fixed throttle, with P and with PI control."""
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 4.6))
    t, fixed, _ = simulate_car()
    _, prop, _ = simulate_car(P_GAIN)
    _, integral, _ = simulate_car(*PI_GAINS)
    drop = linear_damping()
    linear = CRUISE_SPEED + hill_force() / drop * (1 - np.exp(-t * drop / CAR_MASS))
    ax.plot(t, prop, color=C.orange, label="proportional control")
    ax.plot(t, fixed, color=C.red, label="fixed throttle")
    ax.plot(t, linear, color=C.red, ls=":", label="fixed, linear model")
    ax.set(
        xlim=(0, 200),
        ylim=(0, 27),
        xlabel="time since the foot of the hill [s]",
        ylabel="speed [m/s]",
        title="Without feedback the car loses its speed",
    )
    ax.legend(loc="lower left", bbox_to_anchor=(0.0, 0.0))
    bx.plot(t, prop, color=C.orange, label="proportional")
    bx.plot(t, integral, color=C.blue, label="proportional + integral")
    bx.axhline(CRUISE_SPEED, color=C.gray, lw=1, ls=":")
    bx.set(
        xlim=(0, 20),
        ylim=(24.5, 25.1),
        xlabel="time since the foot of the hill [s]",
        ylabel="speed [m/s]",
        title="Only the integral brings it back to 25",
    )
    bx.legend(loc="lower right")
    fig.tight_layout()
    return fig


def plot_delay():
    """Three gains with an engine that answers one second late."""
    fig, ax = plt.subplots(figsize=(8.5, 4.6))
    for gain, color in ((600.0, C.blue), (1500.0, C.orange), (2100.0, C.red)):
        t, v, _ = simulate_car(gain, delay=ENGINE_DELAY, t_end=20.0)
        ax.plot(t, v, color=color, label=f"{gain:.0f} N per m/s")
    ax.axhline(CRUISE_SPEED, color=C.gray, lw=1, ls=":")
    ax.set(
        xlim=(0, 20),
        ylim=(24.2, 25.8),
        xlabel="time since the foot of the hill [s]",
        ylabel="speed [m/s]",
        title="A late engine and a high gain do not go together",
    )
    ax.legend(loc="upper left", ncol=3)
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    use_note_style()

    b = linear_damping()
    print(f"drag slope b = {b:.1f} N s/m, hill force d = {hill_force():.0f} N")
    print(
        f"fixed throttle: speed falls to {terminal_speed():.1f} m/s "
        f"(linear model {CRUISE_SPEED + hill_force() / b:.1f} m/s)"
    )
    _, prop, force = simulate_car(P_GAIN, t_end=60.0)
    print(
        f"proportional, Kp = {P_GAIN:.0f}: final loss {CRUISE_SPEED - prop[-1]:.3f} m/s"
        f" with {force[-1]:.0f} N of extra force"
    )
    t, both, force = simulate_car(*PI_GAINS, t_end=60.0)
    low = int(np.argmin(both))
    print(
        f"PI: largest loss {CRUISE_SPEED - both[low]:.3f} m/s after {t[low]:.1f} s, "
        f"final loss {CRUISE_SPEED - both[-1]:.1e} m/s"
    )
    gain, w = critical_gain()
    print(
        f"engine {ENGINE_DELAY:g} s late: unstable above Kp = {gain:.0f} N per m/s, "
        f"period {2 * np.pi / w:.1f} s"
    )
    finish_figures(
        {
            "control_block_diagram.png": make_figure(),
            "cruise_control_hill.png": plot_hill(),
            "cruise_control_delay.png": plot_delay(),
        },
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
