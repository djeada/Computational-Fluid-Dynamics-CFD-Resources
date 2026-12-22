"""Slider-crank kinematics by relative velocity and acceleration, with the instantaneous centre.

A crank OA (0.1 m) turns at a constant 10 rad/s counterclockwise and drives a
connecting rod AB (0.3 m) whose end B slides on the line through O. At every
crank angle the rigid-body relations v_B = v_A + w_AB x r_B/A and
a_B = a_A + alpha_AB x r_B/A - w_AB^2 r_B/A are solved for the rod's angular
velocity and acceleration and the slider's velocity and acceleration. The
results are checked against finite differences of the exact slider position
and against the instantaneous centre of zero velocity of the rod; the usual
two-term approximation of the piston acceleration is drawn for comparison.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

CRANK = 0.1  # r = OA (m)
ROD = 0.3  # l = AB (m)
CRANK_RATE = 10.0  # omega_OA, counterclockwise, constant (rad/s)
DRAW_ANGLE_DEG = 60.0  # crank angle of the mechanism drawing (deg)


def slider_position(theta, r=CRANK, l=ROD):
    """Exact slider coordinate x_B (m) for crank angle theta (rad)."""
    if np.any(np.abs(r * np.sin(theta)) > l):
        raise ValueError("the rod is too short: the mechanism cannot reach this angle")
    return r * np.cos(theta) + np.sqrt(l**2 - (r * np.sin(theta)) ** 2)


def kinematics(theta, w=CRANK_RATE, r=CRANK, l=ROD):
    """Solve the relative-motion equations at crank angle(s) theta.

    Returns a dict with the positions of A and B, the rod vector r_B/A and
    w_AB, alpha_AB (rad/s, rad/s^2, counterclockwise positive), v_B and a_B
    (m/s, m/s^2, positive along +x).
    """
    theta = np.asarray(theta, dtype=float)
    a_pos = np.array([r * np.cos(theta), r * np.sin(theta)])
    x_b = slider_position(theta, r, l)
    bx, by = x_b - a_pos[0], -a_pos[1]  # r_B/A components
    v_a = w * np.array([-a_pos[1], a_pos[0]])  # omega k x r_A
    acc_a = -(w**2) * a_pos  # constant crank speed: only the normal term
    # j-component of v_B = v_A + w_AB k x r_B/A must vanish.
    w_ab = -v_a[1] / bx
    v_b = v_a[0] - w_ab * by
    # j-component of a_B = a_A + alpha_AB k x r_B/A - w_AB^2 r_B/A must vanish.
    alpha_ab = (w_ab**2 * by - acc_a[1]) / bx
    a_b = acc_a[0] - alpha_ab * by - w_ab**2 * bx
    return {
        "A": a_pos,
        "B": np.array([x_b, np.zeros_like(x_b)]),
        "r_BA": np.array([bx, by]),
        "v_A": v_a,
        "w_AB": w_ab,
        "alpha_AB": alpha_ab,
        "v_B": v_b,
        "a_B": a_b,
    }


def instantaneous_centre(theta, r=CRANK, l=ROD):
    """IC of the rod: line OA extended meets the vertical through B."""
    x_b = slider_position(theta, r, l)
    return np.array([x_b, x_b * np.tan(theta)])


def approximate_piston_acceleration(theta, w=CRANK_RATE, r=CRANK, l=ROD):
    """Two-term series a_B = -r w^2 (cos theta + (r/l) cos 2 theta)."""
    return -r * w**2 * (np.cos(theta) + r / l * np.cos(2.0 * theta))


def finite_difference_check(n=721, w=CRANK_RATE):
    """Central differences of x_B(theta(t)) for v_B and a_B on a periodic grid."""
    theta = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
    dtheta = theta[1] - theta[0]
    x = slider_position(theta)
    v = w * (np.roll(x, -1) - np.roll(x, 1)) / (2.0 * dtheta)
    a = w**2 * (np.roll(x, -1) - 2.0 * x + np.roll(x, 1)) / dtheta**2
    return theta, v, a


def draw_mechanism(ax, theta):
    """Draw the linkage, the velocity vectors and the rod's IC."""
    k = kinematics(theta)
    a, b = k["A"], k["B"]
    ic = instantaneous_centre(theta)
    ax.plot([-0.12, 0.45], [0.0, 0.0], color=C.light, linewidth=8, zorder=0)
    for start in (a, b):
        ax.plot([start[0], ic[0]], [start[1], ic[1]], "--", color=C.gray, lw=1)
    ax.plot([0.0, a[0]], [0.0, a[1]], color=C.gray, linewidth=5)
    ax.plot([a[0], b[0]], [a[1], b[1]], color=C.blue, linewidth=5)
    ax.add_patch(plt.Rectangle((b[0] - 0.035, -0.025), 0.07, 0.05, color="0.4"))
    ax.plot(*ic, "o", color=C.red, ms=9)
    ax.text(
        ic[0] - 0.02, ic[1], "the rod turns\nabout this point", color=C.red, ha="right"
    )
    scale = 0.12  # drawing scale (m per m/s)
    arrows = (
        (a, k["v_A"], "$v_A$", (-0.02, 0.02)),
        (b, [k["v_B"], 0.0], "$v_B$", (-0.01, -0.065)),
    )
    for point, vel, name, shift in arrows:
        tip = np.asarray(point) + scale * np.asarray(vel, dtype=float)
        style = {
            "arrowstyle": "-|>",
            "color": C.orange,
            "lw": 2.5,
            "mutation_scale": 16,
        }
        ax.annotate("", xy=tip, xytext=point, arrowprops=style, zorder=5)
        ax.text(*(tip + shift), name, color=C.orange, fontsize=14)
    for point, name, shift in (
        (np.zeros(2), "O", (-0.01, -0.06)),
        (a, "A", (0.015, 0.02)),
        (b, "B", (0.0, -0.075)),
    ):
        ax.plot(*point, "o", color=C.ink, ms=6, zorder=6)
        ax.text(*(point + shift), name, fontsize=13)
    ax.set(
        xlim=(-0.14, 0.44),
        ylim=(-0.1, 0.64),
        aspect="equal",
        title=f"Crank at {np.degrees(theta):.0f}°",
    )
    ax.axis("off")


def make_figure():
    """Draw the mechanism and the slider velocity over one revolution."""
    fig, (left, right) = plt.subplots(
        1, 2, figsize=(11.5, 4.9), gridspec_kw={"width_ratios": [1.0, 1.3]}
    )
    draw_mechanism(left, np.radians(DRAW_ANGLE_DEG))
    theta = np.linspace(0.0, 2.0 * np.pi, 721)
    k = kinematics(theta)
    th_fd, v_fd, _ = finite_difference_check(n=36)
    right.plot(np.degrees(theta), k["v_B"], color=C.blue, label="relative motion")
    right.plot(
        np.degrees(th_fd), v_fd, "o", color=C.blue, ms=5, label="differences of $x_B$"
    )
    right.plot(
        np.degrees(theta),
        -CRANK * CRANK_RATE * np.sin(theta),
        ":",
        color=C.gray,
        label="endless rod",
    )
    right.plot(
        DRAW_ANGLE_DEG,
        kinematics(np.radians(DRAW_ANGLE_DEG))["v_B"],
        "o",
        color=C.red,
        ms=9,
    )
    right.set(
        xlabel="crank angle (degrees)",
        ylabel="slider velocity (m/s)",
        title="Fastest before the crank stands upright",
        xlim=(0.0, 360.0),
        xticks=np.arange(0, 361, 60),
        ylim=(-1.25, 1.25),
    )
    right.legend(loc="upper left", fontsize=11)
    fig.tight_layout()
    return fig


def plot_acceleration():
    """Slider acceleration with its two-term series, and the rotation of the rod."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.5, 4.5))
    theta = np.linspace(0.0, 2.0 * np.pi, 721)
    deg = np.degrees(theta)
    k = kinematics(theta)
    left.plot(deg, k["a_B"], color=C.blue, label="exact")
    left.plot(
        deg,
        approximate_piston_acceleration(theta),
        "--",
        color=C.orange,
        label="two terms",
    )
    left.plot(
        deg, -CRANK * CRANK_RATE**2 * np.cos(theta), ":", color=C.gray, label="one term"
    )
    left.set(
        ylabel=r"slider acceleration (m/s$^2$)",
        title="Twice as hard at one end as at the other",
        ylim=(-15.0, 15.0),
    )
    left.legend(loc="upper left", fontsize=11, ncol=3)
    right.plot(deg, k["w_AB"], color=C.blue)
    right.axhline(0.0, color=C.gray, lw=0.8)
    right.set(
        ylabel="angular velocity of the rod (rad/s)",
        title="The rod swings to and fro",
        ylim=(-4.0, 4.0),
    )
    for ax in (left, right):
        ax.set(
            xlabel="crank angle (degrees)",
            xlim=(0.0, 360.0),
            xticks=np.arange(0, 361, 60),
        )
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    use_note_style()

    for deg in (0.0, 60.0, 90.0, 180.0):
        theta = np.radians(deg)
        k = kinematics(theta)
        print(
            f"theta = {deg:5.1f} deg: v_B = {k['v_B']:+.4f} m/s, a_B = {k['a_B']:+.3f} m/s^2, "
            f"w_AB = {k['w_AB']:+.4f} rad/s, alpha_AB = {k['alpha_AB']:+.3f} rad/s^2"
        )
    theta, v_fd, a_fd = finite_difference_check()
    k = kinematics(theta)
    print(
        f"max |v_B - FD| = {np.max(np.abs(k['v_B'] - v_fd)):.2e} m/s, "
        f"max |a_B - FD| = {np.max(np.abs(k['a_B'] - a_fd)):.2e} m/s^2"
    )
    finish_figures(
        {
            "dynamics_slider_crank_kinematics.png": make_figure(),
            "slider_acceleration.png": plot_acceleration(),
        },
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
