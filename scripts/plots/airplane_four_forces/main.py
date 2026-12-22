"""Free-body diagram of a light aircraft in a steady climb, with its force polygon.

Computes lift, drag, weight and thrust of a 1100 kg aircraft climbing at
40 m/s on a 6 degree flight path from the equilibrium conditions
L = W cos(gamma) and T = D + W sin(gamma) with the parabolic polar
C_D = C_D0 + k C_L^2, and draws them on a side view of the aircraft and as a
closed force polygon. Thrust is assumed to act along the flight path.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Ellipse, Polygon

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

RHO = 1.225  # kg/m^3
G = 9.81  # m/s^2
MASS = 1100.0  # kg
WING_AREA = 16.2  # m^2
SPAN = 11.0  # m
OSWALD = 0.80
CD0 = 0.027
SPEED = 40.0  # m/s, climb speed
CLIMB_ANGLE = 6.0  # deg, flight-path angle gamma


def climb_forces(speed=SPEED, gamma_deg=CLIMB_ANGLE):
    """Return a dict with L, D, W, T (N), C_L, C_D and the rate of climb."""
    gamma = np.radians(gamma_deg)
    w = MASS * G
    q = 0.5 * RHO * speed**2
    k = 1 / (np.pi * OSWALD * SPAN**2 / WING_AREA)
    lift = w * np.cos(gamma)
    cl = lift / (q * WING_AREA)
    cd = CD0 + k * cl**2
    drag = q * WING_AREA * cd
    thrust = drag + w * np.sin(gamma)
    return dict(
        L=lift,
        D=drag,
        W=w,
        T=thrust,
        CL=cl,
        CD=cd,
        rate_of_climb=speed * np.sin(gamma),
        excess_power=(thrust - drag) * speed,
        gamma=gamma,
    )


def _rotate(points, angle):
    c, s = np.cos(angle), np.sin(angle)
    return points @ np.array([[c, s], [-s, c]])


def draw_aircraft(ax, pitch):
    """Side-view silhouette pitched nose-up by `pitch` radians about the CG."""
    fuselage = Ellipse(
        (0.0, 0.0), 7.5, 1.1, angle=np.degrees(pitch), fc="#ececec", ec=C.gray
    )
    ax.add_patch(fuselage)
    tail = np.array([[-3.4, 0.2], [-3.9, 1.6], [-3.3, 1.6], [-2.6, 0.3]])
    stab = np.array([[-3.9, 0.05], [-3.1, 0.05], [-3.1, -0.1], [-3.9, -0.1]])
    wing = np.array([[0.7, 0.05], [-0.8, 0.05], [-0.8, -0.15], [0.7, -0.1]])
    for shape in (tail, stab, wing):
        ax.add_patch(
            Polygon(_rotate(shape, pitch), closed=True, fc="#d0d0d0", ec=C.gray)
        )


def _arrow(ax, start, vec, colour, label, offset):
    ax.annotate(
        "",
        xy=start + vec,
        xytext=start,
        arrowprops=dict(
            arrowstyle="-|>",
            lw=2.5,
            color=colour,
            mutation_scale=18,
            shrinkA=0,
            shrinkB=0,
        ),
    )
    ax.text(*(start + vec + offset), label, color=colour)


def plot_forces(f):
    """Forces on a side view, and the same vectors joined head to tail."""
    gamma = f["gamma"]
    scale = 6.0 / f["W"]  # drawing units per newton
    along = np.array([np.cos(gamma), np.sin(gamma)])
    normal = np.array([-np.sin(gamma), np.cos(gamma)])
    vec = dict(
        L=f["L"] * scale * normal,
        D=-f["D"] * scale * along,
        W=np.array([0.0, -f["W"] * scale]),
        T=f["T"] * scale * along,
    )
    colours = dict(L=C.blue, D=C.red, W=C.ink, T=C.aqua)

    fig, axes = plt.subplots(
        1, 2, figsize=(11.5, 6), gridspec_kw=dict(width_ratios=[1.35, 1])
    )
    ax = axes[0]
    draw_aircraft(ax, gamma)
    nose, tail = 3.75 * along, -3.75 * along
    origin = np.zeros(2)
    for key, start, name, offset in (
        ("L", origin, "lift", (0.25, -0.7)),
        ("W", origin, "weight", (0.25, 0.2)),
        ("T", nose, "thrust", (-0.6, 0.35)),
        ("D", tail, "drag", (-0.9, -1.2)),
    ):
        label = f"{name}\n{f[key]:.0f} N"
        _arrow(ax, start, vec[key], colours[key], label, offset=offset)
    ax.plot(0, 0, "o", color=C.ink, ms=5)
    base = np.array([-5.4, -4.6])
    ax.plot(*np.c_[base, base + [4.2, 0]], color=C.gray, lw=0.8)
    ax.annotate(
        "",
        xy=base + 4.6 * along,
        xytext=base,
        arrowprops=dict(arrowstyle="-|>", color=C.gray),
    )
    ax.text(*(base + [0, 0.65]), f"flight path, {SPEED:g} m/s", color=C.gray, size=10)
    ax.text(*(base + [4.4, -0.1]), f"{CLIMB_ANGLE:g}°", color=C.gray, size=10)
    ax.set(xlim=(-6, 6), ylim=(-6.8, 6.8), aspect="equal")
    ax.axis("off")
    ax.set_title("Climbing: the lift is smaller than the weight")

    ax = axes[1]
    zoom = ax.inset_axes([0.42, 0.42, 0.58, 0.4])
    for panel in (ax, zoom):
        start = np.zeros(2)
        for key in ("W", "L", "D", "T"):
            arrow = dict(arrowstyle="-|>", lw=2.5, color=colours[key])
            arrow.update(mutation_scale=16, shrinkA=0, shrinkB=0)
            tip = (start + vec[key]) / scale / 1e3
            note = panel.annotate("", tip, start / scale / 1e3, arrowprops=arrow)
            note.arrow_patch.set_clip_on(True)
            note.arrow_patch.set_clip_box(panel.bbox)
            start = start + vec[key]
        panel.set_aspect("equal")
    closure = np.linalg.norm(start) / scale
    ax.text(0.25, -8.6, "weight", color=C.ink)
    ax.text(-0.8, -8.6, "lift", color=C.blue, ha="right")
    ax.set(xlim=(-3, 7.5), ylim=(-11.5, 1))
    ax.set(xlabel="horizontal [kN]", ylabel="vertical [kN]")
    ax.set_title("Head to tail they close")
    zoom.set(xlim=(-2.3, 0.35), ylim=(-0.55, 0.3))
    zoom.tick_params(labelsize=9)
    zoom.text(-0.75, -0.42, "thrust", color=C.aqua, size=11)
    zoom.text(-1.6, 0.05, "drag", color=C.red, size=11)
    zoom.set_title("the top, enlarged", size=10, weight="normal", pad=4)
    fig.tight_layout()
    return fig, closure


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    f = climb_forces()
    print(
        f"V = {SPEED:g} m/s, gamma = {CLIMB_ANGLE:g} deg: C_L = {f['CL']:.3f}, "
        f"C_D = {f['CD']:.4f}, L/D = {f['CL'] / f['CD']:.2f}"
    )
    print(
        f"  W = {f['W']:.0f} N, L = {f['L']:.0f} N, D = {f['D']:.0f} N, "
        f"T = {f['T']:.0f} N, rate of climb = {f['rate_of_climb']:.2f} m/s, "
        f"excess power = {f['excess_power'] / 1e3:.1f} kW"
    )
    fig, closure = plot_forces(f)
    print(f"  force polygon closure error = {closure:.2e} N")
    finish_figures(
        {"airplane_four_forces.png": fig}, output=args.output, show=not args.no_show
    )


if __name__ == "__main__":
    main()
