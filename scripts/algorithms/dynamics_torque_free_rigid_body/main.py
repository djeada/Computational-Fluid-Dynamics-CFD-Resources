"""Torque-free rotation of a rigid box from Euler's equations: stable and unstable axes.

A 0.5 kg box of 200 x 100 x 30 mm is spun at 10 rad/s about each of its three
principal axes with a 1 % disturbance on the other two components. Euler's
equations I1 w1' = (I2 - I3) w2 w3 (and cyclic) are integrated with scipy's
DOP853. Spin about the axes of largest and smallest moment of inertia stays
close to the initial axis, while spin about the intermediate axis grows at the
linearized rate and flips periodically (the tennis-racket or Dzhanibekov
effect). Kinetic energy and the magnitude of the angular momentum, both exact
invariants, are monitored as a check on the integration. A second figure draws
the paths of the angular momentum on the sphere |H| = const as seen from the box.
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

MASS = 0.5  # m (kg)
LENGTH, WIDTH, THICKNESS = 0.20, 0.10, 0.03  # box edges a, b, c (m)
SPIN_RATE = 10.0  # Omega, initial spin about the chosen axis (rad/s)
DISTURBANCE = 0.01  # other two components as a fraction of Omega
DURATION = 8.0  # (s)
RTOL, ATOL = 1e-11, 1e-12  # DOP853 tolerances


def principal_inertia(m=MASS, a=LENGTH, b=WIDTH, c=THICKNESS):
    """Principal moments (kg m^2) about the axes along a, b and c, ascending."""
    return np.array(
        [m * (b**2 + c**2) / 12.0, m * (a**2 + c**2) / 12.0, m * (a**2 + b**2) / 12.0]
    )


def euler_rhs(_t, omega, inertia):
    """Euler's equations with zero applied moment, body-frame components."""
    i1, i2, i3 = inertia
    w1, w2, w3 = omega
    return [
        (i2 - i3) * w2 * w3 / i1,
        (i3 - i1) * w3 * w1 / i2,
        (i1 - i2) * w1 * w2 / i3,
    ]


def spin(axis, inertia=None, rate=SPIN_RATE, eps=DISTURBANCE, duration=DURATION):
    """Integrate a spin about principal axis `axis` (0, 1, 2) with a small disturbance."""
    inertia = principal_inertia() if inertia is None else inertia
    omega0 = np.full(3, eps * rate)
    omega0[axis] = rate
    t = np.linspace(0.0, duration, 2001)
    sol = solve_ivp(
        euler_rhs,
        (0.0, duration),
        omega0,
        args=(inertia,),
        method="DOP853",
        t_eval=t,
        rtol=RTOL,
        atol=ATOL,
    )
    return sol.t, sol.y


def invariants(omega, inertia):
    """Rotational kinetic energy (J) and |H_G| (kg m^2/s) along a solution."""
    h = inertia[:, None] * omega
    return 0.5 * np.sum(inertia[:, None] * omega**2, axis=0), np.linalg.norm(h, axis=0)


def linear_rates(inertia, rate=SPIN_RATE):
    """Small-disturbance rate about each axis: real growth rate for the axis with the
    intermediate moment, wobble frequency (rad/s) for the other two.

    The moments may come in any order.
    """
    i1, i2, i3 = inertia
    rate_1 = rate * np.sqrt(abs((i2 - i1) * (i3 - i1)) / (i2 * i3))
    rate_2 = rate * np.sqrt(abs((i2 - i1) * (i3 - i2)) / (i1 * i3))
    rate_3 = rate * np.sqrt(abs((i3 - i1) * (i3 - i2)) / (i1 * i2))
    return rate_1, rate_2, rate_3


def make_figure():
    """Draw the body-frame angular velocity for spin about each principal axis."""
    inertia = principal_inertia()
    fig, axes = plt.subplots(1, 3, figsize=(13.0, 4.3), sharey=True)
    titles = ("About the long axis", "About the middle axis", "About the short axis")
    for axis, ax in enumerate(axes):
        t, omega = spin(axis)
        for j, color in enumerate((C.blue, C.orange, C.aqua)):
            ax.plot(t, omega[j] / SPIN_RATE, color=color, label=rf"$\omega_{j + 1}$")
        ax.set(
            xlabel="time (s)",
            title=f"{titles[axis]}, $I_{axis + 1}$ = {1e3 * inertia[axis]:.2f} g m$^2$",
            xlim=(0.0, DURATION),
            ylim=(-1.2, 1.55),
        )
        ax.title.set_size(11.5)
    axes[0].set_ylabel("spin in body axes / initial spin")
    axes[1].legend(loc="upper center", ncol=3)
    fig.tight_layout()
    return fig


def momentum_path(direction, inertia, duration=30.0):
    """Path of H / |H| in body axes, starting from the given direction, shape (3, n)."""
    h0 = np.asarray(direction, dtype=float) / np.linalg.norm(direction)
    h0 = h0 * inertia[1] * SPIN_RATE
    t = np.linspace(0.0, duration, 6000)
    sol = solve_ivp(
        euler_rhs,
        (0.0, duration),
        h0 / inertia,
        args=(inertia,),
        method="DOP853",
        t_eval=t,
        rtol=1e-10,
        atol=1e-12,
    )
    h = inertia[:, None] * sol.y
    return h / np.linalg.norm(h, axis=0)


def separatrix(inertia, side, points=721):
    """Great circle on which a spin has the same energy as one about the middle axis.

    It runs through that axis and separates the paths round the other two; there
    is one on each side of the shortest axis (side = -1 or 1). Shape (3, n).
    """
    i1, i2, i3 = inertia
    slope = side * np.sqrt((1.0 / i2 - 1.0 / i3) / (1.0 / i1 - 1.0 / i2))
    across = np.array([slope, 0.0, 1.0]) / np.hypot(slope, 1.0)
    phi = np.linspace(0.0, 2.0 * np.pi, points)
    return np.outer([0.0, 1.0, 0.0], np.cos(phi)) + np.outer(across, np.sin(phi))


def plot_momentum_sphere():
    """Paths of the angular momentum on the sphere, seen from outside."""
    inertia = principal_inertia()
    view = np.array([1.0, 1.15, 0.75])
    view /= np.linalg.norm(view)
    right = np.cross([0.0, 0.0, 1.0], view)
    right /= np.linalg.norm(right)
    up = np.cross(view, right)
    fig, ax = plt.subplots(figsize=(6.4, 6.2))
    ax.add_patch(plt.Circle((0.0, 0.0), 1.0, fc="#f3f6fa", ec=C.light, lw=1.5))

    def draw(path, color, width):
        front = view @ path
        x = np.where(front > 0.0, right @ path, np.nan)
        y = np.where(front > 0.0, up @ path, np.nan)
        ax.plot(x, y, color=color, lw=width)

    for tilt in np.radians((12.0, 27.0, 42.0, 56.0)):
        draw(momentum_path([np.cos(tilt), np.sin(tilt), 0.0], inertia), C.blue, 1.6)
    for tilt in np.radians((6.0, 13.0, 19.0, 25.0)):
        draw(momentum_path([0.0, np.sin(tilt), np.cos(tilt)], inertia), C.aqua, 1.6)
    for side in (-1.0, 1.0):
        draw(separatrix(inertia, side), C.red, 2.2)
    names = (
        ("long axis", C.blue, (0.0, -0.13)),
        ("middle axis", C.red, (0.0, -0.17)),
        ("short axis", C.aqua, (0.0, 0.07)),
    )
    for axis, (name, color, shift) in enumerate(names):
        spot = np.array([right[axis], up[axis]])
        ax.plot(*spot, "o", color=color, ms=8)
        ax.text(
            *(spot + shift),
            name,
            color=color,
            ha="center",
            fontsize=12,
            bbox={"fc": "white", "ec": "none", "alpha": 0.8, "pad": 1.5},
        )
    ax.set(xlim=(-1.08, 1.08), ylim=(-1.08, 1.08), aspect="equal")
    ax.set_title("Paths of the angular momentum, seen from the box")
    ax.axis("off")
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    use_note_style()

    inertia = principal_inertia()
    print(f"I1, I2, I3 = {inertia} kg m^2")
    w1, lam, w3 = linear_rates(inertia)
    print(
        f"linearized: wobble about axis 1 = {w1:.3f} rad/s, growth about axis 2 = {lam:.3f} 1/s, "
        f"wobble about axis 3 = {w3:.3f} rad/s"
    )
    for axis in range(3):
        t, omega = spin(axis)
        energy, h = invariants(omega, inertia)
        print(
            f"spin about axis {axis + 1}: min omega_{axis + 1}/Omega = "
            f"{omega[axis].min() / SPIN_RATE:+.3f}, "
            f"rel. change T = {np.ptp(energy) / energy[0]:.1e}, |H| = {np.ptp(h) / h[0]:.1e}"
        )
    finish_figures(
        {
            "dynamics_torque_free_rigid_body.png": make_figure(),
            "momentum_sphere.png": plot_momentum_sphere(),
        },
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
