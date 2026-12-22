"""Compute added mass of a cylinder and flutter of a two-degree-of-freedom wing section.

The added mass lowers the natural frequency of a body in a dense fluid. The wing
section can move up and down and twist; steady-flow lift couples the two motions and
makes their frequencies merge at the flutter speed.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

sys.path.append(str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures
from _plotting import C, use_note_style

MASS_RATIO = 20.0  # m/(pi rho b^2), b = half chord
AXIS = -0.2  # elastic axis behind midchord, in half chords
OFFSET = 0.1  # centre of mass behind the elastic axis, in half chords
GYRATION2 = 0.24  # squared radius of gyration about the elastic axis, in b^2
FREQUENCY_RATIO = 0.4  # plunge over twist frequency without wind


def added_mass(points=2000):
    """Added mass over displaced mass of a circular cylinder, by integration.

    Uses M = rho * integral of phi dphi/dn with phi = -cos(theta)/r at r = 1 and n
    pointing into the body.
    """
    theta = np.linspace(0, 2 * np.pi, points, endpoint=False)
    phi, phi_n = -np.cos(theta), -np.cos(theta)
    return np.mean(phi * phi_n) * 2


def frequency_ratio(mass_ratio, coefficient=1.0):
    """Natural frequency in the fluid over that in vacuum."""
    return np.sqrt(mass_ratio / (mass_ratio + coefficient))


def section_matrices(speed, offset=OFFSET):
    """Mass and stiffness matrices; speed is U/(b omega_twist)."""
    mass = np.array([[1, offset], [offset, GYRATION2]])
    lift = speed**2 / MASS_RATIO * np.array([[0, 2], [0, -(1 + 2 * AXIS)]])
    return mass, np.diag([FREQUENCY_RATIO**2, GYRATION2]) + lift


def eigenvalues(speed, offset=OFFSET):
    """The two exponents s with non-negative imaginary part, in units omega_twist."""
    mass, stiffness = section_matrices(speed, offset)
    squares = np.linalg.eigvals(np.linalg.solve(mass, stiffness)).astype(complex)
    s = 1j * np.sqrt(squares)
    s = np.where(s.imag < 0, -s, s)
    return s[np.lexsort((s.real, s.imag))]


def flutter_speed(offset=OFFSET):
    """Lowest speed at which the two frequencies merge, or infinity."""

    def discriminant(speed):
        mass, stiffness = section_matrices(speed, offset)
        m = np.linalg.solve(mass, stiffness)
        return (m[0, 0] - m[1, 1]) ** 2 + 4 * m[0, 1] * m[1, 0]

    grid = np.linspace(0, 6, 1201)
    values = np.array([discriminant(v) for v in grid])
    merged = np.flatnonzero(values < 0)
    if merged.size == 0:
        return np.inf  # the two motions never share a frequency
    first = merged[0]
    return brentq(discriminant, grid[first - 1], grid[first])


def divergence_speed():
    """Speed at which the lift moment overcomes the twist spring."""
    return np.sqrt(GYRATION2 * MASS_RATIO / (1 + 2 * AXIS))


def motion(speed, duration=60.0):
    """Time history of twist after a one-degree disturbance."""
    mass, stiffness = section_matrices(speed)
    matrix = np.linalg.solve(mass, stiffness)

    def rhs(t, y):
        return np.concatenate([y[2:], -matrix @ y[:2]])

    t = np.linspace(0, duration, 1500)
    sol = solve_ivp(rhs, (0, duration), [0, 1, 0, 0], t_eval=t, rtol=1e-8, atol=1e-10)
    return t, sol.y[1]


def plot_added_mass():
    fig, ax = plt.subplots(figsize=(8, 4.6))
    ratio = np.logspace(-0.7, 4, 300)
    ax.semilogx(ratio, frequency_ratio(ratio), color=C.blue)
    cases = [
        (0.95, "polyethylene rod\nin water", (10, -28)),
        (7.87, "steel rod in water", (12, -16)),
        (6540, "steel rod in air", (-10, -22)),
    ]
    for value, name, shift in cases:
        ax.plot(value, frequency_ratio(value), "o", color=C.orange, ms=7)
        ax.annotate(
            name, (value, frequency_ratio(value)), shift, textcoords="offset points",
            ha="right" if shift[0] < 0 else "left",
        )  # fmt: skip
    ax.set(
        xlabel="mass of the body / mass of displaced fluid",
        ylabel="frequency in fluid / in vacuum",
        ylim=(0.3, 1.05),
        title="Light bodies in dense fluids vibrate more slowly",
    )
    return fig


def plot_flutter():
    speeds = np.linspace(0, 2.6, 521)
    s = np.array([eigenvalues(v) for v in speeds])
    v_f = flutter_speed()
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.2))
    for k, (color, name) in enumerate(
        ((C.orange, "mostly plunge"), (C.blue, "mostly twist"))
    ):
        axes[0].plot(speeds, s[:, k].imag, color=color, label=name)
        axes[1].plot(speeds, s[:, k].real, color=color)
    for ax in axes[:2]:
        ax.axvline(v_f, color=C.gray, lw=1, ls="--")
        ax.set_xlabel(r"flow speed $U/(b\,\omega_\theta)$")
    axes[0].text(v_f + 0.05, 0.3, "flutter", color=C.gray)
    axes[0].legend(loc="lower left", fontsize=10)
    axes[0].set(ylabel=r"frequency $\omega/\omega_\theta$", ylim=(0, 1.2))
    axes[0].set_title("The frequencies meet")
    axes[1].set(ylabel=r"growth rate $\sigma/\omega_\theta$")
    axes[1].set_title("One motion then grows")
    for factor, color in ((0.9, C.aqua), (1.05, C.red)):
        t, twist = motion(factor * v_f)
        axes[2].plot(t, twist, color=color, lw=1.5, label=f"{factor:g} × flutter speed")
    axes[2].set(xlabel=r"time $\omega_\theta t$", ylabel="twist [degrees]")
    axes[2].set_title("Twist after a small push")
    axes[2].legend(loc="upper left", fontsize=10)
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    print(f"added mass of a cylinder: {added_mass():.4f} times the displaced mass")
    print(
        f"flutter at U/(b omega) = {flutter_speed():.3f}, divergence at {divergence_speed():.3f}"
    )
    figures = {
        "added_mass_frequency.png": plot_added_mass(),
        "wing_section_flutter.png": plot_flutter(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
