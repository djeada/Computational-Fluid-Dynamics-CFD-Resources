"""Solve the mean flow of a turbulent channel with four eddy-viscosity closures.

The mean momentum equation of a fully developed channel is integrated once, so only
the eddy viscosity has to be modelled. Prandtl's mixing length, van Driest's damped
version, Spalart-Allmaras and Wilcox's 1988 k-omega model are compared with the log
law and with published direct numerical simulations.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.linalg import solve_banded

sys.path.append(str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures
from _plotting import C, use_note_style

KAPPA = 0.41  # von Karman constant
B = 5.2  # log-law intercept
A_PLUS = 26.0  # van Driest damping constant
CAP = 0.09  # largest mixing length, as a fraction of the half-height
RE_TAU = 587.19  # friction Reynolds number of the reference simulation

# Every quantity is in wall units: lengths in nu/u_tau, velocities in u_tau.

# Sampled from the channel DNS of Moser, Kim & Mansour (1999), case Re_tau = 590
# (actual value 587.19): y+, u+, du+/dy+, -<u'v'>+, k+.
DNS_590 = np.array(
    [
        (1.10, 1.105, 0.99756, 0.0014, 0.130),
        (2.83, 2.806, 0.97216, 0.0237, 0.761),
        (5.34, 5.131, 0.86330, 0.1279, 2.150),
        (7.46, 6.817, 0.72913, 0.2581, 3.224),
        (11.28, 9.146, 0.49723, 0.4833, 4.362),
        (15.89, 10.968, 0.31082, 0.6621, 4.744),
        (23.23, 12.636, 0.16494, 0.7950, 4.574),
        (31.94, 13.722, 0.09491, 0.8489, 4.181),
        (44.70, 14.640, 0.05566, 0.8647, 3.737),
        (65.98, 15.560, 0.03492, 0.8459, 3.290),
        (94.99, 16.418, 0.02555, 0.8041, 2.946),
        (137.89, 17.358, 0.01910, 0.7331, 2.628),
        (198.23, 18.362, 0.01474, 0.6342, 2.270),
        (291.52, 19.539, 0.01054, 0.4836, 1.741),
        (409.86, 20.561, 0.00688, 0.2880, 1.151),
        (587.19, 21.263, 0.0, 0.0, 0.693),
    ]
)
# Lee & Moser (2015), Table 1: Re_tau and Re_b = U_b delta / nu.
DNS_BULK = ((182, 2857), (544, 10000), (1000, 20000), (5186, 125000))


def log_law(y):
    return np.log(y) / KAPPA + B


def wall_grid(re_tau, n=400, stretch=None):
    """Points from the wall to the centreline, the first one near y+ = 0.05."""
    stretch = np.log(re_tau) if stretch is None else stretch
    s = np.linspace(0, 1, n)
    return re_tau * np.expm1(stretch * s) / np.expm1(stretch)


def velocity_gradient(y, re_tau, nu_t):
    """du/dy from (1 + nu_t) du/dy = 1 - y/delta, the integrated momentum equation."""
    return (1 - y / re_tau) / (1 + nu_t)


def integrate(y, gradient):
    return cumulative_trapezoid(gradient, y, initial=0)


def mixing_length(y, re_tau, damped=True, cap=CAP):
    """Return u and nu_t for Prandtl's closure, nu_t = l^2 du/dy.

    With the closure, the momentum equation is l^2 g^2 + g = 1 - y/delta for g = du/dy.
    """
    length = KAPPA * y
    if damped:
        length = length * -np.expm1(-y / A_PLUS)
    length = np.minimum(length, cap * re_tau)
    stress = 1 - y / re_tau
    gradient = 2 * stress / (1 + np.sqrt(1 + 4 * length**2 * stress))
    return integrate(y, gradient), length**2 * gradient


def implicit_step(y, phi, diffusivity, source, sink, dt, fixed):
    """One implicit Euler step of phi_t = (D phi')' + source - sink * phi.

    The first ``fixed`` nodes keep their values; the last node has zero gradient.
    """
    n = len(y)
    h = np.diff(y)
    face = 0.5 * (diffusivity[1:] + diffusivity[:-1]) / h
    width = np.empty(n)
    width[1:-1] = 0.5 * (h[1:] + h[:-1])
    width[[0, -1]] = 0.5 * h[[0, -1]]
    below, above = np.zeros(n), np.zeros(n)
    below[1:], above[:-1] = face / width[1:], face / width[:-1]
    main_diagonal = 1 / dt + below + above + sink
    rhs = phi / dt + source
    below[:fixed] = above[:fixed] = 0
    main_diagonal[:fixed], rhs[:fixed] = 1, phi[:fixed]
    bands = np.array([np.r_[0, -above[:-1]], main_diagonal, np.r_[-below[1:], 0]])
    return solve_banded((1, 1), bands, rhs)


def march(update, state, tolerance=1e-10, max_steps=20000):
    """Repeat ``update`` until the state stops changing."""
    for _ in range(max_steps):
        new = update(state)
        change = max(np.max(np.abs(b - a)) / np.max(b) for a, b in zip(state, new))
        state = new
        if change < tolerance:
            return state
    raise RuntimeError("the turbulence model did not converge")


def local_step(gradient, re_tau):
    """Time step for each point, a fraction of the local turnover time.

    Only the steady state is wanted, so the points need not march in step.
    """
    return 0.5 / (gradient + 1 / re_tau)


def spalart_allmaras(y, re_tau):
    """Return u and nu_t for the Spalart-Allmaras model without the f_t2 term."""
    cb1, cb2, sigma, cw2, cw3, cv1 = 0.1355, 0.622, 2 / 3, 0.3, 2.0, 7.1
    cw1 = cb1 / KAPPA**2 + (1 + cb2) / sigma
    d = np.maximum(y, 1e-12)

    def eddy_viscosity(nu):
        return nu * nu**3 / (nu**3 + cv1**3)

    def update(state):
        nu = state[0]
        nu_t = eddy_viscosity(nu)
        vorticity = velocity_gradient(y, re_tau, nu_t)
        fv2 = 1 - nu / (1 + nu_t)
        dt = local_step(vorticity, re_tau)
        s = np.maximum(vorticity + nu / (KAPPA * d) ** 2 * fv2, 0.3 * vorticity)
        s = np.maximum(s, 1e-12)
        r = np.minimum(nu / (s * (KAPPA * d) ** 2), 10)
        g = r + cw2 * (r**6 - r)
        fw = g * ((1 + cw3**6) / (g**6 + cw3**6)) ** (1 / 6)
        source = cb1 * s * nu + cb2 / sigma * np.gradient(nu, y) ** 2
        sink = cw1 * fw * nu / d**2
        new = implicit_step(y, nu, (1 + nu) / sigma, source, sink, dt, fixed=1)
        return (np.maximum(new, 0),)

    (nu,) = march(update, (np.minimum(KAPPA * y, CAP * re_tau),))
    nu_t = eddy_viscosity(nu)
    return integrate(y, velocity_gradient(y, re_tau, nu_t)), nu_t


def k_omega(y, re_tau):
    """Return u, nu_t and k for Wilcox's 1988 k-omega model."""
    alpha, beta, beta_star, sigma = 5 / 9, 3 / 40, 0.09, 0.5
    near = int(np.searchsorted(y, 2.5))  # omega = 6 nu / (beta y^2) is exact here
    d = np.maximum(y, y[1])
    wall = 6 / (beta * d**2)

    def update(state):
        k, omega = state
        nu_t = k / omega
        strain = velocity_gradient(y, re_tau, nu_t)
        strain2, dt = strain**2, local_step(strain, re_tau)
        diffusivity = 1 + sigma * nu_t
        k = implicit_step(
            y, k, diffusivity, nu_t * strain2, beta_star * omega, dt, fixed=1
        )
        omega = implicit_step(
            y, omega, diffusivity, alpha * strain2, beta * omega, dt, fixed=near
        )
        return np.maximum(k, 0), omega

    start = 3.3 * np.minimum(y / 10, 1) ** 2 * (1 - 0.8 * y / re_tau)
    k, omega = march(update, (start, wall + 1 / (0.3 * KAPPA * d)))
    nu_t = k / omega
    return integrate(y, velocity_gradient(y, re_tau, nu_t)), nu_t, k


def bulk_velocity(y, u):
    """Mean velocity across the channel, in units of the friction velocity."""
    return np.trapezoid(u, y) / y[-1]


def plot_stress():
    """Split of the total stress and the energy it hands over."""
    y = wall_grid(RE_TAU)
    u, nu_t = mixing_length(y, RE_TAU)
    gradient = velocity_gradient(y, RE_TAU, nu_t)
    turbulent = nu_t * gradient
    dns_y, _, dns_gradient, dns_stress, _ = DNS_590.T
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.5, 4.5))
    left.plot(y / RE_TAU, 1 - y / RE_TAU, "--", color=C.gray, lw=1.5, label="total")
    left.plot(y / RE_TAU, turbulent, color=C.blue, label="turbulent")
    left.plot(y / RE_TAU, gradient, color=C.orange, label="viscous")
    left.plot(dns_y / RE_TAU, dns_stress, "o", color=C.blue, mfc="white", ms=5)
    left.plot(dns_y / RE_TAU, dns_gradient, "o", color=C.orange, mfc="white", ms=5)
    left.plot([], [], "o", color=C.gray, mfc="white", ms=5, label="DNS")
    left.set(
        xlabel=r"height $y/\delta$",
        ylabel=r"shear stress / $\tau_w$",
        title="Eddies carry the stress",
        ylim=(0, 1.04),
    )
    left.legend()
    right.semilogx(y[1:], (turbulent * gradient)[1:], color=C.blue)
    right.semilogx(y[1:], (gradient**2)[1:], color=C.orange)
    right.plot(dns_y, dns_stress * dns_gradient, "o", color=C.blue, mfc="white", ms=5)
    right.axhline(0.25, color=C.gray, lw=1, ls=":")
    right.text(170, 0.27, "limit 1/4", color=C.gray)
    right.text(24, 0.165, "to turbulence", color=C.blue)
    right.text(6.5, 0.70, "directly to heat", color=C.orange)
    right.set(
        xlabel=r"wall distance $y^+$",
        ylabel=r"energy per time and mass [$u_\tau^4/\nu$]",
        title="Production peaks in the buffer layer",
        xlim=(0.5, RE_TAU),
        ylim=(0, 1.04),
    )
    fig.tight_layout()
    return fig


def plot_law_of_the_wall():
    """The damped mixing length at three Reynolds numbers in wall units."""
    fig, ax = plt.subplots(figsize=(8.5, 5))
    cases = ((180, C.aqua), (RE_TAU, C.blue), (5186, C.violet))
    for re_tau, color in cases:
        y = wall_grid(re_tau)
        u, _ = mixing_length(y, re_tau)
        ax.semilogx(y[1:], u[1:], color=color, label=rf"$Re_\tau$ = {re_tau:.0f}")
    linear, log = np.geomspace(0.5, 13, 50), np.geomspace(8, 5186, 50)
    ax.plot(linear, linear, ":", color=C.gray, lw=1.5)
    ax.plot(log, log_law(log), "--", color=C.gray, lw=1.5)
    ax.plot(*DNS_590.T[:2], "o", color=C.blue, mfc="white", label="DNS, 587")
    for edge in (5, 30):
        ax.axvline(edge, color=C.light, lw=1.2, zorder=0)
    ax.text(1.0, 24.5, "sublayer", color=C.gray)
    ax.text(7.2, 24.5, "buffer", color=C.gray)
    ax.text(60, 24.5, "log layer", color=C.gray)
    ax.text(1.9, 8, r"$u^+ = y^+$", color=C.gray)
    ax.text(700, 18.7, "log law", color=C.gray)
    ax.set(
        xlabel=r"wall distance $y^+$",
        ylabel=r"mean velocity $u^+$",
        title="Near the wall, all channels share one profile",
        xlim=(0.5, 7000),
        ylim=(0, 28),
    )
    ax.legend(loc="lower right")
    return fig


def closures(re_tau, n=400):
    """All four closures at one Reynolds number: name, colour, y, u and nu_t."""
    y = wall_grid(re_tau, n)
    return [
        ("mixing length, undamped", C.red, y, *mixing_length(y, re_tau, damped=False)),
        ("mixing length, van Driest", C.blue, y, *mixing_length(y, re_tau)),
        ("Spalart–Allmaras", C.orange, y, *spalart_allmaras(y, re_tau)),
        (r"$k$–$\omega$ (1988)", C.aqua, y, *k_omega(y, re_tau)[:2]),
    ]


def plot_closures():
    """Four closures against the log law and the simulation."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.7))
    for name, color, y, u, nu_t in closures(RE_TAU):
        left.semilogx(y[1:], u[1:], color=color, label=name)
        right.plot(y / RE_TAU, nu_t, color=color)
    log = np.geomspace(15, RE_TAU, 20)
    left.plot(log, log_law(log), "--", color=C.gray, lw=1.2, label="log law")
    left.plot(*DNS_590.T[:2], "o", color=C.ink, mfc="white", ms=5, label="DNS")
    inside = DNS_590[:-1]
    right.plot(
        inside[:, 0] / RE_TAU, inside[:, 3] / inside[:, 2], "o", color=C.ink,
        mfc="white", ms=5,
    )  # fmt: skip
    left.set(
        xlabel=r"wall distance $y^+$",
        ylabel=r"mean velocity $u^+$",
        title="Without damping the profile sinks",
        xlim=(0.5, 700),
        ylim=(0, 24),
    )
    left.legend(fontsize=10, loc="upper left")
    right.set(
        xlabel=r"height $y/\delta$",
        ylabel=r"eddy viscosity $\nu_t/\nu$",
        title="The closures disagree in the core",
    )
    fig.tight_layout()
    return fig


def print_bulk_table():
    """Bulk velocity U_b/u_tau of every closure against Lee & Moser (2015)."""
    print("U_b/u_tau   " + "".join(f"{re:>9}" for re, _ in DNS_BULK))
    print("DNS         " + "".join(f"{b / re:9.2f}" for re, b in DNS_BULK))
    table = [closures(re_tau) for re_tau, _ in DNS_BULK]
    for rows in zip(*table):
        values = "".join(f"{bulk_velocity(y, u):9.2f}" for _, _, y, u, _ in rows)
        print(f"{values}  {rows[0][0]}")


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    print_bulk_table()
    figures = {
        "channel_stress_split.png": plot_stress(),
        "channel_law_of_the_wall.png": plot_law_of_the_wall(),
        "channel_closure_comparison.png": plot_closures(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
