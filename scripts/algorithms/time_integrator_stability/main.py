"""Stability regions, order of accuracy and stiffness of common time integrators.

Follows one rotating mode y' = i y, draws the stability regions of explicit Euler,
RK2, RK3, RK4, AB2 and BDF2 with the scaled eigenvalues of semi-discrete advection
and diffusion operators, measures the order of accuracy on y' = y cos t, and
integrates the stiff Prothero-Robinson problem y' = lambda (y - cos t) - sin t.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import NullFormatter

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

ADVECTION_COURANT = 1.0  # C = a dt / dx for the central-advection overlay
UPWIND_COURANT = 0.8  # C for the upwind-advection overlay
DIFFUSION_NUMBER = 0.5  # r = nu dt / dx^2 for the eigenvalue overlay
N_MODES = 64  # Fourier modes of the periodic semi-discrete operators
ORDER_T_END = 2.0  # final time of the order test (s)
ORDER_STEPS = (10, 20, 40, 80, 160, 320)  # steps over [0, ORDER_T_END]
STIFF_LAMBDA = -1000.0  # eigenvalue of the stiff problem (1/s)
STIFF_T_END = 2.0  # (s)
STIFF_DT = 0.05  # large step: lambda dt = -50 (s)
STIFF_DT_EXPLICIT_STABLE = (
    0.002  # RK4 step inside its stability limit, lambda dt = -2 (s)
)
STIFF_PERTURBATION = 1.0  # y(0) - cos(0): initial fast transient

RK_COEFFS = {  # Taylor coefficients of R(z) for s-stage RK of order s = 1..4
    "Explicit Euler": (1, 1),
    "RK2": (1, 1, 1 / 2),
    "RK3 (SSP)": (1, 1, 1 / 2, 1 / 6),
    "RK4": (1, 1, 1 / 2, 1 / 6, 1 / 24),
}
EXPLICIT = (  # the Runge-Kutta methods, in the order of their colours
    ("Explicit Euler", C.red),
    ("RK2", C.orange),
    ("RK3 (SSP)", C.aqua),
    ("RK4", C.blue),
)
EVALUATIONS = {"Explicit Euler": 1, "RK2": 2, "RK3 (SSP)": 3, "RK4": 4}
ORBIT_DT = 0.5  # step for the rotating mode y' = i y, whose period is 2 pi
ORBIT_STEPS = 12


def rk_stability_function(name, z):
    """R(z) = sum_k z^k / k! up to the method's order (all s-stage, order-s RK)."""
    return np.polyval(RK_COEFFS[name][::-1], z)


def implicit_stability_function(name, z):
    """R(z) of implicit Euler and Crank-Nicolson."""
    if name == "Implicit Euler":
        return 1.0 / (1.0 - z)
    if name == "Crank-Nicolson":
        return (1.0 + 0.5 * z) / (1.0 - 0.5 * z)
    raise ValueError(name)


def multistep_polynomials(name):
    """(rho, sigma) coefficient arrays (highest power first) of AB2 and BDF2."""
    if name == "AB2":
        return np.array([1.0, -1.0, 0.0]), np.array([0.0, 1.5, -0.5])
    if name == "BDF2":
        return np.array([1.5, -2.0, 0.5]), np.array([1.0, 0.0, 0.0])
    raise ValueError(name)


def boundary_locus(name, n=721):
    """Boundary z(phi) = rho(e^{i phi}) / sigma(e^{i phi}) of a two-step method."""
    rho, sigma = multistep_polynomials(name)
    xi = np.exp(1j * np.linspace(0.0, 2.0 * np.pi, n))
    return np.polyval(rho, xi) / np.polyval(sigma, xi)


def multistep_growth(name, z):
    """Largest |root| of rho(xi) - z sigma(xi) = 0, the growth factor per step."""
    rho, sigma = multistep_polynomials(name)
    z = np.atleast_1d(z)
    return np.array([np.max(np.abs(np.roots(rho - zz * sigma))) for zz in z])


def rk_boundary(name, n_rays=360, r_max=6.0, tol=1e-12):
    """Points with |R(z)| = 1 found by bisection along rays from z = -1.

    z = -1 lies inside the region of every RK method here, and each ray is
    marched outwards to the first sign change of |R| - 1, then bisected.
    """
    points = []
    for phi in np.linspace(0.0, 2.0 * np.pi, n_rays, endpoint=False):
        direction = np.exp(1j * phi)
        ds = 0.01
        s = ds
        while s < r_max and abs(rk_stability_function(name, -1 + s * direction)) <= 1:
            s += ds
        lo, hi = s - ds, s
        while hi - lo > tol:
            mid = 0.5 * (lo + hi)
            if abs(rk_stability_function(name, -1 + mid * direction)) <= 1:
                lo = mid
            else:
                hi = mid
        points.append(-1 + 0.5 * (lo + hi) * direction)
    return np.array(points)


def imaginary_axis_limit(name):
    """Largest y with |R(i s)| <= 1 for 0.01 <= s <= y, or 0 if there is none.

    The scan starts at 0.01 so that the O(y^4) growth of RK2 near the origin is
    not hidden by the round-off tolerance.
    """
    y = np.linspace(0.01, 4, 399001)
    ok = np.abs(rk_stability_function(name, 1j * y)) <= 1 + 1e-12
    return 0.0 if not ok[0] else y[np.argmin(ok)] if not ok.all() else y[-1]


def real_axis_limit(name):
    """Most negative x with |R(x)| <= 1 on [x, 0]."""
    x = -np.linspace(0, 6, 600001)[1:]
    ok = np.abs(rk_stability_function(name, x)) <= 1 + 1e-12
    return x[np.argmin(ok)]


def operator_eigenvalues(
    n=N_MODES, c=ADVECTION_COURANT, c_up=UPWIND_COURANT, r=DIFFUSION_NUMBER
):
    """lambda dt of the periodic semi-discrete operators for theta = 2 pi k / n."""
    theta = 2.0 * np.pi * np.arange(n) / n
    central = -1j * c * np.sin(theta)
    upwind = -c_up * (1.0 - np.exp(-1j * theta))
    diffusion = -4.0 * r * np.sin(0.5 * theta) ** 2 + 0j
    return central, upwind, diffusion


# ---- Integrators for linear ODEs y' = a(t) y + b(t) ------------------------


def _f(a, b, t, y):
    return a(t) * y + b(t)


def integrate(method, a, b, y0, t_end, n_steps):
    """Integrate y' = a(t) y + b(t) with a named method; returns times and values.

    Implicit stages are solved exactly because the ODE is linear in y. The
    two-step methods take their first step with a one-step method: RK2 for AB2
    and implicit Euler for BDF2 (one first-order step has a local error of
    O(dt^2), so the global order stays 2, and it keeps the start L-stable).
    """
    dt = t_end / n_steps
    t = np.linspace(0.0, t_end, n_steps + 1)
    y = np.empty(n_steps + 1, dtype=np.result_type(float, y0))
    y[0] = y0
    for n in range(n_steps):
        tn, yn = t[n], y[n]
        if method == "Explicit Euler":
            y[n + 1] = yn + dt * _f(a, b, tn, yn)
        elif method == "RK2":  # Heun's method
            k1 = _f(a, b, tn, yn)
            k2 = _f(a, b, tn + dt, yn + dt * k1)
            y[n + 1] = yn + 0.5 * dt * (k1 + k2)
        elif method == "RK3 (SSP)":  # Shu and Osher (1988)
            y1 = yn + dt * _f(a, b, tn, yn)
            y2 = 0.75 * yn + 0.25 * (y1 + dt * _f(a, b, tn + dt, y1))
            y[n + 1] = yn / 3.0 + 2.0 / 3.0 * (y2 + dt * _f(a, b, tn + 0.5 * dt, y2))
        elif method == "RK4":
            k1 = _f(a, b, tn, yn)
            k2 = _f(a, b, tn + 0.5 * dt, yn + 0.5 * dt * k1)
            k3 = _f(a, b, tn + 0.5 * dt, yn + 0.5 * dt * k2)
            k4 = _f(a, b, tn + dt, yn + dt * k3)
            y[n + 1] = yn + dt / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)
        elif method == "Implicit Euler" or (method == "BDF2" and n == 0):
            y[n + 1] = (yn + dt * b(tn + dt)) / (1.0 - dt * a(tn + dt))
        elif method == "Crank-Nicolson":
            rhs = yn + 0.5 * dt * (_f(a, b, tn, yn) + b(tn + dt))
            y[n + 1] = rhs / (1.0 - 0.5 * dt * a(tn + dt))
        elif method == "BDF2":
            rhs = (4.0 * yn - y[n - 1]) / 3.0 + 2.0 / 3.0 * dt * b(tn + dt)
            y[n + 1] = rhs / (1.0 - 2.0 / 3.0 * dt * a(tn + dt))
        elif method == "AB2" and n == 0:
            k1 = _f(a, b, tn, yn)
            k2 = _f(a, b, tn + dt, yn + dt * k1)
            y[n + 1] = yn + 0.5 * dt * (k1 + k2)
        elif method == "AB2":
            y[n + 1] = yn + dt * (
                1.5 * _f(a, b, tn, yn) - 0.5 * _f(a, b, t[n - 1], y[n - 1])
            )
        else:
            raise ValueError(method)
        if not np.isfinite(y[n + 1]) or abs(y[n + 1]) > 1e30:
            y[n + 1 :] = np.nan
            break
    return t, y


def order_test_problem():
    """y' = cos(t) y, y(0) = 1, exact y = exp(sin t)."""
    return np.cos, lambda t: 0.0 * t, 1.0, lambda t: np.exp(np.sin(t))


def stiff_problem(lam=STIFF_LAMBDA, perturbation=STIFF_PERTURBATION):
    """Prothero-Robinson: y' = lam (y - cos t) - sin t, exact cos t + perturbation e^{lam t}."""

    def a(t):
        return lam + 0.0 * t

    def b(t):
        return -lam * np.cos(t) - np.sin(t)

    def exact(t):
        return np.cos(t) + perturbation * np.exp(lam * t)

    return a, b, 1.0 + perturbation, exact


ORDER_METHODS = (
    "Explicit Euler",
    "Implicit Euler",
    "RK2",
    "AB2",
    "BDF2",
    "Crank-Nicolson",
    "RK3 (SSP)",
    "RK4",
)


def order_study():
    """Final-time errors and observed orders on the smooth test problem."""
    a, b, y0, exact = order_test_problem()
    errors = {}
    for method in ORDER_METHODS:
        errors[method] = np.array(
            [
                abs(
                    integrate(method, a, b, y0, ORDER_T_END, n)[1][-1]
                    - exact(ORDER_T_END)
                )
                for n in ORDER_STEPS
            ]
        )
    return errors


def observed_order(errors, steps=ORDER_STEPS):
    """Slope of log(error) against log(dt) between the two finest runs."""
    return np.log(errors[-2] / errors[-1]) / np.log(steps[-1] / steps[-2])


def orbit(method, dt=ORBIT_DT, n_steps=ORBIT_STEPS):
    """The mode y' = i y, y(0) = 1, whose exact solution stays on the unit circle."""
    return integrate(
        method, lambda t: 1j, lambda t: 0.0, 1.0 + 0j, n_steps * dt, n_steps
    )


def plot_orbits():
    """One rotating mode: growing, shrinking or staying on its circle."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.9))
    circle = np.exp(1j * np.linspace(0, 2 * np.pi, 200))
    left.plot(circle.real, circle.imag, color=C.gray, lw=1.2, label="exact")
    cases = (
        ("Explicit Euler", C.red, "o"),
        ("Implicit Euler", C.violet, "s"),
        ("Crank-Nicolson", C.blue, "^"),
    )
    for method, color, marker in cases:
        t, y = orbit(method)
        left.plot(y.real, y.imag, marker + "-", color=color, lw=1.3, ms=5, label=method)
        right.semilogy(t, np.abs(y), marker + "-", color=color, ms=5)
    right.axhline(1, color=C.gray, lw=1.2)
    left.set(
        xlabel="Re y", ylabel="Im y", aspect="equal", title="Out, in, or on the circle"
    )
    left.set(xlim=(-3.4, 3.6), ylim=(-5.2, 2.2))
    left.legend(fontsize=10, loc="lower left")
    right.set(
        xlabel="time t [s]",
        ylabel="amplitude |y|",
        title=rf"The factor per step, $\Delta t$ = {ORBIT_DT} s",
    )
    right.set_yticks((0.25, 0.5, 1, 2, 4), ("0.25", "0.5", "1", "2", "4"))
    right.yaxis.set_minor_formatter(NullFormatter())
    fig.tight_layout()
    return fig


def _complex_plane(ax, title):
    ax.axhline(0, color=C.gray, lw=0.8)
    ax.axvline(0, color=C.gray, lw=0.8)
    ax.set(xlabel=r"Re $\lambda\Delta t$", title=title, aspect="equal")


def plot_regions():
    """Stability regions and, on top of them, the eigenvalues of three operators."""
    fig, axes = plt.subplots(1, 3, figsize=(14, 5.6))
    x, y = np.linspace(-3.4, 1.4, 481), np.linspace(-3.2, 3.2, 641)
    z = x[None, :] + 1j * y[:, None]
    for name, color in EXPLICIT:
        size = np.abs(rk_stability_function(name, z))
        axes[0].contour(x, y, size, levels=[1], colors=[color], linewidths=2)
        axes[0].plot([], [], color=color, label=name)
    axes[0].set(ylabel=r"Im $\lambda\Delta t$", xlim=(-3.4, 2.6), ylim=(-3.2, 4.9))
    axes[0].legend(fontsize=10, loc="upper left", ncol=2)
    _complex_plane(axes[0], "Runge–Kutta: stable inside")

    for name, color in (("AB2", C.orange), ("BDF2", C.violet)):
        locus = boundary_locus(name)
        axes[1].fill(locus.real, locus.imag, color=color, alpha=0.15, lw=0)
        axes[1].plot(locus.real, locus.imag, color=color)
    axes[1].text(-1.5, 1.05, "AB2: stable\ninside", color=C.orange)
    axes[1].text(0.7, 0.25, "BDF2: unstable\nonly inside", color=C.violet)
    axes[1].set(xlim=(-1.6, 4.4), ylim=(-3.2, 4.9))
    _complex_plane(axes[1], "Two-step methods")

    central, upwind, diffusion = operator_eigenvalues()
    for name, color in (EXPLICIT[-1], EXPLICIT[0]):
        size = np.abs(rk_stability_function(name, z))
        axes[2].contourf(x, y, size, levels=[0, 1], colors=[color], alpha=0.12)
        axes[2].contour(x, y, size, levels=[1], colors=[color], linewidths=1.5)
    operators = (
        (central, "D", f"central advection, C = {ADVECTION_COURANT:g}"),
        (upwind, "o", f"upwind advection, C = {UPWIND_COURANT:g}"),
        (diffusion, "^", f"diffusion, r = {DIFFUSION_NUMBER:g}"),
    )
    for values, marker, label in operators:
        axes[2].plot(
            values.real,
            values.imag,
            marker,
            color=C.ink,
            ms=4,
            mfc="white",
            label=label,
        )
    axes[2].text(-1.35, -1.45, "Euler", color=C.red)
    axes[2].text(-1.6, 2.0, "RK4", color=C.blue)
    axes[2].set(xlim=(-3.4, 2.6), ylim=(-3.2, 4.9))
    axes[2].legend(fontsize=10, loc="upper left")
    _complex_plane(axes[2], "Do the eigenvalues fit?")
    fig.tight_layout()
    return fig


def plot_order(errors):
    """Error against the step, and against the work spent."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.6), sharey=True)
    dt = ORDER_T_END / np.array(ORDER_STEPS)
    for method, color in EXPLICIT:
        p = observed_order(errors[method])
        label = f"{method}: order {p:.2f}"
        left.loglog(dt, errors[method], "o-", color=color, ms=5, label=label)
        work = EVALUATIONS[method] * np.array(ORDER_STEPS)
        right.loglog(work, errors[method], "o-", color=color, ms=5)
    left.set(
        xlabel=r"time step $\Delta t$ [s]",
        ylabel="error at t = 2 s",
        title="The slope is the order",
        ylim=(1e-12, 30),
    )
    left.legend(fontsize=10, loc="lower right")
    right.set(
        xlabel="evaluations of the right-hand side",
        title="Four stages are worth their price",
    )
    fig.tight_layout()
    return fig


def plot_stiff():
    """A transient of one millisecond under steps of fifty milliseconds."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.5, 4.8))
    a, b, y0, exact = stiff_problem()
    fine = np.linspace(0, STIFF_T_END, 2001)
    left.plot(fine, exact(fine), color=C.gray, lw=1.2, label="exact")
    n_steps = int(round(STIFF_T_END / STIFF_DT))
    cases = (
        ("Crank-Nicolson", C.orange, "o"),
        ("Implicit Euler", C.violet, "s"),
        ("BDF2", C.blue, "^"),
    )
    for method, color, marker in cases:
        t, y = integrate(method, a, b, y0, STIFF_T_END, n_steps)
        left.plot(t, y, marker + "-", color=color, lw=1, ms=4, label=method)
    left.set(
        xlabel="time t [s]",
        ylabel="y",
        title="Stable is not the same as damped",
        ylim=(-1.1, 2.9),
    )
    left.legend(fontsize=10, loc="upper right", ncol=2)
    z = -np.logspace(-1, 3, 400)
    growth = (
        ("RK4", C.red, np.abs(rk_stability_function("RK4", z))),
        ("Crank-Nicolson", C.orange, None),
        ("Implicit Euler", C.violet, None),
        ("BDF2", C.blue, multistep_growth("BDF2", z)),
    )
    for name, color, value in growth:
        if value is None:
            value = np.abs(implicit_stability_function(name, z))
        right.loglog(-z, value, color=color, label=name)
    right.axhline(1, color=C.gray, lw=1)
    mark = -STIFF_LAMBDA * STIFF_DT
    right.axvline(mark, color=C.gray, lw=1, ls="--")
    right.text(1.15 * mark, 30, "step used\non the left", color=C.gray, size=10)
    right.set(
        xlabel=r"$-\lambda\Delta t$",
        ylabel="factor per step",
        title="Fast modes: blown up, flipped or removed",
        ylim=(1e-3, 1e3),
    )
    right.legend(fontsize=10, loc="lower left")
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    use_note_style()

    for name in RK_COEFFS:
        print(
            f"{name:15s} real-axis limit {real_axis_limit(name):.4f}, "
            f"imaginary-axis limit {imaginary_axis_limit(name):.4f}"
        )
    errors = order_study()
    for method in ORDER_METHODS:
        print(
            f"{method:15s} observed order {observed_order(errors[method]):.3f}, error at dt = {ORDER_T_END / ORDER_STEPS[-1]:.4g}: {errors[method][-1]:.2e}"
        )
    a, b, y0, exact = stiff_problem()
    n_big = int(round(STIFF_T_END / STIFF_DT))
    for method in ("Implicit Euler", "BDF2", "Crank-Nicolson", "RK4"):
        t, y = integrate(method, a, b, y0, STIFF_T_END, n_big)
        err = np.nanmax(np.abs(y[1:] - exact(t[1:]))) if np.isfinite(y[-1]) else np.inf
        print(f"stiff, dt = {STIFF_DT}: {method:15s} max error after t = 0: {err:.3e}")
    z = STIFF_LAMBDA * STIFF_DT
    print(
        f"z = {z:g}: |R| implicit Euler {abs(implicit_stability_function('Implicit Euler', z)):.4f}, "
        f"Crank-Nicolson {abs(implicit_stability_function('Crank-Nicolson', z)):.4f}, "
        f"BDF2 {multistep_growth('BDF2', z)[0]:.4f}, RK4 {abs(rk_stability_function('RK4', z)):.3e}"
    )

    for method in ("Explicit Euler", "Implicit Euler", "Crank-Nicolson"):
        y = orbit(method)[1]
        print(f"orbit: {method:15s} |y| after {ORBIT_STEPS} steps {abs(y[-1]):.4f}")

    figures = {
        "time_integrator_orbits.png": plot_orbits(),
        "time_integrator_stability.png": plot_regions(),
        "time_integrator_order.png": plot_order(errors),
        "time_integrator_stiff.png": plot_stiff(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
