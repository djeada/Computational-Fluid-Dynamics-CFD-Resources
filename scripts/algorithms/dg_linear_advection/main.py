"""Discontinuous Galerkin method for 1D periodic linear advection with an upwind flux and SSP-RK3.

Solves u_t + a u_x = 0 on the periodic unit interval with a modal Legendre
basis of degree p = 0..3 in every element, an upwind numerical flux at the
element faces and the three-stage strong-stability-preserving Runge-Kutta
method in time. The first figure shows a Gaussian pulse and a square pulse
after one period, with the same number of unknowns for p = 1 and p = 3. The
second shows the L2 error for a smooth wave, which falls as h^(p+1), and the
energy of the pulses with an upwind and with a central flux.
"""

import sys
from functools import lru_cache
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from numpy.polynomial import legendre

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

ADVECTION_SPEED = 1.0  # a [m/s]
DOMAIN_LENGTH = 1.0  # L [m], periodic
PERIOD = DOMAIN_LENGTH / ADVECTION_SPEED  # time for one transit [s]
CFL_BASE = 0.5  # dt = CFL_BASE / (2p + 1) * h / |a|
DEGREES = (0, 1, 2, 3)
N_ELEMENTS_STUDY = (4, 8, 16, 32, 64, 128, 256)
UNKNOWNS_PLOT = 80  # K (p + 1) of the pulse runs
N_QUAD = 12  # Gauss points for projection and error integrals


def legendre_values(xi, degree):
    """P_0..P_degree evaluated at xi, shape (degree + 1, len(xi))."""
    xi = np.atleast_1d(xi)
    return np.array(
        [legendre.legval(xi, np.eye(degree + 1)[m]) for m in range(degree + 1)]
    )


def volume_matrix(degree):
    """S_mn = integral over [-1, 1] of P_m'(xi) P_n(xi) dxi."""
    xq, wq = legendre.leggauss(degree + 2)
    p = legendre_values(xq, degree)
    dp = np.array(
        [
            legendre.legval(xq, legendre.legder(np.eye(degree + 1)[m]))
            for m in range(degree + 1)
        ]
    )
    return (dp * wq) @ p.T


class DGAdvection:
    """Semi-discrete DG operator for u_t + a u_x = 0 on a periodic uniform mesh.

    The state is an array c of shape (K, p + 1) of Legendre coefficients:
    on element k, u_h = sum_m c[k, m] P_m(xi) with x = x_k + (h / 2) xi.
    """

    def __init__(self, n_elements, degree, speed=ADVECTION_SPEED, flux="upwind"):
        self.k = n_elements
        self.p = degree
        self.a = speed
        self.flux = flux
        self.h = DOMAIN_LENGTH / n_elements
        self.centers = (np.arange(n_elements) + 0.5) * self.h
        m = np.arange(degree + 1)
        self.inv_mass = (2 * m + 1) / self.h  # inverse of the diagonal mass matrix
        self.sign_left = (-1.0) ** m  # P_m(-1)
        self.s = volume_matrix(degree)

    def project(self, func):
        """L2 projection of func onto the element polynomials."""
        xq, wq = legendre.leggauss(N_QUAD)
        p = legendre_values(xq, self.p)
        x = self.centers[:, None] + 0.5 * self.h * xq[None, :]
        m = np.arange(self.p + 1)
        return (func(x) * wq) @ p.T * (2 * m + 1) / 2.0

    def face_flux(self, c):
        """Numerical flux a u_hat at the right face of every element."""
        u_left_of_face = c.sum(axis=1)  # u_k(xi = +1)
        u_right_of_face = np.roll(c @ self.sign_left, -1)  # u_{k+1}(xi = -1)
        if self.flux == "upwind":
            u_hat = u_left_of_face if self.a >= 0 else u_right_of_face
        elif self.flux == "central":
            u_hat = 0.5 * (u_left_of_face + u_right_of_face)
        else:
            raise ValueError("flux must be 'upwind' or 'central'")
        return self.a * u_hat

    def rhs(self, c):
        """dc/dt = M^-1 [a S c - (f_hat_right P_m(1) - f_hat_left P_m(-1))]."""
        f_right = self.face_flux(c)
        f_left = np.roll(f_right, 1)
        volume = self.a * c @ self.s.T
        surface = f_right[:, None] - f_left[:, None] * self.sign_left[None, :]
        return (volume - surface) * self.inv_mass

    def stable_dt(self, cfl_base=CFL_BASE):
        return cfl_base / (2 * self.p + 1) * self.h / abs(self.a)

    def ssp_rk3_step(self, c, dt):
        c1 = c + dt * self.rhs(c)
        c2 = 0.75 * c + 0.25 * (c1 + dt * self.rhs(c1))
        return c / 3.0 + 2.0 / 3.0 * (c2 + dt * self.rhs(c2))

    def advance(self, c, t_end, dt=None):
        dt = self.stable_dt() if dt is None else dt
        n_steps = int(np.ceil(t_end / dt - 1e-12))
        dt = t_end / n_steps
        for _ in range(n_steps):
            c = self.ssp_rk3_step(c, dt)
        return c

    def evaluate(self, c, points_per_element=30):
        xi = np.linspace(-1.0, 1.0, points_per_element)
        p = legendre_values(xi, self.p)
        x = self.centers[:, None] + 0.5 * self.h * xi[None, :]
        return x, c @ p

    def l2_error(self, c, exact):
        xq, wq = legendre.leggauss(N_QUAD)
        p = legendre_values(xq, self.p)
        x = self.centers[:, None] + 0.5 * self.h * xq[None, :]
        err = c @ p - exact(x)
        return np.sqrt(0.5 * self.h * np.sum(wq * err**2))

    def mass(self, c):
        """Integral of u_h over the domain (only P_0 contributes)."""
        return self.h * c[:, 0].sum()

    def energy(self, c):
        """Squared L2 norm of u_h."""
        m = np.arange(self.p + 1)
        return np.sum(c**2 * self.h / (2 * m + 1))


def smooth_wave(x):
    return np.sin(2 * np.pi * x / DOMAIN_LENGTH)


def pulses(x):
    """Gaussian pulse centred at 0.25 and a square pulse on [0.6, 0.8]."""
    x = np.mod(x, DOMAIN_LENGTH)
    gauss = np.exp(-(((x - 0.25) / 0.05) ** 2))
    square = ((x > 0.6) & (x < 0.8)).astype(float)
    return gauss + square


def convergence_study(degrees=DEGREES, n_values=N_ELEMENTS_STUDY):
    """L2 error after one period for each degree and element count.

    The time step is reduced as h^((p+1)/3) relative to the base CFL so that
    the third-order time error stays below the spatial error of order p + 1.
    """
    results = {}
    for p in degrees:
        errs = []
        for k in n_values:
            solver = DGAdvection(k, p)
            dt = solver.stable_dt()
            if p >= 2:
                dt *= (solver.h / DOMAIN_LENGTH) ** ((p + 1) / 3.0 - 1.0)
                dt = min(dt, solver.stable_dt())
            c = solver.advance(solver.project(smooth_wave), PERIOD, dt)
            errs.append(solver.l2_error(c, smooth_wave))
        results[p] = np.array(errs)
    return np.array(n_values), results


def observed_orders(n_values, err):
    return np.log(err[:-1] / err[1:]) / np.log(n_values[1:] / n_values[:-1])


@lru_cache
def energy_history(flux, degree=3, n_elements=20, n_periods=5):
    """Energy of the pulses relative to the start after each tenth of a period.

    The time step is a tenth of the usual one, so that the losses of the
    Runge-Kutta method are negligible and only those at the faces remain.
    """
    solver = DGAdvection(n_elements, degree, flux=flux)
    c = solver.project(pulses)
    values = [solver.energy(c)]
    for _ in range(10 * n_periods):
        c = solver.advance(c, 0.1 * PERIOD, 0.1 * solver.stable_dt())
        values.append(solver.energy(c))
    return 0.1 * np.arange(len(values)), np.array(values) / values[0]


def plot_pulses(pulse_solutions):
    fig, axes = plt.subplots(
        1, 2, figsize=(13, 5), sharey=True, constrained_layout=True
    )
    x_fine = np.linspace(0.0, DOMAIN_LENGTH, 1001)
    names = {1: "straight lines", 3: "cubics"}
    for ax, (p, (solver, c)) in zip(axes, pulse_solutions.items(), strict=True):
        ax.plot(x_fine, pulses(x_fine), color=C.blue, lw=3, label="exact")
        x, u = solver.evaluate(c)
        for k in range(solver.k):
            ax.plot(x[k], u[k], color=C.orange, label="DG" if k == 0 else None)
        faces = np.arange(solver.k + 1) * solver.h
        ax.plot(faces, np.full(faces.size, -0.25), "|", color=C.gray, ms=9,
                label="element faces")  # fmt: skip
        ax.set(
            title=f"{solver.k} elements with {names[p]}, {solver.k * (p + 1)} unknowns",
            xlabel="$x$ [m]", ylim=(-0.35, 1.4),
        )  # fmt: skip
    axes[0].set_ylabel("$u$ after one period")
    axes[0].legend(loc="upper left")
    return fig


def plot_convergence(n_values, study):
    fig, axes = plt.subplots(1, 2, figsize=(13, 5), constrained_layout=True)
    ax = axes[0]
    for color, (p, err) in zip(
        (C.red, C.orange, C.aqua, C.blue), study.items(), strict=True
    ):
        rate = observed_orders(n_values, err)[-1]
        ax.loglog(n_values * (p + 1), err, "o-", color=color,
                  label=f"$p = {p}$, slope {rate:.2f}")  # fmt: skip
    ax.set(
        title="Smooth wave: the unknowns are better spent on degree",
        xlabel="number of unknowns $K(p + 1)$", ylabel="RMS error after one period",
    )  # fmt: skip
    ax.legend(loc="lower left")

    ax = axes[1]
    for flux, color in (("central", C.orange), ("upwind", C.blue)):
        t, energy = energy_history(flux)
        ax.plot(t, energy, color=color, label=f"{flux} flux")
    ax.set(
        title="Pulses, $p = 3$: the jumps at the faces dissipate",
        xlabel="periods", ylabel="energy relative to the start", ylim=(0.88, 1.01),
    )  # fmt: skip
    ax.legend(loc="lower left")
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)

    pulse_solutions = {}
    for p in (1, 3):
        solver = DGAdvection(UNKNOWNS_PLOT // (p + 1), p)
        c0 = solver.project(pulses)
        c = solver.advance(c0, PERIOD)
        pulse_solutions[p] = (solver, c)
        x, u = solver.evaluate(c)
        print(
            f"Pulses, p = {p}, K = {solver.k}: L2 error {solver.l2_error(c, pulses):.3e}, "
            f"max u {u.max():.3f}, min u {u.min():.3f}, "
            f"mass change {solver.mass(c) - solver.mass(c0):.1e}, "
            f"energy ratio {solver.energy(c) / solver.energy(c0):.4f}"
        )

    n_values, study = convergence_study()
    print("Smooth wave, L2 error after one period:")
    for p, err in study.items():
        text = ", ".join(f"K={k}: {e:.2e}" for k, e in zip(n_values, err))
        orders = " ".join(f"{q:.2f}" for q in observed_orders(n_values, err))
        print(f"  p = {p}: {text}\n         orders {orders}")

    for flux in ("central", "upwind"):
        _, energy = energy_history(flux)
        print(f"Pulses, p = 3, {flux} flux: energy after 5 periods {energy[-1]:.4f}")

    use_note_style()
    figures = {
        "dg_linear_advection.png": plot_pulses(pulse_solutions),
        "dg_convergence.png": plot_convergence(n_values, study),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
