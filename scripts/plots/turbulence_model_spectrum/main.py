"""Evaluate Pope's model energy spectrum and what it implies for DNS and LES.

The spectrum joins the energy-containing range, the -5/3 inertial range and the viscous
cut-off. Its two free constants are fixed by the kinetic energy and the dissipation, so
it answers quantitative questions: which eddies dissipate, how many grid points a direct
simulation needs, and how fine a filter must be to resolve 80% of the energy.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import root

sys.path.append(str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures
from _plotting import C, use_note_style

KOLMOGOROV = 1.5  # constant C of the inertial range
P0 = 2.0  # E ~ k^P0 for the largest eddies
BETA = 5.2  # rate of the exponential viscous cut-off
KMAX_ETA = 1.5  # resolution usually asked of a spectral DNS
BOX = 8.0  # side of the periodic box in integral scales L11
COURANT = 1 / 20  # sqrt(k) dt / dx in Pope's cost estimate
TURNOVERS = 4.0  # duration of a run in units of k / epsilon

# Units: turbulent kinetic energy k = 1 and dissipation eps = 1, hence L = k^1.5/eps = 1
# and the Kolmogorov length is eta = Re_L^(-3/4) with Re_L = k^2 / (eps nu).


class ModelSpectrum:
    """E(kappa) = C eps^(2/3) kappa^(-5/3) f_L(kappa L) f_eta(kappa eta)."""

    def __init__(self, r_lambda):
        self.r_lambda = r_lambda
        self.re_l = 3 * r_lambda**2 / 20
        self.eta = self.re_l**-0.75
        self.nu = 1 / self.re_l
        self.c_l, self.c_eta = 6.78, 0.40  # the limits for a high Reynolds number
        self.kappa = np.geomspace(1e-4, 40 / self.eta, 6000)
        solution = root(self._residual, [self.c_l, self.c_eta], tol=1e-12)
        if not solution.success:
            raise ValueError("no model spectrum exists at this Reynolds number")
        self.c_l, self.c_eta = solution.x
        self.E = self(self.kappa)

    def __call__(self, kappa):
        large = (kappa / np.sqrt(kappa**2 + abs(self.c_l))) ** (5 / 3 + P0)
        ke = kappa * self.eta
        small = np.exp(-BETA * ((ke**4 + self.c_eta**4) ** 0.25 - self.c_eta))
        return KOLMOGOROV * kappa ** (-5 / 3) * large * small

    def _residual(self, constants):
        self.c_l, self.c_eta = constants
        E = self(self.kappa)
        return [
            self.integral(E) - 1,
            self.integral(2 * self.nu * self.kappa**2 * E) - 1,
        ]

    def integral(self, values):
        """Integrate over all wavenumbers, on the logarithmic grid."""
        return np.trapezoid(values * self.kappa, np.log(self.kappa))

    def share_below(self, weight):
        """Cumulative share of a density over wavenumber, from the large eddies on."""
        x, f = np.log(self.kappa), weight * self.kappa
        total = np.r_[0, np.cumsum(np.diff(x) * (f[1:] + f[:-1]) / 2)]
        return total / total[-1]

    def energy_share(self):
        return self.share_below(self.E)

    def dissipation_share(self):
        return self.share_below(self.kappa**2 * self.E)

    def integral_scale(self):
        """Longitudinal L11 = (3 pi / 4) int E/kappa dkappa / k, isotropic turbulence."""
        return 3 * np.pi / 4 * self.integral(self.E / self.kappa)

    def cutoff_for_energy(self, share):
        """Wavenumber below which the given share of the energy lies."""
        return np.interp(share, self.energy_share(), self.kappa)

    def compensated_width(self, tolerance=0.1):
        """Ratio of the wavenumbers between which E is within tolerance of -5/3."""
        flat = self.E * self.kappa ** (5 / 3) / KOLMOGOROV
        inside = self.kappa[flat > 1 - tolerance]
        return inside[-1] / inside[0] if inside.size else 1.0


def dns_cost(spectrum):
    """Grid points per direction and time steps for a DNS of isotropic turbulence."""
    box = BOX * spectrum.integral_scale()
    kappa_max = KMAX_ETA / spectrum.eta
    points = 2 * kappa_max * box / (2 * np.pi)
    dx = box / points
    steps = TURNOVERS / (COURANT * dx)  # k = eps = 1: a turnover time and speed of 1
    return points, steps


def plot_spectrum():
    """Universal small scales, and the separation of energy and dissipation."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.7))
    for r_lambda, color in ((40, C.aqua), (200, C.blue), (1000, C.violet)):
        s = ModelSpectrum(r_lambda)
        scaled = s.E * s.nu**-1.25  # E / (eps nu^5)^(1/4)
        left.loglog(
            s.kappa * s.eta, scaled, color=color, label=rf"$R_\lambda$ = {r_lambda}"
        )
    line = np.geomspace(3e-4, 0.5, 10)
    left.loglog(line, 4 * KOLMOGOROV * line ** (-5 / 3), "--", color=C.gray, lw=1.2)
    left.text(6e-3, 5e4, r"slope $-5/3$", color=C.gray)
    left.set(
        xlim=(3e-5, 3),
        ylim=(1e-4, 1e8),
        xlabel=r"wavenumber $\kappa\eta$",
        ylabel=r"$E(\kappa)\,/\,(\varepsilon\nu^5)^{1/4}$",
        title="The small eddies share one curve",
    )
    left.legend(loc="upper right")
    s = ModelSpectrum(1000)
    x = s.kappa * s.eta
    energy = s.kappa * s.E
    dissipation = 2 * s.nu * s.kappa**3 * s.E
    for curve, color in ((energy, C.blue), (dissipation, C.orange)):
        right.semilogx(x, curve, color=color)
        right.fill_between(x, curve, color=color, alpha=0.15, lw=0)
    right.text(4e-4, 0.42, "energy", color=C.blue, ha="center")
    right.text(0.12, 0.45, "dissipation", color=C.orange, ha="right")
    right.set(
        xlim=(3e-5, 3),
        ylim=(0, 0.65),
        xlabel=r"wavenumber $\kappa\eta$",
        ylabel=r"share per unit of $\ln\kappa$",
        title=r"Energy and dissipation at $R_\lambda$ = 1000",
    )
    fig.tight_layout()
    return fig


def plot_dns_cost():
    """Grid and total work of a DNS against the Reynolds number of the eddies."""
    r_lambda = np.geomspace(40, 3000, 12)
    spectra = [ModelSpectrum(r) for r in r_lambda]
    re_l = np.array([s.re_l for s in spectra])
    points, steps = np.array([dns_cost(s) for s in spectra]).T
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.5))
    left.loglog(re_l, points**3, "o-", color=C.blue)
    left.loglog(re_l, 4.4 * re_l**2.25, "--", color=C.gray, lw=1.3)
    left.text(3e3, 6e7, r"$4.4\,Re_L^{9/4}$", color=C.gray)
    left.set(ylabel="grid points", title="Points in the box")
    days = points**3 * steps * 1000 / 1e15 / 86400
    right.loglog(re_l, days, "o-", color=C.blue)
    for level, name in ((1 / 1440, "a minute"), (1, "a day"), (365.25, "a year")):
        right.axhline(level, color=C.gray, lw=1, ls=":")
        right.text(260, 1.4 * level, name, color=C.gray)
    right.set(
        ylabel="run time [days]", title=r"Time at $10^{15}$ operations per second"
    )
    for ax in (left, right):
        ax.set_xlabel(r"$Re_L = k^2/(\varepsilon\nu)$")
    fig.tight_layout()
    return fig


def plot_les_cutoff():
    """Resolved shares against the filter width, and the growth of the grids."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.5))
    s = ModelSpectrum(1000)
    width = np.pi / s.kappa / s.integral_scale()
    left.semilogx(width, 100 * s.energy_share(), color=C.blue)
    left.semilogx(width, 100 * s.dissipation_share(), color=C.orange)
    limit = np.pi / s.cutoff_for_energy(0.8) / s.integral_scale()
    left.plot([limit, limit, 10], [0, 80, 80], ":", color=C.gray, lw=1.5)
    left.text(0.35, 84, "80%", color=C.gray)
    left.text(0.05, 101, "energy", color=C.blue)
    left.text(0.12, 7, "dissipation", color=C.orange)
    left.set(
        xlim=(10, 1e-3),
        ylim=(0, 108),
        xlabel=r"filter width $\Delta/L_{11}$ (finer to the right)",
        ylabel="resolved share [%]",
        title="LES keeps the energy, not the dissipation",
    )
    re = np.geomspace(1e6, 1e8, 20)
    rows = (
        ("DNS", 37 / 14, C.red),
        ("wall-resolved LES", 13 / 7, C.blue),
        ("wall-modeled LES", 1.0, C.aqua),
    )
    for name, power, color in rows:
        right.loglog(re, (re / 1e6) ** power, color=color, label=name)
    right.set(
        xlabel=r"plate Reynolds number $Re_{L_x}$",
        ylabel=r"grid points relative to $Re_{L_x} = 10^6$",
        title="Walls make the difference",
    )
    right.legend()
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    print(" R_lambda     Re_L    c_L   c_eta   L11/L  points/side    steps")
    for r_lambda in (40, 100, 200, 500, 1000):
        s = ModelSpectrum(r_lambda)
        points, steps = dns_cost(s)
        print(
            f"{r_lambda:9d} {s.re_l:8.0f} {s.c_l:6.2f} {s.c_eta:7.3f} "
            f"{s.integral_scale():7.3f} {points:12.0f} {steps:8.0f}"
        )
    figures = {
        "model_spectrum.png": plot_spectrum(),
        "dns_cost.png": plot_dns_cost(),
        "les_cutoff.png": plot_les_cutoff(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
