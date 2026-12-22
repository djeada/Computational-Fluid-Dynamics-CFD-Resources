"""Pressure and load capacity of a hydrodynamic journal bearing from the Reynolds equation.

The steady Reynolds equation for an incompressible film between a journal
rotating at omega and a stationary bearing is written in the non-dimensional
form d/dtheta(H^3 dP/dtheta) + d/dzeta(H^3 dP/dzeta) = 6 dH/dtheta with
H = 1 + eps cos(theta) and P = p c^2 / (mu omega R^2). It is discretised with
conservative central differences on a grid periodic in theta.

Three cases are solved: the infinitely long bearing without cavitation (the
full-Sommerfeld solution, checked against its closed form); the long bearing
with the Reynolds (Swift-Stieber) cavitation condition, posed as the linear
complementarity problem P >= 0 and solved by a primal-dual active-set method;
and the finite bearing with L/D = 1 under the same condition. The script plots
pressure against angle for the three models, the Sommerfeld number against the
eccentricity ratio together with the short-bearing (Ocvirk) formula and the
Raimondi-Boyd design table, the film pressure drawn around the journal of a
worked example, and the friction coefficient against the bearing characteristic.
A last figure shows the load-life rule and the scatter of rolling bearings.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import BLUES, C, use_note_style  # noqa: E402

N_THETA = 144  # grid points around the bearing
N_AXIAL = 41  # grid points across the length of the finite bearing (incl. edges)
LENGTH_OVER_DIAMETER = 1.0  # L/D of the finite bearing
PROFILE_ECCENTRICITIES = (0.2, 0.4, 0.6, 0.8)  # eps = e/c of the pressure plots
CURVE_ECCENTRICITIES = (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.97)
FIELD_ECCENTRICITY = 0.6  # eps of the pressure profiles compared in the figure

# Journal bearing of the worked example.
EXAMPLE = {
    "radius": 0.040,  # R (m)
    "length": 0.080,  # L (m)
    "clearance": 60e-6,  # c (m)
    "viscosity": 0.025,  # mu (Pa s)
    "speed": 20.0,  # N (rev/s)
    "load": 10_000.0,  # W (N)
}

# Rolling bearings: ISO 281 load-life exponents, and the Weibull slope used there.
LIFE_EXPONENT = {"ball": 3.0, "roller": 10.0 / 3.0}
WEIBULL_SLOPE = 1.5
RATING = 29.1  # dynamic load rating C of the deep groove ball bearing (kN)

# Raimondi and Boyd (1958), full 360 deg journal bearing, L/D = 1:
# eccentricity ratio, Sommerfeld number, attitude angle (deg).
RAIMONDI_BOYD_LD1 = np.array(
    [
        [0.1, 1.33, 79.5],
        [0.2, 0.631, 74.02],
        [0.4, 0.264, 63.10],
        [0.6, 0.121, 50.58],
        [0.8, 0.0446, 36.24],
        [0.9, 0.0188, 26.45],
        [0.97, 0.00474, 15.47],
    ]
)


def film(theta, eps):
    """Non-dimensional film thickness H = h/c, theta measured from h_max."""
    return 1.0 + eps * np.cos(theta)


def sommerfeld_pressure(theta, eps):
    """Closed-form full-Sommerfeld pressure P = p c^2 / (mu omega R^2), long bearing."""
    return (
        6 * eps * np.sin(theta) * (2 + eps * np.cos(theta))
        / ((2 + eps**2) * (1 + eps * np.cos(theta)) ** 2)
    )  # fmt: skip


def sommerfeld_number_full(eps):
    """S = (2 + eps^2) sqrt(1 - eps^2) / (12 pi^2 eps), full-Sommerfeld long bearing."""
    return (2 + eps**2) * np.sqrt(1 - eps**2) / (12 * np.pi**2 * eps)


def sommerfeld_number_short(eps, l_over_d):
    """Short-bearing (Ocvirk) Sommerfeld number with half-Sommerfeld cavitation.

    S (L/D)^2 = (1 - eps^2)^2 / (pi eps sqrt(pi^2 (1 - eps^2) + 16 eps^2)).
    """
    root = np.sqrt(np.pi**2 * (1 - eps**2) + 16 * eps**2)
    return (1 - eps**2) ** 2 / (np.pi * eps * root) / l_over_d**2


def assemble(eps, n_theta, n_axial=None, l_over_r=None):
    """Matrix A of -div(H^3 grad P) and right-hand side b = -6 dH/dtheta.

    Unknowns are ordered theta-fastest. In 1D (n_axial is None) the grid has
    n_theta points; in 2D it has n_theta x (n_axial - 2) interior points with
    P = 0 on the two bearing edges. Fluxes use H at the cell faces, so the
    scheme is conservative. Returns (A, b, theta, zeta).
    """
    dth = 2 * np.pi / n_theta
    theta = np.arange(n_theta) * dth
    h_east = film(theta + 0.5 * dth, eps) ** 3
    h_west = film(theta - 0.5 * dth, eps) ** 3
    # Source: 6 dH/dtheta integrated over the cell, divided by dtheta.
    source = 6 * (film(theta + 0.5 * dth, eps) - film(theta - 0.5 * dth, eps)) / dth
    if n_axial is None:
        n_z, zeta, dz = 1, np.zeros(1), None
    else:
        zeta_all = np.linspace(-0.5 * l_over_r, 0.5 * l_over_r, n_axial)
        zeta, dz = zeta_all[1:-1], zeta_all[1] - zeta_all[0]
        n_z = zeta.size
    rows, cols, vals = [], [], []
    idx = np.arange(n_theta * n_z).reshape(n_z, n_theta)
    for k in range(n_z):
        i = idx[k]
        ie, iw = np.roll(i, -1), np.roll(i, 1)
        diag = (h_east + h_west) / dth**2
        rows += [i, i, i]
        cols += [i, ie, iw]
        vals += [diag, -h_east / dth**2, -h_west / dth**2]
        if n_axial is not None:
            h3 = film(theta, eps) ** 3  # H does not vary along the axis
            rows.append(i)
            cols.append(i)
            vals.append(2 * h3 / dz**2)
            for kk in (k - 1, k + 1):
                if 0 <= kk < n_z:  # neighbours on the edges are P = 0
                    rows.append(i)
                    cols.append(idx[kk])
                    vals.append(-h3 / dz**2)
    n = n_theta * n_z
    a = coo_matrix(
        (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
        shape=(n, n),
    ).tocsr()
    b = -np.tile(source, n_z)
    return a, b, theta, zeta


def fix_supply_line(a, b, n_theta, n_z):
    """Impose P = 0 on the line theta = 0 (axial supply groove at h_max)."""
    a = a.tolil()
    for k in range(n_z):
        row = k * n_theta
        a.rows[row], a.data[row] = [row], [1.0]
        b[row] = 0.0
    return a.tocsr(), b


def solve_lcp(a, b, max_iter=500):
    """Solve A P = b with P >= 0, A P - b >= 0, P (A P - b) = 0 by primal-dual active set.

    Each iteration solves the linear system with P = 0 on the current
    cavitated set and moves points in or out of it by the sign of P and of the
    multiplier A P - b. The cavitation front moves by about one grid point per
    iteration, so the unconstrained (full-Sommerfeld) solution is used as the
    starting guess. Returns (P, iterations).
    """
    n = b.size
    tol = 1e-10 * np.abs(b).max()  # ignores round-off on the P = 0 supply line
    cavitated = spsolve(a.tocsc(), b) < -tol  # start from the unconstrained solution
    for it in range(1, max_iter + 1):
        free = ~cavitated
        p = np.zeros(n)
        p[free] = spsolve(a[free][:, free].tocsc(), b[free])
        multiplier = a @ p - b
        multiplier[free] = 0.0
        new = (multiplier - p) > tol
        if np.array_equal(new, cavitated):
            return p, it
        cavitated = new
    raise RuntimeError("active-set iteration did not converge")


def solve_long(eps, n_theta=N_THETA, cavitation=True):
    """Pressure P(theta) of the infinitely long bearing."""
    a, b, theta, _ = assemble(eps, n_theta)
    a, b = fix_supply_line(a, b, n_theta, 1)
    p = solve_lcp(a, b)[0] if cavitation else spsolve(a.tocsc(), b)
    return theta, p


def solve_finite(eps, l_over_d=LENGTH_OVER_DIAMETER, n_theta=N_THETA, n_axial=N_AXIAL):
    """Pressure P(theta, zeta) of a finite bearing with Reynolds cavitation."""
    l_over_r = 2 * l_over_d
    a, b, theta, zeta = assemble(eps, n_theta, n_axial, l_over_r)
    a, b = fix_supply_line(a, b, n_theta, zeta.size)
    p, _ = solve_lcp(a, b)
    return theta, zeta, p.reshape(zeta.size, n_theta)


def load_components(theta, p, dzeta=None):
    """Integrals of P cos(theta) and P sin(theta) over the film (trapezoid in zeta).

    For a 1D profile they are per unit length in units of mu omega R^3 / c^2;
    for a 2D field (rows = axial stations) in units of mu omega R^4 / c^2.
    """
    dth = theta[1] - theta[0]
    if p.ndim == 1:
        return np.sum(p * np.cos(theta)) * dth, np.sum(p * np.sin(theta)) * dth
    # Interior rows only; the edges have P = 0 and add nothing.
    return (
        np.sum(p * np.cos(theta)) * dth * dzeta,
        np.sum(p * np.sin(theta)) * dth * dzeta,
    )


def sommerfeld_and_attitude(theta, p, l_over_r=None, dzeta=None):
    """Sommerfeld number S = mu N L D / W (R/c)^2 and attitude angle (deg).

    With W = I mu omega R^3 / c^2 per unit length (1D) or I mu omega R^4 / c^2
    (2D), S = 1/(pi I) for the long bearing and S = (L/R)/(pi I) for the finite one.
    """
    wc, ws = load_components(theta, p, dzeta)
    total = np.hypot(wc, ws)
    s = 1 / (np.pi * total) if l_over_r is None else l_over_r / (np.pi * total)
    return s, np.degrees(np.arctan2(abs(ws), abs(wc)))


def curves():
    """Sommerfeld number and attitude angle against eps for every model."""
    eps = np.array(CURVE_ECCENTRICITIES)
    long_full = np.array(
        [sommerfeld_and_attitude(*solve_long(e, cavitation=False)) for e in eps]
    )
    long_rey = np.array([sommerfeld_and_attitude(*solve_long(e)) for e in eps])
    finite = []
    l_over_r = 2 * LENGTH_OVER_DIAMETER
    for e in eps:
        theta, zeta, p = solve_finite(e)
        finite.append(sommerfeld_and_attitude(theta, p, l_over_r, zeta[1] - zeta[0]))
    return eps, long_full, long_rey, np.array(finite)


def eccentricity(sommerfeld):
    """Eccentricity ratio of the finite bearing at a given Sommerfeld number."""

    def residual(eps):
        theta, zeta, p = solve_finite(eps)
        s, _ = sommerfeld_and_attitude(
            theta, p, 2 * LENGTH_OVER_DIAMETER, zeta[1] - zeta[0]
        )
        return np.log(s / sommerfeld)

    return brentq(residual, 0.05, 0.97, xtol=1e-5)


def friction_variable(eps):
    """(S, (R/c) f, (R/c) f by Petroff) of the finite bearing, friction on the journal.

    The shear stress mu omega R / h + (h / 2R) dp/dtheta is integrated around the
    whole journal, as if the ruptured part of the film were still full of oil.
    """
    theta, zeta, p = solve_finite(eps)
    l_over_r, dzeta = 2 * LENGTH_OVER_DIAMETER, zeta[1] - zeta[0]
    s, _ = sommerfeld_and_attitude(theta, p, l_over_r, dzeta)
    ws = load_components(theta, p, dzeta)[1] / l_over_r
    force = 2 * np.pi / np.sqrt(1 - eps**2) + 0.5 * eps * abs(ws)
    return s, force * np.pi * s, 2 * np.pi**2 * s


def rating_life(load, rating=RATING, kind="ball"):
    """L10 in millions of revolutions; load and rating in the same unit."""
    return (rating / np.asarray(load, dtype=float)) ** LIFE_EXPONENT[kind]


def survival(life_ratio, slope=WEIBULL_SLOPE):
    """Fraction of bearings still running at life_ratio = L / L10 (Weibull)."""
    return 0.9 ** (np.asarray(life_ratio, dtype=float) ** slope)


def reliability_factor(reliability, slope=WEIBULL_SLOPE):
    """a1 = L / L10 at which the given fraction survives (Weibull)."""
    return (np.log(reliability) / np.log(0.9)) ** (1 / slope)


def make_figure(curve_data):
    """Pressure around the film for three models; the design chart S(eps)."""
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 5))
    eps0 = FIELD_ECCENTRICITY
    fine = np.linspace(0, 2 * np.pi, 721)
    ax.plot(
        np.degrees(fine),
        sommerfeld_pressure(fine, eps0),
        color=C.gray,
        ls="--",
        label="long, oil that can be pulled",
    )
    theta, p = solve_long(eps0)
    ax.plot(np.degrees(theta), p, color=C.orange, label="long, film ruptures")
    theta, zeta, field = solve_finite(eps0)
    ax.plot(
        np.degrees(theta),
        field[zeta.size // 2],
        color=C.blue,
        label="$L = D$, film ruptures",
    )
    ax.axhline(0, color=C.ink, lw=1)
    ax.axvline(180, color=C.gray, lw=1, ls=":")
    ax.text(183, -7.6, "thinnest film", color=C.gray)
    ax.set(
        xlim=(0, 360),
        ylim=(-8, 12),
        xticks=range(0, 361, 60),
        xlabel="angle from the thickest film [deg]",
        ylabel=r"$p\,c^2/(\mu\omega R^2)$",
        title="Oil pushes, but it does not pull",
    )
    ax.legend(loc="upper left")

    eps, _, long_rey, finite = curve_data
    fine = np.linspace(0.08, 0.97, 200)
    short = sommerfeld_number_short(fine, LENGTH_OVER_DIAMETER)
    bx.semilogy(eps, long_rey[:, 0], color=C.orange, label="infinitely long")
    bx.semilogy(eps, finite[:, 0], color=C.blue, label="$L = D$")
    bx.semilogy(fine, short, color=C.violet, ls="--", label="short-bearing formula")
    rb = RAIMONDI_BOYD_LD1
    bx.semilogy(rb[:, 0], rb[:, 1], "x", color=C.ink, ms=9, mew=2.2)
    bx.semilogy([], [], "x", color=C.ink, ms=9, mew=2.2, label="Raimondi and Boyd")
    bx.set(
        xlim=(0, 1),
        ylim=(1e-3, 10),
        xlabel=r"eccentricity ratio $\varepsilon$",
        ylabel="Sommerfeld number $S$",
        title="More load, smaller S, nearer the wall",
    )
    bx.legend(loc="lower left")
    fig.tight_layout()
    return fig


def example_bearing(data=None):
    """Operating state of the example: S, eps, attitude (deg), h_min (m), peak pressure (Pa)."""
    d = EXAMPLE if data is None else data
    mean = d["load"] / (2 * d["radius"] * d["length"])
    s = d["viscosity"] * d["speed"] / mean * (d["radius"] / d["clearance"]) ** 2
    eps = eccentricity(s)
    theta, zeta, p = solve_finite(eps)
    _, attitude = sommerfeld_and_attitude(
        theta, p, 2 * LENGTH_OVER_DIAMETER, zeta[1] - zeta[0]
    )
    omega = 2 * np.pi * d["speed"]
    scale = d["viscosity"] * omega * (d["radius"] / d["clearance"]) ** 2
    return {
        "s": s,
        "eps": eps,
        "attitude": attitude,
        "h_min": d["clearance"] * (1 - eps),
        "theta": theta,
        "zeta": zeta,
        "pressure": p * scale,
        "friction": friction_variable(eps)[1] * d["clearance"] / d["radius"],
    }


def plot_film():
    """Film pressure around the journal of the example, and over its unrolled surface."""
    state = example_bearing()
    theta, zeta, p = state["theta"], state["zeta"], state["pressure"] / 1e6
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 5.6), width_ratios=[1, 1.15])
    # Journal turns counter-clockwise, load down. The thinnest film lies at the
    # attitude angle past the bottom, in the direction of rotation.
    thin = -np.pi / 2 + np.radians(state["attitude"])
    angle = thin + np.pi + theta  # theta = 0 at the thickest film
    clearance = 0.18  # drawn clearance / journal radius
    centre = clearance * state["eps"] * np.array([np.cos(thin), np.sin(thin)])
    circ = np.linspace(0, 2 * np.pi, 400)
    bore = 1 + clearance
    ax.fill(1.7 * np.cos(circ), 1.7 * np.sin(circ), color=C.light)
    ax.fill(bore * np.cos(circ), bore * np.sin(circ), color="#fff3d6")
    ax.fill(
        centre[0] + np.cos(circ), centre[1] + np.sin(circ), color="white", ec=C.gray
    )
    middle = p[zeta.size // 2]
    outward = np.array([np.cos(angle), np.sin(angle)])
    foot = centre[:, None] + outward
    for k in range(0, theta.size, 4):
        if middle[k] > 0.15:
            length = 0.45 * middle[k] / middle.max()
            start = foot[:, k] - length * outward[:, k]
            ax.plot(*np.array([start, foot[:, k]]).T, color=C.blue, lw=1.6)
    inner = foot - 0.45 * middle / middle.max() * outward
    ax.plot(*inner[:, middle > 0], color=C.blue)
    ax.plot(0, 0, "+", color=C.ink, ms=14, mew=2)
    ax.plot(*centre, "o", color=C.blue, ms=7)
    arrow = {"arrowstyle": "-|>", "color": C.red, "lw": 3, "mutation_scale": 18}
    ax.annotate("", (centre[0], 0.62), (centre[0], 1.65), arrowprops=arrow)
    ax.text(centre[0] + 0.08, 1.3, "10 kN", color=C.red)
    turn = np.linspace(np.radians(150), np.radians(205), 40)
    ax.plot(0.75 * np.cos(turn), 0.75 * np.sin(turn), color=C.ink, lw=1.6)
    spin = arrow | {"color": C.ink, "lw": 1.6}
    end = 0.75 * np.array([[np.cos(a), np.sin(a)] for a in turn[[-3, -1]]])
    ax.annotate("", end[1], end[0], arrowprops=spin)
    ax.set(xlim=(-1.75, 1.75), ylim=(-1.75, 1.75), aspect="equal")
    ax.set_title("The pressure that carries 10 kN")
    ax.axis("off")

    dz = zeta[1] - zeta[0]
    axial = 40 * np.concatenate(([zeta[0] - dz], zeta, [zeta[-1] + dz]))
    field = np.pad(np.maximum(p, 0), ((1, 1), (0, 0)))
    levels = np.arange(0, 4.6, 0.5)
    filled = bx.contourf(np.degrees(theta), axial, field, levels=levels, cmap=BLUES)
    fig.colorbar(filled, ax=bx, label="film pressure [MPa]")
    bx.axvline(180, color=C.gray, ls=":", lw=1.2)
    bx.set(
        xlabel="angle from the thickest film [deg]",
        ylabel="position along the shaft [mm]",
        xticks=range(0, 360, 60),
        title="Unrolled: zero at the ends",
    )
    bx.grid(False)
    fig.tight_layout()
    return fig


def plot_friction():
    """Friction coefficient against mu N / P for R/c = 1000, with Petroff's law."""
    ratio = 1000.0
    eps = np.array([0.02, 0.05, *CURVE_ECCENTRICITIES, 0.98])
    s, f, petroff = np.array([friction_variable(e) for e in eps]).T
    hersey = s / ratio**2
    fig, ax = plt.subplots(figsize=(9, 5))
    ax.loglog(hersey, petroff / ratio, color=C.orange, ls="--", label="Petroff's law")
    ax.loglog(hersey, f / ratio, color=C.blue, label="computed, full film")
    x = np.array([8e-11, 3e-10, 7e-10, 1.4e-9, 2.6e-9, hersey[-1] * 1.02])
    y = np.array([0.1, 0.095, 0.06, 0.012, 0.0014, f[-1] / ratio])
    smooth = PchipInterpolator(np.log(x), np.log(y))
    x = np.geomspace(x[0], x[-1], 200)
    y = np.exp(smooth(np.log(x)))
    ax.loglog(x, y, color=C.gray, ls=":", label="sketch, surfaces touch")
    ax.axvspan(5e-11, x[-1], color=C.red, alpha=0.06)
    ax.set(
        xlim=(5e-11, 1e-5),
        ylim=(2e-4, 1),
        xlabel=r"$\mu N/P$",
        ylabel="friction coefficient",
        title="Least friction just before the surfaces touch",
    )
    ax.legend(loc="upper right")
    fig.tight_layout()
    return fig


def plot_life():
    """Rating life against load; survival of a group of identical bearings."""
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 4.7))
    load = np.geomspace(1.5, 15, 100)
    for kind, color in (("ball", C.blue), ("roller", C.orange)):
        hours = rating_life(load, kind=kind) * 1e6 / (60 * 1800)
        ax.loglog(load, hours, color=color, label=kind)
    for value, text in ((5.70, "1230 h"), (2.85, "9860 h")):
        hours = rating_life(value) * 1e6 / (60 * 1800)
        ax.plot(value, hours, "o", color=C.ink, zorder=5)
        ax.text(value * 0.95, hours * 0.62, text, ha="right")
    ax.set(
        xlim=(1.5, 15),
        ylim=(50, 1e5),
        xticks=(2, 5, 10),
        xticklabels=("2", "5", "10"),
        xlabel="equivalent load [kN]",
        ylabel="rating life at 1800 rpm [h]",
        title="Half the load, eight times the life",
    )
    ax.minorticks_off()
    ax.legend(loc="upper right")
    ratio = np.linspace(0, 12, 400)
    bx.plot(ratio, 100 * survival(ratio), color=C.blue)
    median = reliability_factor(0.5)
    for x, y, text in ((1, 90, "$L_{10}$"), (median, 50, f"{median:.1f} $L_{{10}}$")):
        bx.plot(x, y, "o", color=C.ink, zorder=5)
        bx.text(x + 0.3, y + 1, text)
    bx.set(
        xlim=(0, 12),
        ylim=(0, 102),
        xlabel="life / rating life",
        ylabel="bearings still running [%]",
        title="Identical bearings, very different lives",
    )
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    use_note_style()

    for e in PROFILE_ECCENTRICITIES:
        theta, p = solve_long(e, cavitation=False)
        err = (
            np.abs(p - sommerfeld_pressure(theta, e)).max()
            / sommerfeld_pressure(theta, e).max()
        )
        print(f"eps = {e}: full-Sommerfeld FD max error {err:.1e} of peak pressure")
    data = curves()
    eps, long_full, long_rey, finite = data
    print(" eps   S_full  S_long_Rey  S_L/D=1  phi_L/D=1  S_short")
    for k, e in enumerate(eps):
        print(
            f"{e:4.2f}  {long_full[k, 0]:.4f}  {long_rey[k, 0]:.4f}      "
            f"{finite[k, 0]:.4f}   {finite[k, 1]:5.1f}     "
            f"{sommerfeld_number_short(e, LENGTH_OVER_DIAMETER):.4f}"
        )

    state = example_bearing()
    print(
        f"example: S = {state['s']:.4f}, eps = {state['eps']:.3f}, attitude "
        f"{state['attitude']:.1f} deg, h_min = {1e6 * state['h_min']:.1f} um, "
        f"peak pressure {state['pressure'].max() / 1e6:.2f} MPa"
    )
    power = state["friction"] * EXAMPLE["load"] * EXAMPLE["radius"]
    power *= 2 * np.pi * EXAMPLE["speed"]
    print(f"example: friction coefficient {state['friction']:.5f}, {power:.0f} W")
    for reliability in (0.95, 0.99, 0.5):
        print(f"a1({reliability}) = {reliability_factor(reliability):.3f}")

    finish_figures(
        {
            "bearings_journal_reynolds.png": make_figure(data),
            "journal_film.png": plot_film(),
            "journal_friction.png": plot_friction(),
            "bearing_life.png": plot_life(),
        },
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
