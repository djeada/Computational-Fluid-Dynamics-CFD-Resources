"""Column buckling: critical stress against slenderness, buckled modes, imperfections.

The first figure draws the column curves of a structural steel: Euler, Johnson and
AISC 360 for a centred load, and the secant formula for a load off centre. The
second shows the first buckled mode for the four classic end conditions, from a
finite-element eigenvalue problem (Hermite beam elements with the consistent
geometric stiffness matrix). The third shows how an initial bow grows with the load
and recovers the critical load from synthetic readings with a Southwell plot.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq

# Allow execution with `python main.py` from any working directory.
sys.path.append(str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures
from _plotting import C, use_note_style

E_STEEL = 200.0e9  # Young's modulus (Pa)
SIGMA_Y = 250.0e6  # yield strength (Pa)
ECCENTRICITY_RATIOS = (0.1, 0.3)  # e c / r^2 for the secant-formula curves
N_ELEMENTS = 40  # elements per column in the buckling eigenproblem

# Southwell test on a pin-ended solid round steel strut.
STRUT_LENGTH = 2.0  # m
STRUT_DIAMETER = 0.030  # m
STRUT_CROOKEDNESS = STRUT_LENGTH / 1000  # initial mid-height bow (m)
READING_NOISE = 0.02e-3  # standard deviation of the dial-gauge readings (m)
SEED = 3

END_CONDITIONS = {
    # name: (constrained DOFs at x = 0, constrained DOFs at x = L, theoretical K)
    "Pinned-pinned": (("v",), ("v",), 1.0),
    "Fixed-free": (("v", "theta"), (), 2.0),
    "Fixed-pinned": (("v", "theta"), ("v",), 0.699),
    "Fixed-fixed": (("v", "theta"), ("v", "theta"), 0.5),
}


def euler_stress(slenderness, e=E_STEEL):
    """Euler critical stress pi^2 E / (KL/r)^2 (Pa)."""
    return np.pi**2 * e / np.asarray(slenderness, dtype=float) ** 2


def transition_slenderness(e=E_STEEL, sy=SIGMA_Y):
    """Slenderness where the Johnson parabola touches the Euler curve."""
    return np.sqrt(2 * np.pi**2 * e / sy)


def johnson_stress(slenderness, e=E_STEEL, sy=SIGMA_Y):
    """Johnson parabola sy - (sy lambda / (2 pi))^2 / E (Pa)."""
    lam = np.asarray(slenderness, dtype=float)
    return sy - (sy * lam / (2 * np.pi)) ** 2 / e


def aisc_stress(slenderness, e=E_STEEL, sy=SIGMA_Y):
    """AISC 360 nominal flexural-buckling stress F_cr (Pa)."""
    fe = euler_stress(np.maximum(slenderness, 1e-9), e)
    return np.where(sy / fe <= 2.25, 0.658 ** (sy / fe) * sy, 0.877 * fe)


def secant_stress(slenderness, ecc_ratio, e=E_STEEL, sy=SIGMA_Y):
    """Mean stress P/A at which the secant formula reaches first yield (Pa)."""

    def peak_minus_yield(mean, lam):
        arg = 0.5 * lam * np.sqrt(mean / e)
        return mean * (1 + ecc_ratio / np.cos(arg)) - sy

    out = []
    for lam in np.atleast_1d(slenderness):
        if ecc_ratio == 0:  # a centred load: yield or Euler, whichever is lower
            out.append(min(sy, euler_stress(lam, e)))
            continue
        upper = min(sy, euler_stress(lam, e)) * (1 - 1e-12)
        out.append(brentq(peak_minus_yield, 1e-6 * sy, upper, args=(lam,)))
    return np.array(out)


def beam_matrices(length, n_elements, ei=1.0):
    """Global elastic and geometric stiffness of a column, DOFs (v, theta) per node."""
    h = length / n_elements
    ke = (ei / h**3) * np.array(
        [
            [12, 6 * h, -12, 6 * h],
            [6 * h, 4 * h**2, -6 * h, 2 * h**2],
            [-12, -6 * h, 12, -6 * h],
            [6 * h, 2 * h**2, -6 * h, 4 * h**2],
        ]
    )
    kg = (1 / (30 * h)) * np.array(
        [
            [36, 3 * h, -36, 3 * h],
            [3 * h, 4 * h**2, -3 * h, -(h**2)],
            [-36, -3 * h, 36, -3 * h],
            [3 * h, -(h**2), -3 * h, 4 * h**2],
        ]
    )
    n_dof = 2 * (n_elements + 1)
    k = np.zeros((n_dof, n_dof))
    g = np.zeros((n_dof, n_dof))
    for el in range(n_elements):
        dofs = slice(2 * el, 2 * el + 4)
        k[dofs, dofs] += ke
        g[dofs, dofs] += kg
    return k, g


def buckling_mode(condition, length=1.0, ei=1.0, n_elements=N_ELEMENTS):
    """Lowest critical load and mode of a column with the named end conditions.

    Solves K phi = P K_G phi. Returns (P_cr, x, v) with v scaled to max |v| = 1.
    """
    base, top, _ = END_CONDITIONS[condition]
    k, g = beam_matrices(length, n_elements, ei)
    offset = {"v": 0, "theta": 1}
    last = 2 * n_elements
    fixed = [offset[d] for d in base] + [last + offset[d] for d in top]
    free = np.setdiff1d(np.arange(k.shape[0]), fixed)
    values, vectors = eigh(k[np.ix_(free, free)], g[np.ix_(free, free)])
    u = np.zeros(k.shape[0])
    u[free] = vectors[:, 0]
    v = u[0::2]
    v /= v[np.argmax(np.abs(v))]
    return values[0], np.linspace(0, length, n_elements + 1), v


def effective_length_factor(condition, n_elements=N_ELEMENTS):
    """K = sqrt(pi^2 EI / (P_cr L^2)) from the finite-element critical load."""
    p_cr, _, _ = buckling_mode(condition, n_elements=n_elements)
    return np.pi / np.sqrt(p_cr)


def southwell_readings(seed=SEED):
    """Synthetic loads (N) and extra mid-height deflections (m) of the test strut."""
    area = np.pi * STRUT_DIAMETER**2 / 4
    inertia = area * STRUT_DIAMETER**2 / 16
    p_cr = np.pi**2 * E_STEEL * inertia / STRUT_LENGTH**2
    rng = np.random.default_rng(seed)
    loads = p_cr * np.linspace(0.15, 0.85, 12)
    ratio = loads / p_cr
    delta = STRUT_CROOKEDNESS * ratio / (1 - ratio)
    return p_cr, loads, delta + READING_NOISE * rng.standard_normal(loads.size)


def southwell_fit(loads, delta):
    """Fit delta/P = delta/P_cr + delta_0/P_cr; return (P_cr, delta_0)."""
    slope, intercept = np.polyfit(delta, delta / loads, 1)
    return 1 / slope, intercept / slope


def amplification(ratio):
    """Factor 1/(1 - P/P_cr) by which an axial load magnifies an initial bow."""
    return 1.0 / (1.0 - np.asarray(ratio, dtype=float))


def first_yield_load(p_cr, area, modulus_section, bow, sy=SIGMA_Y):
    """Load at which a bowed pin-ended column first reaches yield (Perry's equation).

    P/A + P bow/(S (1 - P/P_cr)) = sy is a quadratic in P; the smaller root counts.
    """
    squash = sy * area
    total = squash + p_cr * (1.0 + bow * area / modulus_section)
    return 0.5 * (total - np.sqrt(total**2 - 4.0 * squash * p_cr))


def plot_column_curves():
    """Critical stress against slenderness: theory, design and yielding."""
    lam = np.linspace(1, 250, 600)
    lam_t = transition_slenderness()
    lam_y = np.sqrt(np.pi**2 * E_STEEL / SIGMA_Y)
    mpa = 1e-6
    fig, (left, right) = plt.subplots(1, 2, figsize=(12.5, 4.8), sharey=True)
    above = lam >= lam_t
    for ax in (left, right):
        ax.plot(lam, euler_stress(lam) * mpa, ":", color=C.gray, label="Euler")
        ax.axhline(SIGMA_Y * mpa, color=C.red, lw=1.2, ls="--")
        ax.set(xlabel="slenderness $KL/r$", xlim=(0, 250), ylim=(0, 340))
    curve = np.where(above, euler_stress(lam), johnson_stress(lam))
    left.plot(lam, curve * mpa, color=C.blue, label="Johnson, then Euler")
    left.plot(lam, aisc_stress(lam) * mpa, color=C.orange, label="AISC 360")
    left.plot(lam_t, SIGMA_Y / 2 * mpa, "o", color=C.blue, ms=8)
    left.text(lam_t + 5, SIGMA_Y / 2 * mpa + 4, f"{lam_t:.0f}", color=C.blue)
    left.plot(lam_y, SIGMA_Y * mpa, "o", color=C.gray, ms=8)
    left.text(lam_y + 5, SIGMA_Y * mpa + 5, f"{lam_y:.0f}", color=C.gray)
    left.text(4, SIGMA_Y * mpa + 5, "yield", color=C.red)
    left.set(ylabel="critical stress [MPa]", title="Centred load")
    for ratio, color in zip(ECCENTRICITY_RATIOS, (C.aqua, C.violet), strict=True):
        label = f"$ec/r^2$ = {ratio}"
        right.plot(lam, secant_stress(lam, ratio) * mpa, color=color, label=label)
    right.set_title("Load off centre: mean stress at first yield")
    for ax in (left, right):
        ax.legend(loc="upper right")
    fig.tight_layout()
    return fig


def draw_end(ax, y, kinds, top):
    """Draw a pin (triangle) or a fixed end (hatched wall) at height y."""
    sign = 1 if top else -1
    if "theta" in kinds:
        low = y if top else y - 0.07
        ax.add_patch(
            plt.Rectangle((-0.3, low), 0.6, 0.07, fc="none", ec=C.gray, hatch="////")
        )
    elif "v" in kinds:
        corners = ([0, -0.09, 0.09], [y, y + sign * 0.08, y + sign * 0.08])
        ax.fill(*corners, facecolor=C.light, edgecolor=C.ink)


def plot_modes():
    """First buckled shapes from the finite-element eigenproblem."""
    fig, axes = plt.subplots(1, 4, figsize=(11, 4.8))
    for ax, (condition, (base, top, _)) in zip(axes, END_CONDITIONS.items()):
        p_cr, x, v = buckling_mode(condition)
        sign = 1 if v[np.argmax(np.abs(v))] > 0 else -1
        ax.plot([0, 0], [0, 1], color=C.gray, lw=1, ls="--")
        ax.plot(0.25 * sign * v, x, color=C.blue, lw=3)
        draw_end(ax, 0.0, base, top=False)
        draw_end(ax, 1.0, top, top=True)
        tip = 0.25 * sign * v[-1]
        style = {"arrowstyle": "-|>", "color": C.red, "lw": 2.4, "mutation_scale": 16}
        foot = 1.09 if top else 1.01
        ax.annotate("", (tip, foot), (tip, foot + 0.17), arrowprops=style)
        # Inflection points: sign changes of the curvature inside the column.
        bend = np.diff(v, 2)
        for i in np.nonzero(bend[1:] * bend[:-1] < 0)[0]:
            if 2 < i < len(x) - 5:
                ax.plot(0.25 * sign * v[i + 1], x[i + 1], "o", color=C.orange, ms=9)
        ax.set_title(f"{condition}\n{p_cr / np.pi**2:.2f} × Euler", loc="center")
        ax.set(xlim=(-0.42, 0.42), ylim=(-0.12, 1.3), aspect="equal")
        ax.axis("off")
    fig.tight_layout()
    return fig


def plot_imperfection():
    """Load against deflection for bowed columns, and the Southwell plot."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.5, 4.6))
    ratio = np.linspace(0, 0.99, 600)
    for bow, color in ((0.5, C.aqua), (2.0, C.blue), (6.0, C.orange)):
        left.plot(bow * amplification(ratio), ratio, color=color, label=f"{bow:g} mm")
        left.plot(bow, 0, "o", color=color, clip_on=False)
    left.plot([0, 0, 40], [0, 1, 1], color=C.red, lw=1.6, ls="--")
    left.text(39, 1.02, "perfectly straight column", color=C.red, ha="right")
    left.set(
        xlabel="total bow at mid-height [mm]",
        ylabel="load / critical load",
        xlim=(-0.6, 40),
        ylim=(0, 1.12),
        title="A real column bends from the start",
    )
    left.legend(title="initial bow", loc="lower right")
    p_true, loads, delta = southwell_readings()
    p_fit, d0_fit = southwell_fit(loads, delta)
    right.plot(1e3 * delta, 1e6 * delta / loads, "o", color=C.blue)
    line = np.array([-d0_fit, delta.max() * 1.1])
    right.plot(1e3 * line, 1e6 * (line + d0_fit) / p_fit, color=C.orange)
    right.axvline(0, color=C.gray, lw=1)
    right.text(4, 0.1, f"slope gives $P_{{cr}}$ = {p_fit / 1e3:.2f} kN", color=C.orange)
    right.text(4, 0.03, f"(exact {p_true / 1e3:.2f} kN)", color=C.gray)
    right.set(
        xlabel=r"added deflection $\delta$ [mm]",
        ylabel=r"$\delta/P$ [mm/kN]",
        ylim=(0, None),
        title="Southwell's line, synthetic readings",
    )
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    lam_t = transition_slenderness()
    print(f"transition slenderness sqrt(2 pi^2 E / sY) = {lam_t:.2f}")
    print(f"Euler = yield at KL/r = {np.sqrt(np.pi**2 * E_STEEL / SIGMA_Y):.2f}")
    for condition, (_, _, k_theory) in END_CONDITIONS.items():
        print(
            f"{condition:14s} K from FE = {effective_length_factor(condition):.4f}"
            f" (theory {k_theory})"
        )
    p_true, loads, delta = southwell_readings()
    p_fit, d0_fit = southwell_fit(loads, delta)
    print(
        f"Southwell: P_cr = {p_fit / 1e3:.3f} kN (exact {p_true / 1e3:.3f} kN), "
        f"delta_0 = {d0_fit * 1e3:.3f} mm (true {STRUT_CROOKEDNESS * 1e3:.3f} mm)"
    )
    figures = {
        "beams_buckling_curves.png": plot_column_curves(),
        "beams_buckling_modes.png": plot_modes(),
        "beams_buckling_imperfection.png": plot_imperfection(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
