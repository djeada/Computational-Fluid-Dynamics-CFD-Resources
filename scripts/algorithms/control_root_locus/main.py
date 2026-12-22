"""Root locus of a third-order position servo, checked against the Routh-Hurwitz criterion.

The loop transfer function is K / (s (s + 2) (s + 5)), a DC motor with an
integrating shaft angle, a mechanical pole and an amplifier pole. The closed-loop
poles are the roots of D(s) + K N(s) = 0, computed with numpy.roots for a sweep
of K. The script computes the asymptote centroid and angles, the breakaway point
from dK/ds = 0, the gain where the locus meets the line of damping ratio 0.5,
and the gain where a branch crosses the imaginary axis. That crossing gain is
compared with the critical gain found from the first column of the Routh array.
Two further figures show the step responses at four gains, and a loop whose
controller cancels an unstable pole of the plant instead of moving it.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy import signal

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

# Loop transfer function L(s) = K N(s) / D(s)
NUMERATOR = (1.0,)  # N(s) = 1
DENOMINATOR = tuple(np.poly([0.0, -2.0, -5.0]))  # D(s) = s (s + 2) (s + 5)
K_MIN, K_MAX, N_GAINS = 1e-3, 1e3, 4000  # gain sweep (logarithmic)
TARGET_ZETA = 0.5  # damping ratio for the design point marked on the locus
EPS = 1e-9  # replaces a zero pivot in the Routh array
NUDGE = 1e-3  # disturbance (fraction of the unit reference) for the cancelled pole


def closed_loop_polynomial(k, num=NUMERATOR, den=DENOMINATOR):
    """Coefficients of D(s) + K N(s), highest power first."""
    den = np.asarray(den, dtype=float)
    num = np.asarray(num, dtype=float)
    padded = np.zeros_like(den)
    padded[len(den) - len(num) :] = num
    return den + k * padded


def closed_loop_poles(k, num=NUMERATOR, den=DENOMINATOR):
    """Roots of the closed-loop characteristic polynomial for gain k."""
    return np.roots(closed_loop_polynomial(k, num, den))


def root_locus(gains, num=NUMERATOR, den=DENOMINATOR):
    """Closed-loop poles for each gain, ordered so each column is one branch."""
    branches = np.empty((len(gains), len(den) - 1), dtype=complex)
    previous = np.roots(den)
    for i, k in enumerate(gains):
        roots = closed_loop_poles(k, num, den)
        ordered = np.empty_like(roots)
        free = list(range(len(roots)))
        for j, p in enumerate(previous):  # nearest-neighbour continuation
            best = min(free, key=lambda m: abs(roots[m] - p))
            ordered[j] = roots[best]
            free.remove(best)
        branches[i] = ordered
        previous = ordered
    return branches


def asymptotes(num=NUMERATOR, den=DENOMINATOR):
    """Centroid sigma_a and angles (degrees) of the n - m asymptotes."""
    poles = np.roots(den)
    zeros = np.roots(num) if len(num) > 1 else np.array([])
    excess = len(poles) - len(zeros)
    centroid = (poles.sum().real - zeros.sum().real) / excess
    angles = np.array([(2 * q + 1) * 180.0 / excess for q in range(excess)])
    return centroid, angles


def breakaway_points(num=NUMERATOR, den=DENOMINATOR):
    """Real points with dK/ds = 0 and K = -D/N > 0, as (s, K) pairs."""
    num = np.poly1d(num)
    den = np.poly1d(den)
    candidates = np.roots((num * den.deriv() - num.deriv() * den).coeffs)
    points = []
    for s in candidates:
        if abs(s.imag) < 1e-9:
            k = -den(s.real) / num(s.real)
            if k > 0:
                points.append((s.real, k))
    return points


def routh_array(coeffs, eps=EPS):
    """Routh array of a polynomial (highest power first) as a 2D numpy array.

    A zero pivot is replaced by eps; a row of zeros is replaced by the
    derivative of the auxiliary polynomial formed from the row above it.
    """
    coeffs = np.asarray(coeffs, dtype=float)
    n = len(coeffs) - 1
    width = n // 2 + 1
    table = np.zeros((n + 1, width))
    table[0, : len(coeffs[0::2])] = coeffs[0::2]
    table[1, : len(coeffs[1::2])] = coeffs[1::2]
    for i in range(2, n + 1):
        if np.allclose(table[i - 1], 0.0):
            order = n - (i - 2)  # power of s of the row above the zero row
            powers = order - 2 * np.arange(width)
            table[i - 1] = np.where(powers > 0, table[i - 2] * powers, 0.0)
        if abs(table[i - 1, 0]) < eps:
            table[i - 1, 0] = eps
        for j in range(width - 1):
            table[i, j] = (
                table[i - 1, 0] * table[i - 2, j + 1]
                - table[i - 2, 0] * table[i - 1, j + 1]
            ) / table[i - 1, 0]
    if np.allclose(table[n], 0.0):
        table[n, 0] = eps
    return table


def sign_changes(column):
    """Number of sign changes in the first column (= right-half-plane roots)."""
    signs = np.sign(column[np.abs(column) > 0])
    return int(np.sum(signs[1:] != signs[:-1]))


def routh_critical_gain(num=NUMERATOR, den=DENOMINATOR, k_hi=1e4, tol=1e-10):
    """Gain K > 0 at which the Routh first column first changes sign (bisection).

    The loop must be stable at small gain and have a single stability boundary
    below k_hi; a loop that is stable only above some gain raises ValueError.
    """

    def unstable(k):
        return sign_changes(routh_array(closed_loop_polynomial(k, num, den))[:, 0]) > 0

    k_lo = 1e-6
    if unstable(k_lo) or not unstable(k_hi):
        raise ValueError("no stability boundary in the bracket")
    while k_hi - k_lo > tol * k_hi:
        k_mid = 0.5 * (k_lo + k_hi)
        if unstable(k_mid):
            k_hi = k_mid
        else:
            k_lo = k_mid
    return 0.5 * (k_lo + k_hi)


def crossing_frequency(k, num=NUMERATOR, den=DENOMINATOR):
    """Frequency of the j-omega roots at the critical gain, from the auxiliary polynomial."""
    table = routh_array(closed_loop_polynomial(k, num, den))
    n = len(den) - 1
    # The s^1 row vanishes at the critical gain; the s^2 row above it gives
    # the auxiliary polynomial a s^2 + b = 0.
    a, b = table[n - 2, 0], table[n - 2, 1]
    return np.sqrt(b / a)


def locus_crossing_gain(num=NUMERATOR, den=DENOMINATOR, k_hi=1e4, tol=1e-10):
    """Gain at which the largest real part of the closed-loop poles reaches zero."""

    def max_real(k):
        return closed_loop_poles(k, num, den).real.max()

    k_lo = 1e-6
    while k_hi - k_lo > tol * k_hi:
        k_mid = 0.5 * (k_lo + k_hi)
        if max_real(k_mid) > 0:
            k_hi = k_mid
        else:
            k_lo = k_mid
    return 0.5 * (k_lo + k_hi)


def damping_line_gain(zeta, num=NUMERATOR, den=DENOMINATOR, k_lo=1e-3, k_hi=1e3):
    """Gain at which the complex branch reaches damping ratio zeta (bisection)."""

    def branch_zeta(k):
        p = closed_loop_poles(k, num, den)
        complex_poles = p[p.imag > 1e-9]
        if complex_poles.size == 0:
            return 1.0
        q = complex_poles[0]
        return -q.real / abs(q)

    for _ in range(200):
        k_mid = np.sqrt(k_lo * k_hi)
        if branch_zeta(k_mid) > zeta:
            k_lo = k_mid
        else:
            k_hi = k_mid
    return np.sqrt(k_lo * k_hi)


def step_response(k, t, num=NUMERATOR, den=DENOMINATOR):
    """Closed-loop response to a unit step in the reference at gain k."""
    system = (k * np.asarray(num), closed_loop_polynomial(k, num, den))
    return signal.step(system, T=t)[1]


def cancelled_pole_response(t, disturbance=NUDGE):
    """Unit step response of P = 1/(s - 1) with C = (s - 1)/(s + 1), and a nudge.

    States: plant output y and controller state x, with C = 1 - 2/(s + 1).
    `disturbance` is a constant added at the plant input.
    """
    # e = r - y; u = e - x; dy/dt = y + u + d; dx/dt = -x + 2 e
    a = np.array([[0.0, -1.0], [-2.0, -1.0]])
    b = np.array([[1.0, 1.0], [2.0, 0.0]])  # inputs r, d
    inputs = np.column_stack((np.ones_like(t), np.full_like(t, disturbance)))
    system = signal.StateSpace(a, b, np.array([[1.0, 0.0]]), np.zeros((1, 2)))
    return signal.lsim(system, inputs, t)[1]


def make_figure(gains, branches, data):
    """The locus in the s-plane, and its largest real part against the gain."""
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 6), width_ratios=[1, 1])
    for ang in data["angles"]:
        end = 9.0 * np.exp(1j * np.radians(ang))
        ax.plot(
            [data["centroid"], data["centroid"] + end.real],
            [0, end.imag],
            "--",
            color=C.gray,
            lw=1,
        )
    for branch in branches.T:
        ax.plot(branch.real, branch.imag, color=C.blue, lw=2.6)
    poles = np.roots(DENOMINATOR)
    ax.plot(poles.real, 0 * poles.real, "x", color=C.ink, ms=12, mew=3, zorder=5)
    ax.text(-5, 0.35, "$K = 0$", ha="center")
    w_u, k_u = data["omega_u"], data["k_routh"]
    pair = closed_loop_poles(data["k_zeta"])
    pair = pair[np.abs(pair.imag) > 1e-9]
    ax.plot(pair.real, pair.imag, "o", color=C.orange, ms=9, zorder=5)
    ax.plot([0, 0], [w_u, -w_u], "o", color=C.red, ms=9, zorder=5)
    ax.text(0.25, w_u - 0.35, f"$K$ = {k_u:.0f}", color=C.red)
    ax.annotate(
        f"$K$ = {data['k_zeta']:.1f}",
        (pair.real[0], abs(pair.imag[0])),
        (0.25, 1.1),
        color=C.orange,
        arrowprops={"arrowstyle": "-", "color": C.orange},
    )
    s_b, k_b = data["breakaway"]
    ax.plot(s_b, 0, "o", color=C.aqua, ms=9, zorder=5)
    ax.annotate(
        f"$K$ = {k_b:.2f}",
        (s_b, 0),
        (-2.2, -1.7),
        color=C.aqua,
        ha="right",
        arrowprops={"arrowstyle": "-", "color": C.aqua},
    )
    ax.axhline(0, color=C.gray, lw=0.8)
    ax.axvline(0, color=C.ink, lw=1.4)
    ax.axvspan(0, 3, color=C.red, alpha=0.07)
    ax.set(
        xlim=(-7, 3),
        ylim=(-5, 5),
        aspect="equal",
        xlabel="real part [1/s]",
        ylabel="imaginary part [rad/s]",
        title="Three poles on the move",
    )

    largest = branches.real.max(axis=1)
    bx.semilogx(gains[1:], largest[1:], color=C.blue)
    bx.axhline(0, color=C.ink, lw=1.4)
    bx.axhspan(0, 1.5, color=C.red, alpha=0.07)
    bx.plot(k_b, s_b, "o", color=C.aqua, ms=9)
    bx.plot(data["k_zeta"], pair.real[0], "o", color=C.orange, ms=9)
    bx.plot(k_u, 0, "o", color=C.red, ms=9)
    bx.text(0.13, 0.15, "unstable", color=C.red)
    bx.text(k_b * 0.8, s_b - 0.02, "fastest decay", color=C.aqua, ha="right")
    bx.set(
        xlim=(0.1, 400),
        ylim=(-1, 1.5),
        xlabel="gain $K$",
        ylabel="largest real part [1/s]",
        title="Too little gain is slow, too much is unstable",
    )
    fig.tight_layout()
    return fig


def plot_steps(data):
    """Step responses at the marked gains of the locus and at the stability limit."""
    fig, ax = plt.subplots(figsize=(9, 4.8))
    t = np.linspace(0, 12, 1201)
    for k, color in (
        (data["breakaway"][1], C.aqua),
        (data["k_zeta"], C.orange),
        (35.0, C.blue),
        (data["k_routh"], C.red),
    ):
        ax.plot(t, step_response(k, t), color=color, label=f"$K$ = {k:.3g}")
    ax.axhline(1, color=C.gray, lw=1, ls=":")
    ax.set(
        xlim=(0, 12),
        ylim=(0, 2.35),
        xlabel="time [s]",
        ylabel="shaft angle for a unit step",
        title="At K = 70 the servo never comes to rest",
    )
    ax.legend(ncol=4, loc="upper center")
    fig.tight_layout()
    return fig


def plot_cancelled_pole():
    """A cancelled unstable pole: perfect on paper, lost after the smallest nudge."""
    fig, ax = plt.subplots(figsize=(9, 4.4))
    t = np.linspace(0, 9, 901)
    ax.plot(t, cancelled_pole_response(t), color=C.red, label="with the nudge")
    paper = 0.5 * (1 - np.exp(-2 * t))
    ax.plot(t, paper, color=C.blue, ls="--", label="from $1/(s + 2)$")
    ax.set(
        xlim=(0, 9),
        ylim=(0, 4),
        xlabel="time [s]",
        ylabel="output for a unit step",
        title="A cancelled unstable pole comes back",
    )
    ax.legend(loc="upper left")
    fig.tight_layout()
    return fig


def analyse():
    gains = np.concatenate(([0.0], np.geomspace(K_MIN, K_MAX, N_GAINS)))
    branches = root_locus(gains)
    centroid, angles = asymptotes()
    (breakaway,) = breakaway_points()
    k_routh = routh_critical_gain()
    data = {
        "centroid": centroid,
        "angles": angles,
        "breakaway": breakaway,
        "k_routh": k_routh,
        "k_locus": locus_crossing_gain(),
        "omega_u": crossing_frequency(k_routh),
        "k_zeta": damping_line_gain(TARGET_ZETA),
    }
    return gains, branches, data


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    use_note_style()

    gains, branches, data = analyse()
    print("L(s) = K / (s (s + 2) (s + 5))")
    print(f"Asymptote centroid = {data['centroid']:.4f}, angles = {data['angles']} deg")
    print(
        f"Breakaway point s = {data['breakaway'][0]:.4f} at K = {data['breakaway'][1]:.4f}"
    )
    print(f"Routh critical gain        K_u = {data['k_routh']:.6f}")
    print(f"Locus imaginary-axis gain  K   = {data['k_locus']:.6f}")
    print(f"Crossing frequency  w_u = {data['omega_u']:.6f} rad/s")
    k_z = data["k_zeta"]
    print(
        f"zeta = {TARGET_ZETA} at K = {k_z:.4f}, poles = {np.round(closed_loop_poles(k_z), 4)}"
    )
    print("Routh array at K = 35:")
    print(routh_array(closed_loop_polynomial(35.0)))

    t = np.linspace(0, 40, 40001)
    y = step_response(k_z, t)
    late = np.nonzero(np.abs(y - 1) > 0.02)[0][-1]
    print(f"step at K = {k_z:.2f}: overshoot {100 * (y.max() - 1):.1f} %,", end=" ")
    print(f"settles in {t[late + 1]:.2f} s")
    print(f"cancelled pole after 9 s: y = {cancelled_pole_response(t)[9000]:.2f}")

    finish_figures(
        {
            "control_root_locus.png": make_figure(gains, branches, data),
            "servo_step_responses.png": plot_steps(data),
            "cancelled_pole.png": plot_cancelled_pole(),
        },
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
