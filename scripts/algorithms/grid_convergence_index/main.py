"""Richardson extrapolation and the grid convergence index (GCI) on three meshes.

Implements the three-grid procedure of Celik et al. (2008): observed order p
by fixed-point iteration (valid for unequal refinement ratios), the
Richardson-extrapolated value and the fine-grid GCI with safety factor 1.25.
Diverging triples are recognised and get no error band. The procedure is
demonstrated on the wall gradient of a 1D advection-diffusion problem, whose exact
answer is known, and on an illustrative set of drag coefficients from three car
meshes. A last figure shows a wrong model that matches the reference on one grid.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import NullFormatter
from scipy.linalg import solve_banded

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

# 1D model problem: a u' = eps u'' on (0, 1), u(0) = 0, u(1) = 1.
ADVECTION_SPEED = 1.0  # a (m/s)
DIFFUSIVITY = 0.1  # eps (m^2/s); Peclet number a L / eps = 10
N_SEQUENCE = (4, 8, 16, 32, 64, 128, 256, 512, 1024)  # cells, refinement ratio 2
N_GCI = (16, 32, 64)  # coarse, medium, fine cells for the GCI triple

WRONG_DIFFUSIVITY = 0.0915  # a model input 8.5% too low, for the cancellation figure
CANCELLATION_N = (8, 12, 16, 24, 32, 48, 64, 96, 128, 256)

SAFETY_FACTOR = 1.25  # Fs for three-grid studies (Roache 1994)

# Illustrative drag study: cell counts and C_d on three meshes (fine first).
# These are example numbers of the kind a refinement study produces, not data
# from a specific vehicle.
CD_CELLS = (20.0e6, 7.5e6, 3.0e6)  # cells on fine, medium, coarse mesh
CD_VALUES = (0.3205, 0.3238, 0.3290)  # C_d on fine, medium, coarse mesh


def solve_advection_diffusion(n, a=ADVECTION_SPEED, eps=DIFFUSIVITY):
    """Solve a u' = eps u'' with central differences on n uniform cells.

    Returns the node coordinates and the discrete solution (n + 1 values).
    """
    h = 1.0 / n
    lower = -eps / h**2 - a / (2 * h)  # coefficient of u_{i-1}
    diag = 2 * eps / h**2  # coefficient of u_i
    upper = -eps / h**2 + a / (2 * h)  # coefficient of u_{i+1}
    m = n - 1  # interior unknowns
    ab = np.zeros((3, m))
    ab[0, 1:] = upper
    ab[1, :] = diag
    ab[2, :-1] = lower
    rhs = np.zeros(m)
    rhs[-1] = -upper * 1.0  # u(1) = 1 moved to the right-hand side
    u = np.concatenate(([0.0], solve_banded((1, 1), ab, rhs), [1.0]))
    return np.linspace(0.0, 1.0, n + 1), u


def wall_gradient(n, a=ADVECTION_SPEED, eps=DIFFUSIVITY):
    """Second-order one-sided estimate of du/dx at x = 1 (a skin-friction analogue)."""
    _, u = solve_advection_diffusion(n, a, eps)
    h = 1.0 / n
    return (3 * u[-1] - 4 * u[-2] + u[-3]) / (2 * h)


def exact_wall_gradient(a=ADVECTION_SPEED, eps=DIFFUSIVITY):
    """du/dx at x = 1 of u = (exp(a x / eps) - 1) / (exp(a / eps) - 1)."""
    pe = a / eps
    return pe / (1.0 - np.exp(-pe))


def observed_order(phi1, phi2, phi3, r21, r32, tol=1e-12, max_iter=200):
    """Observed order p from three solutions (1 = fine), Celik et al. (2008).

    Solves p = |ln|eps32 / eps21| + q(p)| / ln r21 with
    q(p) = ln((r21^p - s) / (r32^p - s)) and s = sign(eps32 / eps21) by
    fixed-point iteration. Returns (p, s); s = -1 means oscillatory convergence.
    """
    eps21 = phi2 - phi1
    eps32 = phi3 - phi2
    if eps21 == 0 or eps32 == 0:
        raise ValueError("two meshes give identical values; p is undefined")
    ratio = eps32 / eps21
    s = 1.0 if ratio > 0 else -1.0
    # Equal changes on unequal ratios would start at p = 0, where q is 0 / 0.
    p = abs(np.log(abs(ratio))) / np.log(r21) or 1.0
    for _ in range(max_iter):
        q = np.log((r21**p - s) / (r32**p - s))
        p_new = abs(np.log(abs(ratio)) + q) / np.log(r21)
        if abs(p_new - p) < tol:
            return p_new, s
        p = p_new
    return p, s


def convergence_behaviour(phi1, phi2, phi3, r21, r32):
    """Classify three solutions (1 = fine): monotone, oscillatory or diverging.

    If phi = phi_ext + c h^p with p > 0, then eps32 / eps21 exceeds its limit for
    p -> 0, which is ln r32 / ln r21. If the signs alternate, the limit is -1. A
    ratio short of the limit means that the changes grow under refinement.
    """
    ratio = (phi3 - phi2) / (phi2 - phi1)
    if ratio < 0:
        return "oscillatory" if ratio < -1.0 else "diverging"
    return "monotone" if ratio > np.log(r32) / np.log(r21) else "diverging"


def richardson_extrapolate(phi1, phi2, r21, p):
    """Extrapolated value phi_ext = (r21^p phi1 - phi2) / (r21^p - 1)."""
    return (r21**p * phi1 - phi2) / (r21**p - 1.0)


def gci(phi_fine, phi_coarse, r, p, safety_factor=SAFETY_FACTOR):
    """Relative GCI of the finer of two meshes: Fs |e_a| / (r^p - 1)."""
    e_a = abs((phi_fine - phi_coarse) / phi_fine)
    return safety_factor * e_a / (r**p - 1.0)


def gci_study(phi, h, safety_factor=SAFETY_FACTOR):
    """Full three-grid study. ``phi`` and ``h`` are ordered fine, medium, coarse.

    Returns a dict with r21, r32, p, s, phi_ext, the approximate and
    extrapolated relative errors e_a21 and e_ext21, GCI_fine (GCI_21) and the
    convergence behaviour. For a diverging triple the order, the extrapolated
    value and the GCI are NaN, because they would describe a limit that the data
    move away from.
    """
    phi1, phi2, phi3 = phi
    h1, h2, h3 = h
    r21, r32 = h2 / h1, h3 / h2
    behaviour = convergence_behaviour(phi1, phi2, phi3, r21, r32)
    p, s = observed_order(phi1, phi2, phi3, r21, r32)
    if behaviour == "diverging":
        p = np.nan
    phi_ext = richardson_extrapolate(phi1, phi2, r21, p)
    gci21 = gci(phi1, phi2, r21, p, safety_factor)
    return {
        "r21": r21,
        "r32": r32,
        "p": p,
        "s": s,
        "behaviour": behaviour,
        "phi_ext": phi_ext,
        "e_a21": abs((phi1 - phi2) / phi1),
        "e_ext21": abs((phi_ext - phi1) / phi_ext),
        "gci_fine": gci21,
    }


def representative_size(cells, dimension=3, volume=1.0):
    """Representative cell size h = (volume / cells)^(1/dimension)."""
    return (volume / np.asarray(cells, dtype=float)) ** (1.0 / dimension)


def local_orders(values, h):
    """Observed order of every consecutive triple of a refinement sequence.

    ``values`` and ``h`` run from coarse to fine; entry k uses meshes k, k+1, k+2
    and is plotted against the finest h of the triple.
    """
    return np.array(
        [
            observed_order(
                values[k + 2],
                values[k + 1],
                values[k],
                h[k + 1] / h[k + 2],
                h[k] / h[k + 1],
            )[0]
            for k in range(len(values) - 2)
        ]
    )


def bvp_study():
    """Convergence sequence plus the GCI triple for the model problem."""
    n_seq = np.array(N_SEQUENCE)
    g_seq = np.array([wall_gradient(n) for n in n_seq])
    n_fine_first = N_GCI[::-1]
    phi = [wall_gradient(n) for n in n_fine_first]
    h = [1.0 / n for n in n_fine_first]
    return n_seq, g_seq, phi, h, gci_study(phi, h)


def cd_study():
    """GCI for the illustrative drag coefficients."""
    h = representative_size(CD_CELLS)
    return h, gci_study(CD_VALUES, h)


def _gci_panel(ax, h, phi, res, exact=None, ylabel=""):
    """Solution against h with the extrapolated value and the fine-grid GCI band."""
    h = np.asarray(h)
    hh = np.linspace(0.0, h[-1] / h[0], 50)
    fit = res["phi_ext"] + (phi[0] - res["phi_ext"]) * hh ** res["p"]
    ax.plot(hh, fit, ":", color=C.orange, label=f"fitted power, p = {res['p']:.2f}")
    if exact is not None:
        ax.axhline(exact, color=C.gray, lw=1.2, label="exact")
    ax.plot(h / h[0], phi, "o", color=C.blue, label="three meshes")
    band = res["gci_fine"] * abs(phi[0])
    label = f"GCI, ±{100 * res['gci_fine']:.2f}%"
    ax.errorbar([1.0], [phi[0]], yerr=[band], color=C.red, capsize=5, label=label)
    ax.plot([0.0], [res["phi_ext"]], "*", color=C.orange, ms=14, label="extrapolated")
    ax.set(xlabel=r"cell size $h/h_1$", ylabel=ylabel)


def make_figure(bvp, cd):
    n_seq, g_seq, phi_b, h_b, res_b = bvp
    h_c, res_c = cd
    exact = exact_wall_gradient()
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 9.2))
    _gci_panel(axes[0, 0], h_b, phi_b, res_b, exact, "wall gradient du/dx at x = 1")
    axes[0, 0].set_title("(a) Three grids point to the limit")
    axes[0, 0].legend(fontsize=10, loc="lower left")

    ax = axes[0, 1]
    h_seq = 1.0 / n_seq
    err = np.abs(g_seq - exact)
    ax.loglog(h_seq, 2.2 * err[-1] * (h_seq / h_seq[-1]) ** 2, ":", color=C.gray)
    ax.text(3e-3, 4e-1, "slope 2", color=C.gray)
    ax.loglog(h_seq, err, "o-", color=C.blue, ms=5, label="error")
    used = [list(n_seq).index(n) for n in N_GCI]
    ring = {"mfc": "none", "mec": C.red, "mew": 2, "ms": 11, "ls": "none"}
    ax.loglog(h_seq[used], err[used], "o", label="used in (a)", **ring)
    ax.set(xlabel="cell size h [m]", ylabel="error of the wall gradient")
    ax.set_title("(b) Coarse grids have not settled")
    ax.legend(fontsize=10, loc="lower right")

    ax = axes[1, 0]
    ax.axhline(2.0, color=C.gray, lw=1.2)
    ax.text(0.055, 2.04, "formal order", color=C.gray)
    ax.semilogx(h_seq[2:], local_orders(g_seq, h_seq), "o-", color=C.blue, ms=5)
    ax.plot([h_b[0]], [res_b["p"]], "o", label="triple of (a)", **ring)
    ax.invert_xaxis()
    ax.set(xlabel="finest cell size of the triple [m]", ylabel="observed order p")
    ax.set(ylim=(0, 2.3))
    ax.set_title("(c) The order arrives late")
    ax.legend(fontsize=10, loc="lower right")

    _gci_panel(axes[1, 1], h_c, CD_VALUES, res_c, ylabel="drag coefficient $C_d$")
    axes[1, 1].set_title("(d) Illustrative drag values")
    axes[1, 1].legend(fontsize=10, loc="upper left")
    fig.tight_layout()
    return fig


def cancellation_study(n_values=CANCELLATION_N, eps=WRONG_DIFFUSIVITY):
    """Relative error, against the true answer, of a model with a wrong input."""
    truth = exact_wall_gradient()
    return np.array([wall_gradient(n, eps=eps) / truth - 1.0 for n in n_values])


def plot_cancellation():
    """Refinement makes the agreement worse, and that is the honest answer."""
    fig, ax = plt.subplots(figsize=(8.5, 4.8))
    truth = exact_wall_gradient()
    wrong = 100 * cancellation_study()
    right = [100 * (wall_gradient(n) / truth - 1) for n in CANCELLATION_N]
    model = 100 * (exact_wall_gradient(eps=WRONG_DIFFUSIVITY) / truth - 1)
    ax.axhline(0, color=C.gray, lw=1.2)
    ax.semilogx(CANCELLATION_N, wrong, "o-", color=C.red, label="wrong diffusivity")
    ax.semilogx(CANCELLATION_N, right, "s-", color=C.blue, label="right diffusivity")
    ax.axhline(model, color=C.red, lw=1.2, ls=":")
    ax.text(8, model + 0.8, f"model error, {model:.1f}%", color=C.red)
    ticks = (8, 16, 32, 64, 128, 256)
    ax.set_xticks(ticks, [str(n) for n in ticks])
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set(
        xlabel="number of cells",
        ylabel="deviation from the true answer [%]",
        title="The wrong model looks perfect on one grid",
        ylim=(-22, 16),
    )
    ax.legend(loc="lower right", title="synthetic example")
    return fig


def report(name, res):
    print(
        f"{name}: r21 = {res['r21']:.3f}, r32 = {res['r32']:.3f}, p = {res['p']:.3f}, "
        f"{res['behaviour']}, phi_ext = {res['phi_ext']:.6f}, "
        f"e_a21 = {100 * res['e_a21']:.3f}%, e_ext21 = {100 * res['e_ext21']:.3f}%, "
        f"GCI_fine = {100 * res['gci_fine']:.3f}%"
    )


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    use_note_style()

    bvp = bvp_study()
    cd = cd_study()
    exact = exact_wall_gradient()
    print(f"Exact wall gradient: {exact:.6f}")
    for n, g in zip(bvp[0], bvp[1]):
        print(f"  N = {n:4d}: du/dx(1) = {g:.6f}, error = {abs(g - exact):.3e}")
    report("Model BVP", bvp[4])
    p_local = local_orders(bvp[1], 1.0 / bvp[0])
    print("  observed p of consecutive triples:", " ".join(f"{p:.3f}" for p in p_local))
    print(
        f"  true relative error of fine mesh = {100 * abs(bvp[2][0] - exact) / exact:.3f}%"
    )
    print(
        f"  true relative error of extrapolation = {100 * abs(bvp[4]['phi_ext'] - exact) / exact:.4f}%"
    )
    report("Illustrative C_d", cd[1])

    for n, deviation in zip(CANCELLATION_N, cancellation_study()):
        print(
            f"  wrong diffusivity, N = {n:3d}: {100 * deviation:+.2f}% from the truth"
        )

    figures = {
        "grid_convergence_index.png": make_figure(bvp, cd),
        "error_cancellation.png": plot_cancellation(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
