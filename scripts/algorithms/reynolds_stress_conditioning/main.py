"""Show how a small error in a modelled Reynolds stress reaches the mean flow.

In a fully developed channel the same 1% error is made once in a Reynolds stress
that is inserted into the momentum equation as a fixed source, and once in the
eddy viscosity. Two further checks test a closure before it is used: whether it
gives non-negative normal stresses, and whether its answer turns with the axes.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import cumulative_simpson

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

KAPPA = 0.41  # von Karman constant
A_PLUS = 26.0  # van Driest damping length [wall units]
ERROR = 0.01  # relative error made in the closure
RE_TAU_VALUES = np.array([180, 395, 590, 1000, 2000, 5200])  # friction Reynolds number
C_MU = 0.09  # constant of the k-epsilon eddy viscosity
SEED = 2
N_TRAIN = 200  # shear flows used to fit the two closures of the rotation test
B_COEFFICIENTS = (-0.09, 0.02, 0.01)  # invented constants g1, g2, g3 of the "truth"


def wall_grid(re_tau, n=4001):
    """Points y+ from the wall to the centre, clustered at the wall."""
    s = np.linspace(0, 1, n)
    return re_tau * s**2


def channel(re_tau):
    """y+, U+ and the turbulent shear stress -uv+ of a mixing-length channel."""
    y = wall_grid(re_tau)
    total = 1 - y / re_tau
    mixing = KAPPA * y * (1 - np.exp(-y / A_PLUS))
    slope = 2 * total / (1 + np.sqrt(1 + 4 * mixing**2 * total))
    return y, cumulative_simpson(slope, x=y, initial=0), total - slope


def velocity_from_stress(y, stress, re_tau):
    """Integrate dU+/dy+ = 1 - y+/Re_tau - stress, the stress held fixed."""
    return cumulative_simpson(1 - y / re_tau - stress, x=y, initial=0)


def velocity_from_viscosity(y, viscosity, re_tau):
    """Integrate dU+/dy+ = (1 - y+/Re_tau) / (1 + nu_t+)."""
    return cumulative_simpson((1 - y / re_tau) / (1 + viscosity), x=y, initial=0)


def perturbed_channel(re_tau, error=ERROR):
    """Velocity with the stress, and with the eddy viscosity, too small by error."""
    y, u, stress = channel(re_tau)
    slope = 1 - y / re_tau - stress
    # At the centre both stress and slope vanish; only their ratio matters there.
    viscosity = np.divide(stress, slope, out=np.zeros_like(y), where=slope > 1e-12)
    viscosity[-1] = viscosity[-2]
    explicit = velocity_from_stress(y, (1 - error) * stress, re_tau)
    implicit = velocity_from_viscosity(y, (1 - error) * viscosity, re_tau)
    return y, u, explicit, implicit


def centre_errors(re_tau_values=RE_TAU_VALUES):
    """Relative centreline errors (explicit, implicit) for each Re_tau."""
    rows = []
    for re_tau in re_tau_values:
        _, u, explicit, implicit = perturbed_channel(re_tau)
        rows.append([explicit[-1] / u[-1] - 1, implicit[-1] / u[-1] - 1])
    return np.array(rows)


def plane_strain_stresses(strain):
    """Normal stresses <uu>/k, <vv>/k, <ww>/k of the linear k-epsilon model.

    The mean flow is stretched along x and squeezed along y at the rate S;
    ``strain`` is S k / epsilon.
    """
    shift = 2 * C_MU * np.asarray(strain, dtype=float)
    return 2 / 3 - shift, 2 / 3 + shift, np.full_like(shift, 2 / 3)


def basis(gradient):
    """First three tensors of Pope's basis for a (scaled) velocity gradient."""
    s = 0.5 * (gradient + gradient.T)
    w = 0.5 * (gradient - gradient.T)
    return np.array(
        [s, s @ w - w @ s, s @ s - np.eye(3) * np.trace(s @ s) / 3],
    )


def true_anisotropy(gradient):
    """Invented nonlinear closure used as the truth (synthetic data)."""
    return np.tensordot(B_COEFFICIENTS, basis(gradient), axes=1)


def rotate(tensor, angle):
    """Components of a tensor in axes turned by angle about z [rad]."""
    c, s = np.cos(angle), np.sin(angle)
    q = np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])
    return q @ tensor @ q.T


def raw_features(gradient):
    """The nine components of the gradient and their 45 products."""
    g = gradient.ravel()
    return np.concatenate([g, np.outer(g, g)[np.triu_indices(9)]])


def rotation_study(angles, seed=SEED):
    """Relative errors of two fitted closures when the shear flow is turned.

    Both are linear least-squares fits to the same plane shear flows dU/dy > 0.
    One uses the components of the gradient as inputs, the other one the tensor
    basis. Returns errors of shape (angles, 2).
    """
    rng = np.random.default_rng(seed)
    flows = np.zeros((N_TRAIN, 3, 3))
    flows[:, 0, 1] = rng.uniform(0.5, 4.0, N_TRAIN)
    target = np.array([true_anisotropy(g) for g in flows])
    raw = np.array([raw_features(g) for g in flows])
    weights = np.linalg.lstsq(raw, target.reshape(N_TRAIN, 9), rcond=None)[0]
    tensors = np.array([basis(g) for g in flows])
    columns = tensors.transpose(0, 2, 3, 1).reshape(-1, 3)
    g = np.linalg.lstsq(columns, target.ravel(), rcond=None)[0]
    test = np.zeros((3, 3))
    test[0, 1] = 2.5
    rows = []
    for angle in angles:
        turned = rotate(test, angle)
        truth = true_anisotropy(turned)
        guesses = (
            (raw_features(turned) @ weights).reshape(3, 3),
            np.tensordot(g, basis(turned), axes=1),
        )
        rows.append(
            [np.linalg.norm(b - truth) / np.linalg.norm(truth) for b in guesses]
        )
    return np.array(rows)


def plot_channel(re_tau=1000):
    y, u, explicit, implicit = perturbed_channel(re_tau)
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.8), layout="constrained")
    ax = axs[0]
    ax.semilogx(y[1:], u[1:], color=C.gray, lw=4, alpha=0.5, label="exact closure")
    ax.semilogx(y[1:], implicit[1:], color=C.blue, label="eddy viscosity 1% too small")
    ax.semilogx(y[1:], explicit[1:], color=C.red, label="stress 1% too small")
    ax.set(
        xlim=(1, re_tau),
        ylim=(0, 32),
        xlabel="wall distance $y^+$",
        ylabel="mean velocity $U^+$",
        title=rf"The same 1%, two results ($Re_\tau = {re_tau}$)",
    )
    ax.legend(loc="upper left")
    errors = 100 * centre_errors()
    ax = axs[1]
    ax.loglog(RE_TAU_VALUES, errors[:, 0], "o-", color=C.red, label="stress")
    ax.loglog(RE_TAU_VALUES, errors[:, 1], "o-", color=C.blue, label="eddy viscosity")
    ax.set(
        xlabel=r"friction Reynolds number $Re_\tau$",
        ylabel="error of the centre velocity [%]",
        title="With a fixed stress it grows with $Re$",
        ylim=(0.3, 300),
    )
    ax.set_xticks([200, 500, 1000, 2000, 5000], ["200", "500", "1000", "2000", "5000"])
    ax.minorticks_off()
    ax.legend(title="1% error in the", loc="upper left")
    return fig


def plot_checks():
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.8), layout="constrained")
    strain = np.linspace(0, 6, 200)
    ax = axs[0]
    names = (r"$\overline{u'u'}/k$", r"$\overline{v'v'}/k$", r"$\overline{w'w'}/k$")
    for values, colour, name in zip(
        plane_strain_stresses(strain), (C.blue, C.orange, C.aqua), names
    ):
        ax.plot(strain, values, color=colour, label=name)
    ax.axhspan(-0.6, 0, color=C.red, alpha=0.12, lw=0)
    ax.text(0.15, -0.3, "impossible: a mean square below zero", color=C.red)
    ax.set(
        xlabel=r"strain rate $S k/\varepsilon$",
        ylabel="modelled normal stress",
        title="A linear eddy viscosity can break the rules",
        ylim=(-0.6, 2),
    )
    ax.legend(loc="upper left")
    ax = axs[1]
    angles = np.linspace(0, 90, 46)
    errors = rotation_study(np.radians(angles))
    ax.plot(angles, errors[:, 0], color=C.red, label="fitted to gradient components")
    ax.plot(angles, errors[:, 1], color=C.blue, label="fitted to a tensor basis")
    ax.set(
        xlabel="angle by which the shear flow is turned [deg]",
        ylabel="relative error of the anisotropy",
        title="Turn the axes and one closure fails",
        xticks=range(0, 91, 15),
    )
    ax.legend(loc="center right")
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    print("Re_tau   U+ centre   1% in stress   1% in eddy viscosity")
    for re_tau, (explicit, implicit) in zip(RE_TAU_VALUES, centre_errors()):
        u = channel(re_tau)[1][-1]
        print(f"{re_tau:6d}   {u:9.2f}   {explicit:12.2%}   {implicit:12.2%}")
    print(f"normal stress reaches zero at S k/eps = {1 / (3 * C_MU):.2f}")
    angles = np.array([0, 15, 45, 90])
    for angle, (raw, tensor) in zip(angles, rotation_study(np.radians(angles))):
        print(f"turned by {angle:2d} deg: components {raw:.2f}, basis {tensor:.1e}")

    use_note_style()
    figures = {
        "stress_error_in_channel.png": plot_channel(),
        "closure_checks.png": plot_checks(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
