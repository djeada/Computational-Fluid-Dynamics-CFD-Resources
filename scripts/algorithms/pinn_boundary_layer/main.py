"""Physics-informed neural network for a 1D advection-diffusion boundary layer.

Trains a one-hidden-layer tanh network u_theta(x) so that the residual of
eps u'' - u' = 0 vanishes at collocation points in [0, 1] and the boundary
conditions u(0) = 0, u(1) = 1 hold, for three values of eps. The derivatives
of the network with respect to x are written out analytically, and so is the
Jacobian of the residuals with respect to the weights, which Levenberg-Marquardt
(scipy.optimize.least_squares) uses. The thinner the layer at x = 1, the harder
the training problem: at the smallest eps the network converges to a solution
that hides the jump between two collocation points. Further figures compare the
method with central differences, solve the Blasius equation, and estimate eps
from noisy data.
"""

import sys
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import solve_banded
from scipy.optimize import least_squares

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

EPSILONS = (0.1, 0.02, 0.01)  # diffusivity / advection speed (layer width), [-]
N_HIDDEN = 10  # neurons in the single tanh hidden layer
N_COLLOCATION = 50  # uniformly spaced residual points in [0, 1]
N_EVAL = 4001  # dense grid used to measure the true error and residual
BC_WEIGHT = 1.0  # lambda multiplying the squared boundary-condition misfit
INIT_WEIGHT_STD = 5.0  # std of the initial input weights w_j, [1/length]
MAX_EVALUATIONS = 1000  # residual evaluations allowed per training run
SEED = 0

COMPARISON_EPS = 0.01  # eps of the comparison with central differences
COMPARISON_POINTS = (35, 50, 100, 200, 400)  # points per method
COMPARISON_SEEDS = 5  # random starts of the network at each number of points
ADAPTIVE_ROUNDS = 5  # times that points are added where the residual is large
ADAPTIVE_POINTS = 10  # points added each time
CONTINUATION_EPS = (0.1, 0.05, 0.03, 0.02, 0.014, 0.01)  # layer made thinner in steps

ETA_MAX = 8.0  # outer edge of the Blasius problem, where f' = 1 is imposed
N_ETA = 60  # collocation points of the Blasius problem

INVERSE_EPS = 0.05  # value to be recovered from the data
INVERSE_POINTS = 51  # equally spaced measurements of u
INVERSE_NOISE = 0.01  # standard deviation of their noise
INVERSE_TRIALS = 20  # independent noise realisations


@dataclass
class PINNResult:
    eps: float
    theta: np.ndarray
    x_collocation: np.ndarray
    loss_history: np.ndarray


def exact_solution(x, eps):
    """u(x) = (exp(x/eps) - 1) / (exp(1/eps) - 1), written without overflow."""
    return (np.exp((x - 1.0) / eps) - np.exp(-1.0 / eps)) / (1.0 - np.exp(-1.0 / eps))


def finite_differences(eps, n_points):
    """Central-difference solution of eps u'' - u' = 0 on n equally spaced points."""
    h = 1.0 / (n_points - 1)
    banded = np.zeros((3, n_points))
    banded[0, 2:] = eps / h**2 - 0.5 / h  # coefficient of u_{i+1}
    banded[1, 1:-1] = -2.0 * eps / h**2
    banded[2, :-2] = eps / h**2 + 0.5 / h  # coefficient of u_{i-1}
    banded[1, [0, -1]] = 1.0
    rhs = np.zeros(n_points)
    rhs[-1] = 1.0
    return solve_banded((1, 1), banded, rhs)


def unpack(theta, n_hidden=N_HIDDEN):
    """Split the flat parameter vector into (w, b, v, c)."""
    w = theta[:n_hidden]
    b = theta[n_hidden : 2 * n_hidden]
    v = theta[2 * n_hidden : 3 * n_hidden]
    c = theta[3 * n_hidden]
    return w, b, v, c


def hidden_layer(theta, x, n_hidden=N_HIDDEN):
    """Return tanh(z), its first three z-derivatives, and the weights.

    With t = tanh(z): dt/dz = s = 1 - t^2, d2t/dz2 = q = -2 t s and
    d3t/dz3 = q' = -2 s^2 + 4 t^2 s.
    """
    w, b, v, c = unpack(theta, n_hidden)
    z = np.outer(x, w) + b
    t = np.tanh(z)
    s = 1.0 - t * t
    q = -2.0 * t * s
    dq = -2.0 * s * s + 4.0 * t * t * s
    return t, s, q, dq, w, v, c


def network(theta, x, n_hidden=N_HIDDEN):
    """Evaluate u, du/dx and d2u/dx2 of u(x) = sum_j v_j tanh(w_j x + b_j) + c."""
    t, s, q, _, w, v, c = hidden_layer(theta, x, n_hidden)
    u = t @ v + c
    du = (s * w) @ v
    d2u = (q * w**2) @ v
    return u, du, d2u


def network_jacobians(theta, x, n_hidden=N_HIDDEN):
    """Derivatives of u, u' and u'' with respect to theta = (w, b, v, c).

    Each returned array has one row per point in x and one column per parameter.
    """
    t, s, q, dq, w, v, _ = hidden_layer(theta, x, n_hidden)
    xc = x[:, None]
    ones = np.ones((x.size, 1))
    zeros = np.zeros((x.size, 1))
    j_u = np.hstack([v * s * xc, v * s, t, ones])
    j_du = np.hstack([v * s + v * w * q * xc, v * w * q, w * s, zeros])
    j_d2u = np.hstack(
        [2 * v * w * q + v * w**2 * dq * xc, v * w**2 * dq, w**2 * q, zeros]
    )
    return j_u, j_du, j_d2u


def pde_residual(theta, x, eps, n_hidden=N_HIDDEN):
    """Pointwise residual r(x) = eps u'' - u' of the network."""
    _, du, d2u = network(theta, x, n_hidden)
    return eps * d2u - du


def residual_vector(theta, x, eps, n_hidden=N_HIDDEN, bc_weight=BC_WEIGHT):
    """Stacked residuals whose sum of squares is the PINN loss.

    L(theta) = (1/N) sum_k r(x_k)^2 + lambda [u(0)^2 + (u(1) - 1)^2].
    """
    r = pde_residual(theta, x, eps, n_hidden) / np.sqrt(x.size)
    u_bc = network(theta, np.array([0.0, 1.0]), n_hidden)[0]
    bc = np.sqrt(bc_weight) * (u_bc - np.array([0.0, 1.0]))
    return np.concatenate([r, bc])


def residual_jacobian(theta, x, eps, n_hidden=N_HIDDEN, bc_weight=BC_WEIGHT):
    """Analytic Jacobian of residual_vector with respect to theta."""
    _, j_du, j_d2u = network_jacobians(theta, x, n_hidden)
    j_r = (eps * j_d2u - j_du) / np.sqrt(x.size)
    j_bc = network_jacobians(theta, np.array([0.0, 1.0]), n_hidden)[0]
    return np.vstack([j_r, np.sqrt(bc_weight) * j_bc])


def initial_parameters(rng, n_hidden=N_HIDDEN, weight_std=INIT_WEIGHT_STD):
    """Random input weights with tanh centres -b_j/w_j spread over [0, 1]."""
    w = rng.normal(0.0, weight_std, n_hidden)
    b = -w * rng.uniform(0.0, 1.0, n_hidden)
    v = rng.normal(0.0, 0.1, n_hidden)
    return np.concatenate([w, b, v, [0.0]])


def train_pinn(
    eps,
    n_collocation=N_COLLOCATION,
    n_hidden=N_HIDDEN,
    max_evaluations=MAX_EVALUATIONS,
    seed=SEED,
    points=None,
    start=None,
):
    """Minimise the PINN loss with Levenberg-Marquardt and record its history.

    The residual is evaluated at `points`, by default n_collocation equally spaced
    ones. Training begins at the parameters `start`, by default random ones.
    """
    rng = np.random.default_rng(seed)
    x = np.linspace(0.0, 1.0, n_collocation) if points is None else points
    if start is None:
        start = initial_parameters(rng, n_hidden)
    history = []

    def fun(theta):
        r = residual_vector(theta, x, eps, n_hidden)
        history.append(r @ r)
        return r

    solution = least_squares(
        fun,
        start,
        jac=lambda theta: residual_jacobian(theta, x, eps, n_hidden),
        method="lm",
        max_nfev=max_evaluations,
        xtol=1e-15,
        ftol=1e-15,
        gtol=1e-15,
    )
    return PINNResult(eps, solution.x, x, np.minimum.accumulate(history))


def max_error(result):
    """Largest error of a trained network on the dense grid."""
    x = np.linspace(0.0, 1.0, N_EVAL)
    return np.max(np.abs(network(result.theta, x)[0] - exact_solution(x, result.eps)))


def compare_with_differences(eps=COMPARISON_EPS, points=COMPARISON_POINTS):
    """Maximum errors of central differences and of networks from several starts."""
    differences, networks = [], []
    for n in points:
        x = np.linspace(0.0, 1.0, n)
        error = finite_differences(eps, n) - exact_solution(x, eps)
        differences.append(np.max(np.abs(error)))
        networks.append(
            [max_error(train_pinn(eps, n, seed=k)) for k in range(COMPARISON_SEEDS)]
        )
    return np.array(differences), np.array(networks)


# --- Blasius equation f''' + f f'' / 2 = 0 -------------------------------------


def clustered_points(n_points=N_COLLOCATION):
    """Collocation points crowded towards the layer at x = 1."""
    return 1.0 - np.linspace(1.0, 0.0, n_points) ** 3


def train_adaptively(eps, seed=SEED, rounds=ADAPTIVE_ROUNDS):
    """Train, add ADAPTIVE_POINTS where the residual is largest, and go on training."""
    dense = np.linspace(0.0, 1.0, N_EVAL)
    result = train_pinn(eps, seed=seed)
    for _ in range(rounds):
        residual = np.abs(pde_residual(result.theta, dense, eps))
        worst = dense[np.argsort(residual)[-ADAPTIVE_POINTS:]]
        points = np.union1d(result.x_collocation, worst)
        result = train_pinn(eps, seed=seed, points=points, start=result.theta)
    return result


def train_by_continuation(steps=CONTINUATION_EPS, seed=SEED):
    """Train for a thick layer first and reuse the weights as eps is lowered."""
    result = train_pinn(steps[0], seed=seed)
    for eps in steps[1:]:
        result = train_pinn(eps, seed=seed, start=result.theta)
    return result


def compare_remedies(eps=COMPARISON_EPS, seeds=COMPARISON_SEEDS):
    """Largest errors of four ways to train on about 50 points, for several seeds."""
    trainings = {
        "50 equal spacings": lambda s: train_pinn(eps, seed=s),
        "crowded at the layer": lambda s: train_pinn(
            eps, seed=s, points=clustered_points()
        ),
        "points added at peaks": lambda s: train_adaptively(eps, s),
        "eps lowered in steps": lambda s: train_by_continuation(seed=s),
    }
    return {
        name: np.array([max_error(train(s)) for s in range(seeds)])
        for name, train in trainings.items()
    }


def third_derivative(theta, x, n_hidden=N_HIDDEN):
    """Return f''' of the network and its Jacobian with respect to theta."""
    t, s, _, dq, w, v, _ = hidden_layer(theta, x, n_hidden)
    d2q = 16.0 * t * s**2 - 8.0 * t**3 * s  # fourth derivative of tanh
    j = np.hstack(
        [
            3 * v * w**2 * dq + v * w**3 * d2q * x[:, None],
            v * w**3 * d2q,
            w**3 * dq,
            np.zeros((x.size, 1)),
        ]
    )
    return (dq * w**3) @ v, j


def blasius_residual(theta, eta, n_hidden=N_HIDDEN):
    """Stacked residuals of the equation and of f(0) = f'(0) = 0, f'(eta_max) = 1."""
    f, _, d2f = network(theta, eta, n_hidden)
    d3f = third_derivative(theta, eta, n_hidden)[0]
    f_ends, df_ends, _ = network(theta, np.array([0.0, eta[-1]]), n_hidden)
    boundary = [f_ends[0], df_ends[0], df_ends[1] - 1.0]
    return np.concatenate([(d3f + 0.5 * f * d2f) / np.sqrt(eta.size), boundary])


def blasius_jacobian(theta, eta, n_hidden=N_HIDDEN):
    """Analytic Jacobian of blasius_residual."""
    f, _, d2f = network(theta, eta, n_hidden)
    j_f, _, j_d2f = network_jacobians(theta, eta, n_hidden)
    j_d3f = third_derivative(theta, eta, n_hidden)[1]
    j = j_d3f + 0.5 * (d2f[:, None] * j_f + f[:, None] * j_d2f)
    ends = network_jacobians(theta, np.array([0.0, eta[-1]]), n_hidden)
    return np.vstack([j / np.sqrt(eta.size), ends[0][0], ends[1][0], ends[1][1]])


def train_blasius(seed=SEED, n_points=N_ETA, n_hidden=N_HIDDEN):
    """Solve the Blasius equation with a network; return theta and evaluations."""
    rng = np.random.default_rng(seed)
    start = initial_parameters(rng, n_hidden)
    start[:n_hidden] /= ETA_MAX  # the domain is eta_max times longer
    eta = np.linspace(0.0, ETA_MAX, n_points)
    solution = least_squares(
        blasius_residual,
        start,
        jac=blasius_jacobian,
        args=(eta, n_hidden),
        method="lm",
        max_nfev=MAX_EVALUATIONS,
        xtol=1e-14,
        ftol=1e-14,
        gtol=1e-14,
    )
    return solution.x, solution.nfev


def blasius_reference(eta):
    """(f, f', f'') of Blasius from one integration and a change of scale.

    If g solves the equation with g''(0) = 1 and g' -> c, then f = a g(a eta) with
    a = c^(-1/2) solves it with f' -> 1.
    """

    def rhs(_, y):
        return [y[1], y[2], -0.5 * y[0] * y[2]]

    g = solve_ivp(rhs, (0, 12), [0, 0, 1], rtol=1e-11, atol=1e-13, dense_output=True)
    a = g.y[1, -1] ** -0.5
    return g.sol(a * np.asarray(eta)) * np.array([a, a**2, a**3])[:, None]


# --- Inverse problem: find eps from noisy samples of u ---------------------------


def inverse_data(rng, eps=INVERSE_EPS, noise=INVERSE_NOISE):
    x = np.linspace(0.0, 1.0, INVERSE_POINTS)
    return x, exact_solution(x, eps) + noise * rng.standard_normal(x.size)


def eps_from_differences(x, y):
    """Least-squares eps with u' and u'' taken from differences of the data."""
    h = x[1] - x[0]
    du = (y[2:] - y[:-2]) / (2 * h)
    d2u = (y[2:] - 2 * y[1:-1] + y[:-2]) / h**2
    return (du @ d2u) / (d2u @ d2u)


def eps_from_solver(x, y):
    """Fit eps so that a finite-difference solution matches the data."""
    n = 10 * (x.size - 1) + 1

    def misfit(p):
        return finite_differences(np.exp(p[0]), n)[::10] - y

    return float(np.exp(least_squares(misfit, [np.log(0.2)]).x[0]))


def inverse_residual(p, x, y, eta):
    """Residuals of equation and data; the last parameter is ln(eps)."""
    r = pde_residual(p[:-1], eta, np.exp(p[-1])) / np.sqrt(eta.size)
    misfit = (network(p[:-1], x)[0] - y) / np.sqrt(x.size)
    return np.concatenate([r, misfit])


def inverse_jacobian(p, x, y, eta):
    """Analytic Jacobian of inverse_residual."""
    eps = np.exp(p[-1])
    _, j_du, j_d2u = network_jacobians(p[:-1], eta)
    d2u = network(p[:-1], eta)[2]
    top = np.hstack([eps * j_d2u - j_du, eps * d2u[:, None]]) / np.sqrt(eta.size)
    j_u = network_jacobians(p[:-1], x)[0] / np.sqrt(x.size)
    return np.vstack([top, np.hstack([j_u, np.zeros((x.size, 1))])])


def eps_from_network(x, y, seed=SEED):
    """Train a network on data and equation with eps unknown; return (eps, theta)."""
    start = initial_parameters(np.random.default_rng(seed))
    eta = np.linspace(0.0, 1.0, 101)
    p = least_squares(
        inverse_residual,
        np.append(start, np.log(0.2)),
        jac=inverse_jacobian,
        args=(x, y, eta),
        method="lm",
        max_nfev=MAX_EVALUATIONS,
    ).x
    return float(np.exp(p[-1])), p[:-1]


def inverse_study(trials=INVERSE_TRIALS):
    """Estimates of eps by the three methods for independent noise."""
    estimates = {"differences": [], "network": [], "solver": []}
    for k in range(trials):
        x, y = inverse_data(np.random.default_rng([7, k]))
        estimates["differences"].append(eps_from_differences(x, y))
        estimates["network"].append(eps_from_network(x, y)[0])
        estimates["solver"].append(eps_from_solver(x, y))
    return {name: np.array(values) for name, values in estimates.items()}


# --- Figures ---------------------------------------------------------------------


def plot_results(results):
    """Two solutions that work, one that fails, and how the failure shows."""
    x = np.linspace(0.0, 1.0, N_EVAL)
    colors = (C.blue, C.aqua, C.red)
    fig, axs = plt.subplots(2, 2, figsize=(11, 8.2))
    for ax, chosen in ((axs[0, 0], (0, 1)), (axs[0, 1], (2,))):
        for k in chosen:
            result = results[k]
            u = network(result.theta, x)[0]
            label = rf"network, $\varepsilon = {result.eps}$"
            ax.plot(x, u, color=colors[k], lw=3, label=label)
            exact = exact_solution(x, result.eps)
            ax.plot(x, exact, "--", color=C.ink, lw=1.2, label="exact")
        points = results[0].x_collocation
        ax.plot(points, np.full(points.size, -0.06), "|", color=C.gray, ms=7)
        ax.text(0.5, -0.17, "collocation points", color=C.gray, size=10, ha="center")
        ax.set(xlabel="x", ylabel="u", ylim=(-0.22, 1.1))
    handles, labels = axs[0, 0].get_legend_handles_labels()
    axs[0, 0].legend(handles[:3], labels[:3], fontsize=10, loc="center left")
    axs[0, 1].legend(fontsize=10, loc="center")
    axs[0, 0].set_title("Thick layers: correct")
    axs[0, 1].set_title("Thin layer: entirely wrong")
    for color, result in zip(colors, results):
        label = rf"$\varepsilon = {result.eps}$"
        residual = np.abs(pde_residual(result.theta, x, result.eps))
        axs[1, 0].semilogy(x, residual + 1e-16, color=color, lw=1.3, label=label)
        axs[1, 1].semilogy(result.loss_history, color=color, label=label)
    axs[1, 0].set(xlabel="x", ylabel=r"$|\varepsilon u'' - u'|$", ylim=(1e-8, 1e4))
    axs[1, 0].set_title("Between the points the residual shows it")
    axs[1, 1].set(xlabel="evaluations of the loss", ylabel="training loss")
    axs[1, 1].set_title("The wrong solution has the smallest loss")
    for ax in axs[1]:
        ax.legend(fontsize=10, loc="upper center", ncol=3)
    axs[1, 1].set_ylim(1e-11, 1e3)
    fig.tight_layout()
    return fig


def plot_comparison(differences, networks, points=COMPARISON_POINTS):
    """Maximum error against the number of points for both methods."""
    fig, ax = plt.subplots(figsize=(8, 4.8))
    ax.loglog(points, differences, "o-", color=C.blue, label="central differences")
    for k in range(networks.shape[1]):
        label = "network, five random starts" if k == 0 else None
        ax.loglog(points, networks[:, k], "x", color=C.orange, ms=8, mew=2, label=label)
    ax.set_xticks(points, [str(n) for n in points])
    ax.minorticks_off()
    ax.set(xlabel="number of points", ylabel="largest error in u")
    ax.set_title(rf"Order against luck ($\varepsilon = {COMPARISON_EPS}$)")
    ax.legend(fontsize=11, loc="lower left")
    fig.tight_layout()
    return fig


def plot_blasius(theta):
    """Blasius profile of the network, and its deviation from the reference."""
    eta = np.linspace(0.0, ETA_MAX, 400)
    reference = blasius_reference(eta)
    values = network(theta, eta)
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.5, 4.4))
    names = ("velocity $f'$", "shear $f''$")
    for k, (name, color) in enumerate(zip(names, (C.blue, C.violet)), start=1):
        left.plot(eta, reference[k], color=color, label=name)
        left.plot(eta[::16], values[k][::16], "o", color=C.orange, ms=5)
        right.semilogy(eta, np.abs(values[k] - reference[k]), color=color, label=name)
    left.plot([], [], "o", color=C.orange, ms=5, label="network")
    left.set(xlabel=r"$\eta$", ylabel="value")
    left.set_title("A flat plate without a mesh")
    left.legend(fontsize=10, loc="center right")
    right.set(xlabel=r"$\eta$", ylabel="difference from integration")
    right.set_title("Close, but integration has more digits")
    right.legend(fontsize=10, loc="lower left")
    fig.tight_layout()
    return fig


def plot_inverse(estimates):
    """One noisy data set with the fitted network, and all estimates of eps."""
    x, y = inverse_data(np.random.default_rng([7, 0]))
    fine = np.linspace(0, 1, 400)
    eps, theta = eps_from_network(x, y)
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.6))
    left.plot(x, y, "o", color="#a0a0a0", ms=4, label="noisy measurements")
    left.plot(fine, network(theta, fine)[0], color=C.orange, label="network")
    left.plot(fine, exact_solution(fine, INVERSE_EPS), "--", color=C.ink, lw=1.2)
    left.plot([], [], "--", color=C.ink, lw=1.2, label="truth")
    left.set(xlabel="x", ylabel="u")
    left.set_title(rf"One data set gives $\varepsilon = {eps:.4f}$")
    left.legend(fontsize=10, loc="upper left")
    names = {
        "differences": "differences\nof the data",
        "network": "network",
        "solver": "solver\nin a fit",
    }
    jitter = np.linspace(-0.15, 0.15, len(estimates["network"]))
    colors = (C.red, C.orange, C.blue)
    for k, (key, color) in enumerate(zip(names, colors)):
        right.plot(k + jitter, estimates[key], "o", color=color, ms=5, alpha=0.8)
    right.axhline(INVERSE_EPS, color=C.ink, ls="--", lw=1.2)
    right.text(2.45, INVERSE_EPS * 1.03, "truth", ha="right", size=10)
    right.set_xticks(range(3), list(names.values()))
    right.set(ylabel=r"estimate of $\varepsilon$", ylim=(0, None), xlim=(-0.5, 2.5))
    right.set_title(f"{len(jitter)} data sets, three methods")
    right.grid(axis="x", visible=False)
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    x_eval = np.linspace(0.0, 1.0, N_EVAL)
    results = [train_pinn(eps) for eps in EPSILONS]
    for result in results:
        residual = np.max(np.abs(pde_residual(result.theta, x_eval, result.eps)))
        print(
            f"eps = {result.eps:5.3f}: final loss {result.loss_history[-1]:.2e}, "
            f"max error {max_error(result):.2e}, max dense-grid residual {residual:.2e}"
        )
    differences, networks = compare_with_differences()
    print(f"\neps = {COMPARISON_EPS}: maximum error of both methods")
    for n, fd, nets in zip(COMPARISON_POINTS, differences, networks):
        listed = " ".join(f"{e:.1e}" for e in nets)
        print(f"{n:4d} points: differences {fd:.1e}, network {listed}")

    print("\nremedies on about 50 points: maximum error for five random starts")
    for name, errors in compare_remedies().items():
        print(f"{name:22s} " + " ".join(f"{e:.1e}" for e in errors))

    theta, evaluations = train_blasius()
    shear = network(theta, np.array([0.0]))[2][0]
    exact_shear = blasius_reference([0.0])[2, 0]
    print(
        f"\nBlasius: f''(0) = {shear:.6f} after {evaluations} evaluations, "
        f"reference {exact_shear:.6f}"
    )
    estimates = inverse_study()
    print(f"\nestimates of eps = {INVERSE_EPS} from noisy data (mean, std):")
    for name, values in estimates.items():
        print(f"{name:12s} {values.mean():.4f} {values.std(ddof=1):.4f}")

    figures = {
        "pinn_boundary_layer.png": plot_results(results),
        "pinn_versus_differences.png": plot_comparison(differences, networks),
        "pinn_blasius.png": plot_blasius(theta),
        "pinn_inverse.png": plot_inverse(estimates),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
