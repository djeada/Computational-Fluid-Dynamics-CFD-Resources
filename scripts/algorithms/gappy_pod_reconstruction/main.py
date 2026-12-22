"""Gappy POD: reconstruct wake snapshots from gappy data and from point sensors.

A POD basis is built from complete snapshots of a synthetic cylinder-wake
transverse velocity field. Held-out snapshots taken later in time are then
reconstructed from (a) 50 % of their points, chosen at random, and (b) a few
point sensors placed at random or by QR factorization with column pivoting of
the POD basis. The figures compare true, gappy and reconstructed fields, plot
the reconstruction error against the number of sensors and modes, and show
what changes when the missing points form one hidden region instead of being
scattered. The iterative Everson-Sirovich procedure, which builds the basis
itself from gappy snapshots, is also run and its error is plotted per iteration.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import qr

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _numerics import compute_pod  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

# Wake model (lengths in cylinder diameters D, velocities in U_inf); the same
# model as scripts/plots/pod_energy_and_truncation, here on a uniform grid.
STROUHAL = 0.2  # shedding Strouhal number f D / U_inf [-]
CONVECTION_SPEED = 0.8  # convection speed of the vortices / U_inf [-]
ENVELOPE_PEAK = 4.0  # x/D at which the fluctuation amplitude peaks [-]
HARMONICS = ((1.0, 1), (0.35, 2), (0.15, 3))  # (amplitude [-], harmonic number)
N_BROADBAND = 30  # number of random small-scale travelling structures
BROADBAND_AMPLITUDE = 0.22  # amplitude of the first one; the j-th has A j^-1/2 [-]
NOISE_STD = 0.01  # measurement noise [-]
SEED = 1

X_RANGE = (1.0, 11.0)  # streamwise extent [D]
Y_RANGE = (-3.0, 3.0)  # cross-stream extent [D]
N_X, N_Y = 120, 48
N_TRAIN = 200  # complete snapshots used to build the basis
DT = 0.2  # time between training snapshots [D / U_inf]
N_TEST = 20  # held-out snapshots, at random times in TEST_WINDOW
TEST_WINDOW = (40.0, 60.0)  # [D / U_inf], after the training record

RANK = 10  # modes used for the reconstructions
GAP_FRACTION = 0.5  # fraction of points removed in the gappy test
N_SENSORS_SHOWN = 20  # sensors in the field panels
SENSOR_COUNTS = (10, 11, 12, 14, 17, 20, 25, 30, 40, 60, 80, 120)
N_RANDOM_DRAWS = 50  # random sensor layouts per sensor count
RANKS = tuple(range(1, 41))
SENSORS_FOR_RANK_SWEEP = 30
TRAIN_GAP_FRACTION = 0.3  # fraction of missing points in the iterative test
N_ITERATIONS = 10
HIDDEN_FRACTIONS = tuple(np.linspace(0.1, 0.9, 9))  # part of the field not seen
HIDDEN_SHOWN = 0.7  # hidden fraction of the field panels


def wake_components(seed=SEED):
    """Return the travelling structures as (amplitude, wavenumber, omega, phase, shape)."""
    rng = np.random.default_rng(seed)
    omega = 2.0 * np.pi * STROUHAL  # shedding angular frequency [U_inf / D]
    k = omega / CONVECTION_SPEED  # wavenumber of the vortex street [1 / D]
    profiles = (
        lambda eta: np.exp(-(eta**2)),
        lambda eta: 2.0 * eta * np.exp(-(eta**2)),
        lambda eta: (1.0 - 2.0 * eta**2) * np.exp(-(eta**2)),
    )
    components = [(amp, h * k, h * omega, 0.0, profiles[h - 1]) for amp, h in HARMONICS]
    for j in range(N_BROADBAND):
        k_j = k * rng.uniform(1.5, 6.0)
        centre, width = rng.uniform(-1.0, 1.0), rng.uniform(0.3, 0.8)
        components.append(
            (
                BROADBAND_AMPLITUDE / np.sqrt(j + 1),
                k_j,
                CONVECTION_SPEED * k_j,
                rng.uniform(0.0, 2.0 * np.pi),
                lambda eta, c=centre, s=width: np.exp(-(((eta - c) / s) ** 2)),
            )
        )
    return components


def wake_snapshots(x, y, t, seed=SEED, noise_std=NOISE_STD, noise_seed=None):
    """Return the N x M matrix of v / U_inf, points (x slowest) in rows."""
    X, Y = np.meshgrid(x, y, indexing="ij")
    envelope = (X / ENVELOPE_PEAK) * np.exp(1.0 - X / ENVELOPE_PEAK)
    eta = Y / (0.5 + 0.1 * X)
    data = np.zeros((X.size, t.size))
    for amp, k, omega, phase, shape in wake_components(seed):
        spatial = (amp * envelope * shape(eta)).ravel()
        data += np.outer(spatial * np.cos(k * X.ravel() + phase), np.cos(omega * t))
        data += np.outer(spatial * np.sin(k * X.ravel() + phase), np.sin(omega * t))
    rng = np.random.default_rng(seed + 1000 if noise_seed is None else noise_seed)
    return data + noise_std * rng.standard_normal(data.shape)


def gappy_coefficients(modes, mean, values, observed):
    """Least-squares POD coefficients from the observed entries of one snapshot.

    Solves min_a || D (u - mean - Phi a) ||, i.e. the normal equations
    (Phi^T D Phi) a = Phi^T D (u - mean) with the diagonal 0/1 mask D, using the
    rows of Phi at the observed points. ``observed`` is a boolean mask or an
    index array; ``values`` holds the snapshot at all points or only at the
    observed points. With fewer observations than modes the minimum-norm
    solution is returned.
    """
    rows = modes[observed]
    data = values if values.shape[0] == rows.shape[0] else values[observed]
    coeffs, *_ = np.linalg.lstsq(rows, data - mean[observed], rcond=None)
    return coeffs


def gappy_reconstruct(modes, mean, values, observed):
    """Full-field estimate mean + Phi a from the observed entries."""
    return mean + modes @ gappy_coefficients(modes, mean, values, observed)


def qr_sensors(modes, n_sensors):
    """Sensor indices from QR pivoting of Phi_r^T, then greedy oversampling.

    The first min(r, p) sensors are the leading column pivots of Phi_r^T. Each
    further sensor is the point that maximizes det(Theta^T Theta) when its row
    phi_i of Phi_r is appended to Theta, i.e. the point with the largest
    phi_i^T (Theta^T Theta)^{-1} phi_i.
    """
    n_points, rank = modes.shape
    if not 1 <= n_sensors <= n_points:
        raise ValueError("n_sensors must be between one and the number of points")
    _, _, pivots = qr(modes.T, mode="economic", pivoting=True)
    chosen = list(pivots[: min(rank, n_sensors)])
    available = np.ones(n_points, dtype=bool)
    available[chosen] = False
    while len(chosen) < n_sensors:
        theta = modes[chosen]
        inverse = np.linalg.inv(theta.T @ theta)
        scores = np.einsum("ij,jk,ik->i", modes, inverse, modes)
        scores[~available] = -np.inf
        best = int(np.argmax(scores))
        chosen.append(best)
        available[best] = False
    return np.array(chosen)


def random_sensors(n_points, n_sensors, rng):
    """Indices of n_sensors distinct points chosen uniformly at random."""
    return rng.choice(n_points, size=n_sensors, replace=False)


def relative_error(estimate, truth, mean):
    """|| estimate - truth ||_F / || truth - mean ||_F over all given snapshots."""
    return np.linalg.norm(estimate - truth) / np.linalg.norm(truth - mean)


def reconstruct_all(modes, mean, truth, observed):
    """Reconstruct every column of ``truth`` from its observed points.

    ``observed`` is either one index array shared by all snapshots (fixed
    sensors, solved as one least-squares problem with many right-hand sides)
    or a list with one boolean mask per snapshot.
    """
    if isinstance(observed, np.ndarray):
        return gappy_reconstruct(modes, mean, truth, observed)
    return np.column_stack(
        [
            gappy_reconstruct(modes, mean[:, 0], truth[:, j], obs)
            for j, obs in enumerate(observed)
        ]
    )


def iterative_gappy_pod(data, observed, rank, n_iter, truth=None):
    """Everson-Sirovich gap filling: build a POD basis from gappy snapshots.

    Missing entries (``observed`` False) are first filled with the mean of the
    observed values at that point. Each iteration computes the POD of the
    filled data, re-estimates every snapshot from its observed entries with
    ``rank`` modes, and replaces only the missing entries. Returns the filled
    matrix, the final POD and, if ``truth`` is given, the relative error of the
    filled entries after each iteration (index 0 is the initial mean fill).
    """
    counts = observed.sum(axis=1)
    if np.any(counts == 0):
        raise ValueError("every point must be observed in at least one snapshot")
    point_mean = np.where(observed, data, 0.0).sum(axis=1) / counts
    filled = np.where(observed, data, point_mean[:, None])
    missing = ~observed
    errors = []

    def record():
        if truth is not None:
            scale = np.linalg.norm((truth - truth.mean(axis=1, keepdims=True))[missing])
            errors.append(np.linalg.norm((filled - truth)[missing]) / scale)

    record()
    for _ in range(n_iter):
        pod = compute_pod(filled)
        modes, mean = pod.modes[:, :rank], pod.mean[:, 0]
        for j in range(data.shape[1]):
            estimate = gappy_reconstruct(modes, mean, filled[:, j], observed[:, j])
            filled[missing[:, j], j] = estimate[missing[:, j]]
        record()
    return filled, compute_pod(filled), errors


def downstream_mask(x, y, fraction):
    """Observed points when the last ``fraction`` of the x range is hidden."""
    visible = x < x[0] + (1.0 - fraction) * (x[-1] - x[0])
    return np.repeat(visible, y.size)


def hidden_region_study(modes, mean, test, x, y, rng):
    """Error and smallest singular value of Theta: one region against scatter.

    Rows: hidden fraction, error (region), error (scatter), sigma_min (region),
    sigma_min (scatter), with equally many hidden points in both cases.
    """
    rows = []
    for fraction in HIDDEN_FRACTIONS:
        region = downstream_mask(x, y, fraction)
        scatter = rng.permutation(region)
        row = [fraction]
        for mask in (region, scatter):
            estimate = reconstruct_all(modes, mean, test, [mask] * test.shape[1])
            row.append(relative_error(estimate, test, mean))
        for mask in (region, scatter):
            row.append(np.linalg.svd(modes[mask], compute_uv=False)[-1])
        rows.append(row)
    return np.array(rows).T


def run_experiments(seed=SEED):
    """Compute every quantity shown in the figure and return them in a dict."""
    rng = np.random.default_rng(seed + 7)
    x = np.linspace(*X_RANGE, N_X)
    y = np.linspace(*Y_RANGE, N_Y)
    train = wake_snapshots(x, y, DT * np.arange(N_TRAIN), seed)
    t_test = np.sort(rng.uniform(*TEST_WINDOW, N_TEST))
    test = wake_snapshots(x, y, t_test, seed, noise_seed=seed + 2000)
    pod = compute_pod(train)
    mean = pod.mean
    n_points = train.shape[0]
    modes = pod.modes[:, :RANK]

    full = mean + modes @ (modes.T @ (test - mean))
    gap_masks = [rng.random(n_points) >= GAP_FRACTION for _ in range(N_TEST)]
    gappy = reconstruct_all(modes, mean, test, gap_masks)

    shown_qr = qr_sensors(modes, N_SENSORS_SHOWN)
    shown_random = random_sensors(n_points, N_SENSORS_SHOWN, rng)
    qr_field = gappy_reconstruct(modes, mean[:, 0], test[:, 0], shown_qr)
    random_field = gappy_reconstruct(modes, mean[:, 0], test[:, 0], shown_random)

    qr_errors, random_errors = [], []
    for p in SENSOR_COUNTS:
        sensors = qr_sensors(modes, p)
        qr_errors.append(
            relative_error(reconstruct_all(modes, mean, test, sensors), test, mean)
        )
        draws = []
        for _ in range(N_RANDOM_DRAWS):
            sensors = random_sensors(n_points, p, rng)
            draws.append(
                relative_error(reconstruct_all(modes, mean, test, sensors), test, mean)
            )
        random_errors.append(draws)

    rank_full, rank_gappy, rank_qr = [], [], []
    for r in RANKS:
        basis = pod.modes[:, :r]
        rank_full.append(
            relative_error(mean + basis @ (basis.T @ (test - mean)), test, mean)
        )
        rank_gappy.append(
            relative_error(reconstruct_all(basis, mean, test, gap_masks), test, mean)
        )
        sensors = qr_sensors(basis, SENSORS_FOR_RANK_SWEEP)
        rank_qr.append(
            relative_error(reconstruct_all(basis, mean, test, sensors), test, mean)
        )

    train_observed = rng.random(train.shape) >= TRAIN_GAP_FRACTION
    _, gappy_pod, fill_errors = iterative_gappy_pod(
        np.where(train_observed, train, np.nan),
        train_observed,
        RANK,
        N_ITERATIONS,
        truth=train,
    )
    gappy_basis = gappy_pod.modes[:, :RANK]
    test_from_gappy_basis = relative_error(
        reconstruct_all(gappy_basis, gappy_pod.mean, test, gap_masks), test, mean
    )

    hidden = hidden_region_study(modes, mean, test, x, y, rng)
    hidden_mask = downstream_mask(x, y, HIDDEN_SHOWN)
    hidden_field = gappy_reconstruct(modes, mean[:, 0], test[:, 0], hidden_mask)

    return dict(
        hidden=hidden,
        hidden_mask=hidden_mask,
        hidden_field=hidden_field,
        x=x,
        y=y,
        test=test,
        mean=mean,
        energy=np.cumsum(pod.energy_fractions),
        full=full,
        gappy=gappy,
        gap_mask=gap_masks[0],
        shown_qr=shown_qr,
        shown_random=shown_random,
        qr_field=qr_field,
        random_field=random_field,
        qr_errors=np.array(qr_errors),
        random_errors=np.array(random_errors),
        rank_full=np.array(rank_full),
        rank_gappy=np.array(rank_gappy),
        rank_qr=np.array(rank_qr),
        fill_errors=np.array(fill_errors),
        test_from_gappy_basis=test_from_gappy_basis,
        cond_qr=np.linalg.cond(modes[shown_qr]),
        cond_random=np.linalg.cond(modes[shown_random]),
    )


def draw_field(ax, res, values, title):
    """Signed field with the colour limits of the true snapshot; gaps are gray."""
    x, y = res["x"], res["y"]
    limit = np.abs(res["test"][:, 0]).max()
    mesh = ax.pcolormesh(
        x,
        y,
        values.reshape(x.size, y.size).T,
        cmap="RdBu_r",
        vmin=-limit,
        vmax=limit,
        shading="nearest",
        rasterized=True,
    )
    ax.set(title=title, aspect="equal", facecolor=C.light)
    ax.title.set_fontsize(12)
    ax.grid(False)
    return mesh


def plot_fields(res):
    x, y = res["x"], res["y"]
    truth = res["test"][:, 0]
    X, Y = (g.ravel() for g in np.meshgrid(x, y, indexing="ij"))

    def err(field):
        return 100 * relative_error(field, truth, res["mean"][:, 0])

    fig, axes = plt.subplots(
        2, 3, figsize=(13.5, 6), sharex=True, sharey=True, layout="constrained"
    )
    gappy = res["gappy"][:, 0]
    panels = (
        ("True snapshot (synthetic wake)", truth),
        ("Half of the points removed", np.where(res["gap_mask"], truth, np.nan)),
        (f"Rebuilt from that half: error {err(gappy):.0f}%", gappy),
        ("Chosen (o) and random sensors", truth),
        (f"From the chosen sensors: {err(res['qr_field']):.0f}%", res["qr_field"]),
        (
            f"From the random sensors: {err(res['random_field']):.0f}%",
            res["random_field"],
        ),
    )
    for ax, (title, values) in zip(axes.flat, panels, strict=True):
        mesh = draw_field(ax, res, values, title)
    for idx, marker, color in (
        (res["shown_qr"], "o", C.ink),
        (res["shown_random"], "^", C.aqua),
    ):
        axes[1, 0].plot(X[idx], Y[idx], marker, color=color, ms=7, mfc="none", mew=2)
    for ax in axes[1]:
        ax.set_xlabel("$x/D$")
    for ax in axes[:, 0]:
        ax.set_ylabel("$y/D$")
    fig.colorbar(mesh, ax=axes, shrink=0.8, label=r"$v/U_\infty$")
    return fig


def plot_errors(res):
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.9), layout="constrained")
    ax = axes[0]
    counts = np.array(SENSOR_COUNTS)
    lo, med, hi = np.percentile(res["random_errors"], (10, 50, 90), axis=1)
    ax.fill_between(counts, lo, hi, color=C.aqua, alpha=0.2, lw=0)
    ax.loglog(counts, med, "^-", color=C.aqua, label="random (median, 10 to 90%)")
    ax.loglog(counts, res["qr_errors"], "o-", color=C.ink, label="chosen by QR")
    ax.axhline(
        res["rank_full"][RANK - 1], color=C.blue, ls="--", label="whole field known"
    )
    ax.set(
        ylim=(0.15, 60),
        xlabel="number of sensors",
        ylabel="relative error",
        title=f"{RANK} modes: placement matters when p is small",
    )
    ax.set_xticks([10, 20, 50, 100], ["10", "20", "50", "100"])
    ax.minorticks_off()
    ax.legend(loc="upper right")

    ax = axes[1]
    ax.plot(RANKS, res["rank_full"], color=C.blue, label="whole field known")
    ax.plot(RANKS, res["rank_gappy"], "--", color=C.orange, label="half of the points")
    ax.plot(
        RANKS,
        res["rank_qr"],
        "o-",
        ms=3.5,
        color=C.ink,
        label=f"{SENSORS_FOR_RANK_SWEEP} chosen sensors",
    )
    ax.axvline(SENSORS_FOR_RANK_SWEEP, color=C.gray, ls=":", lw=1.5)
    ax.set(
        ylim=(0, 1.0),
        xlabel="number of modes",
        ylabel="relative error",
        title="More modes than sensors: worse",
    )
    ax.legend(loc="upper right")

    ax = axes[2]
    iterations = np.arange(res["fill_errors"].size)
    ax.plot(iterations, res["fill_errors"], "o-", color=C.blue)
    ax.set(
        ylim=(0, 1.1),
        xticks=iterations[::2],
        xlabel="iteration",
        ylabel="relative error of the filled entries",
        title="A basis built from data with holes",
    )
    return fig


def plot_hidden_region(res):
    truth = res["test"][:, 0]
    estimate = res["hidden_field"]
    fraction, region, scatter, *_ = res["hidden"]
    fig, axes = plt.subplots(
        1,
        3,
        figsize=(15, 4.6),
        layout="constrained",
        width_ratios=(1, 1, 1.1),
    )
    error = 100 * relative_error(estimate, truth, res["mean"][:, 0])
    visible = np.where(res["hidden_mask"], truth, np.nan)
    draw_field(axes[0], res, visible, f"{100 * HIDDEN_SHOWN:.0f}% hidden in one piece")
    draw_field(axes[1], res, estimate, f"What the fit makes of it: error {error:.0f}%")
    for ax in axes[:2]:
        ax.set(xlabel="$x/D$", ylabel="$y/D$")
    ax = axes[2]
    ax.plot(100 * fraction, region, "s-", color=C.red, label="one hidden region")
    ax.plot(100 * fraction, scatter, "o-", color=C.blue, label="scattered points")
    ax.set(
        xlabel="part of the field that is missing  [%]",
        ylabel="relative error",
        ylim=(0, 0.7),
        title="Same number of gaps, different place",
    )
    ax.legend(loc="upper left")
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)

    use_note_style()
    res = run_experiments()
    print(
        f"Basis: {N_TRAIN} complete snapshots, {N_X * N_Y} points; r = {RANK} "
        f"modes hold {100 * res['energy'][RANK - 1]:.1f} % of the energy"
    )
    print(f"Test-set error, full-data projection: {res['rank_full'][RANK - 1]:.3f}")
    print(
        f"Test-set error, {100 * GAP_FRACTION:.0f} % random gaps: "
        f"{relative_error(res['gappy'], res['test'], res['mean']):.3f}"
    )
    print(
        f"Condition number of Phi at {N_SENSORS_SHOWN} sensors: "
        f"QR {res['cond_qr']:.1f}, random {res['cond_random']:.1f}"
    )
    for p, e_qr, draws in zip(SENSOR_COUNTS, res["qr_errors"], res["random_errors"]):
        print(f"p = {p:3d}: QR {e_qr:.3f}, random median {np.median(draws):.3f}")
    best = int(np.argmin(res["rank_qr"]))
    print(
        f"With {SENSORS_FOR_RANK_SWEEP} QR sensors the error is lowest at "
        f"r = {RANKS[best]} ({res['rank_qr'][best]:.3f})"
    )
    print(
        f"Everson-Sirovich filled-entry error: {res['fill_errors'][0]:.3f} (mean fill)"
        f" -> {res['fill_errors'][-1]:.3f} after {N_ITERATIONS} iterations"
    )
    print(
        f"Test-set error with the basis built from gappy data: "
        f"{res['test_from_gappy_basis']:.3f}"
    )

    for fraction, region, scatter, s_region, s_scatter in res["hidden"].T:
        print(
            f"{100 * fraction:.0f} % hidden: error {region:.3f} (one region),"
            f" {scatter:.3f} (scattered); sigma_min {s_region:.4f}, {s_scatter:.3f}"
        )
    finish_figures(
        {
            "gappy_pod_reconstruction.png": plot_fields(res),
            "gappy_pod_errors.png": plot_errors(res),
            "gappy_pod_hidden_region.png": plot_hidden_region(res),
        },
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
