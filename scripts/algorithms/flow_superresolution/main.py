"""Super-resolution and POD denoising of synthetic two-dimensional flow fields.

Super-resolution: random divergence-free velocity fields with a k^-3 energy
spectrum are block-averaged 4x to mimic PIV or coarse-grid data. A cubic-spline
(bicubic) interpolant and a ridge-regression patch model trained on separate
fields both reconstruct a held-out field, compared by relative L2 error and
energy spectrum. The same model is then given fields with another spectrum, and
a random sample with realistic small scales is compared with the smooth best
estimate. Cleansing: noisy snapshots of a convected vortex street are
denoised by truncating their POD, with the error plotted against the rank.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import zoom

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _numerics import compute_pod  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

SEED = 0
N_HIGH = 128  # high-resolution grid points per direction on [0, 2 pi)
FACTOR = 4  # down-sampling factor per direction
SPECTRUM_PEAK = 3.0  # wavenumber of the energy-spectrum peak
SPECTRUM_SLOPE = 3.0  # E(k) ~ k^-SLOPE above the peak
N_TRAIN = 40  # training fields for the patch model
PATCH = 5  # low-resolution patch width used as input (odd)
RIDGE = 1e-3  # ridge penalty, relative to the mean diagonal of X^T X

TEST_SLOPES = (5.0 / 3.0, 3.0, 5.0)  # spectra on which the patch model is tested
N_TEST = 10  # held-out fields per slope

STREET_NX, STREET_NY = 128, 64  # vortex-street grid [points]
STREET_SNAPSHOTS = 80  # snapshots over one period
VORTEX_RADIUS = 0.35  # Gaussian vortex radius [domain units]
NOISE_LEVEL = 0.5  # noise standard deviation / field RMS


def wavenumbers(n):
    """Integer wavenumbers of an n-point periodic grid on [0, 2 pi)."""
    return np.fft.fftfreq(n, d=1.0 / n)


def random_velocity_field(rng, n=N_HIGH, k0=SPECTRUM_PEAK, slope=SPECTRUM_SLOPE):
    """Divergence-free (u, v) with E(k) ~ k^4 / (1 + (k/k0)^2)^((4 + slope)/2).

    White noise is filtered in Fourier space to give the stream function psi,
    then u = d psi / dy and v = -d psi / dx are evaluated spectrally. The 2D
    shell factor 2 pi k is removed so that the shell-summed spectrum is E(k).
    """
    k = wavenumbers(n)
    kx, ky = np.meshgrid(k, k)  # rows are y, columns are x
    kk = np.hypot(kx, ky)
    kk[0, 0] = 1.0
    energy = (kk / k0) ** 4 / (1 + (kk / k0) ** 2) ** ((4 + slope) / 2)
    amplitude = np.sqrt(energy / (2 * np.pi * kk)) / kk  # |psi_hat|
    amplitude[0, 0] = 0.0
    # Drop the Nyquist modes, whose derivative has no Hermitian partner.
    amplitude[(np.abs(kx) == n // 2) | (np.abs(ky) == n // 2)] = 0.0
    psi_hat = np.fft.fft2(rng.standard_normal((n, n))) * amplitude
    u = np.real(np.fft.ifft2(1j * ky * psi_hat))
    v = np.real(np.fft.ifft2(-1j * kx * psi_hat))
    scale = np.sqrt(np.mean(u**2 + v**2) / 2)
    return u / scale, v / scale


def block_average(field, factor=FACTOR):
    """Measurement operator H: average over factor x factor blocks."""
    n_rows, n_cols = field.shape
    return field.reshape(n_rows // factor, factor, n_cols // factor, factor).mean(
        axis=(1, 3)
    )


def bicubic_upsample(coarse, factor=FACTOR):
    """Periodic cubic-spline interpolation with cell-centred samples."""
    return zoom(coarse, factor, order=3, mode="grid-wrap", grid_mode=True)


def patch_features(coarse, patch=PATCH):
    """Rows of the periodic patch x patch neighbourhood of every coarse cell."""
    half = patch // 2
    shifts = [
        np.roll(coarse, (-a, -b), axis=(0, 1))
        for a in range(-half, half + 1)
        for b in range(-half, half + 1)
    ]
    features = np.stack([s.ravel() for s in shifts], axis=1)
    return np.hstack([features, np.ones((features.shape[0], 1))])


def block_targets(fine, factor=FACTOR):
    """Rows of the factor x factor fine values inside every coarse cell."""
    n_rows, n_cols = fine.shape
    blocks = fine.reshape(n_rows // factor, factor, n_cols // factor, factor)
    return blocks.transpose(0, 2, 1, 3).reshape(-1, factor * factor)


def assemble_blocks(rows, shape, factor=FACTOR):
    """Inverse of block_targets."""
    n_rows, n_cols = shape
    blocks = rows.reshape(n_rows // factor, n_cols // factor, factor, factor)
    return blocks.transpose(0, 2, 1, 3).reshape(shape)


def fit_patch_model(
    fine_fields, factor=FACTOR, patch=PATCH, ridge=RIDGE, measure=block_average
):
    """Ridge regression W = (X^T X + lambda I)^-1 X^T Y from patches to blocks."""
    x = np.vstack([patch_features(measure(f, factor), patch) for f in fine_fields])
    y = np.vstack([block_targets(f, factor) for f in fine_fields])
    gram = x.T @ x
    lam = ridge * np.trace(gram) / gram.shape[0]
    return np.linalg.solve(gram + lam * np.eye(gram.shape[0]), x.T @ y)


def patch_upsample(coarse, weights, factor=FACTOR, patch=PATCH):
    """Apply the learned linear map to every coarse cell."""
    rows = patch_features(coarse, patch) @ weights
    shape = (coarse.shape[0] * factor, coarse.shape[1] * factor)
    return assemble_blocks(rows, shape, factor)


def relative_l2(estimate, truth):
    """||estimate - truth||_2 / ||truth||_2."""
    return float(np.linalg.norm(estimate - truth) / np.linalg.norm(truth))


def energy_spectrum(field):
    """Shell-summed spectrum of 0.5 |u_hat|^2, u_hat normalized by n^2."""
    n = field.shape[0]
    u_hat = np.fft.fft2(field) / n**2
    k = wavenumbers(n)
    shell = np.rint(np.hypot(*np.meshgrid(k, k))).astype(int)
    spectrum = np.bincount(shell.ravel(), weights=0.5 * np.abs(u_hat.ravel()) ** 2)
    return np.arange(1, n // 2), spectrum[1 : n // 2]


def lowpass(field, k_cut):
    """Keep only Fourier modes with |k_x| < k_cut and |k_y| < k_cut."""
    k = wavenumbers(field.shape[0])
    kx, ky = np.meshgrid(k, k)
    mask = (np.abs(kx) < k_cut) & (np.abs(ky) < k_cut)
    return np.real(np.fft.ifft2(np.fft.fft2(field) * mask))


def super_resolution_case(seed=SEED):
    """Train on N_TRAIN fields, test on one held-out field; return all results."""
    rng = np.random.default_rng(seed)
    train = [random_velocity_field(rng)[0] for _ in range(N_TRAIN)]
    truth = random_velocity_field(rng)[0]
    weights = fit_patch_model(train)
    coarse = block_average(truth)
    ridge = patch_upsample(coarse, weights)
    # Matheron's rule: best estimate plus the reconstruction error of an unrelated
    # field gives a random field that agrees with the data and has full spectrum.
    other = random_velocity_field(rng)[0]
    sample = ridge + other - patch_upsample(block_average(other), weights)
    return {
        "sample": sample,
        "weights": weights,
        "truth": truth,
        "coarse": coarse,
        "bicubic": bicubic_upsample(coarse),
        "ridge": ridge,
        "lowpass": lowpass(truth, N_HIGH // FACTOR // 2),
    }


def point_samples(field, factor=FACTOR):
    """One fine value per coarse cell (row and column 1 of 0..3), not an average."""
    return field[factor // 2 - 1 :: factor, factor // 2 - 1 :: factor]


def generalization_study(weights, slopes=TEST_SLOPES, n_test=N_TEST, seed=SEED + 10):
    """Mean errors on inputs that differ from the training data of ``weights``.

    The rows are fields with a spectrum k^-slope, block averaged, and last the
    training spectrum again with point samples in place of averages. Columns:
    cubic spline, the given model, a model trained on data of the tested kind.
    """
    table = []
    cases = [(slope, block_average) for slope in slopes]
    cases.append((SPECTRUM_SLOPE, point_samples))
    for slope, measure in cases:
        rng = np.random.default_rng(seed)
        train = [random_velocity_field(rng, slope=slope)[0] for _ in range(N_TRAIN)]
        matched = fit_patch_model(train, measure=measure)
        errors = []
        for _ in range(n_test):
            truth = random_velocity_field(rng, slope=slope)[0]
            coarse = measure(truth)
            estimates = (
                bicubic_upsample(coarse),
                patch_upsample(coarse, weights),
                patch_upsample(coarse, matched),
            )
            errors.append([relative_l2(e, truth) for e in estimates])
        table.append(np.mean(errors, axis=0))
    return np.array(table)


def vortex_street(nx=STREET_NX, ny=STREET_NY, n_snap=STREET_SNAPSHOTS):
    """Vorticity of a convected Karman-like street, one period of snapshots.

    Two staggered rows of Gaussian vortices of opposite sign in a periodic box
    of size 4 x 2; the street moves one wavelength (2) over the snapshots.
    Returns an array of shape (ny, nx, n_snap).
    """
    length, height, wavelength = 4.0, 2.0, 2.0
    x = (np.arange(nx) + 0.5) * length / nx
    y = (np.arange(ny) + 0.5) * height / ny
    xx, yy = np.meshgrid(x, y)
    snaps = np.zeros((ny, nx, n_snap))
    for t in range(n_snap):
        shift = wavelength * t / n_snap
        for row_y, sign, offset in ((0.7, 1.0, 0.0), (1.3, -1.0, 0.5 * wavelength)):
            for j in range(int(length / wavelength)):
                xc = (j * wavelength + offset + shift) % length
                dx = (xx - xc + length / 2) % length - length / 2
                r2 = dx**2 + (yy - row_y) ** 2
                # Vortices breathe slightly so the snapshots are not a pure translation.
                strength = 1.0 + 0.2 * np.sin(2 * np.pi * t / n_snap + j)
                snaps[:, :, t] += sign * strength * np.exp(-r2 / VORTEX_RADIUS**2)
    return snaps


def gavish_donoho_threshold(shape, sigma):
    """Optimal hard threshold for singular values with known noise sigma.

    tau = lambda(beta) sqrt(n) sigma, beta = m / n (m <= n),
    lambda(beta) = sqrt(2 (beta + 1) + 8 beta / (beta + 1 + sqrt(beta^2 + 14 beta + 1))).
    """
    m, n = sorted(shape)
    beta = m / n
    lam = np.sqrt(
        2 * (beta + 1) + 8 * beta / (beta + 1 + np.sqrt(beta**2 + 14 * beta + 1))
    )
    return lam * np.sqrt(n) * sigma


def cleansing_case(seed=SEED, noise_level=NOISE_LEVEL):
    """Noisy snapshot matrix, POD truncation errors for every rank."""
    rng = np.random.default_rng(seed + 1)
    clean = vortex_street()
    shape = clean.shape
    clean_mat = clean.reshape(-1, shape[-1])
    sigma = noise_level * np.sqrt(np.mean(clean_mat**2))
    noisy_mat = clean_mat + sigma * rng.standard_normal(clean_mat.shape)
    pod = compute_pod(noisy_mat)
    ranks = np.arange(0, 41)
    errors = np.array([relative_l2(pod.reconstruct(r), clean_mat) for r in ranks])
    tau = gavish_donoho_threshold(noisy_mat.shape, sigma)
    rank_gd = int(np.sum(pod.singular_values > tau))
    return {
        "shape": shape,
        "clean": clean_mat,
        "noisy": noisy_mat,
        "pod": pod,
        "clean_singular_values": compute_pod(clean_mat).singular_values,
        "ranks": ranks,
        "errors": errors,
        "noisy_error": relative_l2(noisy_mat, clean_mat),
        "tau": tau,
        "rank_gd": rank_gd,
    }


EXTENT = (0, 2 * np.pi, 0, 2 * np.pi)
NYQUIST = N_HIGH // FACTOR // 2  # highest wavenumber on the coarse grid


def show_fields(fig, axs, panels, limit, extent, label):
    """Signed fields side by side with one symmetric colour bar."""
    for ax, (title, field) in zip(axs, panels):
        im = ax.imshow(
            field, origin="lower", cmap="RdBu_r", vmin=-limit, vmax=limit, extent=extent
        )
        ax.set(title=title, xlabel="$x$")
        ax.grid(False)
    axs[0].set_ylabel("$y$")
    fig.colorbar(im, ax=list(axs), shrink=0.8, label=label)


def plot_spectra(ax, sr, styles):
    for key, label, colour, ls in styles:
        k, e = energy_spectrum(sr[key])
        ax.loglog(k, e, color=colour, ls=ls, label=label)
    ax.axvline(NYQUIST, color=C.gray, lw=1, ls=":")
    ax.text(NYQUIST * 1.06, 0.2, "coarse-grid limit", color=C.gray, va="center")
    ax.set(ylim=(1e-9, 1), xlabel="wavenumber $k$", ylabel="energy spectrum $E(k)$")
    ax.legend(loc="lower left")


def plot_super_resolution(sr):
    fig = plt.figure(figsize=(13.5, 9), layout="constrained")
    top, bottom = fig.subfigures(2, 1, height_ratios=[1, 1.25])
    truth = sr["truth"]
    errors = {key: relative_l2(sr[key], truth) for key in ("bicubic", "ridge")}
    panels = [
        ("Truth, 128 x 128", truth),
        ("Input, 32 x 32", sr["coarse"]),
        (f"Spline, error {errors['bicubic']:.3f}", sr["bicubic"]),
        (f"Learned, error {errors['ridge']:.3f}", sr["ridge"]),
    ]
    axs = top.subplots(1, 4, sharey=True)
    show_fields(top, axs, panels, np.abs(truth).max(), EXTENT, "$u/u_{rms}$")

    axs = bottom.subplots(1, 2, width_ratios=[1, 1.5])
    error = sr["ridge"] - truth
    show_fields(
        bottom,
        axs[:1],
        [("Error of the learned map", error)],
        np.abs(error).max(),
        EXTENT,
        "error$/u_{rms}$",
    )
    styles = [
        ("truth", "truth", C.ink, "-"),
        ("bicubic", "cubic spline", C.orange, "-"),
        ("ridge", "learned map", C.blue, "-"),
    ]
    plot_spectra(axs[1], sr, styles)
    axs[1].set_title("Neither one recovers the scales that were averaged out")
    return fig


def plot_limits(sr, table):
    fig = plt.figure(figsize=(13.5, 9), layout="constrained")
    top, bottom = fig.subfigures(2, 1, height_ratios=[1, 1.1])
    truth = sr["truth"]
    part = slice(0, N_HIGH // 2)
    panels = [
        ("Truth (one quarter)", truth[part, part]),
        (
            f"Best estimate, error {relative_l2(sr['ridge'], truth):.2f}",
            sr["ridge"][part, part],
        ),
        (
            f"Invented detail, error {relative_l2(sr['sample'], truth):.2f}",
            sr["sample"][part, part],
        ),
    ]
    axs = top.subplots(1, 3, sharey=True)
    extent = (0, np.pi, 0, np.pi)
    show_fields(top, axs, panels, np.abs(truth).max(), extent, "$u/u_{rms}$")

    axs = bottom.subplots(1, 2)
    styles = [
        ("truth", "truth", C.ink, "-"),
        ("ridge", "best estimate", C.blue, "-"),
        ("sample", "invented detail", C.red, "--"),
    ]
    plot_spectra(axs[0], sr, styles)
    axs[0].set_title("The invented detail has the right spectrum")

    x = np.arange(len(table))
    names = (
        "cubic spline",
        r"trained on $k^{-3}$ averages",
        "trained on matching data",
    )
    for j, (name, colour) in enumerate(zip(names, (C.orange, C.blue, C.aqua))):
        bars = axs[1].bar(
            x + 0.27 * (j - 1), table[:, j], 0.25, color=colour, label=name
        )
        axs[1].bar_label(bars, fmt="%.2f", fontsize=10, padding=2)
    axs[1].set_xticks(
        x, ["$k^{-5/3}$", "$k^{-3}$", "$k^{-5}$", "$k^{-3}$, point\nsamples"]
    )
    axs[1].set(
        xlabel="test data",
        ylabel="relative error",
        title="What the test data do to the error",
        ylim=(0, 1.12 * table.max()),
    )
    axs[1].grid(axis="x", visible=False)
    axs[1].legend(loc="upper right")
    return fig


def plot_cleansing(cl):
    fig = plt.figure(figsize=(13.5, 8), layout="constrained")
    top, bottom = fig.subfigures(2, 1, height_ratios=[1, 1.35])
    ny, nx, _ = cl["shape"]
    snap = 10
    r_best = int(cl["ranks"][np.argmin(cl["errors"])])
    clean = cl["clean"][:, snap].reshape(ny, nx)
    rebuilt = cl["pod"].reconstruct(r_best)[:, snap].reshape(ny, nx)
    panels = [
        ("Clean snapshot", clean),
        (
            f"With noise, error {cl['noisy_error']:.2f}",
            cl["noisy"][:, snap].reshape(ny, nx),
        ),
        (f"{r_best} POD modes, error {cl['errors'][r_best]:.3f}", rebuilt),
    ]
    axs = top.subplots(1, 3, sharey=True)
    show_fields(top, axs, panels, np.abs(clean).max(), (0, 4, 0, 2), "vorticity")

    axs = bottom.subplots(1, 2)
    axs[0].semilogy(cl["ranks"], cl["errors"], "o-", ms=5, color=C.blue)
    axs[0].axhline(cl["noisy_error"], color=C.red, ls="--")
    axs[0].text(40, cl["noisy_error"] * 1.06, "noisy data", color=C.red, ha="right")
    axs[0].plot(r_best, cl["errors"][r_best], "o", ms=11, mfc="none", mec=C.ink, mew=2)
    axs[0].set(
        xlabel="number of POD modes kept",
        ylabel="relative error against clean data",
        title="Every mode beyond the fourth adds noise",
    )
    axs[0].set_yticks([0.1, 0.2, 0.5, 1.0], ["0.1", "0.2", "0.5", "1"])
    axs[0].set_ylim(0.1, 1.3)
    axs[0].minorticks_off()

    n_show = 40
    index = np.arange(1, n_show + 1)
    noisy = cl["pod"].singular_values[:n_show]
    axs[1].semilogy(index, noisy, "o", ms=5, color=C.orange, label="noisy data")
    clean_values = cl["clean_singular_values"][:n_show]
    axs[1].semilogy(
        index[: clean_values.size],
        clean_values,
        "s",
        ms=5,
        color=C.blue,
        label="clean data",
    )
    axs[1].axhline(cl["tau"], color=C.gray, ls=":")
    axs[1].text(40, cl["tau"] * 1.2, "threshold", color=C.gray, ha="right")
    axs[1].set(
        xlabel="mode number",
        ylabel="singular value",
        title="The noise hides everything after mode 4",
        ylim=(1e-2, 400),
    )
    axs[1].legend(loc="lower left")
    return fig


def parse_args(argv=None):
    parser = create_parser(__doc__)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    sr = super_resolution_case()
    for key in ("bicubic", "ridge", "lowpass"):
        print(f"{key:8s} relative L2 error: {relative_l2(sr[key], sr['truth']):.4f}")
    print(
        f"{'sample':8s} relative L2 error: {relative_l2(sr['sample'], sr['truth']):.4f}"
    )
    table = generalization_study(sr["weights"])
    print("mean errors: spline, trained at slope 3, trained at the test slope")
    names = [f"slope {slope:.2f}" for slope in TEST_SLOPES] + ["point samples"]
    for name, row in zip(names, table):
        print(f"  {name:13s}: " + "  ".join(f"{v:.3f}" for v in row))
    cl = cleansing_case()
    r_best = int(cl["ranks"][np.argmin(cl["errors"])])
    print(f"noisy snapshots relative L2 error: {cl['noisy_error']:.3f}")
    print(f"best POD rank {r_best}: error {cl['errors'][r_best]:.4f}")
    print(
        f"Gavish-Donoho rank {cl['rank_gd']}: error {cl['errors'][cl['rank_gd']]:.4f}"
    )
    use_note_style()
    figures = {
        "flow_superresolution.png": plot_super_resolution(sr),
        "superresolution_limits.png": plot_limits(sr, table),
        "flow_cleansing.png": plot_cleansing(cl),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
