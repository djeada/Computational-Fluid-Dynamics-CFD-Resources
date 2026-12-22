"""POD, DMD and a mean-field model of a computed cylinder wake at Re = 100.

Solves the two-dimensional Navier-Stokes equations around a circular cylinder
in vorticity-streamfunction form on a polar grid. The flow is first brought to
the steady symmetric solution, which is unstable at Re = 100, then disturbed
slightly, and followed until it sheds vortices periodically. Snapshots of the
velocity are decomposed with POD (area-weighted, method of snapshots) and DMD,
and the growth from the steady flow to the limit cycle is compared with the
three-mode mean-field model of Noack et al. (2003).
"""

import sys
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _numerics import PODResult, compute_pod  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

# Lengths are in cylinder diameters D, velocities in the free-stream speed U.
REYNOLDS = 100.0  # U D / nu
N_R, N_THETA = 101, 96  # radial points (uniform in ln r) and angles
R_OUTER = 40.0  # outer boundary [D]
DT = 0.01  # time step [D/U]
R_SPONGE = 15.0  # viscosity grows like 1 + (r / R_SPONGE)^6 to absorb the wake
T_STEADY = 100.0  # time allowed to reach the steady symmetric flow [D/U]
T_UNSTEADY = 170.0  # time followed after the disturbance [D/U]
DISTURBANCE = 1e-5  # vorticity amplitude of the disturbance [U/D]
SAVE_EVERY = 25  # steps between snapshots (0.25 D/U)

R_WINDOW = 12.0  # POD and DMD use the region r < R_WINDOW [D]
N_CYCLE = 98  # snapshots on the limit cycle: 24.5 D/U, four shedding periods
LINEAR_WINDOW = (40.0, 65.0)  # exponential growth after the disturbance [D/U]
N_SHOWN = 10


def _real_matmul(matrices, vectors):
    """Apply one real matrix per Fourier mode to complex vectors."""
    out = np.matmul(matrices, np.stack([vectors.real, vectors.imag], axis=-1))
    return out[..., 0] + 1j * out[..., 1]


class WakeSolver:
    """Vorticity-streamfunction solver with Fourier modes in the angle.

    With xi = ln(r / 0.5) the equations are

        r^2 dw/dt = psi_xi w_theta - psi_theta w_xi + nu (w_xixi + w_thetatheta)
        psi_xixi + psi_thetatheta = -r^2 w.

    Diffusion is implicit and convection explicit (second-order backward
    differences). The wall vorticity is chosen, mode by mode, so that the new
    streamfunction satisfies the no-slip condition psi_xi = 0 exactly.
    """

    def __init__(self, reynolds=REYNOLDS, n_r=N_R, n_theta=N_THETA, dt=DT):
        self.nu, self.dt, self.n_theta = 1.0 / reynolds, dt, n_theta
        xi = np.linspace(0.0, np.log(2.0 * R_OUTER), n_r)
        self.h = h = xi[1]
        self.r = 0.5 * np.exp(xi)
        self.theta = 2.0 * np.pi * np.arange(n_theta) / n_theta
        self.k = np.arange(n_theta // 3 + 1)  # the 2/3 rule removes aliasing
        self.time = 0.0

        r2 = self.r**2
        nu = self.nu * (1.0 + (self.r / R_SPONGE) ** 6)
        identity = np.eye(n_r)
        second = (np.eye(n_r, k=1) - 2.0 * identity + np.eye(n_r, k=-1)) / h**2
        interior = identity.copy()
        interior[[0, -1]] = 0.0
        outflow = np.zeros(n_r)
        outflow[-3:] = 0.5, -2.0, 1.5  # one-sided d/dxi = 0
        wall_slope = np.zeros(n_r)
        wall_slope[:3] = -1.5, 2.0, -0.5

        # Uniform stream psi = (r - 1 / 4r) sin(theta) at the outer boundary.
        psi_outer = np.zeros(self.k.size, dtype=complex)
        psi_outer[1] = -0.5j * n_theta * (self.r[-1] - 0.25 / self.r[-1])
        n_k = self.k.size
        self.advance = np.empty((n_k, n_r, n_r))
        self.poisson = np.empty((n_k, n_r, n_r))
        self.advance_outer = np.empty((n_k, n_r), dtype=complex)
        self.poisson_outer = np.empty((n_k, n_r), dtype=complex)
        for k in self.k:
            laplace = second - k**2 * identity
            helmholtz = 1.5 * identity - dt * (nu / r2)[:, None] * laplace
            helmholtz[0] = identity[0]
            helmholtz[-1] = outflow
            inverse = np.linalg.inv(helmholtz)
            laplace[0] = identity[0]
            laplace[-1] = outflow if k == 0 else identity[-1]
            green = np.linalg.inv(laplace)
            self.poisson[k] = -green @ (r2[:, None] * interior)
            self.poisson_outer[k] = green[:, -1] * psi_outer[k]
            # Vorticity for a given right-hand side, plus the wall response
            # that cancels the slip velocity it would produce.
            free, response = inverse @ interior, inverse[:, 0]
            slip = wall_slope @ self.poisson[k]
            strength = slip @ response
            self.advance[k] = free - np.outer(response, slip @ free) / strength
            self.advance_outer[k] = (
                -response * (wall_slope @ self.poisson_outer[k]) / strength
            )
        self.w = np.zeros((n_k, n_r), dtype=complex)
        self.w_old = self.w
        self.psi = self.poisson_outer.copy()
        self.convection_old = None

    def d_xi(self, f):
        """Central difference in xi, one-sided at both ends."""
        out = np.empty_like(f)
        out[:, 1:-1] = f[:, 2:] - f[:, :-2]
        out[:, 0] = -3.0 * f[:, 0] + 4.0 * f[:, 1] - f[:, 2]
        out[:, -1] = 3.0 * f[:, -1] - 4.0 * f[:, -2] + f[:, -3]
        return out / (2.0 * self.h)

    def convection(self):
        ik = 1j * self.k[:, None]
        psi_xi, psi_th, w_xi, w_th = np.fft.irfft(
            np.stack(
                [self.d_xi(self.psi), ik * self.psi, self.d_xi(self.w), ik * self.w]
            ),
            n=self.n_theta,
            axis=1,
        )
        product = (psi_xi * w_th - psi_th * w_xi) / self.r**2
        return np.fft.rfft(product, axis=0)[: self.k.size]

    def step(self, symmetric=False):
        """Advance one time step; ``symmetric`` keeps the flow mirror-symmetric."""
        new = self.convection()
        old = new if self.convection_old is None else self.convection_old
        rhs = 2.0 * self.w - 0.5 * self.w_old + self.dt * (2.0 * new - old)
        w = _real_matmul(self.advance, rhs) + self.advance_outer
        if symmetric:  # vorticity odd in theta: purely imaginary coefficients
            w = 1j * w.imag
        self.w_old, self.w, self.convection_old = self.w, w, new
        self.psi = _real_matmul(self.poisson, w) + self.poisson_outer
        self.time += self.dt

    def forces(self):
        """Drag and lift coefficients from wall pressure and wall friction."""
        wall = np.fft.irfft(self.w[:, 0], n=self.n_theta)
        slope = np.fft.irfft(self.d_xi(self.w)[:, 0], n=self.n_theta)
        sin, cos = np.sin(self.theta), np.cos(self.theta)
        # At the wall dp/dtheta = nu dw/dxi; p is eliminated by parts.
        d_theta = 2.0 * np.pi / self.n_theta
        drag = self.nu * np.sum((slope - wall) * sin) * d_theta
        lift = -self.nu * np.sum((slope - wall) * cos) * d_theta
        return drag, lift


@dataclass(frozen=True)
class WakeData:
    """Velocity and vorticity on the points r < R_WINDOW; time in columns."""

    x: np.ndarray  # (n_theta, n_r) coordinates [D]
    y: np.ndarray
    weights: np.ndarray  # cell areas of the flattened grid [D^2]
    times: np.ndarray  # since the disturbance [D/U]
    velocity: np.ndarray  # (2 N, M): all u, then all v
    vorticity: np.ndarray  # (N, M)
    steady: np.ndarray  # (2 N,) velocity of the steady flow
    drag: np.ndarray
    lift: np.ndarray

    @property
    def double_weights(self):
        """Weights of the stacked (u, v) vector."""
        return np.tile(self.weights, 2)


@lru_cache(maxsize=1)
def simulate():
    """Steady flow, disturbance and transient; takes about fifteen seconds."""
    solver = WakeSolver()
    keep = solver.r < R_WINDOW
    r, theta = solver.r[keep], solver.theta
    cos, sin = np.cos(theta)[:, None], np.sin(theta)[:, None]

    def fields():
        u_r = np.fft.irfft(1j * solver.k[:, None] * solver.psi, solver.n_theta, axis=0)
        u_t = -np.fft.irfft(solver.d_xi(solver.psi), solver.n_theta, axis=0)
        u_r, u_t = u_r[:, keep] / r, u_t[:, keep] / r
        velocity = np.concatenate([(u_r * cos - u_t * sin), (u_r * sin + u_t * cos)])
        w = np.fft.irfft(solver.w, solver.n_theta, axis=0)[:, keep]
        return velocity.ravel(), w.ravel()

    for _ in range(round(T_STEADY / DT)):
        solver.step(symmetric=True)
    steady = fields()[0]
    bump = np.exp(-(((solver.r - 1.2) / 0.4) ** 2))
    solver.w[1] += DISTURBANCE * solver.n_theta * bump
    velocity, vorticity, forces, times = [], [], [], []
    for n in range(1, round(T_UNSTEADY / DT) + 1):
        solver.step()
        if n % SAVE_EVERY == 0:
            v, w = fields()
            velocity.append(v)
            vorticity.append(w)
            forces.append(solver.forces())
            times.append(n * DT)
    radial = np.full(r.size, solver.h)
    radial[0] *= 0.5  # trapezoidal rule at the wall
    areas = np.broadcast_to(r**2 * radial * theta[1], (theta.size, r.size))
    drag, lift = np.array(forces).T
    return WakeData(
        x=r * cos,
        y=r * sin,
        weights=areas.ravel(),
        times=np.array(times),
        velocity=np.array(velocity).T,
        vorticity=np.array(vorticity).T,
        steady=steady,
        drag=drag,
        lift=lift,
    )


def shedding_frequency(times, signal):
    """Mean frequency between upward zero crossings, linearly interpolated."""
    up = np.flatnonzero((signal[:-1] < 0) & (signal[1:] >= 0))
    fraction = -signal[up] / (signal[up + 1] - signal[up])
    crossings = times[up] + fraction * (times[up + 1] - times[up])
    return 1.0 / np.diff(crossings).mean()


def weighted_pod(snapshots, weights, method="snapshot"):
    """POD in the inner product sum_k w_k f_k g_k; modes satisfy Phi^T W Phi = I."""
    root = np.sqrt(weights)[:, None]
    scaled = compute_pod(root * snapshots, method)
    return PODResult(
        scaled.mean / root,
        scaled.modes / root,
        scaled.singular_values,
        scaled.coefficients,
        scaled.n_snapshots,
    )


def dmd_eigenvalues(snapshots, weights, rank):
    """Eigenvalues lambda of the rank-r DMD operator of raw snapshots."""
    scaled = np.sqrt(weights)[:, None] * snapshots
    u, s, vh = np.linalg.svd(scaled[:, :-1], full_matrices=False)
    u, s, vh = u[:, :rank], s[:rank], vh[:rank]
    return np.linalg.eigvals(u.T @ scaled[:, 1:] @ vh.T / s)


@dataclass(frozen=True)
class MeanField:
    """Coordinates of the transient and the constants of the mean-field model."""

    a: np.ndarray  # (3, M): two shedding modes and the shift mode
    sigma: float  # growth rate of the instability [U/D]
    omega: float  # its angular frequency [U/D]
    beta: float  # da/dt = (sigma - beta a_shift) a
    gamma: float  # dphase/dt = omega + gamma a_shift
    kappa: float  # d a_shift/dt = -sigma_shift a_shift + kappa A^2
    sigma_shift: float


def mean_field(data, pod):
    """Project the transient on two POD modes and the shift mode; fit the model.

    The growth rate and frequency come from the linear stage, beta, gamma and
    the ratio kappa / sigma_shift from the limit cycle. sigma_shift, the rate at
    which the mean flow follows the amplitude, is the least-squares fit of
    d a_shift/dt = sigma_shift (ratio A^2 - a_shift) over the transient.
    """
    w = data.double_weights
    shift = pod.mean[:, 0] - data.steady
    pair = pod.modes[:, :2]
    shift = shift - pair @ (pair.T @ (w * shift))
    shift /= np.sqrt(np.sum(w * shift**2))
    basis = np.column_stack([pair, shift])
    a = basis.T @ (w[:, None] * (data.velocity - data.steady[:, None]))

    linear = (data.times >= LINEAR_WINDOW[0]) & (data.times <= LINEAR_WINDOW[1])
    growth = data.velocity[:, linear] - data.steady[:, None]
    dt = data.times[1] - data.times[0]
    leading = np.log(dmd_eigenvalues(growth, w, 2)[0]) / dt
    sigma, omega = leading.real, abs(leading.imag)

    cycle = slice(-N_CYCLE, None)
    amplitude = np.hypot(a[0], a[1])
    a_shift = a[2, cycle].mean()
    phase = np.unwrap(np.arctan2(a[1], a[0]))
    omega_cycle = abs(np.polyfit(data.times[cycle], phase[cycle], 1)[0])
    ratio = a_shift / np.mean(amplitude[cycle] ** 2)
    lag = ratio * amplitude**2 - a[2]
    sigma_shift = np.sum(lag * np.gradient(a[2], data.times)) / np.sum(lag**2)
    return MeanField(
        a,
        sigma,
        omega,
        beta=sigma / a_shift,
        gamma=(omega_cycle - omega) / a_shift,
        kappa=sigma_shift * ratio,
        sigma_shift=sigma_shift,
    )


def integrate_mean_field(model, a0, duration, dt=0.01):
    """Integrate the three-mode model with the classical Runge-Kutta method."""

    def rate(a):
        growth = model.sigma - model.beta * a[2]
        turn = model.omega + model.gamma * a[2]
        return np.array(
            [
                growth * a[0] - turn * a[1],
                growth * a[1] + turn * a[0],
                -model.sigma_shift * a[2] + model.kappa * (a[0] ** 2 + a[1] ** 2),
            ]
        )

    states = [np.asarray(a0, dtype=float)]
    for _ in range(round(duration / dt)):
        a = states[-1]
        k1 = rate(a)
        k2 = rate(a + 0.5 * dt * k1)
        k3 = rate(a + 0.5 * dt * k2)
        k4 = rate(a + dt * k3)
        states.append(a + dt / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4))
    return dt * np.arange(len(states)), np.array(states).T


def _draw_field(ax, data, values, limit, title):
    """Signed field on the polar grid, closed in the angle, near the wake."""
    shape = data.x.shape

    def closed(f):
        f = np.asarray(f).reshape(shape)
        return np.vstack([f, f[:1]])

    ax.pcolormesh(
        closed(data.x),
        closed(data.y),
        closed(values),
        vmin=-limit,
        vmax=limit,
        cmap="RdBu_r",
        shading="gouraud",
        rasterized=True,
    )
    ax.add_patch(plt.Circle((0, 0), 0.5, color=C.gray, zorder=3))
    ax.set(xlim=(-1, 10), ylim=(-2.6, 2.6), aspect="equal", title=title)
    ax.set_xlabel(r"$x/D$")
    ax.set_ylabel(r"$y/D$")
    ax.grid(False)


def vorticity_modes(data, pod, n_modes):
    """Vorticity of the velocity modes: the same combination of snapshots."""
    cycle = data.vorticity[:, -N_CYCLE:]
    fluctuation = cycle - cycle.mean(axis=1, keepdims=True)
    c = pod.coefficients[:n_modes]
    return fluctuation @ c.T / np.sum(c**2, axis=1)


def plot_modes(data, pod):
    fig, axes = plt.subplots(2, 2, figsize=(12, 7), layout="constrained")
    cycle = data.vorticity[:, -N_CYCLE:]
    _draw_field(axes[0, 0], data, cycle[:, 0], 2.0, "One snapshot: vorticity")
    _draw_field(axes[0, 1], data, cycle.mean(axis=1), 2.0, "The mean: no vortices")
    modes = vorticity_modes(data, pod, 3)
    share = 100 * pod.energy_fractions
    for ax, k, text in ((axes[1, 0], 0, ""), (axes[1, 1], 1, ", a quarter wave on")):
        limit = np.percentile(np.abs(modes[:, k]), 99)
        _draw_field(
            ax, data, modes[:, k], limit, f"Mode {k + 1}: {share[k]:.0f}%{text}"
        )
    return fig


def plot_energy(data, pod):
    fig, (left, right) = plt.subplots(1, 2, figsize=(12, 4.8), layout="constrained")
    n = np.arange(1, N_SHOWN + 1)
    left.bar(n, 100 * pod.energy_fractions[:N_SHOWN], color=C.blue, width=0.65)
    left.set(
        yscale="log",
        xticks=n,
        xlabel="mode",
        ylabel="share of the energy [%]",
        title="Modes come in pairs",
    )
    a = pod.coefficients / np.sqrt(pod.eigenvalues[0])
    right.plot(a[0], a[1], color=C.blue, label=r"$a_2$ against $a_1$: circle")
    right.plot(a[0], 3 * a[2], color=C.orange, label=r"$3a_3$ against $a_1$: two loops")
    right.set(
        aspect="equal",
        xlabel=r"$a_1 / \sqrt{\lambda_1}$",
        ylabel=r"$a_i / \sqrt{\lambda_1}$",
        title="The flow runs around a closed loop",
        ylim=(-1.8, 2.7),
    )
    right.legend(loc="upper center", ncols=1)
    return fig


def plot_correlation(data, pod):
    """Snapshot correlation matrix and its two leading eigenvectors."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(12, 4.8), layout="constrained")
    c = pod.coefficients
    correlation = c.T @ c / (pod.n_snapshots - 1)
    limit = np.abs(correlation).max()
    t = data.times[-N_CYCLE:] - data.times[-N_CYCLE]
    mesh = left.pcolormesh(t, t, correlation, cmap="RdBu_r", vmin=-limit, vmax=limit)
    fig.colorbar(mesh, ax=left, label=r"$K_{jl}$  [$U^2D^2$]")
    left.set(
        aspect="equal",
        xlabel=r"time of snapshot $l$  [$D/U$]",
        ylabel=r"time of snapshot $j$  [$D/U$]",
        title="Who resembles whom",
    )
    left.grid(False)
    for k, color in enumerate((C.blue, C.orange)):
        v = c[k] / pod.singular_values[k]
        right.plot(t, v, color=color, label=rf"$v_{k + 1}$")
    right.set(
        xlabel=r"time  [$D/U$]",
        ylabel="eigenvector component",
        ylim=(-0.17, 0.2),
        title="Its eigenvectors are the time signals",
    )
    right.legend(ncols=2, loc="upper right")
    return fig


def cycle_dmd(data, rank=7):
    """DMD of the raw limit-cycle snapshots: (frequency, growth rate) pairs."""
    dt = data.times[1] - data.times[0]
    values = dmd_eigenvalues(
        data.velocity[:, -N_CYCLE:], data.double_weights, rank
    ).astype(complex)
    omega = np.log(values) / dt
    order = np.argsort(np.abs(omega.imag))
    return values[order], omega[order].imag / (2 * np.pi), omega[order].real


def plot_dmd(data, model):
    fig, (left, right) = plt.subplots(1, 2, figsize=(12, 5), layout="constrained")
    values, frequency, _ = cycle_dmd(data)
    angle = np.linspace(-0.45 * np.pi, 0.45 * np.pi, 200)
    left.plot(np.cos(angle), np.sin(angle), color=C.light, zorder=1)
    left.plot(values.real, values.imag, "o", color=C.blue, ms=9)
    base = np.abs(frequency[1])
    for value, f in zip(values, frequency):
        if f < -1e-6:
            continue
        k = round(f / base)
        text = "mean flow, $f = 0$" if k == 0 else rf"$f = {f:.3f}\,U/D$"
        left.annotate(
            text,
            (value.real, value.imag),
            (-12, 0),
            textcoords="offset points",
            ha="right",
            va="center",
        )
    left.set(
        aspect="equal",
        xlim=(0.2, 1.1),
        ylim=(-0.8, 0.8),
        xlabel=r"$\mathrm{Re}\,\lambda$",
        ylabel=r"$\mathrm{Im}\,\lambda$",
        title="On the cycle: shedding and its harmonics",
    )
    amplitude = np.hypot(model.a[0], model.a[1])
    start = int(np.searchsorted(data.times, LINEAR_WINDOW[0]))
    forecast = amplitude[start] * np.exp(model.sigma * (data.times - data.times[start]))
    right.axvspan(*LINEAR_WINDOW, color=C.light, alpha=0.6, lw=0)
    right.semilogy(data.times, amplitude, color=C.blue, label="simulation")
    right.semilogy(
        data.times[start:], forecast[start:], "--", color=C.red, label="DMD forecast"
    )
    right.set(
        ylim=(1e-4, 1e3),
        xlabel=r"time after the disturbance  [$D/U$]",
        ylabel=r"amplitude of the shedding pair  [$UD$]",
        title="A linear model cannot saturate",
    )
    right.text(np.mean(LINEAR_WINDOW), 3e2, "fitted\nhere", ha="center", va="center")
    right.legend(loc="lower right")
    return fig


def plot_transient(data, model):
    fig, (left, right) = plt.subplots(1, 2, figsize=(12, 4.8), layout="constrained")
    amplitude = np.hypot(model.a[0], model.a[1])
    start = int(np.searchsorted(data.times, LINEAR_WINDOW[0]))
    t0 = data.times[start]
    t, a = integrate_mean_field(model, model.a[:, start], data.times[-1] - t0)
    left.plot(data.times, amplitude, color=C.blue, label="simulation")
    left.plot(t + t0, np.hypot(a[0], a[1]), "--", color=C.orange, label="three modes")
    two = amplitude[start] * np.exp(model.sigma * t)
    left.plot(t + t0, two, ":", color=C.red, label="without the shift mode")
    top = 1.35 * amplitude.max()
    left.set(
        ylim=(0, top),
        xlabel=r"time after the disturbance  [$D/U$]",
        ylabel=r"shedding amplitude $A$  [$UD$]",
        title="The shift mode stops the growth",
    )
    left.legend(loc="lower right")
    right.plot(amplitude, model.a[2], color=C.blue, label="simulation")
    grid = np.linspace(0, amplitude.max(), 100)
    right.plot(
        grid,
        model.kappa / model.sigma_shift * grid**2,
        "--",
        color=C.orange,
        label=r"$a_\Delta = (\kappa/\sigma_\Delta)A^2$",
    )
    right.set(
        xlabel=r"shedding amplitude $A$  [$UD$]",
        ylabel=r"shift-mode amplitude $a_\Delta$  [$UD$]",
        title="The mean flow follows the amplitude",
    )
    right.legend(loc="upper left")
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    data = simulate()
    cycle = slice(-N_CYCLE, None)
    pod = weighted_pod(data.velocity[:, cycle], data.double_weights)
    plain = compute_pod(data.velocity[:, cycle], "snapshot")
    model = mean_field(data, pod)
    print(
        f"Limit cycle: St = {shedding_frequency(data.times[cycle], data.lift[cycle]):.4f},"
        f" mean drag {data.drag[cycle].mean():.3f},"
        f" lift amplitude {np.abs(data.lift[cycle]).max():.3f}"
    )
    for name, result in (("area-weighted", pod), ("unweighted", plain)):
        text = np.array2string(100 * result.energy_fractions[:8], precision=3)
        print(f"Energy of modes 1-8 [%], {name}: {text}")
    print("DMD on the cycle, frequency and growth rate:")
    for _, f, g in zip(*cycle_dmd(data)):
        print(f"  {f:+.4f}  {g:+.5f}")
    print(
        f"DMD of the growing disturbance: St = {model.omega / (2 * np.pi):.4f},"
        f" growth rate {model.sigma:.4f} U/D"
    )
    print(
        f"Mean-field model: beta = {model.beta:.4f}, gamma = {model.gamma:.4f},"
        f" kappa = {model.kappa:.4f}, sigma_shift = {model.sigma_shift:.4f}, shift amplitude"
        f" {model.a[2, cycle].mean():.3f}, A = {np.hypot(*model.a[:2, cycle]).mean():.3f}"
    )
    finish_figures(
        {
            "wake_pod_modes.png": plot_modes(data, pod),
            "wake_pod_energy.png": plot_energy(data, pod),
            "wake_snapshot_correlation.png": plot_correlation(data, pod),
            "wake_dmd.png": plot_dmd(data, model),
            "wake_mean_field.png": plot_transient(data, model),
        },
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
