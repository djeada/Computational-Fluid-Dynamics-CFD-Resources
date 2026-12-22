"""What open boundaries do to waves and to fluid that want to leave the domain.

Sends a sound pulse along a duct into an outlet with fixed pressure, with a
non-reflecting characteristic condition, and with the relaxed condition that lies
between them, and compares the reflected amplitude with the exact reflection
coefficient. A second problem, steady advection-diffusion, shows the boundary layer
and the wiggles created by prescribing a value where the flow leaves the domain.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import solve_banded

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

DENSITY = 1.2  # [kg/m^3]
SOUND_SPEED = 340.0  # [m/s]
LENGTH = 1.0  # duct length [m]
N_NODES = 400
AMPLITUDE = 100.0  # pressure of the pulse [Pa]
PULSE_CENTRE, PULSE_WIDTH = 0.6, 0.06  # [m], width is the standard deviation
OUTLETS = ("fixed pressure", "relaxed", "non-reflecting")
RELAXATION = 2000.0  # K of the relaxed outlet [1/s]

SPEED = 1.0  # advection-diffusion problem [m/s]
PECLET = 50.0  # U L / Gamma


def reflection_coefficient(omega, rate):
    """Amplitude ratio (reflected / incident) of the relaxed outlet.

    The incoming wave obeys dw/dt = -K p'. With p' = (w_out + w)/2 this gives
    w / w_out = -(K/2) / (i omega + K/2): -1 for K -> infinity and 0 for K = 0.
    """
    return -0.5 * rate / (1j * omega + 0.5 * rate)


def march_duct(outlet, times, n=N_NODES, rate=RELAXATION):
    """Pressure disturbance in the duct at the requested times.

    The two characteristic variables w+- = p' +- rho c u' move by exactly one node
    per step, so everything that differs between the cases comes from the outlet.
    The inlet never reflects. Returns x, the pressures and the number of steps.
    """
    if outlet not in OUTLETS:
        raise ValueError(f"unknown outlet: {outlet}")
    x = np.linspace(0, LENGTH, n + 1)
    dt = LENGTH / n / SOUND_SPEED
    right = 2 * AMPLITUDE * np.exp(-((x - PULSE_CENTRE) ** 2) / (2 * PULSE_WIDTH**2))
    left = np.zeros_like(x)
    result, step = [], 0
    for target in times:
        while step < round(target / dt):
            old_out, old_in = right[-1], left[-1]
            right = np.concatenate(([0.0], right[:-1]))
            left = np.concatenate((left[1:], [0.0]))
            if outlet == "fixed pressure":
                left[-1] = -right[-1]
            elif outlet == "relaxed":  # trapezoidal rule for dw/dt = -K (w_out + w)/2
                q = 0.25 * rate * dt
                left[-1] = ((1 - q) * old_in - q * (old_out + right[-1])) / (1 + q)
            step += 1
        result.append(0.5 * (right + left))
    return x, np.array(result), step


def advect_diffuse(n, outlet, peclet=PECLET):
    """Steady U phi' = Gamma phi'' on (0, 1), phi(0) = 1, central finite volumes.

    ``outlet`` is "fixed value" (phi = 0) or "zero gradient". Returns cell centres
    and cell values.
    """
    if outlet not in ("fixed value", "zero gradient"):
        raise ValueError(f"unknown outlet: {outlet}")
    dx = 1.0 / n
    d, f = SPEED / peclet / dx, SPEED
    west, east = d + f / 2, d - f / 2
    diag = np.full(n, 2 * d)
    rhs = np.zeros(n)
    diag[0] = 3 * d + f / 2
    rhs[0] = (2 * d + f) * 1.0
    if outlet == "fixed value":
        diag[-1] = 3 * d - f / 2
    else:
        diag[-1] = d + f / 2
    ab = np.zeros((3, n))
    ab[0, 1:], ab[1], ab[2, :-1] = -east, diag, -west
    return (np.arange(n) + 0.5) * dx, solve_banded((1, 1), ab, rhs)


def exact_fixed_value(x, peclet=PECLET):
    """Solution with phi(0) = 1 and phi(1) = 0."""
    x = np.asarray(x)
    return 1 - (np.exp(peclet * (x - 1)) - np.exp(-peclet)) / (1 - np.exp(-peclet))


def plot_pulse():
    """Before and after the pulse has met the outlet."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.5, 4.7), sharey=True)
    before, after = 0.0, 0.8 / SOUND_SPEED
    colors = (C.red, C.orange, C.blue)
    for outlet, color in zip(OUTLETS, colors):
        x, p, _ = march_duct(outlet, (before, after))
        right.plot(x, p[1], color=color, label=outlet)
    x, p, _ = march_duct("non-reflecting", (0.0, 0.25 / SOUND_SPEED))
    left.plot(x, p[0], color=C.gray, label="t = 0")
    left.plot(x, p[1], color=C.blue, label=f"t = {0.25 / SOUND_SPEED * 1e3:.2f} ms")
    left.annotate("", (0.8, 108), (0.62, 108), arrowprops={"arrowstyle": "->"})
    left.set(
        xlabel="x [m]",
        ylabel="pressure disturbance [Pa]",
        title="A pulse on its way out",
        ylim=(-115, 135),
    )
    left.legend(fontsize=10, loc="lower left")
    right.annotate("", (0.42, -108), (0.6, -108), arrowprops={"arrowstyle": "->"})
    right.set(xlabel="x [m]", title=f"What comes back, t = {after * 1e3:.2f} ms")
    right.legend(fontsize=10, loc="upper left")
    fig.tight_layout()
    return fig


def plot_reflection():
    """The compromise: hold the mean pressure, let the sound out."""
    fig, ax = plt.subplots(figsize=(8.5, 4.6))
    frequency = np.logspace(0, 4, 300)
    for rate, color in ((200.0, C.blue), (RELAXATION, C.orange), (20000.0, C.red)):
        size = np.abs(reflection_coefficient(2 * np.pi * frequency, rate))
        ax.semilogx(frequency, size, color=color, label=f"K = {rate:,.0f} 1/s")
    ax.set(
        xlabel="frequency [Hz]",
        ylabel="reflected / incident amplitude",
        title="Slow changes are held, fast ones pass",
        ylim=(0, 1.08),
    )
    ax.legend(loc="lower left")
    return fig


def plot_outflow():
    """A value forced on the fluid at the exit."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.5, 4.7), sharey=True)
    fine = np.linspace(0, 1, 1001)
    for ax, n in ((left, 10), (right, 100)):
        ax.plot(
            fine, exact_fixed_value(fine), color=C.gray, lw=1.2, label="exact, φ = 0"
        )
        for outlet, color, marker in (
            ("fixed value", C.red, "o"),
            ("zero gradient", C.blue, "s"),
        ):
            x, phi = advect_diffuse(n, outlet)
            ms = 5 if n < 50 else 2.5
            ax.plot(x, phi, marker + "-", color=color, ms=ms, lw=1.4, label=outlet)
        ax.set(xlabel="x / L", title=f"{n} cells, cell Péclet number {PECLET / n:g}")
    left.set(ylabel=r"$\varphi$", ylim=(-0.1, 2.9))
    left.legend(fontsize=10, loc="upper left")
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    for outlet in OUTLETS:
        _, p, _ = march_duct(outlet, (0.8 / SOUND_SPEED,))
        print(f"{outlet:15s} reflected peak {p[0][np.argmax(np.abs(p[0]))]:8.2f} Pa")
    for f in (10, 100, 1000):
        size = abs(reflection_coefficient(2 * np.pi * f, RELAXATION))
        print(f"  K = {RELAXATION:g} 1/s, {f:4d} Hz: |R| = {size:.3f}")
    for n in (10, 100):
        for outlet in ("fixed value", "zero gradient"):
            x, phi = advect_diffuse(n, outlet)
            print(
                f"  {n:3d} cells, {outlet:13s}: max {phi.max():.4f}, last {phi[-1]:.4f}"
            )
    figures = {
        "outlet_pulse_reflection.png": plot_pulse(),
        "relaxed_outlet_reflection.png": plot_reflection(),
        "outflow_value_or_gradient.png": plot_outflow(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
