"""Morison wave force on a vertical pile in a linear (Airy) wave.

Solves the dispersion relation omega^2 = g k tanh(k h) by Newton iteration,
evaluates the Airy particle velocity and acceleration over the depth of a
vertical pile, and integrates the drag and inertia terms of the Morison
equation from the seabed to the still-water level. The figure shows the
force amplitudes per unit length against depth, the time series of the drag,
inertia and total base shear over one wave period with the maximum marked,
and how the share of drag and inertia in the peak force depends on the
Keulegan-Carpenter number. Further figures show the motion of the water under
the wave with the dispersion relation, and a map of the force regimes with the
MacCamy-Fuchs correction of the inertia term for bodies wide enough to scatter
the wave.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.special import h1vp

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import BLUES, C, use_note_style  # noqa: E402

G = 9.81  # gravitational acceleration (m/s^2)
RHO_SEA = 1025.0  # seawater density (kg/m^3)

# Example: monopile in intermediate water depth.
PILE_DIAMETER = 2.0  # D (m)
WATER_DEPTH = 20.0  # h (m)
WAVE_HEIGHT = 6.0  # H, crest to trough (m)
WAVE_PERIOD = 10.0  # T (s)
DRAG_COEFF = 1.0  # C_d (-)
INERTIA_COEFF = 2.0  # C_m = 1 + C_a (-)

SLENDER_DIAMETER = 0.5  # brace compared with the pile (m)

N_DEPTH = 64  # Gauss-Legendre points over the depth
N_TIME = 721  # samples over one wave period


def wave_number(omega, depth, g=G, tol=1e-12, max_iter=50):
    """Solve omega^2 = g k tanh(k h) for k (rad/m) by Newton iteration.

    The starting value omega^2 / (g sqrt(tanh(omega^2 h / g))) is within a
    few per cent of the root at every depth, so a handful of steps suffices.
    """
    k0 = omega**2 / g
    k = k0 / np.sqrt(np.tanh(k0 * depth))
    for _ in range(max_iter):
        th = np.tanh(k * depth)
        f = g * k * th - omega**2
        df = g * th + g * k * depth * (1.0 - th**2)
        step = f / df
        k = k - step
        if np.all(np.abs(step) < tol * k):
            return k
    raise RuntimeError("dispersion relation did not converge")


def depth_decay(z, k, depth):
    """cosh k(z + h) / sinh kh, written so that it cannot overflow in deep water."""
    return (
        np.exp(k * z)
        * (1.0 + np.exp(-2.0 * k * (z + depth)))
        / (1.0 - np.exp(-2.0 * k * depth))
    )


def airy_kinematics(z, phase, height, period, depth, g=G):
    """Horizontal velocity and acceleration at x = 0 under an Airy wave.

    z is measured upward from the still-water level (-h <= z <= 0) and
    phase = omega t. The surface elevation is eta = (H/2) cos(phase), so the
    crest passes at phase 0 and the fluid acceleration peaks a quarter period
    earlier, at phase -pi/2. Returns (u, du/dt) broadcast over z and phase.
    """
    omega = 2.0 * np.pi / period
    k = wave_number(omega, depth, g)
    a = 0.5 * height
    shape = depth_decay(np.asarray(z, dtype=float), k, depth)
    u = a * omega * shape * np.cos(phase)
    dudt = -a * omega**2 * shape * np.sin(phase)
    return u, dudt


def morison_per_length(u, dudt, diameter, cd, cm, rho=RHO_SEA):
    """Drag and inertia force per unit length (N/m) of the Morison equation."""
    drag = 0.5 * rho * diameter * cd * np.abs(u) * u
    inertia = rho * cm * np.pi * diameter**2 / 4.0 * dudt
    return drag, inertia


def pile_force(
    phase,
    diameter=PILE_DIAMETER,
    depth=WATER_DEPTH,
    height=WAVE_HEIGHT,
    period=WAVE_PERIOD,
    cd=DRAG_COEFF,
    cm=INERTIA_COEFF,
    rho=RHO_SEA,
    n_depth=N_DEPTH,
    stretch=False,
):
    """Drag, inertia and total base shear (N) and overturning moment (N m).

    Integrates the Morison force per unit length from z = -h to z = 0 (linear
    theory) with Gauss-Legendre quadrature. With ``stretch`` it integrates to
    the instantaneous surface instead, using Wheeler stretching: the profile
    between the bed and still water is spread over the actual water column.
    The moment is taken about the seabed.
    """
    xg, wg = np.polynomial.legendre.leggauss(n_depth)
    k = wave_number(2.0 * np.pi / period, depth)
    reach = min(depth, 40.0 / k)  # below this the water does not move
    z = -reach * 0.5 * (1.0 - xg)  # map [-1, 1] to the moving layer
    w = 0.5 * reach * wg
    phase = np.atleast_1d(phase)
    column = np.ones_like(phase, dtype=float)
    if stretch:
        column += 0.5 * height * np.cos(phase) / depth
    u, dudt = airy_kinematics(z[:, None], phase[None, :], height, period, depth)
    fd, fi = morison_per_length(u, dudt, diameter, cd, cm, rho)
    drag = (w @ fd) * column
    inertia = (w @ fi) * column
    moment = ((w * (z + depth)) @ (fd + fi)) * column**2
    return drag, inertia, drag + inertia, moment


def force_amplitudes(
    diameter=PILE_DIAMETER,
    depth=WATER_DEPTH,
    height=WAVE_HEIGHT,
    period=WAVE_PERIOD,
    cd=DRAG_COEFF,
    cm=INERTIA_COEFF,
    rho=RHO_SEA,
):
    """Closed-form amplitudes (F_D, F_I) of the depth-integrated force (N).

    With a = H/2 and kh from the dispersion relation,
    F_I = rho C_m (pi D^2 / 4) a omega^2 / k and
    F_D = (1/2) rho D C_d (a omega)^2 [sinh(2kh)/(4k) + h/2] / sinh^2(kh).
    """
    omega = 2.0 * np.pi / period
    k = wave_number(omega, depth)
    a = 0.5 * height
    f_i = rho * cm * np.pi * diameter**2 / 4.0 * a * omega**2 / k
    # The same fraction multiplied through by 4 exp(-2kh), which cannot overflow.
    e = np.exp(-2.0 * k * depth)
    profile = ((1.0 - e**2) / (2.0 * k) + 2.0 * depth * e) / (1.0 - e) ** 2
    f_d = 0.5 * rho * diameter * cd * (a * omega) ** 2 * profile
    return f_d, f_i


def peak_force(f_d, f_i):
    """Maximum over phase of F_D |cos(phi)| cos(phi) - F_I sin(phi).

    The peak is F_I when F_D <= F_I / 2, and F_D + F_I^2 / (4 F_D) otherwise.
    """
    f_d = np.asarray(f_d, dtype=float)
    f_i = np.asarray(f_i, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        mixed = f_d + f_i**2 / (4.0 * f_d)
    return np.where(f_d <= f_i / 2.0, f_i, mixed)


def drag_to_inertia_ratio(kc, cd=DRAG_COEFF, cm=INERTIA_COEFF):
    """Ratio of drag to inertia amplitude per unit length, C_d KC / (pi^2 C_m)."""
    return cd * np.asarray(kc) / (np.pi**2 * cm)


def maccamy_fuchs_cm(ka):
    """Effective inertia coefficient of a vertical cylinder that scatters the wave.

    4 / (pi (ka)^2 |H1'(ka)|), with k the wave number and a the radius; it
    tends to the slender-body value 2 as ka goes to zero.
    """
    ka = np.asarray(ka, dtype=float)
    return 4.0 / (np.pi * ka**2 * np.abs(h1vp(1, ka)))


def make_kinematics_figure():
    """Water velocity and particle orbits under the wave, and wavelength by depth."""
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.9), width_ratios=(1.25, 1))
    ax = axes[0]
    omega = 2.0 * np.pi / WAVE_PERIOD
    k = wave_number(omega, WATER_DEPTH)
    a = 0.5 * WAVE_HEIGHT
    length = 2.0 * np.pi / k
    x = np.linspace(-length / 2, length / 2, 300)
    eta = a * np.cos(k * x)
    ax.fill_between(x, -WATER_DEPTH, eta, color="#e3f0fd")
    ax.plot(x, eta, color=C.blue)
    ax.axhline(0, color=C.gray, ls="--", lw=1)
    ax.axhline(-WATER_DEPTH, color=C.gray, lw=3)
    xs = np.linspace(-length / 2, length / 2, 13)
    zs = np.linspace(-18.5, -4.5, 4)
    xx, zz = np.meshgrid(xs, zs)
    cosh = depth_decay(zz, k, WATER_DEPTH)
    sinh = np.sinh(k * (zz + WATER_DEPTH)) / np.sinh(k * WATER_DEPTH)
    u, v = a * omega * cosh * np.cos(k * xx), a * omega * sinh * np.sin(k * xx)
    ax.quiver(xx, zz, u, v, np.hypot(u, v), cmap=BLUES, clim=(-1, 2.4), width=4e-3)
    angle = np.linspace(0, 2 * np.pi, 80)
    for level in zs:
        cx = a * depth_decay(level, k, WATER_DEPTH)
        cz = a * np.sinh(k * (level + WATER_DEPTH)) / np.sinh(k * WATER_DEPTH)
        ax.plot(cx * np.cos(angle), level + cz * np.sin(angle), color=C.orange, lw=1.5)
    ax.set(xlabel="distance from the crest [m]", ylabel="elevation [m]")
    ax.set(xlim=(-length / 2, length / 2), ylim=(-21, 6))
    ax.set_title("The motion under a 6 m wave fades with depth")

    ax = axes[1]
    period = np.linspace(2.0, 20.0, 200)
    deep = G * period**2 / (2.0 * np.pi)
    ax.plot(period, deep, color=C.gray, ls="--", lw=1.5, label="deep water")
    for depth, color in ((100.0, C.violet), (20.0, C.blue), (5.0, C.aqua)):
        waves = 2.0 * np.pi / wave_number(2.0 * np.pi / period, depth)
        ax.plot(period, waves, color=color, label=f"{depth:g} m deep")
    ax.plot(WAVE_PERIOD, length, "o", color=C.ink, zorder=5)
    ax.annotate(
        f"{length:.0f} m",
        (WAVE_PERIOD, length),
        (11.2, 78),
        arrowprops={"arrowstyle": "-", "color": C.gray},
    )
    ax.set(xlim=(2, 20), ylim=(0, 450), xlabel="period [s]", ylabel="wavelength [m]")
    ax.set_title("Shallow water shortens the wave")
    ax.legend(loc="upper left")
    fig.tight_layout()
    return fig


def make_regime_figure():
    """Which force dominates, by wave height and width, and the diffraction factor."""
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.2), width_ratios=(1.25, 1))
    ax = axes[0]
    ratio = np.geomspace(3e-3, 1.0, 300)  # D / L in deep water
    low, high = 0.05, 100.0
    # In deep water KC = pi H / D at the surface, and H / L < 1/7 without breaking.
    breaking = np.minimum(1.0 / 7.0 / ratio, high)
    first = np.pi * INERTIA_COEFF / (2.0 * DRAG_COEFF)
    slender = ratio <= 0.2
    ax.fill_between(
        ratio, low, np.minimum(breaking, first), where=slender, color="#cfe4fb", lw=0
    )
    ax.fill_between(
        ratio,
        first,
        breaking,
        where=slender & (breaking > first),
        color="#fde0cf",
        lw=0,
    )
    ax.fill_between(ratio, low, breaking, where=~slender, color="#ded7f8", lw=0)
    ax.loglog(ratio, breaking, color=C.gray)
    ax.text(0.09, 2.4, "waves break", color=C.gray, rotation=-39)
    ax.text(4e-3, 3.8, "drag adds\nto the peak", color="#b54510")
    ax.text(4e-3, 0.25, "inertia sets\nthe peak", color="#1757ac")
    ax.text(0.22, 0.062, "scattering", color=C.violet)
    cases = (  # name, D (m), H (m), T (s), label offset in points
        ("0.5 m brace", 0.5, 6.0, 10.0, (8, 2)),
        ("2 m pile", 2.0, 6.0, 10.0, (8, 2)),
        ("8 m monopile", 8.0, 6.0, 10.0, (-104, -5)),
        ("50 m caisson", 50.0, 6.0, 10.0, (-122, 4)),
    )
    for name, diameter, height, period, offset in cases:
        wave = G * period**2 / (2.0 * np.pi)
        point = (diameter / wave, height / diameter)
        ax.plot(*point, "o", color=C.ink)
        ax.annotate(name, point, offset, textcoords="offset points")
    ax.set(xlim=(3e-3, 1), ylim=(low, high))
    ax.set(xlabel="diameter / wavelength", ylabel="wave height / diameter")
    ax.set_title("Which law applies? (deep water)")

    ax = axes[1]
    ka = np.linspace(0.02, 2.5, 300)
    ax.plot(ka, maccamy_fuchs_cm(ka), color=C.blue, label="with scattering")
    ax.axhline(2.0, color=C.red, ls="--", label="slender body, $C_m = 2$")
    ax.axvline(0.2 * np.pi, color=C.gray, ls=":", lw=1.5)
    ax.text(0.2 * np.pi + 0.05, 0.12, "$D/L = 0.2$", color=C.gray)
    ax.set(xlim=(0, 2.5), ylim=(0, 2.6), xlabel="$\\pi D / L$")
    ax.set(ylabel="effective inertia coefficient")
    ax.set_title("Wide bodies feel less than Morison says")
    ax.legend(loc="upper right", bbox_to_anchor=(1.0, 0.75), fontsize=11)
    fig.tight_layout()
    return fig


def make_figure(depth_case, time_case, kc_case):
    """Force over the depth, base shear over a period, and shares against KC."""
    z, fd_amp, fi_amp = depth_case
    phase, drag, inertia, total, i_max = time_case
    kc, kc_example = kc_case
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.9))

    ax = axes[0]
    ax.plot(fi_amp / 1e3, z, color=C.blue, label="inertia")
    ax.plot(fd_amp / 1e3, z, color=C.orange, label="drag")
    ax.set(xlim=(0, 11), ylim=(-WATER_DEPTH, 0))
    ax.set(xlabel="amplitude per length [kN/m]", ylabel="elevation [m]")
    ax.set_title("Drag fades faster with depth")
    ax.legend(loc="center left")

    ax = axes[1]
    deg = np.degrees(phase)
    ax.plot(deg, inertia / 1e3, color=C.blue, lw=1.5, label="inertia")
    ax.plot(deg, drag / 1e3, color=C.orange, lw=1.5, label="drag")
    ax.plot(deg, total / 1e3, color=C.ink, label="total")
    ax.plot(deg[i_max], total[i_max] / 1e3, "o", color=C.red, ms=8)
    ax.text(
        deg[i_max], total[i_max] / 1e3 + 12, f"{total[i_max] / 1e3:.0f} kN", ha="center"
    )
    ax.set(xlim=(-180, 180), ylim=(-170, 190), xticks=np.arange(-180, 181, 90))
    ax.set(xlabel="phase, crest at 0 [degrees]", ylabel="force on the pile [kN]")
    ax.set_title("The peak comes before the crest")
    ax.legend(loc="upper right", fontsize=11)

    ax = axes[2]
    ratio = drag_to_inertia_ratio(kc)
    fmax = peak_force(ratio, 1.0)
    ax.semilogx(kc, 1.0 / fmax, color=C.blue, label="inertia")
    ax.semilogx(kc, ratio / fmax, color=C.orange, label="drag")
    kc_first = np.pi**2 * INERTIA_COEFF / (2 * DRAG_COEFF)
    ax.axvline(kc_first, color=C.gray, ls="--", lw=1.3)
    ax.text(kc_first * 0.92, 0.45, f"KC = {kc_first:.1f}", ha="right", color=C.gray)
    ax.axvline(kc_example, color=C.red, lw=1.3)
    ax.text(kc_example * 1.08, 0.04, "pile,\nsurface", color=C.red)
    ax.set(ylim=(0, 1.15), xlim=(kc[0], kc[-1]))
    ax.set(xlabel="Keulegan–Carpenter number", ylabel="amplitude / peak force")
    ax.set_title("Drag matters above KC = 10")
    ax.legend(loc="center left", bbox_to_anchor=(0, 0.72))
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)

    omega = 2.0 * np.pi / WAVE_PERIOD
    k = wave_number(omega, WATER_DEPTH)
    wavelength = 2.0 * np.pi / k
    u_max, _ = airy_kinematics(0.0, 0.0, WAVE_HEIGHT, WAVE_PERIOD, WATER_DEPTH)
    _, a_max = airy_kinematics(0.0, -np.pi / 2, WAVE_HEIGHT, WAVE_PERIOD, WATER_DEPTH)
    kc_example = u_max * WAVE_PERIOD / PILE_DIAMETER
    print(
        f"k = {k:.5f} rad/m, wavelength = {wavelength:.1f} m, kh = {k * WATER_DEPTH:.3f}, "
        f"D/L = {PILE_DIAMETER / wavelength:.4f}"
    )
    print(
        f"surface u_max = {u_max:.3f} m/s, du/dt max = {a_max:.3f} m/s^2, "
        f"KC = {kc_example:.2f}"
    )

    z = np.linspace(-WATER_DEPTH, 0.0, 200)
    u_amp, _ = airy_kinematics(z, 0.0, WAVE_HEIGHT, WAVE_PERIOD, WATER_DEPTH)
    _, a_amp = airy_kinematics(z, -np.pi / 2, WAVE_HEIGHT, WAVE_PERIOD, WATER_DEPTH)
    fd_amp, fi_amp = morison_per_length(
        u_amp, a_amp, PILE_DIAMETER, DRAG_COEFF, INERTIA_COEFF
    )

    phase = np.linspace(-np.pi, np.pi, N_TIME)
    drag, inertia, total, moment = pile_force(phase)
    i_max = int(np.argmax(total))
    f_d, f_i = force_amplitudes()
    print(f"closed form: F_D = {f_d / 1e3:.1f} kN, F_I = {f_i / 1e3:.1f} kN")
    print(
        f"quadrature:  F_D = {drag.max() / 1e3:.1f} kN, F_I = {inertia.max() / 1e3:.1f} kN"
    )
    print(
        f"peak base shear = {total[i_max] / 1e3:.1f} kN at omega t = "
        f"{np.degrees(phase[i_max]):.1f} deg (closed form {peak_force(f_d, f_i) / 1e3:.1f} kN)"
    )
    print(f"peak overturning moment about seabed = {moment.max() / 1e6:.2f} MN m")

    for diameter in (PILE_DIAMETER, SLENDER_DIAMETER):
        _, _, plain, m_plain = pile_force(phase, diameter=diameter)
        _, _, crest, m_crest = pile_force(phase, diameter=diameter, stretch=True)
        print(
            f"D = {diameter:g} m: peak {plain.max() / 1e3:.1f} kN and "
            f"{m_plain.max() / 1e6:.3f} MN m up to still water, "
            f"{crest.max() / 1e3:.1f} kN and {m_crest.max() / 1e6:.3f} MN m to the surface"
        )
    values = ", ".join(
        f"{x:g}: {maccamy_fuchs_cm(x):.2f}" for x in (0.1, 0.5, 1.0, 2.0)
    )
    print(f"MacCamy-Fuchs inertia coefficient at ka = {values}")

    use_note_style()
    kc = np.logspace(0, 2.3, 400)
    fig = make_figure(
        (z, fd_amp, fi_amp),
        (phase, drag, inertia, total, i_max),
        (kc, kc_example),
    )
    finish_figures(
        {
            "fluid_loading_morison_wave_force.png": fig,
            "wave_kinematics.png": make_kinematics_figure(),
            "force_regimes.png": make_regime_figure(),
        },
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
