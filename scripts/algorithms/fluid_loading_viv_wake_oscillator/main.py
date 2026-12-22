"""Vortex-induced vibration of a cylinder with a van der Pol wake oscillator.

Integrates the coupled structure and wake oscillators of Facchinetti, de
Langre and Biolley (2004) for an elastically mounted rigid cylinder free to
move across the flow. The wake variable q stands for the fluctuating lift
coefficient and obeys a van der Pol equation forced by the cylinder
acceleration; the cylinder is a damped oscillator forced by the lift. A sweep
over the reduced velocity U_r = U / (f_n D) gives the steady amplitude
response and the response frequency, which locks onto the natural frequency
over a band of U_r instead of following the Strouhal law. A second sweep over
structural damping gives the peak amplitude against mass-damping. The model is
then applied to a steel chimney, from its critical wind speeds to the fatigue of
its base. A last figure shows galloping of a square section, computed from the
measured side force by averaging over a cycle and by direct integration.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

# Wake-oscillator constants of Facchinetti et al. (2004).
STROUHAL = 0.2  # St, shedding frequency f_s = St U / D
LIFT_AMPLITUDE = 0.3  # C_L0, lift coefficient of the fixed cylinder
DRAG_COEFF = 2.0  # C_D in the stall parameter gamma = C_D / (4 pi St)
VDP_EPS = 0.3  # van der Pol parameter epsilon
COUPLING_A = 12.0  # acceleration coupling coefficient A
ADDED_MASS_COEFF = 1.0  # C_a of the potential-flow added mass

# Cases.
MASS_RATIOS = (2.0, 20.0)  # m* = m / (rho pi D^2 / 4): water-like and heavier
DAMPING = 0.002  # structural damping ratio zeta of the U_r sweep
UR_SWEEP = np.linspace(2.0, 14.0, 61)  # reduced velocities U / (f_n D)
UR_PEAK = np.linspace(3.5, 9.0, 23)  # band searched for the peak amplitude
DAMPING_SWEEP = np.logspace(-3.5, -0.5, 13)  # zeta values of the mass-damping sweep

DURATION = 800.0  # dimensionless time (units of 1 / Omega_f)
DT = 0.08  # RK4 time step (dimensionless)
KEEP = 0.4  # fraction of the record (at the end) used for statistics

# Steel chimney of the design example (illustrative values).
CHIMNEY_DIAMETER = 3.0  # m
CHIMNEY_HEIGHT = 78.0  # m
CHIMNEY_MASS = 600.0  # kg/m
CHIMNEY_DAMPING = 0.01  # damping ratio without a damper
CHIMNEY_DAMPER = 0.03  # damping ratio with a damper
STEEL_DENSITY = 7850.0  # kg/m^3
STEEL_MODULUS = 210e9  # Pa
RHO_AIR = 1.225  # kg/m^3
WIND_SCALE, WIND_SHAPE = 8.0, 2.0  # Weibull law of the mean wind at the top (m/s, -)
CANTILEVER_ROOTS = (1.8751, 4.6941)  # beta H of the first two bending modes

# Side force of a square prism, C_y = A1 a - A3 a^3 + A5 a^5 - A7 a^7 with
# a = (velocity of the body) / (wind speed); Parkinson and Smith (1964).
SQUARE_CY = (2.69, -168.0, 6270.0, -59900.0)


def model_coefficients(ur, mass_ratio, damping):
    """Dimensionless coefficients of the coupled oscillators.

    Time is scaled with the Strouhal angular frequency Omega_f = 2 pi St U / D
    and displacement with D. Returns (delta, c, forcing) for
        y'' + c y' + delta^2 y = forcing q,
    with delta = 1 / (St U_r), c = 2 zeta delta + gamma / mu and
    forcing = C_L0 / (16 pi^2 St^2 mu), where mu = (m* + C_a) pi / 4.
    """
    ur = np.asarray(ur, dtype=float)
    mu = (np.asarray(mass_ratio, dtype=float) + ADDED_MASS_COEFF) * np.pi / 4.0
    delta = 1.0 / (STROUHAL * ur)
    gamma = DRAG_COEFF / (4.0 * np.pi * STROUHAL)
    c = 2.0 * np.asarray(damping, dtype=float) * delta + gamma / mu
    forcing = LIFT_AMPLITUDE / (16.0 * np.pi**2 * STROUHAL**2 * mu)
    return delta, c, forcing


def simulate(
    ur,
    mass_ratio,
    damping,
    duration=DURATION,
    dt=DT,
    coupling=COUPLING_A,
    q0=0.1,
):
    """Integrate all cases at once with RK4; returns (t, y, q) of the kept tail.

    ``ur``, ``mass_ratio`` and ``damping`` broadcast to one array of cases.
    The wake equation q'' + eps (q^2 - 1) q' + q = A y'' uses the structural
    acceleration from the structure equation, so the system is explicit.
    """
    ur, mass_ratio, damping = np.broadcast_arrays(
        np.asarray(ur, float), np.asarray(mass_ratio, float), np.asarray(damping, float)
    )
    delta, c, forcing = model_coefficients(ur, mass_ratio, damping)

    def rhs(state):
        y, v, q, w = state
        acc = forcing * q - c * v - delta**2 * y
        wake = -VDP_EPS * (q * q - 1.0) * w - q + coupling * acc
        return np.stack((v, acc, w, wake))

    state = np.stack(
        (np.zeros_like(ur), np.zeros_like(ur), np.full_like(ur, q0), np.zeros_like(ur))
    )
    n_steps = int(round(duration / dt))
    n_keep = int(KEEP * n_steps)
    y_tail = np.empty((n_keep,) + ur.shape)
    q_tail = np.empty_like(y_tail)
    for i in range(n_steps):
        k1 = rhs(state)
        k2 = rhs(state + 0.5 * dt * k1)
        k3 = rhs(state + 0.5 * dt * k2)
        k4 = rhs(state + dt * k3)
        state = state + dt / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        j = i - (n_steps - n_keep)
        if j >= 0:
            y_tail[j] = state[0]
            q_tail[j] = state[2]
    t = dt * np.arange(n_steps - n_keep + 1, n_steps + 1)
    return t, y_tail, q_tail


def dominant_frequency(signal, dt=DT):
    """Angular frequency of the largest peak of a Hann-windowed, padded FFT."""
    x = signal - signal.mean(axis=0)
    window = np.hanning(len(x)).reshape((-1,) + (1,) * (x.ndim - 1))
    n_fft = 8 * len(x)
    spectrum = np.abs(np.fft.rfft(x * window, n=n_fft, axis=0))
    freqs = 2.0 * np.pi * np.fft.rfftfreq(n_fft, dt)
    return freqs[spectrum.argmax(axis=0)]


def response(ur, mass_ratio, damping, **kwargs):
    """Amplitude A/D and response frequency ratio f / f_n for each case."""
    ur, mass_ratio, damping = np.broadcast_arrays(
        np.asarray(ur, float), np.asarray(mass_ratio, float), np.asarray(damping, float)
    )
    dt = kwargs.get("dt", DT)
    _, y, q = simulate(ur, mass_ratio, damping, **kwargs)
    delta, _, _ = model_coefficients(ur, mass_ratio, damping)
    amplitude = np.abs(y).max(axis=0)
    f_ratio = dominant_frequency(y, dt) / delta
    wake_ratio = dominant_frequency(q, dt) / delta
    return amplitude, f_ratio, wake_ratio


def lock_in_band(ur, f_ratio, tol=0.05):
    """First and last U_r at which |f / f_n - 1| < tol (None if never)."""
    locked = np.abs(f_ratio - 1.0) < tol
    if not locked.any():
        return None
    return ur[locked].min(), ur[locked].max()


def chimney_properties():
    """Frequencies (Hz), critical speeds (m/s), mass ratio and Scruton number."""
    area = CHIMNEY_MASS / STEEL_DENSITY
    inertia = area * CHIMNEY_DIAMETER**2 / 8.0  # thin-walled tube
    stiffness = np.sqrt(STEEL_MODULUS * inertia / CHIMNEY_MASS)
    roots = np.array(CANTILEVER_ROOTS)
    frequency = roots**2 * stiffness / (2.0 * np.pi * CHIMNEY_HEIGHT**2)
    decrement = 2.0 * np.pi * CHIMNEY_DAMPING
    return {
        "wall": area / (np.pi * CHIMNEY_DIAMETER),
        "frequency": frequency,
        "critical": frequency * CHIMNEY_DIAMETER / STROUHAL,
        "mass_ratio": CHIMNEY_MASS / (RHO_AIR * np.pi * CHIMNEY_DIAMETER**2 / 4.0),
        "scruton": 2.0 * CHIMNEY_MASS * decrement / (RHO_AIR * CHIMNEY_DIAMETER**2),
    }


def chimney_response(speed, damping):
    """Sway amplitude (m) of the top at wind speeds in m/s, from the wake model."""
    data = chimney_properties()
    ur = np.asarray(speed, dtype=float) / (data["frequency"][0] * CHIMNEY_DIAMETER)
    return response(ur, data["mass_ratio"], damping)[0] * CHIMNEY_DIAMETER


def chimney_base_stress(sway):
    """Bending stress amplitude (Pa) at the base for a first-mode sway of the top (m)."""
    curvature = CANTILEVER_ROOTS[0] ** 2 * np.asarray(sway) / CHIMNEY_HEIGHT**2
    return STEEL_MODULUS * curvature * CHIMNEY_DIAMETER / 2.0


def hours_per_year(low, high, scale=WIND_SCALE, shape=WIND_SHAPE):
    """Hours a year with the mean wind between two speeds (Weibull distribution)."""
    return 8760.0 * (
        np.exp(-((low / scale) ** shape)) - np.exp(-((high / scale) ** shape))
    )


def square_side_force(a):
    """Side-force coefficient of a square prism moving at a = velocity / wind speed."""
    a = np.asarray(a, dtype=float)
    return sum(c * a ** (2 * i + 1) for i, c in enumerate(SQUARE_CY))


def galloping_branch(r):
    """Speed U/U_g and amplitude A omega/U_g for a velocity amplitude r = A omega/U.

    The work of the side force over a cycle equals that of the damper when
    U/U_g = A1 / (A1 + 3/4 A3 r^2 + 5/8 A5 r^4 + 35/64 A7 r^6), signs included.
    """
    a1, a3, a5, a7 = SQUARE_CY
    r = np.asarray(r, dtype=float)
    slope = a1 + 0.75 * a3 * r**2 + 0.625 * a5 * r**4 + 35.0 / 64.0 * a7 * r**6
    return a1 / slope, r * a1 / slope


def gallop(speed, start, damping=0.01, cycles=600, steps=40):
    """Final amplitude A omega/U_g of the full equation from a start amplitude.

    ``speed`` is U/U_g; RK4 in the time omega t.
    """
    speed, y = np.broadcast_arrays(np.asarray(speed, float), np.asarray(start, float))
    v = np.zeros_like(y)
    dt = 2.0 * np.pi / steps

    def acceleration(y, v):
        push = speed**2 * square_side_force(v / speed) / SQUARE_CY[0]
        return -y + 2.0 * damping * (push - v)

    for _ in range(cycles * steps):
        k1v, k1a = v, acceleration(y, v)
        k2v, k2a = v + dt / 2 * k1a, acceleration(y + dt / 2 * k1v, v + dt / 2 * k1a)
        k3v, k3a = v + dt / 2 * k2a, acceleration(y + dt / 2 * k2v, v + dt / 2 * k2a)
        k4v, k4a = v + dt * k3a, acceleration(y + dt * k3v, v + dt * k3a)
        y = y + dt / 6 * (k1v + 2 * k2v + 2 * k3v + k4v)
        v = v + dt / 6 * (k1a + 2 * k2a + 2 * k3a + k4a)
    return np.hypot(y, v)


def make_figure(sweep, peak):
    """Amplitude and frequency against reduced velocity, and the Griffin plot."""
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.9))
    colors = (C.blue, C.orange)
    for m_star, color in zip(MASS_RATIOS, colors):
        amp, f_ratio = sweep[m_star]
        label = f"$m^*$ = {m_star:g}"
        mass_damping = (m_star + ADDED_MASS_COEFF) * DAMPING_SWEEP
        axes[0].plot(UR_SWEEP, amp, "o-", ms=3.5, color=color, label=label)
        axes[1].plot(UR_SWEEP, f_ratio, "o-", ms=3.5, color=color, label=label)
        axes[2].loglog(mass_damping, peak[m_star], "o-", ms=5, color=color, label=label)
    axes[0].set(xlabel="reduced velocity $U/(f_nD)$", ylabel="amplitude / diameter")
    axes[0].set(xlim=(2, 14), ylim=(0, 0.27), title="A band of speeds, not a point")
    axes[0].legend()

    ax = axes[1]
    ax.plot(UR_SWEEP, STROUHAL * UR_SWEEP, "--", color=C.gray, lw=1.3)
    ax.axhline(1.0, color=C.gray, ls=":", lw=1.5)
    ax.text(8.0, 1.95, "fixed cylinder", color=C.gray, ha="right")
    ax.text(13.9, 1.05, "natural frequency", color=C.gray, ha="right")
    ax.set(xlabel="reduced velocity $U/(f_nD)$", ylabel="frequency / natural frequency")
    ax.set(xlim=(2, 14), ylim=(0.3, 2.9), title="The heavy cylinder locks in")
    ax.legend(loc="upper left")

    ax = axes[2]
    ax.set(
        xlabel=r"mass-damping $(m^* + C_a)\,\zeta$",
        ylabel="largest amplitude / diameter",
    )
    ax.set_title("Mass times damping decides")
    ax.legend(loc="lower left")
    fig.tight_layout()
    return fig


def make_chimney_figure(speed, bare, damped):
    """Shedding frequency, hours of wind and sway of the steel chimney."""
    data = chimney_properties()
    f1, f2 = data["frequency"]
    band = speed[bare > 0.5 * bare.max()]
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.7))
    ax = axes[0]
    u = np.linspace(0, 60, 200)
    ax.plot(u, STROUHAL * u / CHIMNEY_DIAMETER, color=C.blue)
    for f, uc, name in zip((f1, f2), data["critical"], ("first mode", "second mode")):
        ax.axhline(f, color=C.gray, ls="--", lw=1.3)
        ax.plot(uc, f, "o", color=C.red, ms=8, zorder=5)
        x, ha = (1, "left") if uc > 30 else (59, "right")
        ax.text(x, f + 0.08, f"{name}, {f:.2f} Hz", color=C.gray, ha=ha)
        ax.text(uc + 1, f - 0.28, f"{uc:.1f} m/s", color=C.red)
    ax.set(xlim=(0, 60), ylim=(0, 4.2), xlabel="wind speed at the top [m/s]")
    ax.set(ylabel="shedding frequency [Hz]", title="Two critical speeds")

    ax = axes[1]
    u = np.linspace(0, 25, 300)
    density = hours_per_year(u - 0.5, u + 0.5) * (u > 0.5)
    ax.plot(u[u > 0.5], density[u > 0.5], color=C.blue)
    inside = (u >= band[0]) & (u <= band[-1])
    ax.fill_between(u[inside], 0, density[inside], color=C.orange, alpha=0.5, lw=0)
    ax.text(
        10.2, 760, f"{hours_per_year(band[0], band[-1]):.0f} hours", color="#b54510"
    )
    ax.set(xlim=(0, 25), ylim=(0, 1100), xlabel="wind speed at the top [m/s]")
    ax.set(ylabel="hours a year, per m/s", title="The first one is everyday wind")

    ax = axes[2]
    ax.plot(speed, 1e3 * bare, color=C.orange, label=r"$\zeta$ = 0.01")
    ax.plot(speed, 1e3 * damped, color=C.blue, label=r"$\zeta$ = 0.03, damper")
    ax.set(xlim=(speed[0], speed[-1]), ylim=(0, None))
    ax.set(xlabel="wind speed at the top [m/s]", ylabel="sway amplitude [mm]")
    ax.set_title("What a damper does (wake model)")
    ax.legend(loc="upper right")
    fig.tight_layout()
    return fig


def make_galloping_figure():
    """Side force of a square section, and its galloping amplitude against speed."""
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.9))
    ax = axes[0]
    a = np.linspace(0, 0.32, 300)
    ax.plot(np.degrees(np.arctan(a)), square_side_force(a), color=C.blue)
    ax.plot(np.degrees(np.arctan(a)), SQUARE_CY[0] * a, "--", color=C.gray, lw=1.4)
    ax.text(5.6, 0.36, "slope at rest", color=C.gray, ha="right")
    ax.axhline(0, color=C.gray, lw=1)
    ax.set(xlim=(0, 17.5), ylim=(-0.15, 0.7), ylabel="force along the motion, $C_y$")
    ax.set(xlabel="angle at which the wind arrives [degrees]")
    ax.set_title("The wind pushes a moving square onward")

    ax = axes[1]
    r = np.linspace(1e-4, 0.32, 4000)
    speed, amplitude = galloping_branch(r)
    keep = (speed > 0) & (speed < 4)
    speed, amplitude = speed[keep], amplitude[keep]
    turn = np.sign(np.gradient(speed))
    for sign, color, label in ((1, C.blue, "stable"), (-1, C.red, "unstable")):
        x = np.where(turn == sign, speed, np.nan)
        ax.plot(x, amplitude, "-" if sign > 0 else "--", color=color, label=label)
    ax.plot([0, 1], [0, 0], color=C.blue, lw=4)
    tests = np.array([0.8, 1.2, 1.5, 2.0, 2.5, 3.0])
    ax.plot(tests, gallop(tests, 0.02), "o", color=C.ink, label="from a small push")
    ax.plot(
        tests,
        gallop(tests, 1.2),
        "s",
        mfc="none",
        color=C.ink,
        label="from a large one",
    )
    ax.set(xlim=(0, 3.2), ylim=(-0.02, 1.15), xlabel="wind speed / onset speed $U/U_g$")
    ax.set(
        ylabel=r"amplitude $A\omega_n/U_g$",
        title="Beyond the onset there is no upper end",
    )
    ax.legend(loc="upper left", fontsize=11)
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)

    # One batched integration: U_r sweep for each mass ratio, then the
    # (zeta, U_r) grid for each mass ratio.
    n_ur, n_pk, n_z = len(UR_SWEEP), len(UR_PEAK), len(DAMPING_SWEEP)
    ur_all, m_all, z_all = [], [], []
    for m_star in MASS_RATIOS:
        ur_all.append(UR_SWEEP)
        m_all.append(np.full(n_ur, m_star))
        z_all.append(np.full(n_ur, DAMPING))
    for m_star in MASS_RATIOS:
        zz, uu = np.meshgrid(DAMPING_SWEEP, UR_PEAK, indexing="ij")
        ur_all.append(uu.ravel())
        m_all.append(np.full(uu.size, m_star))
        z_all.append(zz.ravel())
    amp, f_ratio, _ = response(
        np.concatenate(ur_all), np.concatenate(m_all), np.concatenate(z_all)
    )

    sweep, peak = {}, {}
    start = 0
    for m_star in MASS_RATIOS:
        sweep[m_star] = (amp[start : start + n_ur], f_ratio[start : start + n_ur])
        start += n_ur
    for m_star in MASS_RATIOS:
        block = amp[start : start + n_z * n_pk].reshape(n_z, n_pk)
        peak[m_star] = block.max(axis=1)
        start += n_z * n_pk

    for m_star in MASS_RATIOS:
        a, f = sweep[m_star]
        i = int(np.argmax(a))
        band = lock_in_band(UR_SWEEP, f)
        band_text = "none" if band is None else f"{band[0]:.1f} to {band[1]:.1f}"
        print(
            f"m* = {m_star:g}, zeta = {DAMPING:g}: peak A/D = {a[i]:.3f} at U_r = "
            f"{UR_SWEEP[i]:.1f} (f/f_n = {f[i]:.3f}); |f/f_n - 1| < 5% for U_r {band_text}"
        )
        print(
            "  peak A/D over zeta = "
            + ", ".join(
                f"{z:.4f}: {p:.3f}" for z, p in zip(DAMPING_SWEEP, peak[m_star])
            )
        )

    data = chimney_properties()
    speed = np.linspace(5.0, 13.0, 81)
    bare = chimney_response(speed, CHIMNEY_DAMPING)
    damped = chimney_response(speed, CHIMNEY_DAMPER)
    band = speed[bare > 0.5 * bare.max()]
    print(
        f"chimney: wall {1e3 * data['wall']:.1f} mm, frequencies "
        f"{data['frequency'][0]:.3f} and {data['frequency'][1]:.2f} Hz, critical speeds "
        f"{data['critical'][0]:.2f} and {data['critical'][1]:.1f} m/s, "
        f"m* = {data['mass_ratio']:.1f}, Sc = {data['scruton']:.1f}"
    )
    for name, sway in (("bare", bare), ("damped", damped)):
        print(
            f"  {name}: sway {1e3 * sway.max():.0f} mm at {speed[sway.argmax()]:.1f} m/s, "
            f"base stress amplitude {chimney_base_stress(sway.max()) / 1e6:.1f} MPa"
        )
    print(
        f"  more than half of the largest sway from {band[0]:.1f} to {band[-1]:.1f} m/s, "
        f"{hours_per_year(band[0], band[-1]):.0f} hours a year"
    )

    use_note_style()
    finish_figures(
        {
            "fluid_loading_viv_wake_oscillator.png": make_figure(sweep, peak),
            "chimney_screening.png": make_chimney_figure(speed, bare, damped),
            "square_galloping.png": make_galloping_figure(),
        },
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
