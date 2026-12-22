"""Static margin, modes of motion and pilot loop of a light airplane.

A wing-and-tail model gives the neutral point and the moment that a gust
causes. The linearized longitudinal equations of a representative 1100 kg
light airplane in level flight at 55 m/s give the short-period and phugoid
modes, compared with the classical approximations, and their change with the
static margin. The lateral equations give the roll, spiral and Dutch-roll
modes. A pure-gain pilot with a 0.3 s reaction delay shows how a loop around
a stable airplane becomes unstable, and an unstable airframe held by a
rate-limited elevator shows how a control system runs out of speed.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

G = 9.81  # m/s^2

# Representative four-seat light aircraft, sea level, level flight.
AIRCRAFT = dict(
    mass=1100.0,  # kg
    inertia_y=1825.0,  # kg m^2, pitch moment of inertia
    wing_area=16.2,  # m^2
    chord=1.49,  # m, mean aerodynamic chord
    span=11.0,  # m
    rho=1.225,  # kg/m^3
    speed=55.0,  # m/s, trim airspeed
    cd0=0.027,  # zero-lift drag coefficient
    oswald=0.80,  # span efficiency
    cl_alpha=4.6,  # 1/rad, aircraft lift-curve slope
    cm_alpha=-0.89,  # 1/rad, static stability (static margin 0.19)
    cm_q=-12.4,  # pitch damping per unit q c / (2U)
    cm_alpha_dot=-5.2,  # per unit alpha_dot c / (2U)
    cl_delta_e=0.43,  # 1/rad, elevator lift effectiveness
    cm_delta_e=-1.28,  # 1/rad, elevator control power
)

# Wing, tail and centre of gravity consistent with the coefficients above.
# Positions are fractions of the mean chord behind its leading edge.
GEOMETRY = dict(
    a_wing=4.11,  # 1/rad, lift slope of wing with fuselage
    h_ac=0.20,  # aerodynamic centre of wing with fuselage
    cm_ac=-0.05,  # moment coefficient about it
    tail_area=3.4,  # m^2
    tail_arm=4.6,  # m, from h_ac to the aerodynamic centre of the tail
    a_tail=4.0,  # 1/rad, lift slope of the tail on its own area
    eta=0.9,  # dynamic pressure at the tail over that of the flight
)
CM_ZERO = 0.06  # moment coefficient at zero lift, elevator neutral

# Lateral derivatives typical of a small single-engine airplane, per radian,
# rates made non-dimensional with b / (2U).
LATERAL = dict(
    inertia_x=1285.0,  # kg m^2
    inertia_z=2667.0,  # kg m^2
    cy_beta=-0.31,
    cl_beta=-0.089,
    cn_beta=0.065,
    cy_p=-0.037,
    cl_p=-0.47,
    cn_p=-0.03,
    cy_r=0.21,
    cl_r=0.096,
    cn_r=-0.099,
)

ELEVATOR_STEP = np.radians(-1.0)  # rad, trailing edge up (nose-up command)
PILOT_DELAY = 0.3  # s, pilot reaction time
PILOT_GAINS = (0.5, 1.0)  # fractions of the critical gain, plus PIO_FACTOR
PIO_FACTOR = 1.1  # gain above critical used to show the divergent PIO
PITCH_COMMAND = np.radians(2.0)  # rad, step in commanded pitch attitude

# Unstable airframe with an artificial stability system.
UNSTABLE_CM_ALPHA = 0.9  # 1/rad, centre of gravity behind the neutral point
RATE_LIMIT = np.radians(10.0)  # rad/s, fastest elevator movement
GUSTS_DEG = (4.0, 9.0)  # deg, sudden changes of the angle of attack


# --------------------------------------------------------------------------
# Static stability from wing and tail
# --------------------------------------------------------------------------
def wing_tail(ac=AIRCRAFT, geo=GEOMETRY):
    """Total lift slope, tail part of it, downwash gradient and neutral point."""
    s, c = ac["wing_area"], ac["chord"]
    ar = ac["span"] ** 2 / s
    downwash = 2 * geo["a_wing"] / (np.pi * ar)
    a_tail = geo["eta"] * geo["tail_area"] / s * geo["a_tail"] * (1 - downwash)
    a_total = geo["a_wing"] + a_tail
    h_n = geo["h_ac"] + a_tail / a_total * geo["tail_arm"] / c
    return dict(
        a_total=a_total,
        a_tail=a_tail,
        downwash=downwash,
        h_n=h_n,
        tail_volume=geo["tail_area"] * geo["tail_arm"] / (s * c),
    )


def gust_moments(d_alpha, h, ac=AIRCRAFT, geo=GEOMETRY):
    """Extra lift of wing and tail (N) and moments about the CG (N m, nose up)."""
    model = wing_tail(ac, geo)
    qs = 0.5 * ac["rho"] * ac["speed"] ** 2 * ac["wing_area"]
    wing = geo["a_wing"] * d_alpha * qs
    tail = model["a_tail"] * d_alpha * qs
    arm_wing = (h - geo["h_ac"]) * ac["chord"]
    arm_tail = geo["tail_arm"] - arm_wing
    return wing, tail, wing * arm_wing, -tail * arm_tail


def elevator_to_trim(cl, ac=AIRCRAFT, cm_zero=CM_ZERO):
    """Elevator angle (rad) and angle of attack from zero lift at trim.

    Solves lift = cl and moment = 0 together, so the lift of the elevator
    itself is included.
    """
    a = np.array(
        [[ac["cl_alpha"], ac["cl_delta_e"]], [ac["cm_alpha"], ac["cm_delta_e"]]]
    )
    alpha, delta = np.linalg.solve(a, [cl, -cm_zero])
    return delta, alpha


def trim_and_derivatives(ac=AIRCRAFT):
    """Return trim quantities and the dimensional stability derivatives.

    Body (stability) axes, x forward along the trim velocity, z down,
    nose-up pitch positive. Thrust effects and Z_q, Z_wdot are neglected.
    """
    u0 = ac["speed"]
    q_dyn = 0.5 * ac["rho"] * u0**2
    s, c, m, iy = ac["wing_area"], ac["chord"], ac["mass"], ac["inertia_y"]
    ar = ac["span"] ** 2 / s
    k = 1 / (np.pi * ac["oswald"] * ar)
    cl = m * G / (q_dyn * s)
    cd = ac["cd0"] + k * cl**2
    cd_alpha = 2 * k * cl * ac["cl_alpha"]
    d = dict(u0=u0, cl=cl, cd=cd, q_dyn=q_dyn, aspect_ratio=ar)
    d["Xu"] = -2 * cd * q_dyn * s / (m * u0)
    d["Xw"] = -(cd_alpha - cl) * q_dyn * s / (m * u0)
    d["Zu"] = -2 * cl * q_dyn * s / (m * u0)
    d["Zw"] = -(ac["cl_alpha"] + cd) * q_dyn * s / (m * u0)
    d["Mu"] = 0.0
    d["Mw"] = ac["cm_alpha"] * q_dyn * s * c / (iy * u0)
    d["Mwdot"] = ac["cm_alpha_dot"] * c / (2 * u0) * q_dyn * s * c / (iy * u0)
    d["Mq"] = ac["cm_q"] * c / (2 * u0) * q_dyn * s * c / iy
    d["Zde"] = -ac["cl_delta_e"] * q_dyn * s / m
    d["Mde"] = ac["cm_delta_e"] * q_dyn * s * c / iy
    return d


def state_space(d):
    """A and B of x = [u, w, q, theta], input elevator deflection (rad)."""
    u0 = d["u0"]
    a = np.array(
        [
            [d["Xu"], d["Xw"], 0.0, -G],
            [d["Zu"], d["Zw"], u0, 0.0],
            [
                d["Mu"] + d["Mwdot"] * d["Zu"],
                d["Mw"] + d["Mwdot"] * d["Zw"],
                d["Mq"] + d["Mwdot"] * u0,
                0.0,
            ],
            [0.0, 0.0, 1.0, 0.0],
        ]
    )
    b = np.array([0.0, d["Zde"], d["Mde"] + d["Mwdot"] * d["Zde"], 0.0])
    return a, b


def mode_properties(eigenvalue):
    """Natural frequency (rad/s), damping ratio and period (s) of a complex pole."""
    wn = abs(eigenvalue)
    zeta = -eigenvalue.real / wn
    period = 2 * np.pi / abs(eigenvalue.imag)
    return wn, zeta, period


def split_modes(eigenvalues):
    """Return (short-period, phugoid) poles with positive imaginary part."""
    upper = sorted((e for e in eigenvalues if e.imag > 0), key=abs)
    if len(upper) != 2:
        raise ValueError("expected two oscillatory longitudinal modes")
    return upper[1], upper[0]


def short_period_approximation(d):
    """omega_sp and zeta_sp from the constant-speed two-state model."""
    u0 = d["u0"]
    z_alpha, m_alpha = u0 * d["Zw"], u0 * d["Mw"]
    m_alpha_dot = u0 * d["Mwdot"]
    wn = np.sqrt(z_alpha * d["Mq"] / u0 - m_alpha)
    zeta = -(d["Mq"] + m_alpha_dot + z_alpha / u0) / (2 * wn)
    return wn, zeta


def phugoid_approximation(d):
    """Lanchester frequency sqrt(2) g/U and the damping of the 2-state model."""
    wn = np.sqrt(-d["Zu"] * G / d["u0"])
    zeta = -d["Xu"] / (2 * wn)
    return wn, zeta, np.sqrt(2) * G / d["u0"]


def step_response(a, b, amplitude, t):
    """Exact zero-order-hold response of x' = A x + B u to a step in u."""
    dt = t[1] - t[0]
    n = len(b)
    aug = np.zeros((n + 1, n + 1))
    aug[:n, :n], aug[:n, n] = a * dt, b * dt
    phi = expm(aug)
    ad, bd = phi[:n, :n], phi[:n, n]
    x = np.zeros((len(t), n))
    for i in range(1, len(t)):
        x[i] = ad @ x[i - 1] + bd * amplitude
    return x


def altitude(x, t, u0):
    """Height change from h' = U (theta - alpha), alpha = w / U."""
    hdot = u0 * x[:, 3] - x[:, 1]
    return np.concatenate([[0.0], np.cumsum(0.5 * (hdot[1:] + hdot[:-1]) * np.diff(t))])


# --------------------------------------------------------------------------
# Pilot in the loop
# --------------------------------------------------------------------------
def pitch_frequency_response(a, b, omega):
    """theta / delta_e at s = j omega."""
    out = []
    for w in np.atleast_1d(omega):
        x = np.linalg.solve(1j * w * np.eye(4) - a, b)
        out.append(x[3])
    return np.array(out)


def lateral_matrix(ac=AIRCRAFT, lat=LATERAL):
    """A of x = [beta, p, r, phi] in level flight (rad, rad/s)."""
    u0, s, span = ac["speed"], ac["wing_area"], ac["span"]
    q_dyn = 0.5 * ac["rho"] * u0**2
    side = q_dyn * s / (ac["mass"] * u0)
    roll = q_dyn * s * span / lat["inertia_x"]
    yaw = q_dyn * s * span / lat["inertia_z"]
    rate = span / (2 * u0)
    return np.array(
        [
            [
                side * lat["cy_beta"],
                side * lat["cy_p"] * rate,
                side * lat["cy_r"] * rate - 1.0,
                G / u0,
            ],
            [
                roll * lat["cl_beta"],
                roll * lat["cl_p"] * rate,
                roll * lat["cl_r"] * rate,
                0.0,
            ],
            [
                yaw * lat["cn_beta"],
                yaw * lat["cn_p"] * rate,
                yaw * lat["cn_r"] * rate,
                0.0,
            ],
            [0.0, 1.0, 0.0, 0.0],
        ]
    )


def lateral_modes(a):
    """Return (roll subsidence, spiral, Dutch roll) eigenvalues."""
    eig = np.linalg.eigvals(a)
    real = np.sort(eig[np.abs(eig.imag) < 1e-9].real)
    dutch = eig[eig.imag > 1e-9]
    if len(real) != 2 or len(dutch) != 1:
        raise ValueError("expected two real modes and one oscillation")
    return real[0], real[1], dutch[0]


def critical_pilot_gain(a, b, delay=PILOT_DELAY):
    """Gain K of delta_e = K (theta - theta_c) at which the loop is neutral.

    The open loop is L(j w) = -K G(j w) exp(-j w tau); the loop is neutral
    where its phase is -180 degrees and |L| = 1.
    """

    def phase(w):
        val = -pitch_frequency_response(a, b, w)[0] * np.exp(-1j * w * delay)
        return np.angle(val)

    # Scan for the first -180 degree crossing above the phugoid.
    grid = np.linspace(0.8, 20, 4000)
    phases = np.unwrap([phase(w) for w in grid])
    idx = np.where(np.diff(np.sign(phases + np.pi)) != 0)[0][0]
    w180 = brentq(
        lambda w: np.interp(w, grid, phases) + np.pi, grid[idx], grid[idx + 1]
    )
    mag = abs(pitch_frequency_response(a, b, w180)[0])
    return 1 / mag, w180


def simulate_pilot_loop(a, b, gain, t, delay=PILOT_DELAY, command=PITCH_COMMAND):
    """Integrate the aircraft with a delayed pure-gain pitch-attitude pilot.

    delta_e(t) = gain (theta(t - tau) - theta_c); the delay is applied with a
    history buffer on a fixed step, and each step is propagated exactly with
    the zero-order-hold discretization.
    """
    dt = t[1] - t[0]
    n = len(b)
    aug = np.zeros((n + 1, n + 1))
    aug[:n, :n], aug[:n, n] = a * dt, b * dt
    phi = expm(aug)
    ad, bd = phi[:n, :n], phi[:n, n]
    lag = int(round(delay / dt))
    x = np.zeros((len(t), n))
    de = np.zeros(len(t))
    for i in range(1, len(t)):
        theta_seen = x[i - 1 - lag, 3] if i - 1 - lag >= 0 else 0.0
        de[i - 1] = np.clip(gain * (theta_seen - command), -0.5, 0.5)
        x[i] = ad @ x[i - 1] + bd * de[i - 1]
    de[-1] = de[-2]
    return x, de


def simulate_augmented(gust, t, rate_limit=RATE_LIMIT, cm_alpha=UNSTABLE_CM_ALPHA):
    """Unstable airframe with angle-of-attack feedback through a slow elevator.

    The feedback is chosen so that the airplane behaves like AIRCRAFT as long as
    the elevator can follow. Returns the angle of attack and the elevator (rad).
    """
    ac = dict(AIRCRAFT, cm_alpha=cm_alpha)
    a, b = state_space(trim_and_derivatives(ac))
    gain = (AIRCRAFT["cm_alpha"] - cm_alpha) / AIRCRAFT["cm_delta_e"]
    dt, n = t[1] - t[0], len(b)
    aug = np.zeros((n + 1, n + 1))
    aug[:n, :n], aug[:n, n] = a * dt, b * dt
    phi = expm(aug)
    x, delta = np.zeros((len(t), n)), np.zeros(len(t))
    x[0, 1] = gust * ac["speed"]
    for i in range(1, len(t)):
        wanted = gain * x[i - 1, 1] / ac["speed"]
        step = np.clip(wanted - delta[i - 1], -rate_limit * dt, rate_limit * dt)
        delta[i] = delta[i - 1] + step
        x[i] = phi[:n, :n] @ x[i - 1] + phi[:n, n] * delta[i]
    return x[:, 1] / ac["speed"], delta


def margin_sweep(margins):
    """Longitudinal eigenvalues for each static margin, shape (len, 4)."""
    out = []
    for margin in margins:
        ac = dict(AIRCRAFT, cm_alpha=-margin * AIRCRAFT["cl_alpha"])
        out.append(np.linalg.eigvals(state_space(trim_and_derivatives(ac))[0]))
    return np.array(out)


# --------------------------------------------------------------------------
# Figures
# --------------------------------------------------------------------------
def plot_static_margin():
    """Gust forces to scale on a side view, and moment curves for three CGs."""
    ac, geo, model = AIRCRAFT, GEOMETRY, wing_tail()
    h = model["h_n"] + ac["cm_alpha"] / ac["cl_alpha"]
    c = ac["chord"]
    wing, tail, m_wing, m_tail = gust_moments(np.radians(2.0), h)
    fig, (left, right) = plt.subplots(
        1, 2, figsize=(12.5, 4.8), gridspec_kw=dict(width_ratios=[1.35, 1])
    )
    # Side view, x aft of the leading edge of the mean chord, in metres.
    body_x = [-2.1, -1.9, -1.0, -0.3, 0.6, 1.6, 5.4, 5.6, 5.5, 1.5, -1.5, -2.1]
    body_y = [-0.1, 0.2, 0.3, 0.85, 0.95, 0.6, 0.25, 0.2, 0.0, -0.45, -0.45, -0.1]
    left.fill(body_x, body_y, color="#ececec", ec=C.gray, lw=1)
    left.fill([4.7, 5.3, 5.8, 5.6], [0.25, 1.5, 1.5, 0.2], color="#dcdcdc", ec=C.gray)
    left.plot([0, c], [0.9, 0.85], color=C.ink, lw=5, solid_capstyle="round")
    x_tail = geo["h_ac"] * c + geo["tail_arm"]
    left.plot([x_tail - 0.25, x_tail + 0.65], [0.3, 0.3], color=C.ink, lw=4)
    scale = 2.2 / wing
    marks = ((geo["h_ac"] * c, 0.95, wing, C.blue), (x_tail, 0.35, tail, C.orange))
    for x0, y0, force, color in marks:
        arrow = dict(arrowstyle="-|>", color=color, lw=2.5, mutation_scale=16)
        shrink = dict(shrinkA=0, shrinkB=0)
        left.annotate("", (x0, y0 + force * scale), (x0, y0), arrowprops=arrow | shrink)
    x_wing = geo["h_ac"] * c
    left.text(x_wing - 0.15, 2.6, f"wing\n+{wing:.0f} N", color=C.blue, ha="right")
    left.text(x_tail - 0.15, 0.95, f"tail\n+{tail:.0f} N", color=C.orange, ha="right")
    left.plot(h * c, 0.1, "o", color=C.ink, ms=8)
    left.text(h * c + 0.1, -0.22, "centre of gravity", va="center", size=10)
    left.plot(model["h_n"] * c, 0.1, "D", color=C.red, ms=7)
    left.text(model["h_n"] * c + 0.15, 0.1, "neutral point", color=C.red, size=10)
    for y, x1, text in (
        (-1.0, x_wing, f"{(h * c - x_wing) * 100:.0f} cm"),
        (-1.5, x_tail, f"{x_tail - h * c:.2f} m"),
    ):
        left.annotate("", (x1, y), (h * c, y), arrowprops=dict(arrowstyle="<->"))
        side = "right" if x1 < h * c else "center"
        x_text = x1 - 0.1 if x1 < h * c else (x1 + h * c) / 2
        left.text(x_text, y + (0 if side == "right" else 0.08), text, ha=side, size=10)
    left.plot([h * c, h * c], [0, -1.6], ":", color=C.gray, lw=1)
    left.set(xlim=(-2.4, 6.2), ylim=(-1.8, 3.4), aspect="equal")
    left.axis("off")
    left.set_title("An upward gust of 2°: a small force on a long arm wins")

    alpha = np.linspace(0, 12, 50)
    for h_cg, color, name in (
        (h, C.blue, "ahead of"),
        (model["h_n"], C.gray, "at"),
        (model["h_n"] + 0.1, C.red, "behind"),
    ):
        slope = ac["cl_alpha"] * (h_cg - model["h_n"])
        cm = CM_ZERO + slope * np.radians(alpha)
        right.plot(alpha, cm, color=color, label=f"{name} the neutral point")
    trim = np.degrees(CM_ZERO / -ac["cm_alpha"])
    right.plot(trim, 0, "o", color=C.blue, ms=8)
    right.annotate("trim", (trim, 0), (trim - 1.7, -0.045), color=C.blue)
    right.axhline(0, color=C.ink, lw=0.8)
    right.set(xlabel="angle of attack from zero lift [deg]", ylabel="$C_m$ (nose up)")
    right.set_title("Moment curves, centre of gravity ...")
    right.legend(fontsize=10, loc="lower left")
    fig.tight_layout()
    return fig


def plot_modes(d, a, b, eig):
    """Eigenvalues and the response to an elevator step."""
    sp, ph = split_modes(eig)
    lanchester = phugoid_approximation(d)[2]
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.6))
    ax = axes[0]
    for e, color in ((sp, C.blue), (ph, C.orange)):
        ax.plot([e.real] * 2, [e.imag, -e.imag], "x", color=color, ms=10, mew=2.5)
    ax.axhline(0, color=C.gray, lw=0.8)
    ax.axvline(0, color=C.gray, lw=0.8)
    ax.text(sp.real + 0.25, sp.imag, "short period", color=C.blue, va="center")
    ax.text(-0.25, 0.45, "phugoid", color=C.orange, ha="right")
    ax.set(xlim=(-5, 0.8), ylim=(-5, 5))
    ax.set(xlabel="real part [1/s]", ylabel="imaginary part [rad/s]")
    ax.set_title("Two pairs, far apart")
    zoom = ax.inset_axes([0.2, 0.33, 0.36, 0.33])
    zoom.plot([ph.real] * 2, [ph.imag, -ph.imag], "x", color=C.orange, ms=8, mew=2)
    zoom.plot([0, 0], [lanchester, -lanchester], "o", mfc="none", color=C.gray, ms=7)
    zoom.axvline(0, color=C.gray, lw=0.8)
    zoom.set(xlim=(-0.06, 0.02), ylim=(-0.34, 0.34))
    zoom.set_title("enlarged; o Lanchester", size=8, weight="normal", pad=3)
    zoom.tick_params(labelsize=8)

    t_short = np.linspace(0, 5, 501)
    x = step_response(a, b, ELEVATOR_STEP, t_short)
    ax = axes[1]
    alpha = np.degrees(x[:, 1] / d["u0"])
    ax.plot(t_short, alpha, color=C.blue, label="angle of attack [deg]")
    ax.plot(
        t_short, np.degrees(x[:, 2]), "--", color=C.blue, label="pitch rate [deg/s]"
    )
    ax.set(xlabel="time [s]", ylabel="change", ylim=(0, 4.6))
    ax.set_title("The first seconds: short period")
    ax.legend(fontsize=10)

    t_long = np.linspace(0, 150, 3001)
    x = step_response(a, b, ELEVATOR_STEP, t_long)
    ax = axes[2]
    ax.plot(t_long, x[:, 0], color=C.orange, label="speed [m/s]")
    ax.plot(
        t_long, np.degrees(x[:, 3]), "--", color=C.orange, label="pitch angle [deg]"
    )
    alpha = np.degrees(x[:, 1] / d["u0"])
    ax.plot(t_long, alpha, color=C.blue, lw=1.5, label="angle of attack [deg]")
    ax.axhline(0, color=C.gray, lw=0.8)
    ax.set(xlabel="time [s]", ylabel="change", ylim=(-16, 21))
    ax.set_title("The next minutes: phugoid")
    ax.legend(fontsize=10, loc="upper right")
    fig.tight_layout()
    return fig


def plot_margin_sweep():
    """How the four longitudinal eigenvalues move with the static margin."""
    margins = np.linspace(0.30, -0.10, 401)
    eig = margin_sweep(margins)
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.5, 4.8))
    shade = np.repeat(margins[:, None], 4, axis=1)
    points = left.scatter(
        eig.real, eig.imag, c=shade, s=7, cmap="RdBu", vmin=-0.3, vmax=0.3
    )
    bar = fig.colorbar(points, ax=left, label="static margin")
    bar.ax.set_ylim(-0.1, 0.3)
    left.axvline(0, color=C.ink, lw=0.8)
    left.set(xlabel="real part [1/s]", ylabel="imaginary part [rad/s]")
    left.set_title("The oscillation collapses onto the axis")
    growth = eig.real.max(axis=1)
    right.plot(100 * margins, growth, color=C.blue)
    right.fill_between(
        100 * margins, 0, growth, where=growth > 0, color=C.red, alpha=0.2
    )
    right.axhline(0, color=C.ink, lw=0.8)
    right.axvline(0, color=C.gray, lw=1, ls=":")
    right.invert_xaxis()
    right.set(xlabel="static margin [% of the chord]")
    right.set_ylabel("largest real part [1/s]")
    right.set_title("Behind the neutral point it diverges")
    fig.tight_layout()
    return fig


def plot_lateral():
    """Recovery from a sideslip, and the price of dihedral."""
    a = lateral_matrix()
    t = np.linspace(0, 12, 1201)
    start = np.radians([5.0, 0.0, 0.0, 0.0])
    phi = expm(a * t[1])
    x = np.zeros((len(t), 4))
    x[0] = start
    for i in range(1, len(t)):
        x[i] = phi @ x[i - 1]
    x = np.degrees(x)
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.5, 4.6))
    left.plot(t, x[:, 0], color=C.blue, label="sideslip")
    left.plot(t, x[:, 3], color=C.orange, label="bank angle")
    left.axhline(0, color=C.gray, lw=0.8)
    left.set(xlabel="time [s]", ylabel="angle [deg]")
    left.set_title("After a sideslip of 5°: Dutch roll")
    left.legend()

    effect = np.linspace(0.0, 0.2, 81)
    modes = [
        lateral_modes(lateral_matrix(lat=dict(LATERAL, cl_beta=-e))) for e in effect
    ]
    spiral = np.array([m[1] for m in modes])
    zeta = np.array([-m[2].real / abs(m[2]) for m in modes])
    right.plot(spiral, zeta, color=C.blue)
    right.axvspan(0, 0.05, color=C.red, alpha=0.08, lw=0)
    right.axvline(0, color=C.ink, lw=0.8)
    for e in (0.0, 0.05, -LATERAL["cl_beta"], 0.15, 0.2):
        k = int(np.argmin(abs(effect - e)))
        this = e == -LATERAL["cl_beta"]
        color = C.orange if this else C.blue
        right.plot(spiral[k], zeta[k], "o", color=color, ms=9 if this else 6)
        text = f"{effect[k]:.2f}" + (" (this airplane)" if this else "")
        right.annotate(
            text,
            (spiral[k], zeta[k]),
            (-8, 4),
            textcoords="offset points",
            ha="right",
            size=10,
        )
    right.set(xlim=(-0.09, 0.05), ylim=(0.17, 0.275))
    right.set(xlabel="spiral eigenvalue [1/s]", ylabel="damping ratio of Dutch roll")
    right.text(0.025, 0.18, "spiral\ndiverges", color=C.red, ha="center")
    right.set_title(r"More dihedral effect $-C_{l_\beta}$: one gains, one loses")
    fig.tight_layout()
    return fig


def plot_pilot_loop(a, b):
    """The same command with three pilot gains."""
    k_crit, w180 = critical_pilot_gain(a, b)
    t = np.linspace(0, 10, 2001)
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6))
    colors = (C.blue, C.orange, C.red)
    for factor, color in zip((*PILOT_GAINS, PIO_FACTOR), colors, strict=True):
        x, de = simulate_pilot_loop(a, b, factor * k_crit, t)
        label = f"gain {factor * k_crit:.2f}"
        axes[0].plot(t, np.degrees(x[:, 3]), color=color, label=label)
        axes[1].plot(t, np.degrees(de), color=color, label=label)
    wanted = np.degrees(PITCH_COMMAND)
    axes[0].axhline(wanted, color=C.gray, ls=":", lw=1.5, label="wanted")
    axes[0].set(ylim=(-6, 14), xlabel="time [s]", ylabel="pitch angle [deg]")
    axes[0].set_title(f"A pilot who reacts after {PILOT_DELAY} s")
    axes[0].legend(fontsize=10, loc="upper left", ncol=2)
    axes[1].set(ylim=(-13, 13), xlabel="time [s]", ylabel="elevator [deg]")
    axes[1].set_title("What the pilot does")
    fig.tight_layout()
    return fig, k_crit, w180


def plot_rate_limit():
    """Two gusts on an unstable airframe with a rate-limited elevator."""
    t = np.linspace(0, 4, 4001)
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6))
    for gust, color in zip(GUSTS_DEG, (C.blue, C.red), strict=True):
        alpha, delta = simulate_augmented(np.radians(gust), t)
        shown = np.abs(alpha) < np.radians(25)
        end = len(t) if shown.all() else int(np.argmin(shown))
        label = f"gust of {gust:g}°"
        axes[0].plot(t[:end], np.degrees(alpha[:end]), color=color, label=label)
        axes[1].plot(t[:end], np.degrees(delta[:end]), color=color, label=label)
        ideal, _ = simulate_augmented(np.radians(gust), t, rate_limit=np.inf)
        axes[0].plot(t, np.degrees(ideal), ":", color=color, lw=1.5)
    axes[0].set(ylim=(-22, 25), xlabel="time [s]", ylabel="angle of attack [deg]")
    axes[0].set_title("Same airplane, same controller")
    axes[0].legend(loc="upper left")
    axes[1].set(xlabel="time [s]", ylabel="elevator [deg]")
    axes[1].set_title(f"The elevator moves at most {np.degrees(RATE_LIMIT):.0f}°/s")
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    model = wing_tail()
    margin = -AIRCRAFT["cm_alpha"] / AIRCRAFT["cl_alpha"]
    print(
        f"Wing and tail: lift slope {model['a_total']:.2f} /rad, neutral point "
        f"{model['h_n']:.3f} c, static margin {margin:.3f}"
    )
    d = trim_and_derivatives()
    a, b = state_space(d)
    eig = np.linalg.eigvals(a)
    sp, ph = split_modes(eig)
    print(f"Trim: U = {d['u0']:.1f} m/s, C_L = {d['cl']:.3f}, C_D = {d['cd']:.4f}")
    print(
        "Derivatives: "
        + ", ".join(
            f"{k} = {d[k]:.4g}"
            for k in ("Xu", "Xw", "Zu", "Zw", "Mw", "Mwdot", "Mq", "Zde", "Mde")
        )
    )
    for name, e in (("short period", sp), ("phugoid", ph)):
        wn, zeta, period = mode_properties(e)
        print(
            f"  {name}: lambda = {e.real:.4f} +/- {e.imag:.4f}j, "
            f"omega_n = {wn:.3f} rad/s, zeta = {zeta:.3f}, period = {period:.2f} s"
        )
    sp_wn, sp_z = short_period_approximation(d)
    ph_wn, ph_z, lanchester = phugoid_approximation(d)
    print(
        f"  short-period approximation: omega_n = {sp_wn:.3f} rad/s, zeta = {sp_z:.3f}"
    )
    print(
        f"  phugoid approximation: omega_n = {ph_wn:.4f} rad/s (Lanchester {lanchester:.4f}), "
        f"zeta = {ph_z:.4f}, period = {2 * np.pi / lanchester:.1f} s"
    )
    roll, spiral, dutch = lateral_modes(lateral_matrix())
    wn, zeta, period = mode_properties(dutch)
    print(
        f"Lateral: roll time constant {-1 / roll:.3f} s, spiral {spiral:+.4f} 1/s "
        f"(half in {np.log(2) / abs(spiral):.0f} s), Dutch roll period {period:.2f} s, "
        f"zeta = {zeta:.3f}"
    )

    fig_modes = plot_modes(d, a, b, eig)
    fig_pio, k_crit, w180 = plot_pilot_loop(a, b)
    print(
        f"Pilot loop: critical gain {k_crit:.3f} rad/rad at {w180:.3f} rad/s "
        f"(period {2 * np.pi / w180:.2f} s) with a {PILOT_DELAY} s delay"
    )

    finish_figures(
        {
            "airplane_static_margin.png": plot_static_margin(),
            "airplane_longitudinal_modes.png": fig_modes,
            "airplane_margin_sweep.png": plot_margin_sweep(),
            "airplane_lateral_modes.png": plot_lateral(),
            "airplane_pilot_induced_oscillation.png": fig_pio,
            "airplane_rate_limit.png": plot_rate_limit(),
        },
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
