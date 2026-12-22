"""Road load, traction, braking, ride, coastdown and crash of a passenger car.

The road-load equation is split into its rolling and aerodynamic parts to find
the speed at which they are equal, the power needed at constant speed, and the
energy over a synthetic drive cycle with and without recovery of braking
energy. The same car then accelerates through its gears or with an electric
motor, brakes with a fixed or an ideal split between the axles, locks a wheel,
rides over a rough road as a quarter car, coasts down to reveal its drag area,
and hits a rigid barrier.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, least_squares

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

GRAVITY = 9.81  # (m/s^2)
RHO_AIR = 1.225  # (kg/m^3)
KWH = 3.6e6  # (J)

# Mid-size car.
MASS = 1500.0  # test mass (kg)
C_RR = 0.010  # rolling-resistance coefficient
C_D = 0.30  # drag coefficient
FRONTAL_AREA = 2.2  # A (m^2)
REGEN_FRACTION = 0.6  # share of braking energy at the wheels that is recovered

# Synthetic drive cycle: (cruise speed km/h, cruise time s, stop time s).
CYCLE_SEGMENTS = (
    (30.0, 20.0, 15.0),
    (50.0, 40.0, 15.0),
    (30.0, 30.0, 10.0),
    (50.0, 60.0, 20.0),
    (80.0, 120.0, 10.0),
    (60.0, 60.0, 10.0),
    (120.0, 300.0, 10.0),
    (100.0, 120.0, 20.0),
)
ACCELERATION = 1.0  # cycle acceleration (m/s^2)
DECELERATION = 0.8  # cycle braking deceleration (m/s^2)
CYCLE_DT = 0.5  # cycle time step (s)

# Quarter car.
SPRUNG_MASS = 400.0  # m_s, a quarter of the body (kg)
UNSPRUNG_MASS = 40.0  # m_u, wheel, hub, brake (kg)
SPRING_RATE = 22.0e3  # k_s, suspension spring (N/m)
TYRE_RATE = 200.0e3  # k_t, tyre vertical stiffness (N/m)
DAMPING_RATIOS = (0.2, 0.5)  # zeta = c_s / (2 sqrt(k_s m_s))

# Powertrain. The engine curve is synthetic, shaped like that of a 2.0 L engine.
WHEEL_RADIUS = 0.31  # tyre rolling radius (m)
ENGINE_TORQUE = 190.0  # largest engine torque (N m), at ENGINE_PEAK_RPM
ENGINE_PEAK_RPM = 4000.0
ENGINE_RPM = (1000.0, 6500.0)  # useful speed range
GEARS = (3.6, 2.1, 1.4, 1.05, 0.82)
FINAL_DRIVE = 4.1
DRIVELINE_EFFICIENCY = 0.90
MOTOR_TORQUE = 300.0  # electric motor up to its base speed (N m)
MOTOR_POWER = 105.0e3  # and its power above it (W)
MOTOR_RATIO = 9.0
MOTOR_EFFICIENCY = 0.95  # of the fixed gear

# Axles and tyres.
WHEELBASE = 2.7  # L (m)
CG_TO_REAR = 1.5  # b, centre of gravity ahead of the rear axle (m)
CG_HEIGHT = 0.55  # h (m)
GRIP = 0.9  # friction coefficient, dry road
# Magic-formula coefficients (B, C, D, E), illustrative values.
TYRE_DRY = (10.0, 1.9, 1.0, 0.97)
TYRE_WET = (12.0, 2.3, 0.82, 1.0)
TYRE_SNOW = (5.0, 2.0, 0.3, 1.0)
WHEEL_INERTIA = 1.2  # one wheel with its disc (kg m^2)

# Rough road, ISO 8608 spectrum G(n) = G0 (n / n0)^-2.
ROUGHNESS = 64.0e-6  # G0 (m^3), geometric mean of class B
N_REF = 0.1  # n0 (cycles/m)

# Coastdown and crash.
ROTATING_MASS = 50.0  # equivalent mass of wheels and driveline (kg)
CRASH_SPEED = 56.0 / 3.6  # (m/s)
# Force against crush, (m) and (N), illustrative.
STAGED_FRONT = (
    (0.0, 0.1, 0.12, 0.4, 0.45, 0.8),
    (0, 160e3, 250e3, 300e3, 460e3, 520e3),
)
WEAK_FRONT = ((0.0, 0.1, 0.55, 0.6, 0.8), (0, 80e3, 130e3, 400e3, 4.4e6))
OCCUPANT_MASS = 75.0  # (kg)
RESTRAINT = (0.03, 150.0e3, 18.0e3)  # slack (m), stiffness (N/m), limit (N)


def rolling_force(mass=MASS, crr=C_RR):
    return mass * GRAVITY * crr


def aero_force(speed, cd=C_D, area=FRONTAL_AREA, rho=RHO_AIR):
    return 0.5 * rho * cd * area * speed**2


def road_load(speed, accel=0.0, grade=0.0, mass=MASS):
    """Tractive force F = m g C_rr + rho C_d A U^2/2 + m g sin(theta) + m a (N).

    The rolling term leaves out cos(theta), which is 0.99 on a 14% slope.
    """
    return (
        rolling_force(mass)
        + aero_force(speed)
        + mass * GRAVITY * np.sin(grade)
        + mass * accel
    )


def crossover_speed(mass=MASS, crr=C_RR, cd=C_D, area=FRONTAL_AREA, rho=RHO_AIR):
    """Speed at which aerodynamic drag equals rolling resistance (m/s)."""
    return np.sqrt(2.0 * mass * GRAVITY * crr / (rho * cd * area))


def constant_speed_energy(speed):
    """Wheel energy per 100 km at constant speed on a level road (kWh)."""
    return road_load(speed) * 1.0e5 / KWH


def drive_cycle(segments=CYCLE_SEGMENTS, dt=CYCLE_DT):
    """Speed trace (m/s) of trapezoidal segments that each start and end at rest."""
    speeds = [0.0]
    for v_kmh, cruise, stop in segments:
        v = v_kmh / 3.6
        speeds += list(
            np.arange(1, int(v / (ACCELERATION * dt)) + 1) * ACCELERATION * dt
        )
        speeds += [v] * int(cruise / dt)
        speeds += list(
            v - np.arange(1, int(v / (DECELERATION * dt)) + 1) * DECELERATION * dt
        )
        speeds += [0.0] * int(stop / dt)
    u = np.clip(np.array(speeds), 0.0, None)
    return np.arange(len(u)) * dt, u


def cycle_energy(t, u):
    """Distance (m), traction and braking energy at the wheels (J) of a speed trace."""
    dt = t[1] - t[0]
    u_mid = 0.5 * (u[1:] + u[:-1])
    accel = np.diff(u) / dt
    power = road_load(u_mid, accel) * u_mid
    power = np.where(u_mid > 0.0, power, 0.0)  # no rolling load when stationary
    distance = np.sum(u_mid) * dt
    traction = np.sum(np.clip(power, 0.0, None)) * dt
    braking = -np.sum(np.clip(power, None, 0.0)) * dt
    return distance, traction, braking, power


def quarter_car_matrices(
    zeta, ms=SPRUNG_MASS, mu=UNSPRUNG_MASS, ks=SPRING_RATE, kt=TYRE_RATE
):
    """Mass, damping and stiffness matrices for the coordinates (z_s, z_u)."""
    cs = 2.0 * zeta * np.sqrt(ks * ms)
    m = np.diag([ms, mu])
    c = np.array([[cs, -cs], [-cs, cs]])
    k = np.array([[ks, -ks], [-ks, ks + kt]])
    return m, c, k


def natural_frequencies(ms=SPRUNG_MASS, mu=UNSPRUNG_MASS, ks=SPRING_RATE, kt=TYRE_RATE):
    """Undamped body and wheel-hop frequencies (Hz) from the eigenvalue problem."""
    m, _, k = quarter_car_matrices(0.0, ms, mu, ks, kt)
    omega2 = np.sort(np.linalg.eigvals(np.linalg.solve(m, k)).real)
    return np.sqrt(omega2) / (2.0 * np.pi)


def quarter_car_response(freq, zeta):
    """Body acceleration and tyre deflection per unit road displacement.

    The road enters through the tyre spring as a force k_t z_r on the wheel.
    Returns |a_s / z_r| in (m/s^2)/m and |(z_u - z_r) / z_r|.
    """
    m, c, k = quarter_car_matrices(zeta)
    force = np.array([0.0, TYRE_RATE])
    accel = np.empty(len(freq))
    tyre = np.empty(len(freq))
    for i, f in enumerate(freq):
        w = 2.0 * np.pi * f
        z = np.linalg.solve(k - w**2 * m + 1j * w * c, force)
        accel[i] = abs(-(w**2) * z[0])
        tyre[i] = abs(z[1] - 1.0)
    return accel, tyre


# --------------------------------------------------------------------------
# Traction
# --------------------------------------------------------------------------
def engine_torque(rpm):
    """Full-load torque of the synthetic engine (N m), zero outside its range."""
    rpm = np.asarray(rpm, float)
    torque = ENGINE_TORQUE * (1.0 - 0.2 * ((rpm - ENGINE_PEAK_RPM) / 2500.0) ** 2)
    low, high = ENGINE_RPM
    return np.where((rpm >= low) & (rpm <= high), torque, 0.0)


def gear_force(speed, gear):
    """Wheel force (N) at full load in one gear, and the engine speed (rpm)."""
    ratio = GEARS[gear] * FINAL_DRIVE
    rpm = np.asarray(speed) * ratio / WHEEL_RADIUS * 60.0 / (2.0 * np.pi)
    force = engine_torque(rpm) * ratio * DRIVELINE_EFFICIENCY / WHEEL_RADIUS
    return force, rpm


def best_gear_force(speed):
    """Largest wheel force over all gears; below idle the clutch slips in first."""
    slip_limit = ENGINE_RPM[0] * 2.0 * np.pi / 60.0 * WHEEL_RADIUS
    slip_limit /= GEARS[0] * FINAL_DRIVE
    speed = np.maximum(speed, slip_limit * (1.0 + 1e-9))
    return np.max([gear_force(speed, i)[0] for i in range(len(GEARS))], axis=0)


def motor_force(speed):
    """Wheel force of the electric drive: constant torque, then constant power."""
    speed = np.asarray(speed, float)
    torque_limit = MOTOR_TORQUE * MOTOR_RATIO * MOTOR_EFFICIENCY / WHEEL_RADIUS
    power = MOTOR_POWER * MOTOR_EFFICIENCY
    return np.minimum(torque_limit, power / np.maximum(speed, 1e-6))


def traction_limit(mu=GRIP, front_driven=True):
    """Largest force of one driven axle, with the load transfer it causes (N)."""
    weight = MASS * GRAVITY
    if front_driven:
        return mu * weight * CG_TO_REAR / (WHEELBASE + mu * CG_HEIGHT)
    return mu * weight * (WHEELBASE - CG_TO_REAR) / (WHEELBASE - mu * CG_HEIGHT)


def top_speed(force=best_gear_force):
    """Speed at which the drive just balances the road load (m/s)."""
    return brentq(lambda u: float(force(u)) - road_load(u), 20.0, 100.0)


def sprint_time(force=best_gear_force, target=100.0 / 3.6, dt=0.002):
    """Time from rest to `target`, limited by front-axle grip (s)."""
    speed, time, grip = 0.0, 0.0, traction_limit()
    while speed < target:
        drive = min(float(force(speed)), grip)
        speed += (drive - road_load(speed)) / (MASS + ROTATING_MASS) * dt
        time += dt
    return time


# --------------------------------------------------------------------------
# Braking
# --------------------------------------------------------------------------
def axle_loads(decel):
    """Front and rear axle loads (N) at a deceleration in m/s^2."""
    front = MASS * (GRAVITY * CG_TO_REAR + decel * CG_HEIGHT) / WHEELBASE
    return front, MASS * GRAVITY - front


def ideal_front_share(mu):
    """Front share of the braking force at which both axles lock together."""
    return (CG_TO_REAR + mu * CG_HEIGHT) / WHEELBASE


def lock_decelerations(front_share, mu=GRIP):
    """Deceleration (m/s^2) at which the front and the rear axle lock."""
    front_share = np.asarray(front_share, float)
    front = front_share * WHEELBASE - mu * CG_HEIGHT
    # The front never locks if its load grows faster than its braking force.
    front = np.where(front > 0.0, mu * GRAVITY * CG_TO_REAR / np.abs(front), np.inf)
    rear = mu * GRAVITY * (WHEELBASE - CG_TO_REAR)
    rear = rear / ((1.0 - front_share) * WHEELBASE + mu * CG_HEIGHT)
    return front, rear


def tyre_friction(slip, coefficients=TYRE_DRY):
    """Braking force over vertical load at a braking slip between 0 and 1."""
    b, c, d, e = coefficients
    x = b * np.asarray(slip, float)
    return d * np.sin(c * np.arctan(x - e * (x - np.arctan(x))))


def brake_one_wheel(torque, speed=100.0 / 3.6, abs_on=False, tyre=TYRE_WET, dt=2.0e-4):
    """Stop a quarter of the car with one braked wheel.

    The brake torque rises over 0.1 s to `torque`. With `abs_on` it is released
    above 18% slip and applied again below 8%, at a finite rate.
    Returns time, car speed and wheel circumferential speed.
    """
    mass, load = MASS / 4.0, MASS * GRAVITY / 4.0
    rim, applied, releasing = speed, 0.0, False
    history = [(0.0, speed, rim)]
    while speed > 0.5 and len(history) < 100000:
        slip = np.clip((speed - rim) / speed, 0.0, 1.0)
        force = float(tyre_friction(slip, tyre)) * load
        if abs_on:
            releasing = slip > 0.18 or (releasing and slip > 0.08)
        goal = 0.0 if releasing else torque
        step = 10.0 * torque * dt
        applied += np.clip(goal - applied, -step, step)
        rim += (force * WHEEL_RADIUS - applied) * WHEEL_RADIUS / WHEEL_INERTIA * dt
        rim = min(max(rim, 0.0), speed)
        speed -= force / mass * dt
        history.append((history[-1][0] + dt, speed, rim))
    return np.array(history).T


# --------------------------------------------------------------------------
# Ride on a rough road
# --------------------------------------------------------------------------
def ride_rms(zeta, speed=80.0 / 3.6, roughness=ROUGHNESS, spring=SPRING_RATE):
    """RMS body acceleration (m/s^2) and RMS tyre load over static load."""
    freq = np.logspace(-1, np.log10(50.0), 700)
    m, c, k = quarter_car_matrices(zeta, ks=spring)
    w = 2.0 * np.pi * freq[:, None, None]
    force = np.broadcast_to(np.array([0.0, TYRE_RATE])[:, None], (len(freq), 2, 1))
    z = np.linalg.solve(k - w**2 * m + 1j * w * c, force)[..., 0]
    accel = np.abs(w[:, 0, 0] ** 2 * z[:, 0])
    tyre = np.abs(z[:, 1] - 1.0)
    road = roughness * N_REF**2 * speed / freq**2  # m^2/Hz
    static = (SPRUNG_MASS + UNSPRUNG_MASS) * GRAVITY
    rms_accel = np.sqrt(np.trapezoid(accel**2 * road, freq))
    rms_load = TYRE_RATE * np.sqrt(np.trapezoid(tyre**2 * road, freq))
    return rms_accel, rms_load / static


# --------------------------------------------------------------------------
# Coastdown
# --------------------------------------------------------------------------
def coastdown(grade=0.0, headwind=0.0, noise=0.0, seed=1, speeds=(120.0, 20.0)):
    """Speed record of a coasting car, sampled every second (s, m/s)."""
    inertia = MASS + ROTATING_MASS

    def rhs(_, u):
        drag = rolling_force() + MASS * GRAVITY * grade + aero_force(u + headwind)
        return -drag / inertia

    def slow(_, u):
        return u[0] - speeds[1] / 3.6

    slow.terminal = True
    sol = solve_ivp(
        rhs, (0, 600), [speeds[0] / 3.6], events=slow, dense_output=True, rtol=1e-9
    )
    t = np.arange(0.0, sol.t[-1], 1.0)
    rng = np.random.default_rng(seed)
    return t, sol.sol(t)[0] + rng.normal(0.0, noise, len(t))


def coastdown_curve(t, f0, f2, u0):
    """Exact solution of m dU/dt = -(F0 + F2 U^2)."""
    angle = np.arctan(u0 * np.sqrt(f2 / f0))
    return np.sqrt(f0 / f2) * np.tan(
        angle - t * np.sqrt(f0 * f2) / (MASS + ROTATING_MASS)
    )


def fit_coastdown(t, u):
    """Least-squares F0 (N) and drag area C_d A (m^2) of a speed record."""

    def residual(x):
        return coastdown_curve(t, 100.0 * x[0], x[1], x[2]) - u

    fit = least_squares(residual, [1.5, 0.4, u[0]], bounds=([0.1, 0.05, 1], np.inf))
    return 100.0 * fit.x[0], 2.0 * fit.x[1] / RHO_AIR


# --------------------------------------------------------------------------
# Crash
# --------------------------------------------------------------------------
def crash(front=STAGED_FRONT, speed=CRASH_SPEED, dt=1.0e-5):
    """Hit a rigid wall: crush of the car and motion of a restrained occupant.

    Returns time, crush (m), car deceleration, occupant deceleration (m/s^2) and
    the forward motion of the occupant in the car (m), until both have stopped.
    """
    crush, body = 0.0, 0.0
    v_car = v_body = speed
    slack, stiffness, limit = RESTRAINT
    out = []
    for i in range(int(0.3 / dt)):
        force = np.interp(crush, *front)
        a_car = force / MASS if v_car > 0.0 else 0.0
        stretch = max(body - crush - slack, 0.0)
        a_body = min(stiffness * stretch, limit) / OCCUPANT_MASS
        out.append((i * dt, crush, a_car, a_body, body - crush))
        if v_body <= 0.0:
            break
        v_car = max(v_car - a_car * dt, 0.0)
        v_body -= a_body * dt
        crush += v_car * dt
        body += v_body * dt
    return np.array(out).T


# --------------------------------------------------------------------------
# Figures
# --------------------------------------------------------------------------
def make_road_load_figure():
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.7))
    u = np.linspace(0.0, 45.0, 300)
    u_c = crossover_speed() * 3.6
    ax = axes[0]
    ax.axhline(rolling_force(), color=C.orange, label="rolling")
    ax.plot(u * 3.6, aero_force(u), color=C.blue, label="air")
    ax.plot(u_c, rolling_force(), "o", color=C.ink, ms=8)
    ax.annotate(f"{u_c:.0f} km/h", (u_c, rolling_force()), (u_c - 12, 200))
    ax.set(xlim=(0, 160), ylim=(0, 800))
    ax.set(xlabel="speed [km/h]", ylabel="resistance [N]")
    ax.set_title("Air takes over at town-road speed")
    ax.legend(loc="upper left")

    t, speed = drive_cycle()
    distance, traction, braking, power = cycle_energy(t, speed)
    ax = axes[1]
    t_mid = 0.5 * (t[1:] + t[:-1])
    for sign, color, name in ((1, C.blue, "driving"), (-1, C.red, "braking")):
        part = np.where(sign * power > 0, power, 0.0) / 1e3
        ax.fill_between(t_mid, part, color=color, lw=0, label=name)
    ax.set(xlabel="time [s]", ylabel="power at the wheels [kW]")
    ax.set_title("A synthetic trip in eight stages")
    ax.legend(loc="upper left")

    ax = axes[2]
    u_e = np.linspace(20.0, 150.0, 200)
    per_100 = 1.0e5 / distance / KWH
    net = (traction - REGEN_FRACTION * braking) * per_100
    ax.plot(u_e, constant_speed_energy(u_e / 3.6), color=C.blue, label="steady speed")
    ax.axhline(traction * per_100, color=C.red, ls="--", label="trip, friction brakes")
    label = f"trip, {REGEN_FRACTION:.0%} recovered"
    ax.axhline(net, color=C.aqua, ls="--", label=label)
    ax.set(ylim=(0, 26), xlabel="speed [km/h]", ylabel="energy [kWh per 100 km]")
    ax.set_title("What the wheels ask for")
    ax.legend(loc="upper left")
    fig.tight_layout()
    return fig


def make_tractive_figure():
    """Wheel force through five gears and from an electric motor."""
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.8), sharey=True)
    u = np.linspace(0.3, 72.0, 1500)
    for ax, title in zip(
        axes, ("An engine needs five gears", "A motor needs one"), strict=True
    ):
        ax.plot(u * 3.6, road_load(u) / 1e3, color=C.gray)
        ax.text(165, 0.45, "road load", color=C.gray)
        ax.axhline(traction_limit() / 1e3, color=C.red, ls="--", lw=1.5)
        ax.text(
            258, traction_limit() / 1e3 + 0.12, "tyres slip", color=C.red, ha="right"
        )
        ax.set(xlim=(0, 260), ylim=(0, 9.5), xlabel="speed [km/h]")
        ax.set_title(title)
    axes[0].set_ylabel("force at the wheels [kN]")
    for i in range(len(GEARS)):
        force, _ = gear_force(u, i)
        force = np.where(force > 0, force, np.nan) / 1e3
        axes[0].plot(u * 3.6, force, color=C.blue)
        k = int(np.nanargmax(force))
        axes[0].text(u[k] * 3.6, force[k] + 0.12, str(i + 1), color=C.blue, ha="center")
    power = np.max(engine_torque(RPM_GRID) * RPM_GRID) * 2 * np.pi / 60
    power *= DRIVELINE_EFFICIENCY
    axes[0].plot(u * 3.6, power / u / 1e3, ":", color=C.ink, lw=1.2)
    axes[0].text(78, 4.4, "full power")
    axes[1].plot(u * 3.6, motor_force(u) / 1e3, color=C.blue)
    fig.tight_layout()
    return fig


RPM_GRID = np.linspace(*ENGINE_RPM, 2000)


def make_braking_figure():
    """Which axle locks first, the slip curve, and a wheel that locks."""
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.7))
    ax = axes[0]
    share = np.linspace(0.4, 1.0, 400)
    for mu, color, name in ((GRIP, C.blue, "dry"), (0.3, C.aqua, "snow")):
        front, rear = lock_decelerations(share, mu)
        best = ideal_front_share(mu)
        limit = np.minimum(front, rear) / GRAVITY
        ax.plot(share, np.where(share <= best, limit, np.nan), "--", color=color)
        ax.plot(share, np.where(share >= best, limit, np.nan), color=color)
        ax.plot(best, mu, "o", color=color, ms=7)
        ax.text(best, mu + 0.03, name, color=color, ha="center")
    ax.text(0.41, 1.03, "dashed: the rear locks first", color=C.red)
    ax.set(ylim=(0, 1.12), xlabel="front share of the braking force")
    ax.set_ylabel("deceleration at first lock [$g$]")
    ax.set_title("The best split depends on the road")

    ax = axes[1]
    slip = np.linspace(0, 1, 500)
    for tyre, color, name, y in (
        (TYRE_DRY, C.blue, "dry", 0.88),
        (TYRE_WET, C.orange, "wet", 0.68),
        (TYRE_SNOW, C.aqua, "snow", 0.33),
    ):
        ax.plot(100 * slip, tyre_friction(slip, tyre), color=color)
        ax.text(60, y, name, color=color)
    ax.set(ylim=(0, 1.1), xlabel="slip [%]", ylabel="braking force / load")
    ax.set_title("Grip peaks, then falls")

    ax = axes[2]
    for torque, abs_on, color, name in (
        (BRAKE_TORQUE, False, C.red, "locks"),
        (BRAKE_TORQUE, True, C.blue, "ABS"),
    ):
        t, car, rim = brake_one_wheel(torque, abs_on=abs_on)
        ax.plot(t, car * 3.6, ":", color=color)
        ax.plot(t, rim * 3.6, color=color, lw=1.5, label=f"wheel, {name}")
    ax.set(xlabel="time [s]", ylabel="speed [km/h]")
    ax.set_title("On a wet road (dots: the car)")
    ax.legend()
    fig.tight_layout()
    return fig


BRAKE_TORQUE = 1100.0  # firm push on the pedal, one average wheel (N m)


def make_quarter_car_figure():
    freq = np.logspace(-1, np.log10(30.0), 600)
    modes = natural_frequencies()
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.7))
    for zeta, color in zip(DAMPING_RATIOS, (C.blue, C.orange), strict=True):
        for ax, values in zip(axes, quarter_car_response(freq, zeta), strict=True):
            ax.loglog(freq, values, color=color, label=rf"$\zeta$ = {zeta}")
    for ax in axes:
        for f0 in modes:
            ax.axvline(f0, color=C.gray, ls=":", lw=1.2)
        ax.set_xlabel("frequency [Hz]")
        ax.legend(loc="upper left")
    for f0, name in zip(modes, ("body", "wheel"), strict=True):
        axes[1].text(f0 * 1.06, 4e-3, f"{name}\n{f0:.1f} Hz", color=C.gray)
    axes[0].set_ylabel("body acceleration per road height [1/s²]")
    axes[1].set_ylabel("tyre deflection per road height")
    axes[0].set_title("Comfort")
    axes[1].set_title("Grip")
    fig.tight_layout()
    return fig


def make_ride_figure():
    """Comfort against grip as the damper is changed, for two springs."""
    fig, ax = plt.subplots(figsize=(7.6, 5))
    zetas = np.linspace(0.06, 1.0, 80)
    for spring, color, name in (
        (SPRING_RATE, C.blue, "22 kN/m"),
        (2.0 * SPRING_RATE, C.orange, "44 kN/m"),
    ):
        # The same damper sizes for both springs, quoted for the softer one.
        scale = np.sqrt(SPRING_RATE / spring)
        curve = np.array([ride_rms(z * scale, spring=spring) for z in zetas])
        ax.plot(100 * curve[:, 1], curve[:, 0], color=color, label=f"spring {name}")
        for z in (0.1, 0.2, 0.5, 1.0):
            accel, load = ride_rms(z * scale, spring=spring)
            ax.plot(100 * load, accel, "o", color=color, ms=6)
            if spring == SPRING_RATE:
                ax.annotate(
                    rf"$\zeta$ = {z}",
                    (100 * load, accel),
                    (0, -16),
                    textcoords="offset points",
                    size=10,
                    ha="center",
                )
    ax.set(xlabel="rms variation of the tyre load [% of the static load]")
    ax.set_ylabel("rms body acceleration [m/s²]")
    ax.set_title("A damper buys comfort or grip, not both")
    ax.legend()
    ax.margins(0.1)
    fig.tight_layout()
    return fig


COASTDOWN_CASES = (
    ("calm, level", dict()),
    ("0.2% uphill", dict(grade=0.002)),
    ("0.2% downhill", dict(grade=-0.002)),
    ("2 m/s headwind", dict(headwind=2.0)),
    ("2 m/s tailwind", dict(headwind=-2.0)),
)


def make_coastdown_figure():
    """Records of a coasting car and the drag area fitted to each of them."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(12.5, 4.7))
    colors = (C.ink, C.orange, C.orange, C.blue, C.blue)
    true = C_D * FRONTAL_AREA
    for i, ((name, case), color) in enumerate(
        zip(COASTDOWN_CASES, colors, strict=True)
    ):
        t, u = coastdown(noise=0.03, **case)
        style = "--" if i in (2, 4) else "-"
        left.plot(t, u * 3.6, style, color=color, lw=1.6)
        area = fit_coastdown(t, u)[1]
        right.plot(area, -i, "o", color=color, ms=9)
        right.text(area + 0.006, -i, f"{area:.3f}", va="center")
    right.axvline(true, color=C.gray, ls=":")
    right.set_yticks([-i for i in range(5)], [name for name, _ in COASTDOWN_CASES])
    right.set(xlim=(0.55, 0.80), ylim=(-4.6, 0.6))
    right.set(xlabel="fitted drag area $C_dA$ [m²]")
    right.set_title(f"The truth is {true:.2f} m²")
    left.set(xlabel="time [s]", ylabel="speed [km/h]", ylim=(0, 125))
    left.set_title("Five coastdowns of the same car")
    fig.tight_layout()
    return fig


def make_crash_figure():
    """Crush force and deceleration of a staged and a weak front structure."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(12.5, 4.7))
    for front, color, name in (
        (STAGED_FRONT, C.blue, "staged front"),
        (WEAK_FRONT, C.red, "weak front"),
    ):
        t, crush, a_car, a_body, _ = crash(front)
        x = np.linspace(0, crush.max(), 400)
        left.plot(x, np.interp(x, *front) / 1e3, color=color, label=name)
        left.fill_between(x, np.interp(x, *front) / 1e3, color=color, alpha=0.12, lw=0)
        right.plot(1e3 * t, a_car / GRAVITY, color=color, label=f"car, {name}")
        if front is STAGED_FRONT:
            right.plot(1e3 * t, a_body / GRAVITY, color=C.aqua, label="occupant")
    left.set(xlabel="crush [m]", ylabel="force on the wall [kN]", ylim=(0, None))
    left.set_title("Both areas are the same 182 kJ")
    left.legend(loc="upper left")
    right.set(xlabel="time [ms]", ylabel="deceleration [$g$]", ylim=(0, None))
    right.set_title("The weak front saves its force for last")
    right.legend(loc="upper right")
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    use_note_style()

    u_c = crossover_speed()
    print(
        f"Rolling resistance {rolling_force():.0f} N, crossover speed {u_c:.1f} m/s "
        f"= {u_c * 3.6:.0f} km/h"
    )
    for v_kmh in (50, 90, 120):
        v = v_kmh / 3.6
        print(
            f"  {v_kmh:3d} km/h: force {road_load(v):.0f} N, power {road_load(v) * v / 1e3:.1f} kW, "
            f"{constant_speed_energy(v):.1f} kWh/100 km"
        )
    t, speed = drive_cycle()
    distance, traction, braking, _ = cycle_energy(t, speed)
    per_100 = 1.0e5 / distance / KWH
    print(
        f"Cycle: {t[-1]:.0f} s, {distance / 1e3:.2f} km, mean speed {distance / t[-1] * 3.6:.0f} km/h"
    )
    print(
        f"  traction {traction * per_100:.1f} kWh/100 km, braking {braking * per_100:.1f} kWh/100 km, "
        f"net with {REGEN_FRACTION:.0%} recovery "
        f"{(traction - REGEN_FRACTION * braking) * per_100:.1f} kWh/100 km"
    )
    f_body, f_wheel = natural_frequencies()
    print(f"Quarter car: body {f_body:.2f} Hz, wheel hop {f_wheel:.2f} Hz")

    print(
        f"Top speed {top_speed() * 3.6:.0f} km/h with gears, "
        f"{top_speed(motor_force) * 3.6:.0f} km/h with the motor; 0-100 km/h in "
        f"{sprint_time():.1f} s and {sprint_time(motor_force):.1f} s "
        f"(front tyres carry {traction_limit():.0f} N)"
    )
    front, rear = axle_loads(GRIP * GRAVITY)
    print(
        f"Braking at {GRIP} g: front axle carries {front / (front + rear):.0%}, "
        f"first lock with 60% front brakes at "
        f"{min(lock_decelerations(0.6)) / GRAVITY:.2f} g"
    )
    for name, abs_on in (("locked wheel", False), ("ABS", True)):
        for road, tyre in (("dry", TYRE_DRY), ("wet", TYRE_WET)):
            torque = BRAKE_TORQUE * (1.2 if road == "dry" else 1.0)
            t, car, _ = brake_one_wheel(torque, abs_on=abs_on, tyre=tyre)
            print(f"  {name}, {road}: {np.trapezoid(car, t):.1f} m from 100 km/h")
    for zeta in (0.2, 0.5):
        accel, load = ride_rms(zeta)
        print(
            f"Class B road at 80 km/h, zeta = {zeta}: body {accel:.2f} m/s^2 rms, "
            f"tyre load {load:.1%} rms"
        )
    for name, case in COASTDOWN_CASES:
        f0, area = fit_coastdown(*coastdown(noise=0.03, **case))
        print(f"Coastdown, {name}: F0 = {f0:.0f} N, C_d A = {area:.3f} m^2")
    for name, front in (("staged", STAGED_FRONT), ("weak", WEAK_FRONT)):
        t, crush, a_car, a_body, shift = crash(front)
        print(
            f"Crash, {name} front: crush {crush.max():.2f} m, peak "
            f"{a_car.max() / GRAVITY:.0f} g, occupant {a_body.max() / GRAVITY:.1f} g, "
            f"moves {shift.max():.2f} m"
        )

    finish_figures(
        {
            "car_road_load.png": make_road_load_figure(),
            "car_tractive_force.png": make_tractive_figure(),
            "car_braking.png": make_braking_figure(),
            "car_quarter_car.png": make_quarter_car_figure(),
            "car_ride_tradeoff.png": make_ride_figure(),
            "car_coastdown.png": make_coastdown_figure(),
            "car_crash_pulse.png": make_crash_figure(),
        },
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
