"""Eulerian and Lagrangian descriptions, and what a flow does to a small piece of fluid.

Five figures: the time-dependent Double Gyre as a velocity field and as particle
paths (fourth-order Runge-Kutta); a fixed and a drifting thermometer in the same air
stream; streamline, pathline and streakline in an oscillating wind; a square of fluid
under strain, rotation and shear; and small paddles carried round by two vortices.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import expm

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures, positive_int  # noqa: E402
from _plotting import BLUES, C, use_note_style  # noqa: E402

DT = 0.01  # time step (non-dimensional time units)
NUM_STEPS = 500  # default number of RK4 steps
NUM_PARTICLES = 20
SEED = 42

AIR_SPEED = 2.0  # drift speed of the thermometer example [m/s]
WIND_SPEED = 2.0  # steady wind of the smoke example [m/s]
GUST_SPEED = 2.0  # amplitude of the oscillating cross-wind [m/s]
GUST_PERIOD = 10.0  # [s]


def double_gyre_velocity(x, y, t, A=0.25, epsilon=0.25, omega=2 * np.pi):
    """
    Compute the velocity field (u,v) of the time-dependent Double Gyre at time t.

    Parameters
    ----------
    x, y : array_like
        Positions where velocity is evaluated.
    t : float
        Current time.
    A : float
        Amplitude of the velocity field.
    epsilon : float
        Strength of the horizontal oscillation.
    omega : float
        Oscillation frequency.

    Returns
    -------
    u, v : ndarray
        The velocity components at each input point.
    """
    # f(x, t)
    f = epsilon * np.sin(omega * t) * x**2 + (1 - 2 * epsilon * np.sin(omega * t)) * x

    # df/dx
    dfdx = 2 * epsilon * np.sin(omega * t) * x + (1 - 2 * epsilon * np.sin(omega * t))

    # Velocity field, from the stream function psi = A sin(pi f) sin(pi y)
    u = -np.pi * A * np.sin(np.pi * f) * np.cos(np.pi * y)
    v = np.pi * A * np.cos(np.pi * f) * np.sin(np.pi * y) * dfdx

    return u, v


def rk4_step(x, y, t, dt, velocity_func):
    """
    Perform one time-step of 4th-order Runge-Kutta integration for 2D particle positions.

    Parameters
    ----------
    x, y : ndarray
        Current particle positions (arrays of the same shape).
    t : float
        Current time.
    dt : float
        Time step.
    velocity_func : callable
        Function that returns (u, v) given (x, y, t).

    Returns
    -------
    x_next, y_next : ndarray
        Particle positions at time t + dt
    """
    # k1
    u1, v1 = velocity_func(x, y, t)
    k1x = dt * u1
    k1y = dt * v1

    # k2
    u2, v2 = velocity_func(x + 0.5 * k1x, y + 0.5 * k1y, t + 0.5 * dt)
    k2x = dt * u2
    k2y = dt * v2

    # k3
    u3, v3 = velocity_func(x + 0.5 * k2x, y + 0.5 * k2y, t + 0.5 * dt)
    k3x = dt * u3
    k3y = dt * v3

    # k4
    u4, v4 = velocity_func(x + k3x, y + k3y, t + dt)
    k4x = dt * u4
    k4y = dt * v4

    x_next = x + (k1x + 2 * k2x + 2 * k3x + k4x) / 6.0
    y_next = y + (k1y + 2 * k2y + 2 * k3y + k4y) / 6.0

    return x_next, y_next


def compute_eulerian_field(nx=20, ny=10, t=0.0):
    """
    Compute the Eulerian velocity field on a 2D grid at time t.
    """
    x = np.linspace(0, 2, nx)
    y = np.linspace(0, 1, ny)
    X, Y = np.meshgrid(x, y)
    U, V = double_gyre_velocity(X, Y, t)
    return X, Y, U, V


def compute_lagrangian_trajectories(
    num_particles=NUM_PARTICLES, num_steps=NUM_STEPS, dt=DT, seed=SEED
):
    """
    Compute Lagrangian trajectories using 4th-order Runge-Kutta in the Double Gyre.

    Returns an array of shape (num_particles, num_steps + 1, 2).
    """
    # Random (seeded) initial positions in the domain [0,2]x[0,1]
    rng = np.random.default_rng(seed=seed)
    x0 = 2.0 * rng.random(num_particles)
    y0 = 1.0 * rng.random(num_particles)

    trajectories = np.zeros((num_particles, num_steps + 1, 2))
    trajectories[:, 0, 0] = x0
    trajectories[:, 0, 1] = y0

    # Time integration
    t = 0.0
    for n in range(num_steps):
        x_current = trajectories[:, n, 0]
        y_current = trajectories[:, n, 1]

        x_next, y_next = rk4_step(
            x_current, y_current, t, dt, velocity_func=double_gyre_velocity
        )

        trajectories[:, n + 1, 0] = x_next
        trajectories[:, n + 1, 1] = y_next
        t += dt

    return trajectories


def make_figure(num_steps=NUM_STEPS, dt=DT):
    """Build the side-by-side Eulerian / Lagrangian figure."""
    # --- Eulerian field at t=0 ---
    X, Y, U, V = compute_eulerian_field(nx=20, ny=15, t=0.0)

    # --- Lagrangian trajectories ---
    trajectories = compute_lagrangian_trajectories(num_steps=num_steps, dt=dt)

    fig, (ax_euler, ax_lagrange) = plt.subplots(1, 2, figsize=(12, 3.9), sharey=True)
    ax_euler.quiver(X, Y, U, V, color=C.blue, width=0.004)
    ax_euler.set_title("Eulerian: velocity at fixed points, t = 0")
    for path in trajectories:
        color = C.blue if path[0, 0] < 1 else C.orange
        ax_lagrange.plot(path[:, 0], path[:, 1], color=color, lw=1)
        ax_lagrange.plot(*path[0], "o", ms=5, color=color)
    ax_lagrange.set_title(f"Lagrangian: twenty particles, 0 ≤ t ≤ {num_steps * dt:g}")
    for ax in (ax_euler, ax_lagrange):
        ax.set(xlabel="x", xlim=(-0.04, 2.04), ylim=(-0.04, 1.04), aspect="equal")
        ax.grid(False)
    ax_euler.set_ylabel("y")
    fig.tight_layout()
    return fig


def air_temperature(x, t):
    """Temperature [°C] of an air stream that crosses from cold sea to warm land.

    The warm-up happens around x = 60 m, and everything cools by 0.02 K/s.
    """
    return 18.0 + 4.0 * np.tanh((x - 60.0) / 20.0) - 0.02 * t


def plot_moving_probe(speed=AIR_SPEED):
    """The same temperature field read by a mast and by a balloon."""
    t = np.linspace(0, 60, 200)
    x = np.linspace(0, 120, 200)
    field = air_temperature(x[:, None], t[None, :])
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.3))
    filled = left.contourf(t, x, field, 12, cmap=BLUES)
    fig.colorbar(filled, ax=left, label="temperature [°C]")
    for position, color, name in (
        (np.full_like(t, 60.0), C.aqua, "mast at x = 60 m"),
        (speed * t, C.orange, f"balloon drifting at {speed:g} m/s"),
    ):
        left.plot(t, position, color=color, lw=3)
        right.plot(t, air_temperature(position, t), color=color, lw=3, label=name)
    left.set(xlabel="time [s]", ylabel="position x [m]", title="One field, two routes")
    left.grid(False)
    right.set(
        xlabel="time [s]",
        ylabel="reading [°C]",
        title="The mast cools, the balloon warms",
        ylim=(12, 24),
    )
    right.legend(loc="upper left")
    fig.tight_layout()
    return fig


def gusty_wind_lines(now, wind=WIND_SPEED, gust=GUST_SPEED, period=GUST_PERIOD):
    """Lines through the origin at time ``now`` in u = wind, v = gust cos(omega t).

    Returns the streamline, the pathline of the particle released at t = 0 and the
    streakline of particles released from 0 to ``now``, each as (x, y).
    """
    omega = 2 * np.pi / period
    time = np.linspace(0, now, 300)
    path = wind * time, gust / omega * np.sin(omega * time)
    age = now - time
    streak = (
        wind * age,
        gust / omega * (np.sin(omega * now) - np.sin(omega * time)),
    )
    stream = path[0], gust * np.cos(omega * now) / wind * path[0]
    return stream, path, streak


def plot_lines(now=12.5):
    """Streamline, pathline and streakline from one chimney at one instant."""
    fig, ax = plt.subplots(figsize=(9, 4.4))
    names = ("streamline now", "pathline of the first puff", "streakline: the smoke")
    styles = zip(gusty_wind_lines(now), names, (C.aqua, C.blue, C.orange))
    for (x, y), name, color in styles:
        ax.plot(x, y, color=color, label=name, lw=3 if color == C.orange else 2)
    ax.plot(0, 0, "o", color=C.ink, ms=9, zorder=5)
    ax.text(-0.4, -0.75, "source", ha="right", color=C.ink)
    ax.set(
        xlabel="x [m]",
        ylabel="y [m]",
        title=f"Same wind, same instant (t = {now:g} s), three different lines",
        xlim=(-3, 26),
        ylim=(-5, 7),
    )
    ax.legend(loc="upper right")
    return fig


def deform(points, gradient, time):
    """Positions after ``time`` of points carried by the linear flow u = A x."""
    return points @ expm(np.asarray(gradient, float) * time).T


def plot_fluid_element():
    """A square of fluid under pure strain, pure rotation and simple shear."""
    cases = [
        ("Strain", [[0.5, 0], [0, -0.5]], C.blue),
        ("Rotation", [[0, 0.5], [-0.5, 0]], C.aqua),
        ("Shear = strain + rotation", [[0, 1.0], [0, 0]], C.orange),
    ]
    grid = np.linspace(-1.9, 1.9, 9)
    X, Y = np.meshgrid(grid, grid)
    square = np.array([[-1, -1], [1, -1], [1, 1], [-1, 1], [-1, -1]]) * 0.8
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.3))
    for ax, (name, gradient, color) in zip(axes, cases):
        A = np.array(gradient)
        ax.quiver(
            X, Y, A[0, 0] * X + A[0, 1] * Y, A[1, 0] * X + A[1, 1] * Y,
            color="#b8b8b8", width=0.005,
        )  # fmt: skip
        ax.plot(*square.T, "--", color=C.gray, lw=1.5)
        after = deform(square, A, 0.9)
        ax.fill(*after.T, color=color, alpha=0.25)
        ax.plot(*after.T, color=color)
        for diagonal in (square[[0, 2]], square[[1, 3]]):
            ax.plot(*deform(diagonal, A, 0.9).T, color=color, lw=1)
        ax.set(xlim=(-2.2, 2.2), ylim=(-2.2, 2.2), aspect="equal", title=name)
        ax.set(xticks=[], yticks=[])
        ax.grid(False)
    fig.tight_layout()
    return fig


def paddle_track(start, turn_rate, spin_rate, times):
    """Positions and orientations of a paddle on a circular streamline.

    ``turn_rate`` is the angular velocity of its travel round the centre and
    ``spin_rate`` = vorticity/2 that of its own rotation.
    """
    angle = turn_rate * times
    c, s = np.cos(angle), np.sin(angle)
    x = c * start[0] - s * start[1]
    y = s * start[0] + c * start[1]
    return np.stack([x, y], axis=1), spin_rate * times


def plot_paddles():
    """Paddles carried by a rigidly rotating fluid and by a free vortex."""
    fig, axes = plt.subplots(1, 2, figsize=(10, 5))
    quarter = np.arange(8) * np.pi / 4  # eight instants of one revolution
    cases = (
        ("Rigid rotation: the paddle spins", 1.0, C.blue),
        ("Free vortex: it circles without spinning", 0.0, C.orange),
    )
    ring = np.linspace(0, 2 * np.pi, 200)
    for ax, (title, spin, color) in zip(axes, cases):
        for radius in (0.5, 1.0, 1.5):
            ax.plot(radius * np.cos(ring), radius * np.sin(ring), color=C.light, lw=1.2)
        positions, tilt = paddle_track((1.0, 0.0), 1.0, spin, quarter)
        for (x, y), a in zip(positions, tilt):
            for k, shade in ((0, C.red), (1, color)):  # mark one of the two blades
                d = 0.2 * np.array(
                    [np.cos(a + k * np.pi / 2), np.sin(a + k * np.pi / 2)]
                )
                ax.plot(
                    [x - d[0], x + d[0]], [y - d[1], y + d[1]], color=shade, lw=3.5,
                    solid_capstyle="round",
                )  # fmt: skip
        ax.annotate(
            "", (1.5 * np.cos(0.55), 1.5 * np.sin(0.55)), (1.5, 0),
            arrowprops={
                "arrowstyle": "-|>", "color": C.gray,
                "connectionstyle": "arc3,rad=0.14",
            },
        )  # fmt: skip
        ax.plot(0, 0, "+", color=C.gray, ms=12)
        ax.set(xlim=(-1.7, 1.7), ylim=(-1.7, 1.7), aspect="equal", title=title)
        ax.axis("off")
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    parser.add_argument(
        "--steps",
        type=positive_int,
        default=NUM_STEPS,
        metavar="N",
        help=f"number of RK4 time steps (default {NUM_STEPS})",
    )
    args = parser.parse_args(argv)

    use_note_style()
    figures = {
        "eulerian_lagrangian_flows.png": make_figure(num_steps=args.steps),
        "moving_probe.png": plot_moving_probe(),
        "streamlines_pathlines_streaklines.png": plot_lines(),
        "fluid_element.png": plot_fluid_element(),
        "vorticity_paddles.png": plot_paddles(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
