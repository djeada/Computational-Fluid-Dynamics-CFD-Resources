"""Impulse and impact: the same momentum taken away quickly or slowly, and collisions.

The first figure compares half-sine force pulses that stop the same person from
50 km/h in 100 ms and in 30 ms. The area below both curves, the impulse, is the
same. The second figure shows the outcome of a head-on collision with a body at
rest against the mass ratio, for a perfectly elastic and a perfectly plastic
impact, and the share of the kinetic energy that is lost.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

PERSON_MASS = 75.0  # (kg)
CRASH_SPEED = 50.0 / 3.6  # (m/s)
STOP_TIMES = (0.100, 0.030)  # illustrative: held by the belt, hitting the dashboard (s)


def half_sine_pulse(t, impulse, duration):
    """Force (N) of a half-sine pulse with the given impulse (N s) and duration (s)."""
    t = np.asarray(t, dtype=float)
    inside = (t >= 0.0) & (t <= duration)
    peak = np.pi * impulse / (2.0 * duration)
    return np.where(inside, peak * np.sin(np.pi * t / duration), 0.0)


def stopping_length(speed, duration):
    """Distance covered while a half-sine pulse brings a body from speed to rest (m)."""
    return 0.5 * speed * duration


def collide(m_a, m_b, v_a, v_b, e):
    """Velocities after a central impact with coefficient of restitution e."""
    total = m_a + m_b
    v_centre = (m_a * v_a + m_b * v_b) / total
    gap = e * (v_a - v_b)
    return v_centre - m_b / total * gap, v_centre + m_a / total * gap


def energy_loss(m_a, m_b, v_a, v_b, e):
    """Kinetic energy lost in the impact (J)."""
    return 0.5 * m_a * m_b / (m_a + m_b) * (1.0 - e**2) * (v_a - v_b) ** 2


def plot_pulses():
    """Two pulses with equal area."""
    impulse = PERSON_MASS * CRASH_SPEED
    fig, ax = plt.subplots(figsize=(8.5, 4.6))
    t = np.linspace(0.0, 0.12, 1201)
    labels = ("held by the belt", "stopped by the dashboard")
    for duration, color, label in zip(STOP_TIMES, (C.blue, C.red), labels):
        force = half_sine_pulse(t, impulse, duration) / 1e3
        ax.fill_between(1e3 * t, force, color=color, alpha=0.15, lw=0)
        ax.plot(1e3 * t, force, color=color)
        ax.text(
            1e3 * duration * (0.78 if color == C.red else 0.72),
            0.8 * force.max(),
            f"{label}\n{1e3 * duration:.0f} ms, {force.max():.0f} kN",
            color=color,
        )
    ax.set(
        xlabel="time (ms)",
        ylabel="force on the person (kN)",
        title=f"Equal areas: {impulse:.0f} N·s each",
        xlim=(0.0, 120.0),
        ylim=(0.0, None),
    )
    fig.tight_layout()
    return fig


def plot_outcomes():
    """Velocities after the impact and the energy lost, against the mass ratio."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.0, 4.6))
    ratio = np.logspace(-2, 2, 401)  # m_B / m_A
    a1, b1 = collide(1.0, ratio, 1.0, 0.0, 1.0)
    _, both = collide(1.0, ratio, 1.0, 0.0, 0.0)
    left.semilogx(ratio, b1, color=C.orange, label="B, elastic")
    left.semilogx(ratio, both, "--", color=C.gray, label="both, stuck together")
    left.semilogx(ratio, a1, color=C.blue, label="A, elastic")
    left.axhline(0.0, color=C.gray, lw=0.8)
    left.plot(1.0, 0.0, "o", color=C.blue, ms=7)
    left.text(1.15, 0.08, "A stops", color=C.blue)
    left.set(
        ylabel="velocity after / speed of A before",
        title="A heavy A pushes on, a light A bounces back",
        ylim=(-1.1, 2.4),
    )
    left.legend(loc="upper right", fontsize=11)
    for e, color in ((0.0, C.red), (0.5, C.orange), (0.8, C.aqua)):
        share = energy_loss(1.0, ratio, 1.0, 0.0, e) / 0.5
        right.semilogx(ratio, 100.0 * share, color=color, label=f"e = {e:g}")
    right.set(
        ylabel="kinetic energy lost (%)",
        title="A heavy target takes the most",
        ylim=(0.0, 105.0),
    )
    right.legend(loc="upper left", fontsize=11)
    for ax in (left, right):
        ax.set(
            xlabel="mass of B, at rest / mass of A",
            xlim=(1e-2, 1e2),
            xticks=[0.01, 0.1, 1, 10, 100],
            xticklabels=["0.01", "0.1", "1", "10", "100"],
        )
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    impulse = PERSON_MASS * CRASH_SPEED
    for duration in STOP_TIMES:
        peak = half_sine_pulse(duration / 2.0, impulse, duration)
        print(
            f"stop in {1e3 * duration:.0f} ms: mean {impulse / duration / 1e3:.1f} kN, "
            f"peak {peak / 1e3:.1f} kN, {peak / PERSON_MASS / 9.81:.0f} g, "
            f"over {stopping_length(CRASH_SPEED, duration):.2f} m"
        )
    v_a, v_b = collide(2.0, 3.0, 6.0, 0.0, 0.7)
    lost = energy_loss(2.0, 3.0, 6.0, 0.0, 0.7)
    print(
        f"2 kg at 6 m/s on 3 kg, e = 0.7: {v_a:.2f}, {v_b:.2f} m/s, {lost:.1f} J lost"
    )
    finish_figures(
        {"force_pulses.png": plot_pulses(), "collision_outcomes.png": plot_outcomes()},
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
