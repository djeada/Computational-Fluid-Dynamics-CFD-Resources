"""Fanno and Rayleigh flow: how friction and heating drive a duct flow to Mach 1.

The figures show both processes on a temperature-entropy diagram, a normal shock
as the jump between the two points the lines share, the Mach number and pressure
along pipes of three lengths, and a stream heated until it chokes.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

GAMMA = 1.4  # ratio of specific heats (air) [-]
R = 287.0  # gas constant of air [J/(kg K)]
CP = GAMMA * R / (GAMMA - 1)  # specific heat at constant pressure [J/(kg K)]
T0 = 305.4  # total temperature of the pipe's reservoir [K]
P0 = 212.9e3  # total pressure of the pipe's reservoir [Pa]
FRICTION = 0.4  # f_D/D = 4f/D of the pipe (f_D = 0.02, D = 0.05 m) [1/m]
COMBUSTOR_MACH = 0.2  # entry of the heated duct [-]
COMBUSTOR_T0 = 403.2  # total temperature there [K]


def total_ratios(mach, gamma=GAMMA):
    """T0/T and p0/p."""
    ratio = 1 + 0.5 * (gamma - 1) * np.asarray(mach, dtype=float) ** 2
    return ratio, ratio ** (gamma / (gamma - 1))


def entropy(temperature, pressure, gamma=GAMMA):
    """Entropy change over R from temperature and pressure ratios."""
    return gamma / (gamma - 1) * np.log(temperature) - np.log(pressure)


def fanno(mach, gamma=GAMMA):
    """Fanno ratios to the sonic state: length 4 f L*/D, T, p, rho, p0 and s/R."""
    m = np.asarray(mach, dtype=float)
    temperature = (gamma + 1) / (2 + (gamma - 1) * m**2)
    pressure = np.sqrt(temperature) / m
    total = pressure * total_ratios(m, gamma)[1] / total_ratios(1.0, gamma)[1]
    length = (1 - m**2) / (gamma * m**2)
    length = length + (gamma + 1) / (2 * gamma) * np.log(m**2 * temperature)
    return {
        "length": length,
        "T": temperature,
        "p": pressure,
        "rho": pressure / temperature,
        "p0": total,
        "s": entropy(temperature, pressure, gamma),
    }


def rayleigh(mach, gamma=GAMMA):
    """Rayleigh ratios to the sonic state: T0, T, p, rho, p0 and s/R."""
    m = np.asarray(mach, dtype=float)
    pressure = (1 + gamma) / (1 + gamma * m**2)
    temperature = (m * pressure) ** 2
    t_ratio, p_ratio = total_ratios(m, gamma)
    t_sonic, p_sonic = total_ratios(1.0, gamma)
    return {
        "T0": temperature * t_ratio / t_sonic,
        "T": temperature,
        "p": pressure,
        "rho": pressure / temperature,
        "p0": pressure * p_ratio / p_sonic,
        "s": entropy(temperature, pressure, gamma),
    }


def invert(relation, key, value, supersonic=False):
    """Mach number at which relation(M)[key] equals value on one branch."""
    ends = (1.0, 1e4) if supersonic else (1e-4, 1.0)
    return brentq(lambda m: float(relation(m)[key]) - value, *ends, xtol=1e-13)


def heated_mach(mach, heat, total_temperature, supersonic=False):
    """Mach number after adding heat [J/kg]; raises ValueError beyond choking."""
    ratio = rayleigh(mach)["T0"] * (1 + heat / (CP * total_temperature))
    if ratio > 1:
        raise ValueError("thermally choked: the duct cannot take this much heat")
    return invert(rayleigh, "T0", ratio, supersonic)


def maximum_heat(mach, total_temperature):
    """Heat [J/kg] that brings a stream of given M and T0 [K] to Mach 1."""
    return CP * total_temperature * (1 / rayleigh(mach)["T0"] - 1)


def pipe_profile(inlet_mach, length, n=400):
    """Position [m], Mach number and pressure [Pa] along the pipe."""
    start = float(fanno(inlet_mach)["length"])
    end = start - FRICTION * length
    if end < -1e-9:
        raise ValueError("the pipe is longer than the choking length")
    last = 1.0 if end < 1e-9 else invert(fanno, "length", end)
    mach = np.linspace(inlet_mach, last, n)
    ratios = fanno(mach)
    inlet_pressure = P0 / total_ratios(inlet_mach)[1]
    return (
        (start - ratios["length"]) / FRICTION,
        mach,
        inlet_pressure * ratios["p"] / ratios["p"][0],
    )


def arrow(ax, s, temperature, k, color):
    """Arrowhead at point k of a curve, pointing along it."""
    ax.annotate(
        "", (s[k + 1], temperature[k + 1]), (s[k], temperature[k]),
        arrowprops={"arrowstyle": "-|>", "color": color, "mutation_scale": 20},
    )  # fmt: skip


def plot_ts():
    """Fanno and Rayleigh lines with the direction friction and heating take."""
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.8), sharex=True)
    slow, fast = np.geomspace(0.01, 1, 400), np.geomspace(8, 1, 400)
    cases = ((fanno, "Friction (Fanno line)"), (rayleigh, "Heating (Rayleigh line)"))
    for ax, (relation, title) in zip(axes, cases, strict=True):
        for mach, color, name in (
            (slow, C.blue, "subsonic"),
            (fast, C.orange, "supersonic"),
        ):
            state = relation(mach)
            ax.plot(state["s"], state["T"], color=color, label=name)
            arrow(ax, state["s"], state["T"], np.searchsorted(state["s"], -1.4), color)
        ax.plot(0, 1, "o", color=C.ink, ms=7)
        ax.annotate(
            "M = 1", (0, 1), (0.0, 0.55), ha="center", color=C.ink,
            arrowprops={"arrowstyle": "-", "color": C.gray},
        )  # fmt: skip
        ax.set(
            xlabel=r"entropy $(s - s^*)/R$", title=title,
            xlim=(-3.6, 0.35), ylim=(0, 1.32),
        )  # fmt: skip
    peak = rayleigh(1 / np.sqrt(GAMMA))
    axes[1].plot(peak["s"], peak["T"], "o", color=C.red, ms=7)
    axes[1].text(peak["s"], peak["T"] + 0.05, "hottest: M = 0.845", ha="right")
    axes[0].set_ylabel(r"temperature $T/T^*$")
    axes[0].legend(loc="lower left", bbox_to_anchor=(0, 0.42))
    fig.tight_layout()
    return fig


def plot_shock():
    """The two lines through one Mach 2 state cross again behind the shock."""
    fig, ax = plt.subplots(figsize=(8, 5))
    mach = np.concatenate([np.linspace(0.05, 1, 400), np.linspace(1, 3.2, 300)])
    for relation, color, name in (
        (fanno, C.blue, r"Fanno line: same $\rho V$ and $h_0$"),
        (rayleigh, C.orange, r"Rayleigh line: same $\rho V$ and $p + \rho V^2$"),
    ):
        state, start = relation(mach), relation(2.0)
        ax.plot(
            state["s"] - start["s"], state["T"] / start["T"], color=color, label=name
        )
    behind = (1 + 0.2 * 4) / (1.4 * 4 - 0.2)
    jump = fanno(np.sqrt(behind))
    s2 = jump["s"] - fanno(2.0)["s"]
    t2 = jump["T"] / fanno(2.0)["T"]
    ax.annotate(
        "", (s2, t2), (0, 1), zorder=5,
        arrowprops={"arrowstyle": "-|>", "color": C.red, "lw": 2, "ls": "--",
                    "mutation_scale": 18, "shrinkA": 4, "shrinkB": 5},
    )  # fmt: skip
    ax.plot([0, s2], [1, t2], "o", color=C.ink, ms=8, zorder=6)
    ax.text(0.03, 0.9, r"ahead: $M_1 = 2$")
    ax.text(s2, t2 + 0.2, r"behind: $M_2 = 0.577$", ha="center")
    ax.text(0.2, 1.24, "shock", color=C.red, ha="left")
    ax.set(
        xlabel=r"entropy rise $(s - s_1)/R$",
        ylabel=r"temperature $T/T_1$",
        xlim=(-0.9, 0.75),
        ylim=(0.4, 2.45),
        title="A shock jumps between the two points the lines share",
    )
    ax.legend(loc="upper left", fontsize=11)
    return fig


def plot_pipe():
    """The pipe of the worked example at three lengths."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.4), sharex=True)
    limit = float(fanno(0.3)["length"]) / FRICTION
    slower = invert(fanno, "length", FRICTION * 20.0)
    for inlet, length, color, name in (
        (0.3, 8.0, C.aqua, "8 m: not choked"),
        (0.3, limit, C.blue, f"{limit:.2f} m: just choked"),
        (slower, 20.0, C.orange, "20 m: choked, less flow"),
    ):
        x, mach, pressure = pipe_profile(inlet, length)
        width = 6 if length == 8.0 else 2  # it lies under the longer pipe's curve
        left.plot(x, mach, color=color, lw=width, label=name)
        right.plot(x, 1e-3 * pressure, color=color, lw=width)
        left.plot(x[-1], mach[-1], "o", color=color)
        right.plot(x[-1], 1e-3 * pressure[-1], "o", color=color)
    left.axhline(1, color=C.gray, ls=":", lw=1)
    left.set(ylabel="Mach number M", ylim=(0, 1.08), title="Friction speeds up the air")
    right.set(
        ylabel="pressure p [kPa]", ylim=(0, 215), title="The pressure drops ever faster"
    )
    left.legend(loc="lower right", fontsize=11)
    for ax in (left, right):
        ax.set(xlabel="distance along the pipe x [m]", xlim=(0, 20.6))
    fig.tight_layout()
    return fig


def plot_heating():
    """The combustor of the worked example, heated until it chokes."""
    limit = maximum_heat(COMBUSTOR_MACH, COMBUSTOR_T0)
    heat = np.linspace(0, limit * (1 - 1e-12), 400)
    mach = np.array([heated_mach(COMBUSTOR_MACH, q, COMBUSTOR_T0) for q in heat])
    state, start = rayleigh(mach), rayleigh(COMBUSTOR_MACH)
    total = COMBUSTOR_T0 * state["T0"] / start["T0"]
    static = total / total_ratios(mach)[0]
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.4), sharex=True)
    left.plot(1e-3 * heat, total, color=C.blue, label=r"total temperature $T_0$")
    left.plot(1e-3 * heat, static, color=C.orange, label=r"static temperature $T$")
    peak = rayleigh(1 / np.sqrt(GAMMA))["T0"] / start["T0"]
    peak = 1e-3 * CP * COMBUSTOR_T0 * (peak - 1)  # heat at the highest T [kJ/kg]
    left.plot(peak, static.max(), "o", color=C.red)
    left.annotate(
        f"M = {1 / np.sqrt(GAMMA):.3f}", (peak, static.max()), (1200, 2230),
        color=C.ink,
        arrowprops={"arrowstyle": "-", "color": C.gray},
    )  # fmt: skip
    left.set(ylabel="temperature [K]", ylim=(0, 2700), title="Hotter, then cooler")
    left.legend(loc="lower right", fontsize=11)
    right.plot(1e-3 * heat, mach, color=C.violet, label="Mach number M")
    right.plot(
        1e-3 * heat, state["p0"] / start["p0"], color=C.red,
        label=r"total pressure $p_0/p_{01}$",
    )  # fmt: skip
    right.set(ylim=(0, 1.05))
    right.set_title(f"Choked at {1e-3 * limit:.0f} kJ/kg")
    right.legend(loc="lower right", fontsize=11)
    for ax in (left, right):
        ax.set(xlabel="heat added q [kJ/kg]", xlim=(0, 2000))
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    exit_mach = invert(fanno, "length", fanno(0.3)["length"] - FRICTION * 8.0)
    limit = float(fanno(0.3)["length"]) / FRICTION
    print(f"Fanno: M = 0.3 chokes after {limit:.2f} m; M = {exit_mach:.4f} after 8 m")
    mach = heated_mach(COMBUSTOR_MACH, 8e5, COMBUSTOR_T0)
    heat = 1e-3 * maximum_heat(COMBUSTOR_MACH, COMBUSTOR_T0)
    print(f"Rayleigh: 800 kJ/kg gives M = {mach:.4f}; choking at {heat:.1f} kJ/kg")
    figures = {
        "fanno_rayleigh_ts.png": plot_ts(),
        "shock_on_both_lines.png": plot_shock(),
        "fanno_pipe.png": plot_pipe(),
        "rayleigh_heating.png": plot_heating(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
