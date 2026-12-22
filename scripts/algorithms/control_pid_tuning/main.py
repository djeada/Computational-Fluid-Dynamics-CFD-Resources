"""PID tuning of a first-order-plus-dead-time process: Ziegler-Nichols against SIMC, and integrator windup.

The process is an electrically heated water stream whose outlet temperature
responds to heater power as G(s) = K exp(-theta s) / (tau s + 1). Three
controllers are tuned from the model: Ziegler-Nichols PID from the step-response
(reaction-curve) table, Ziegler-Nichols PID from the ultimate gain and period,
and the SIMC PI rule of Skogestad (2003) with tau_c = theta. Each closed loop is
simulated in discrete time for a set-point step and a load disturbance, and its
gain margin, phase margin and peak sensitivity are computed. Further figures show
what the P, I and D terms do one at a time, a set-point step with the heater
power limited, with and without back-calculation anti-windup, and the effect of
the derivative filter on a noisy measurement. A relay test estimates the
ultimate gain and period without a model.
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

PROCESS_GAIN = 2.0  # K, outlet temperature rise per heater power (K/kW)
TIME_CONSTANT = 10.0  # tau, mixing-volume time constant (s)
DEAD_TIME = 3.0  # theta, transport delay from heater to sensor (s)
DT = 0.01  # controller sample time and simulation step (s)
T_END = 120.0  # simulated time per run (s)
DERIVATIVE_FILTER_N = 10.0  # N, derivative filter T_f = T_d / N
SETPOINT_STEP = 1.0  # set-point change (K)
LOAD_STEP = -0.5  # load disturbance at the process input (kW), e.g. colder inflow
U_MAX = 0.65  # heater power limit for the windup study (kW); steady state needs 0.5
U_MIN = 0.0  # heater cannot cool (kW)
RELAY = 0.5  # amplitude of the relay test (kW)
NOISE = 0.01  # standard deviation of the synthetic sensor noise (K)


def ultimate_gain_period(k=PROCESS_GAIN, tau=TIME_CONSTANT, theta=DEAD_TIME):
    """Ultimate gain and period of the FOPDT process under proportional control.

    The phase arctan(w tau) + w theta reaches 180 deg at w_u; K_u = 1/|G(j w_u)|.
    """
    w_u = brentq(lambda w: np.arctan(w * tau) + w * theta - np.pi, 1e-6, np.pi / theta)
    k_u = np.sqrt(1.0 + (w_u * tau) ** 2) / k
    return k_u, 2.0 * np.pi / w_u


def zn_step_pid(k=PROCESS_GAIN, tau=TIME_CONSTANT, theta=DEAD_TIME):
    """Ziegler-Nichols reaction-curve PID: Kc = 1.2 tau/(K theta), Ti = 2 theta, Td = theta/2."""
    return {"kc": 1.2 * tau / (k * theta), "ti": 2.0 * theta, "td": 0.5 * theta}


def zn_ultimate_pid(k=PROCESS_GAIN, tau=TIME_CONSTANT, theta=DEAD_TIME):
    """Ziegler-Nichols ultimate-gain PID: Kc = 0.6 Ku, Ti = Tu/2, Td = Tu/8."""
    k_u, t_u = ultimate_gain_period(k, tau, theta)
    return {"kc": 0.6 * k_u, "ti": t_u / 2.0, "td": t_u / 8.0}


def simc_pi(k=PROCESS_GAIN, tau=TIME_CONSTANT, theta=DEAD_TIME, tau_c=None):
    """SIMC PI (Skogestad 2003): Kc = tau/(K (tau_c + theta)), Ti = min(tau, 4 (tau_c + theta))."""
    tau_c = theta if tau_c is None else tau_c
    return {
        "kc": tau / (k * (tau_c + theta)),
        "ti": min(tau, 4.0 * (tau_c + theta)),
        "td": 0.0,
    }


def controller_response(omega, gains, n=DERIVATIVE_FILTER_N):
    """C(j omega) of the ideal-form PID with a first-order derivative filter."""
    s = 1j * np.asarray(omega, dtype=float)
    td = gains["td"]
    deriv = td * s / (1.0 + td / n * s) if td > 0 else 0.0
    return gains["kc"] * (1.0 + 1.0 / (gains["ti"] * s) + deriv)


def process_response(omega, k=PROCESS_GAIN, tau=TIME_CONSTANT, theta=DEAD_TIME):
    s = 1j * np.asarray(omega, dtype=float)
    return k * np.exp(-theta * s) / (tau * s + 1.0)


def loop_margins(gains):
    """Gain margin, phase margin (deg) and peak sensitivity M_s of C G.

    A margin is infinite when the loop has no crossover of its kind.
    """
    omega = np.logspace(-3, 1.5, 200000)
    loop = controller_response(omega, gains) * process_response(omega)
    mag = np.abs(loop)
    phase = np.unwrap(np.angle(loop))
    i_gc = np.nonzero((mag[:-1] >= 1.0) & (mag[1:] < 1.0))[0]
    i_pc = np.nonzero((phase[:-1] > -np.pi) & (phase[1:] <= -np.pi))[0]
    return {
        "gm": 1.0 / mag[i_pc[0]] if i_pc.size else np.inf,
        "pm": 180.0 + np.degrees(phase[i_gc[0]]) if i_gc.size else np.inf,
        "ms": np.max(1.0 / np.abs(1.0 + loop)),
    }


def simulate(
    gains,
    setpoint=SETPOINT_STEP,
    load=0.0,
    t_load=0.0,
    u_limits=(-np.inf, np.inf),
    anti_windup=True,
    t_end=T_END,
    dt=DT,
    k=PROCESS_GAIN,
    tau=TIME_CONSTANT,
    theta=DEAD_TIME,
    noise=None,
    filter_n=DERIVATIVE_FILTER_N,
):
    """Discrete-time closed loop of the PID and the FOPDT process.

    The process is discretized exactly for a zero-order hold,
    y[k+1] = a y[k] + K (1 - a) v[k - d] with a = exp(-dt/tau), where v is the
    applied heater power plus the load and d = theta/dt samples. The PID acts
    on the error in P and I and on the measurement in D (no derivative kick),
    with derivative filter T_f = T_d / N. With anti_windup the integrator uses
    back-calculation with tracking time T_t = sqrt(T_i T_d) (T_t = T_i / 2
    for a PI controller). `noise` holds one measurement error (K) per sample.

    Returns t, y, the command u before saturation and the applied u.
    """
    n = int(round(t_end / dt))
    delay = int(round(theta / dt))
    a = np.exp(-dt / tau)
    kc, ti, td = gains["kc"], gains["ti"], gains["td"]
    tf = td / filter_n
    t_track = np.sqrt(ti * td) if td > 0 else 0.5 * ti
    t = np.arange(n + 1) * dt
    y = np.zeros(n + 1)
    u_cmd = np.zeros(n + 1)
    u_app = np.zeros(n + 1)
    v_hist = np.zeros(n + 1 + delay)  # v_hist[i + delay] is the input at step i
    integral = 0.0
    deriv = 0.0
    noise = np.zeros(n + 1) if noise is None else noise
    y_prev = noise[0]
    for i in range(n + 1):
        measured = y[i] + noise[i]
        e = setpoint - measured
        if td > 0:
            deriv = (tf * deriv - kc * td * (measured - y_prev)) / (tf + dt)
        u = kc * e + integral + deriv
        u_sat = min(max(u, u_limits[0]), u_limits[1])
        integral += kc * dt / ti * e
        if anti_windup:
            integral += dt / t_track * (u_sat - u)
        u_cmd[i], u_app[i] = u, u_sat
        v_hist[i + delay] = u_sat + (load if t[i] >= t_load else 0.0)
        y_prev = measured
        if i < n:
            y[i + 1] = a * y[i] + k * (1.0 - a) * v_hist[i]
    return t, y, u_cmd, u_app


def step_metrics(t, y, target, band=0.02):
    """Overshoot (%) and 2 % settling time of a set-point response."""
    overshoot = 100.0 * max(0.0, (y.max() - target) / target)
    outside = np.nonzero(np.abs(y - target) > band * abs(target))[0]
    settling = (
        t[outside[-1] + 1] if outside.size and outside[-1] + 1 < t.size else np.nan
    )
    return overshoot, settling


def iae(t, y, target):
    """Integral of the absolute error."""
    return np.trapezoid(np.abs(target - y), t)


def relay_test(amplitude=RELAY, t_end=100.0, dt=DT):
    """Replace the controller by an on-off relay; returns (t, y, K_u, T_u) as estimated.

    The describing function of the relay gives K_u = 4 d / (pi a) from the
    amplitude a of the limit cycle; T_u is its period.
    """
    n, delay = int(round(t_end / dt)), int(round(DEAD_TIME / dt))
    decay = np.exp(-dt / TIME_CONSTANT)
    y, u = np.zeros(n + 1), np.zeros(n + 1)
    for i in range(n):
        u[i] = amplitude if y[i] <= 0 else -amplitude
        late = u[i - delay] if i >= delay else 0.0
        y[i + 1] = decay * y[i] + PROCESS_GAIN * (1 - decay) * late
    t = np.arange(n + 1) * dt
    last = y[n // 2 :]
    rising = np.nonzero((last[:-1] <= 0) & (last[1:] > 0))[0]
    period = np.diff(rising).mean() * dt
    size = 0.5 * (last.max() - last.min())
    return t, y, 4 * amplitude / (np.pi * size), period


def tunings():
    return {
        "Ziegler-Nichols step PID": zn_step_pid(),
        "Ziegler-Nichols ultimate PID": zn_ultimate_pid(),
        r"SIMC PI ($\tau_c = \theta$)": simc_pi(),
    }


def make_figure(results):
    """Set-point and load responses of the three tunings."""
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 4.8))
    names = ("Ziegler–Nichols, step", "Ziegler–Nichols, ultimate", "SIMC")
    for name, res, color in zip(names, results.values(), (C.red, C.orange, C.blue)):
        ax.plot(res["sp"][0], res["sp"][1], color=color, label=name)
        bx.plot(res["ld"][0], res["ld"][1], color=color, label=name)
    ax.axhline(SETPOINT_STEP, color=C.gray, lw=1, ls=":")
    bx.axhline(0.0, color=C.gray, lw=1, ls=":")
    ax.set(
        xlim=(0, 60),
        ylim=(0, 1.7),
        xlabel="time [s]",
        ylabel="temperature change [K]",
        title="Asked for 1 K more: SIMC is calm",
    )
    bx.set(
        xlim=(0, 60),
        ylim=(-0.42, 0.06),
        xlabel="time [s]",
        ylabel="temperature deviation [K]",
        title="0.5 kW lost: Ziegler–Nichols recovers sooner",
    )
    ax.legend(loc="lower right")
    fig.tight_layout()
    return fig


def plot_actions():
    """P alone at three gains; then the I and D terms added to the middle one."""
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 4.8), sharey=True)
    p_only = {"ti": 1e15, "td": 0.0}
    for kc, color in ((0.5, C.aqua), (1.5, C.blue), (2.8, C.red)):
        t, y, _, _ = simulate({"kc": kc} | p_only)
        ax.plot(t, y, color=color, label=f"$K_c$ = {kc}")
    for gains, color, label in (
        ({"kc": 1.5} | p_only, C.blue, "P"),
        ({"kc": 1.5, "ti": 10.0, "td": 0.0}, C.orange, "PI"),
        ({"kc": 1.5, "ti": 10.0, "td": 1.2}, C.violet, "PID"),
    ):
        t, y, _, _ = simulate(gains)
        bx.plot(t, y, color=color, label=label)
    for axis in (ax, bx):
        axis.axhline(SETPOINT_STEP, color=C.gray, lw=1, ls=":")
        axis.set(xlim=(0, 60), ylim=(0, 1.95), xlabel="time [s]")
        axis.legend(loc="upper right", ncol=3)
    ax.set(ylabel="temperature change [K]", title="P alone: too low or too nervous")
    bx.set_title("I removes the error, D the swing")
    fig.tight_layout()
    return fig


def plot_windup(windup):
    """Temperature and heater command with a power limit."""
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 4.6))
    for (label, (t, y, u_cmd, _)), color in zip(windup.items(), (C.red, C.blue)):
        ax.plot(t, y, color=color, label=label)
        bx.plot(t, u_cmd, color=color, label=label)
    ax.axhline(SETPOINT_STEP, color=C.gray, lw=1, ls=":")
    bx.axhline(U_MAX, color=C.ink, lw=1.2)
    bx.text(59, U_MAX + 0.02, "all the heater has", ha="right")
    ax.set(
        xlim=(0, 60),
        ylim=(0, 1.3),
        xlabel="time [s]",
        ylabel="temperature change [K]",
        title="Windup: 15% too hot",
    )
    bx.set(
        xlim=(0, 60),
        ylim=(0.4, 1.15),
        xlabel="time [s]",
        ylabel="power asked for [kW]",
        title="The controller asks for the impossible",
    )
    ax.legend(loc="lower right")
    fig.tight_layout()
    return fig


def noisy_runs():
    """Heater command of the ultimate-gain PID with sensor noise, for two filters."""
    n = int(round(40.0 / 0.1)) + 1
    noise = NOISE * np.random.default_rng(0).standard_normal(n)
    return {
        filter_n: simulate(
            zn_ultimate_pid(), t_end=40.0, dt=0.1, noise=noise, filter_n=filter_n
        )
        for filter_n in (100.0, 5.0)
    }


def plot_noise():
    """The derivative makes the heater command nervous unless it is filtered."""
    fig, ax = plt.subplots(figsize=(9, 4.4))
    for (n, (t, _, u, _)), color in zip(noisy_runs().items(), (C.orange, C.blue)):
        ax.plot(t, u, color=color, lw=1.3, label=f"$N$ = {n:.0f}")
    ax.set(
        xlim=(0, 40),
        ylim=(-1, 3.2),
        xlabel="time [s]",
        ylabel="power asked for [kW]",
        title="Synthetic sensor noise of 0.01 K, multiplied by the derivative",
    )
    ax.legend(loc="upper right")
    fig.tight_layout()
    return fig


def analyse():
    results = {}
    for name, gains in tunings().items():
        results[name] = {
            "gains": gains,
            "margins": loop_margins(gains),
            "sp": simulate(gains),
            "ld": simulate(gains, setpoint=0.0, load=LOAD_STEP),
        }
    pi = simc_pi()
    windup = {
        "no anti-windup": simulate(pi, u_limits=(U_MIN, U_MAX), anti_windup=False),
        "back-calculation": simulate(pi, u_limits=(U_MIN, U_MAX), anti_windup=True),
    }
    return results, windup


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    use_note_style()

    k_u, t_u = ultimate_gain_period()
    print(
        f"Process K = {PROCESS_GAIN} K/kW, tau = {TIME_CONSTANT} s, theta = {DEAD_TIME} s"
    )
    print(f"Ultimate gain K_u = {k_u:.4f} kW/K, ultimate period T_u = {t_u:.4f} s")
    results, windup = analyse()
    for name, res in results.items():
        g, m = res["gains"], res["margins"]
        t, y, _, _ = res["sp"]
        os_, ts = step_metrics(t, y, SETPOINT_STEP)
        t_l, y_l, _, _ = res["ld"]
        print(
            f"{name.replace('$', '').replace(chr(92), ''):34s} Kc = {g['kc']:.3f},"
            f" Ti = {g['ti']:.2f} s, Td = {g['td']:.2f} s | GM = {m['gm']:.2f},"
            f" PM = {m['pm']:.1f} deg, Ms = {m['ms']:.2f} | overshoot {os_:.1f} %,"
            f" t_s = {ts:.1f} s, IAE sp = {iae(t, y, SETPOINT_STEP):.2f},"
            f" peak load dev = {y_l.min():.3f} K, IAE load = {iae(t_l, y_l, 0.0):.2f},"
            f" final error {SETPOINT_STEP - y[-1]:.1e}"
        )
    for label, (t, y, u_cmd, u_app) in windup.items():
        os_, ts = step_metrics(t, y, SETPOINT_STEP)
        print(
            f"Saturated SIMC PI, {label}: overshoot {os_:.1f} %, t_s = {ts:.1f} s,"
            f" max PID output {u_cmd.max():.2f} kW"
        )

    _, _, k_relay, t_relay = relay_test()
    print(f"Relay test: K_u = {k_relay:.2f} kW/K, T_u = {t_relay:.2f} s")
    for n, (t, _, u, _) in noisy_runs().items():
        print(f"Noise, N = {n:.0f}: command scatters by {u[t > 30].std():.3f} kW")

    finish_figures(
        {
            "control_pid_tuning.png": make_figure(results),
            "pid_actions.png": plot_actions(),
            "pid_windup.png": plot_windup(windup),
            "pid_noise.png": plot_noise(),
        },
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
