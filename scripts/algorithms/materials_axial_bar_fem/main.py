"""Solve statically indeterminate axial bars with two-node finite elements.

A steel-aluminium bar is fixed between two rigid walls, loaded by a point
force at the joint and heated uniformly. The finite element solution is
compared with the hand solution from equilibrium plus compatibility, for the
force alone, the temperature change alone and both together (superposition).
A tapered bar under an end load checks the deformation integral
delta = int N/(E A) dx: with constant-area elements the tip displacement
converges to the closed form at second order. Two more figures show a long cable
under its own weight and the stress waves in a rod struck by a falling mass.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle

# Allow execution with `python main.py` from any working directory.
sys.path.append(str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures
from _plotting import C, use_note_style

# Two-material bar between rigid walls: (length m, area m^2, E Pa, alpha 1/K)
STEEL = (0.40, 600e-6, 200e9, 12e-6)
ALUMINIUM = (0.30, 900e-6, 70e9, 23e-6)
LOAD_B = 60e3  # force at the joint B, positive towards C (N)
DELTA_T = 30.0  # uniform temperature rise (K)
ELEMENTS_PER_SEGMENT = 8

# Tapered steel bar, fixed at x = 0, end load at x = L
TAPER_LENGTH = 1.0  # (m)
TAPER_W0, TAPER_W1 = 0.060, 0.020  # width at the root and at the tip (m)
TAPER_T = 0.010  # thickness (m)
TAPER_E = 200e9  # (Pa)
TAPER_LOAD = 20e3  # (N)

E_STEEL = 200e9  # (Pa)
RHO_STEEL = 7850.0  # (kg/m^3)
GRAVITY = 9.81  # (m/s^2)
CABLE_AREA = 500e-6  # steel area of the hanging cable (m^2)
ROD_LENGTH = 2.0  # rod struck by a falling mass (m)
ROD_AREA = np.pi * 0.020**2 / 4  # 20 mm diameter (m^2)


def build_mesh(segments, per_segment=ELEMENTS_PER_SEGMENT):
    """Return node positions and per-element (EA, alpha) for prismatic segments."""
    x = [0.0]
    ea, alpha = [], []
    for length, area, modulus, expansion in segments:
        start = x[-1]
        x.extend(start + length * np.arange(1, per_segment + 1) / per_segment)
        ea.extend([modulus * area] * per_segment)
        alpha.extend([expansion] * per_segment)
    return np.array(x), np.array(ea), np.array(alpha)


def solve_bar(x, ea, alpha=None, delta_t=0.0, nodal_loads=None, fixed=(0, -1)):
    """Solve K u = f for a bar of two-node elements.

    x are node positions (m), ea the element axial stiffness E A (N), alpha the
    element expansion coefficients (1/K), delta_t a uniform temperature change
    (K), nodal_loads a dict {node index: force (N)} and fixed the indices of
    nodes with u = 0. Returns nodal displacements u (m), element axial forces
    N (N, tension positive) and the reactions at the fixed nodes (N).
    """
    n = len(x)
    length = np.diff(x)
    alpha = np.zeros_like(ea) if alpha is None else alpha
    k = np.zeros((n, n))
    f = np.zeros(n)
    for e, (le, eae, ae) in enumerate(zip(length, ea, alpha)):
        k[e : e + 2, e : e + 2] += eae / le * np.array([[1.0, -1.0], [-1.0, 1.0]])
        f[e : e + 2] += eae * ae * delta_t * np.array([-1.0, 1.0])
    for node, force in (nodal_loads or {}).items():
        f[node] += force
    fixed = sorted({i % n for i in fixed})
    free = [i for i in range(n) if i not in fixed]
    u = np.zeros(n)
    u[free] = np.linalg.solve(k[np.ix_(free, free)], f[free])
    axial = ea * (np.diff(u) / length - alpha * delta_t)
    reactions = k[fixed] @ u - f[fixed]
    return u, axial, reactions


def hand_solution(load=LOAD_B, delta_t=DELTA_T, seg1=STEEL, seg2=ALUMINIUM):
    """Return (N_AB, N_BC, u_B) from equilibrium and compatibility.

    Equilibrium at B gives N_BC = N_AB - P; compatibility requires the total
    elongation sum(N_i L_i/(E_i A_i) + alpha_i dT L_i) to vanish.
    """
    f1 = seg1[0] / (seg1[2] * seg1[1])
    f2 = seg2[0] / (seg2[2] * seg2[1])
    thermal = delta_t * (seg1[3] * seg1[0] + seg2[3] * seg2[0])
    n_ab = (load * f2 - thermal) / (f1 + f2)
    n_bc = n_ab - load
    u_b = n_ab * f1 + seg1[3] * delta_t * seg1[0]
    return n_ab, n_bc, u_b


def taper_exact(
    length=TAPER_LENGTH,
    w0=TAPER_W0,
    w1=TAPER_W1,
    t=TAPER_T,
    modulus=TAPER_E,
    load=TAPER_LOAD,
):
    """Return the exact tip displacement P/E int_0^L dx/A(x) of the tapered bar (m)."""
    # ln(w0/w1)/(w0 - w1), written so that it tends to 1/w1 for a bar without taper
    x = (w0 - w1) / w1
    mean_inverse = (np.log1p(x) / x if x != 0 else 1.0) / w1
    return load * length / (modulus * t) * mean_inverse


def taper_fem(
    elements,
    length=TAPER_LENGTH,
    w0=TAPER_W0,
    w1=TAPER_W1,
    t=TAPER_T,
    modulus=TAPER_E,
    load=TAPER_LOAD,
):
    """Return the FE tip displacement with the area of each element at its midpoint."""
    x = np.linspace(0.0, length, elements + 1)
    mid = 0.5 * (x[:-1] + x[1:])
    ea = modulus * t * (w0 + (w1 - w0) * mid / length)
    u, _, _ = solve_bar(x, ea, nodal_loads={elements: load}, fixed=(0,))
    return u[-1]


def strain_energy(x, ea, u):
    """Return U = 1/2 u^T K u = sum N^2 L / (2 E A) for a purely mechanical load (J)."""
    length = np.diff(x)
    axial = ea * np.diff(u) / length
    return float(np.sum(axial**2 * length / (2.0 * ea)))


def hanging_cable(y, payload=0.0, length=1000.0, area=CABLE_AREA):
    """Return (stress in Pa, displacement in m) at depth y of a hanging steel cable."""
    y = np.asarray(y, dtype=float)
    weight = RHO_STEEL * GRAVITY
    stress = weight * (length - y) + payload / area
    moved = (weight * (length * y - y**2 / 2) + payload * y / area) / E_STEEL
    return stress, moved


def impact_energy(mass, height, length=ROD_LENGTH, area=ROD_AREA):
    """Peak stress (Pa) when a mass falls on a massless rod: energy balance."""
    static = mass * GRAVITY / area
    delta = static * length / E_STEEL
    return static * (1.0 + np.sqrt(1.0 + 2.0 * height / delta))


def impact_waves(mass, height, length=ROD_LENGTH, area=ROD_AREA, cells=400, trips=8):
    """Stress history at the fixed end of an elastic rod with its own mass.

    The mass sticks to the free end, x = 0, and the other end is held. On a grid
    with dx = c dt the leapfrog scheme for the wave equation has no error in the
    rod; the equation of motion of the mass is the boundary condition. Returns the
    times (s) and the stress (Pa, positive when the falling mass stretches the rod).
    """
    c = np.sqrt(E_STEEL / RHO_STEEL)
    dx = length / cells
    dt = dx / c
    ea = E_STEEL * area
    lumped = mass + 0.5 * RHO_STEEL * area * dx
    speed = np.sqrt(2.0 * GRAVITY * height) * mass / lumped
    old = np.zeros(cells + 1)
    now = np.zeros(cells + 1)
    now[0] = speed * dt + 0.5 * mass * GRAVITY / lumped * dt**2
    steps = trips * cells
    stress = np.zeros(steps + 1)
    for k in range(1, steps + 1):
        new = np.zeros(cells + 1)
        new[1:-1] = now[2:] + now[:-2] - old[1:-1]
        force = mass * GRAVITY - ea * (now[0] - now[1]) / dx
        new[0] = 2 * now[0] - old[0] + dt**2 * force / lumped
        old, now = now, new
        stress[k] = E_STEEL * now[-2] / dx
    return dt * np.arange(1, steps + 2), stress


def bar_cases():
    """Solve the bar between walls for the force, the heating and both."""
    x, ea, alpha = build_mesh([STEEL, ALUMINIUM])
    area = np.repeat([STEEL[1], ALUMINIUM[1]], ELEMENTS_PER_SEGMENT)
    for name, load, dt in (
        ("force only", LOAD_B, 0.0),
        ("heating only", 0.0, DELTA_T),
        ("both", LOAD_B, DELTA_T),
    ):
        u, axial, _ = solve_bar(x, ea, alpha, dt, {ELEMENTS_PER_SEGMENT: load})
        yield name, x, u, axial / area


def draw_bar(ax):
    """Sketch the two-material bar between walls."""
    l1, l2 = STEEL[0], ALUMINIUM[0]
    h1, h2 = 0.06, 0.09
    ax.add_patch(Rectangle((0, -h1 / 2), l1, h1, facecolor=C.light, edgecolor=C.ink))
    ax.add_patch(Rectangle((l1, -h2 / 2), l2, h2, facecolor="#dcebfb", edgecolor=C.ink))
    for xw in (-0.02, l1 + l2):
        ax.add_patch(
            Rectangle((xw, -0.08), 0.02, 0.16, fc="none", ec=C.gray, hatch="////")
        )
    style = {"arrowstyle": "-|>", "color": C.red, "lw": 2.4, "mutation_scale": 16}
    ax.annotate("", xy=(l1 + 0.14, 0.07), xytext=(l1, 0.07), arrowprops=style)
    ax.text(l1 + 0.15, 0.07, f"{LOAD_B / 1e3:.0f} kN", color=C.red, va="center")
    ax.text(l1 / 2, 0, "steel", ha="center", va="center")
    ax.text(l1 + l2 / 2, 0, "aluminium", ha="center", va="center")
    for xp, name in ((0, "A"), (l1, "B"), (l1 + l2, "C")):
        ax.text(xp, -0.1, name, ha="center", va="top")
    ax.set(xlim=(-0.05, 0.75), ylim=(-0.14, 0.1), aspect="equal")
    ax.set_title(f"Held between walls, heated by {DELTA_T:.0f} K")
    ax.set_axis_off()


def make_figure():
    """The bar between walls: sketch, stress, displacement, and the taper study."""
    fig, axes = plt.subplots(2, 2, figsize=(12, 7.6))
    (sketch, stress), (disp, conv) = axes
    draw_bar(sketch)
    colors = (C.blue, C.orange, C.aqua)
    offsets = ((0.02, 6), (0.02, 6), (0.02, -17))
    for (name, x, u, sigma), color, (dx, dy) in zip(bar_cases(), colors, offsets):
        disp.plot(x, 1e3 * u, color=color, label=name, lw=4 if color == C.blue else 2)
        stress.step(x, np.append(sigma, sigma[-1]) / 1e6, where="post", color=color)
        for position, value in ((dx, sigma[0]), (STEEL[0] + dx, sigma[-1])):
            stress.annotate(
                f"{name}: {value / 1e6:.1f}"
                if position == dx
                else f"{value / 1e6:.1f}",
                (position, value / 1e6),
                (0, dy),
                textcoords="offset points",
                color=color,
            )
    stress.axhline(0.0, color=C.gray, lw=1)
    stress.set(
        ylim=(-100, 85),
        xlabel="position $x$ [m]",
        ylabel="stress [MPa], tension positive",
        title="The two loads simply add",
    )
    disp.set(
        xlabel="position $x$ [m]",
        ylabel="displacement [mm]",
        title="Heating alone hardly moves the joint",
    )
    disp.legend()
    exact = taper_exact()
    counts = np.array([1, 2, 4, 8, 16, 32, 64])
    errors = np.array([abs(taper_fem(m) - exact) / exact for m in counts])
    conv.loglog(counts, 100 * errors, "o-", color=C.violet)
    conv.loglog(counts, 9.0 / counts**2.0, "--", color=C.gray, lw=1.2)
    conv.text(2.6, 0.15, "slope $-2$", color=C.gray)
    conv.set(
        xlabel="number of elements in the tapered bar",
        ylabel="error of the elongation [%]",
        title="Tapered bar as a staircase of straight ones",
    )
    conv.set_xticks(counts, counts)
    conv.minorticks_off()
    fig.tight_layout()
    return fig


def plot_cable(payload=40e3):
    """Stress and displacement along a 1000 m cable, empty and loaded."""
    y = np.linspace(0, 1000, 200)
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.8), sharey=True)
    for load, color, label in (
        (0.0, C.blue, "own weight"),
        (payload, C.orange, f"with {payload / 1e3:.0f} kN at the end"),
    ):
        stress, moved = hanging_cable(y, load)
        left.plot(stress / 1e6, y, color=color, label=label)
        right.plot(moved, y, color=color)
        left.plot(stress[0] / 1e6, 0, "o", color=color, ms=8, clip_on=False)
        right.plot(moved[-1], 1000, "o", color=color, ms=8, clip_on=False)
        right.annotate(
            f"{moved[-1]:.2f} m",
            (moved[-1], 1000),
            (-22, 10),
            textcoords="offset points",
            ha="right",
        )
        left.annotate(
            f"{stress[0] / 1e6:.0f} MPa",
            (stress[0] / 1e6, 0),
            (12, -5),
            textcoords="offset points",
            ha="left",
        )
    left.set(
        ylabel="depth below the winch [m]",
        xlabel="stress [MPa]",
        ylim=(1000, 0),
        xlim=(0, 200),
        title="Stress is largest at the top",
    )
    right.set(xlabel="downward displacement [m]", title="Stretch adds up on the way")
    right.set_xlim(0, None)
    left.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, fontsize=10)
    fig.tight_layout()
    return fig


def plot_impact(mass=10.0, height=0.05):
    """Stress at the fixed end after an impact, against the energy estimate."""
    time, stress = impact_waves(mass, height)
    estimate = impact_energy(mass, height)
    fig, ax = plt.subplots(figsize=(8.6, 4.4))
    ax.plot(1e3 * time, stress / 1e6)
    ax.axhline(estimate / 1e6, color=C.orange, ls="--")
    ax.text(
        1.45, estimate / 1e6 + 14, "energy estimate, rod without mass", color=C.orange
    )
    peak = np.argmax(stress)
    ax.plot(1e3 * time[peak], stress[peak] / 1e6, "o", color=C.red, ms=8)
    ax.annotate(
        f"{stress[peak] / 1e6:.0f} MPa",
        (1e3 * time[peak], stress[peak] / 1e6),
        (8, 0),
        textcoords="offset points",
        color=C.red,
    )
    ax.axhline(0, color=C.gray, lw=1)
    ax.set(
        xlabel="time after the impact [ms]",
        ylabel="stress at the fixed end [MPa]",
        ylim=(None, 125),
        title="A stress wave in the rod exceeds the simple estimate",
    )
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    x, ea, alpha = build_mesh([STEEL, ALUMINIUM])
    for name, load, dt in (
        ("force only", LOAD_B, 0.0),
        ("temperature only", 0.0, DELTA_T),
        ("both", LOAD_B, DELTA_T),
    ):
        u, axial, reactions = solve_bar(x, ea, alpha, dt, {ELEMENTS_PER_SEGMENT: load})
        n_ab, n_bc, u_b = hand_solution(load, dt)
        print(
            f"{name}: N_AB = {axial[0] / 1e3:.3f} kN (hand {n_ab / 1e3:.3f}), "
            f"N_BC = {axial[-1] / 1e3:.3f} kN (hand {n_bc / 1e3:.3f}), "
            f"u_B = {u[ELEMENTS_PER_SEGMENT] * 1e3:.4f} mm (hand {u_b * 1e3:.4f}), "
            f"reactions {reactions[0] / 1e3:.3f}, {reactions[1] / 1e3:.3f} kN"
        )
    u, _, _ = solve_bar(x, ea, alpha, 0.0, {ELEMENTS_PER_SEGMENT: LOAD_B})
    print(
        f"strain energy (force only) = {strain_energy(x, ea, u):.3f} J, "
        f"P u_B / 2 = {0.5 * LOAD_B * u[ELEMENTS_PER_SEGMENT]:.3f} J"
    )
    exact = taper_exact()
    for m in (1, 4, 16, 64):
        print(
            f"tapered bar, {m:2d} elements: tip = {taper_fem(m) * 1e3:.5f} mm "
            f"(exact {exact * 1e3:.5f} mm)"
        )
    time, stress = impact_waves(10.0, 0.05)
    print(
        f"impact of 10 kg from 50 mm: energy estimate {impact_energy(10, 0.05) / 1e6:.1f}"
        f" MPa, waves {stress.max() / 1e6:.1f} MPa at {1e3 * time[stress.argmax()]:.2f} ms"
    )
    figures = {
        "materials_axial_bar_fem.png": make_figure(),
        "materials_hanging_cable.png": plot_cable(),
        "materials_rod_impact.png": plot_impact(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
