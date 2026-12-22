"""Draw model engineering and true stress-strain curves of a ductile and a brittle material.

The ductile metal follows a Ramberg-Osgood law between true stress and true
strain, eps = sigma/E + 0.002 (sigma/sigma_02)^n, while the deformation is
uniform. Engineering stress and strain follow from constant volume, the
ultimate tensile strength is the maximum of the engineering curve (the
Considere condition), and the drop after necking is drawn as a schematic
curve to fracture. The left panel shows both curves with the toughness area
shaded; the right panel zooms on small strains to show the 0.2 % offset
construction, the modulus of resilience and a brittle material that is linear
to fracture. Further figures show why the neck begins, an Ashby chart, and the
effects of loading rate and time.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

# Allow execution with `python main.py` from any working directory.
sys.path.append(str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures
from _plotting import C, use_note_style

# Ductile metal model (structural-steel-like values, not a specific grade)
E_DUCTILE = 200e3  # Young's modulus (MPa)
SIGMA_02 = 350.0  # 0.2 % offset yield strength (MPa)
N_RO = 8.0  # Ramberg-Osgood exponent (-)
OFFSET = 0.002  # plastic strain of the offset construction (-)
STRAIN_FRACTURE = 0.30  # engineering strain at fracture (-)
FRACTURE_RATIO = 0.80  # engineering stress at fracture / UTS (-), schematic

# Brittle material model: linear elastic to fracture
E_BRITTLE = 120e3  # Young's modulus (MPa)
SIGMA_FRACTURE_BRITTLE = 300.0  # fracture strength (MPa)

# Rate dependence of mild steel, Cowper-Symonds constants (Jones, Structural Impact)
CS_RATE = 40.4  # rate that doubles the flow stress (1/s)
CS_EXPONENT = 5.0

# Typical (Young's modulus in GPa, density in t/m^3); composite and wood along the fibres
MATERIALS = {
    "steel": (210.0, 7.85),
    "aluminium 6061-T6": (69.0, 2.70),
    "titanium Ti-6Al-4V": (114.0, 4.43),
    "concrete C30/37": (33.0, 2.40),
    "carbon-epoxy": (135.0, 1.60),
    "softwood C24": (11.0, 0.42),
}


def ramberg_osgood_strain(sigma, modulus=E_DUCTILE, sigma_02=SIGMA_02, n=N_RO):
    """Return total strain for stress sigma (MPa) from the Ramberg-Osgood law."""
    sigma = np.asarray(sigma, dtype=float)
    return sigma / modulus + OFFSET * np.abs(sigma / sigma_02) ** n * np.sign(sigma)


def offset_yield(modulus=E_DUCTILE, sigma_02=SIGMA_02, n=N_RO, offset=OFFSET):
    """Return the stress where the line sigma = E (eps - offset) meets the curve."""

    def gap(sigma):
        return ramberg_osgood_strain(sigma, modulus, sigma_02, n) - (
            sigma / modulus + offset
        )

    return brentq(gap, 1e-6 * sigma_02, 10.0 * sigma_02)


def true_curve(sigma_max=None, points=4000):
    """Return true strain and true stress arrays of the ductile model."""
    if sigma_max is None:
        sigma_max = 3.0 * SIGMA_02
    sigma_true = np.linspace(0.0, sigma_max, points)
    return ramberg_osgood_strain(sigma_true), sigma_true


def engineering_from_true(eps_true, sigma_true):
    """Convert true to engineering values assuming uniform, constant-volume strain."""
    eps_eng = np.expm1(eps_true)
    return eps_eng, sigma_true / (1.0 + eps_eng)


def hardening_rate(sigma, modulus=E_DUCTILE, sigma_02=SIGMA_02, n=N_RO):
    """Return the slope d sigma_t / d eps_t of the Ramberg-Osgood curve (MPa)."""
    plastic = OFFSET * n / sigma_02 * (np.asarray(sigma, float) / sigma_02) ** (n - 1)
    return 1.0 / (1.0 / modulus + plastic)


def ultimate_point(modulus=E_DUCTILE, sigma_02=SIGMA_02, n=N_RO):
    """Return (engineering strain, UTS, true strain, true stress) at necking.

    The force is largest where the hardening rate equals the true stress.
    """
    model = (modulus, sigma_02, n)
    sigma = brentq(lambda s: hardening_rate(s, *model) - s, 1e-6 * sigma_02, modulus)
    eps = float(ramberg_osgood_strain(sigma, *model))
    return *engineering_from_true(eps, sigma), eps, sigma


def engineering_curve(points=600):
    """Return the full engineering curve: model to UTS, schematic drop to fracture."""
    eps_u, uts, _, sigma_u_true = ultimate_point()
    eps_pre, sig_pre = engineering_from_true(*true_curve(sigma_u_true))
    eps_post = np.linspace(eps_u, STRAIN_FRACTURE, points)[1:]
    s = (eps_post - eps_u) / (STRAIN_FRACTURE - eps_u)
    sig_post = uts - (1.0 - FRACTURE_RATIO) * uts * s**2
    return eps_pre, sig_pre, eps_post, sig_post


def toughness(eps, sigma):
    """Return the area under a stress-strain curve (MPa = MJ/m^3)."""
    return float(np.trapezoid(sigma, eps))


def cowper_symonds(rate, d=CS_RATE, q=CS_EXPONENT):
    """Return dynamic / static flow stress at the strain rate `rate` (1/s)."""
    return 1.0 + (np.asarray(rate, dtype=float) / d) ** (1.0 / q)


def relaxation(time, n):
    """Return sigma/sigma_0 at fixed strain under Norton creep.

    The time is measured in units of 1/(E B sigma_0^(n-1)), the time in which the
    initial creep rate would use up the elastic strain.
    """
    time = np.asarray(time, dtype=float)
    if n == 1:
        return np.exp(-time)
    return (1.0 + (n - 1) * time) ** (-1.0 / (n - 1))


def make_figure():
    """Draw the full curves and the small-strain detail."""
    eps_u, uts, eps_u_true, sig_u_true = ultimate_point()
    eps_pre, sig_pre, eps_post, sig_post = engineering_curve()
    eps_t, sig_t = true_curve(sig_u_true)
    eps_bf = SIGMA_FRACTURE_BRITTLE / E_BRITTLE
    fig, (full, zoom) = plt.subplots(1, 2, figsize=(12, 4.8))

    eps_eng = np.concatenate([eps_pre, eps_post])
    sig_eng = np.concatenate([sig_pre, sig_post])
    full.fill_between(eps_eng, sig_eng, color=C.blue, alpha=0.12)
    full.plot(eps_t, sig_t, color=C.orange, label="true stress and strain")
    full.plot(eps_pre, sig_pre, color=C.blue, label="engineering, model")
    full.plot(eps_post, sig_post, ":", color=C.blue, label="after necking, sketched")
    brittle = ([0, eps_bf], [0, SIGMA_FRACTURE_BRITTLE])
    full.plot(*brittle, color=C.violet, label="brittle material")
    full.plot(eps_u, uts, "o", color=C.blue, ms=8)
    full.annotate(
        f"{uts:.0f} MPa, neck begins",
        (eps_u, uts),
        (-60, -24),
        textcoords="offset points",
    )
    full.text(0.1, 210, f"{toughness(eps_eng, sig_eng):.0f} MJ/m³", size=15)
    full.set(
        xlim=(0, 0.31),
        ylim=(0, 640),
        xlabel="strain [-]",
        ylabel="stress [MPa]",
        title="The whole test",
    )
    full.legend(loc="lower right", fontsize=10)

    sy = offset_yield()
    sig_grid = np.linspace(0.0, 1.2 * SIGMA_02, 2000)
    zoom.plot(1e3 * ramberg_osgood_strain(sig_grid), sig_grid, color=C.blue)
    zoom.plot(1e3 * np.array(brittle[0]), brittle[1], color=C.violet)
    zoom.plot(1e3 * eps_bf, SIGMA_FRACTURE_BRITTLE, "x", color=C.red, ms=10, mew=3)
    zoom.text(1e3 * eps_bf + 0.2, 285, "breaks", color=C.red)
    zoom.fill_between([0, 1e3 * sy / E_DUCTILE], [0, sy], color=C.aqua, alpha=0.25)
    offset = np.array([OFFSET, sy / E_DUCTILE + OFFSET])
    zoom.plot(1e3 * offset, [0, sy], "--", color=C.gray, lw=1.5)
    zoom.plot(1e3 * offset[1], sy, "o", color=C.blue, ms=8)
    zoom.annotate(
        f"yield strength {sy:.0f} MPa",
        (1e3 * offset[1], sy),
        (4, -20),
        textcoords="offset points",
    )
    zoom.text(3.1, 130, "line of slope $E$,\nshifted by 0.2%", color=C.gray)
    zoom.set(
        xlim=(0, 8),
        ylim=(0, 440),
        xlabel="strain [thousandths]",
        ylabel="stress [MPa]",
        title="The first 0.8%",
    )
    fig.tight_layout()
    return fig


def plot_necking():
    """Why the force has a maximum: hardening against the loss of area."""
    eps_e, uts, eps_u, sig_u = ultimate_point()
    sigma = np.linspace(200.0, 1.25 * sig_u, 2000)
    eps = ramberg_osgood_strain(sigma)
    keep = eps < 0.25
    sigma, eps = sigma[keep], eps[keep]
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.4), sharex=True)
    area = np.exp(-eps)
    left.plot(eps, sigma / uts, color=C.orange)
    left.plot(eps, area, color=C.aqua)
    left.plot(eps, sigma * area / uts, color=C.blue, lw=3)
    left.text(0.12, 1.19, "true stress", color=C.orange, ha="right")
    left.text(0.12, 0.82, "cross-section", color=C.aqua, ha="right")
    left.text(0.245, 0.93, "force", color=C.blue, ha="right")
    left.set(
        ylabel="relative to the maximum force\nand the initial area",
        ylim=(0.6, 1.3),
        title="Force = stress × area",
    )
    right.plot(eps, sigma, color=C.orange)
    right.plot(eps, hardening_rate(sigma), color=C.violet)
    right.plot(eps_u, sig_u, "o", color=C.ink, ms=8)
    right.text(0.25, 690, r"true stress $\sigma_t$", color=C.orange, ha="right")
    right.text(
        0.135, 1250, r"hardening rate $d\sigma_t/d\varepsilon_t$", color=C.violet
    )
    right.set(ylabel="[MPa]", ylim=(0, 1500), title="The neck begins where they cross")
    for ax in (left, right):
        ax.axvline(eps_u, color=C.gray, lw=1, ls="--")
        ax.set(xlabel=r"true strain $\varepsilon_t$ [-]", xlim=(0, 0.26))
    fig.tight_layout()
    return fig


def plot_ashby():
    """Stiffness against density for the materials of the note's table."""
    fig, ax = plt.subplots(figsize=(8.4, 5.2))
    rho = np.logspace(-0.7, 1.3, 50)
    for slope, name, style in ((1, "tie", "-"), (2, "beam", "--"), (3, "panel", ":")):
        steel = MATERIALS["steel"]
        ax.plot(rho, steel[0] * (rho / steel[1]) ** slope, style, color=C.gray, lw=1.2)
        x = {1: 0.22, 2: 1.35, 3: 2.35}[slope]
        y = steel[0] * (x / steel[1]) ** slope
        ax.text(x * 1.04, y * 0.72, name, color=C.gray)
    for name, (modulus, density) in MATERIALS.items():
        ax.plot(density, modulus, "o", color=C.blue, ms=12)
        place = {"textcoords": "offset points", "ha": "left"}
        shift = (10, -14)
        if name in ("steel", "carbon-epoxy"):
            place["ha"], shift = "right", (-8, 8)
        ax.annotate(name, (density, modulus), shift, **place)
    ax.set(
        xscale="log",
        yscale="log",
        xlim=(0.2, 20),
        ylim=(3, 500),
        xlabel="density [t/m³]",
        ylabel="Young's modulus [GPa]",
        title="Above a line: lighter than steel at equal stiffness",
    )
    ax.set_xticks(
        [0.2, 0.5, 1, 2, 5, 10, 20], ["0.2", "0.5", "1", "2", "5", "10", "20"]
    )
    ax.set_yticks([5, 10, 20, 50, 100, 200, 500], [5, 10, 20, 50, 100, 200, 500])
    ax.minorticks_off()
    fig.tight_layout()
    return fig


def plot_rate_and_time():
    """Cowper-Symonds rate factor and stress relaxation under Norton creep."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.2))
    rate = np.logspace(-4, 3, 200)
    left.semilogx(rate, cowper_symonds(rate))
    for value, label, ha in (
        (1e-3, "tensile test", "left"),
        (CS_RATE, "crash", "right"),
    ):
        left.plot(value, cowper_symonds(value), "o", color=C.blue, ms=8)
        text = f"{label}: {cowper_symonds(value):.2f}"
        left.annotate(
            text,
            (value, cowper_symonds(value)),
            (-8, 10) if ha == "right" else (-30, 14),
            textcoords="offset points",
            ha=ha,
        )
    left.set(
        xlabel="strain rate [1/s]",
        ylabel="flow stress / static flow stress",
        ylim=(1, 3),
        title="Mild steel pulled fast is stronger",
    )
    time = np.linspace(0, 10, 300)
    for n, color in ((1, C.blue), (3, C.orange), (6, C.aqua)):
        right.plot(time, relaxation(time, n), color=color)
        right.text(9.9, relaxation(9.9, n) + 0.03, f"n = {n}", color=color, ha="right")
    right.set(
        xlabel=r"time [$1/(E B\sigma_0^{\,n-1})$]",
        ylabel=r"remaining stress $\sigma/\sigma_0$",
        ylim=(0, 1.02),
        title="A tightened bolt loses its tension",
    )
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    eps_u, uts, eps_u_true, sig_u_true = ultimate_point()
    eps_pre, sig_pre, eps_post, sig_post = engineering_curve()
    u_t = toughness(
        np.concatenate([eps_pre, eps_post]), np.concatenate([sig_pre, sig_post])
    )
    sy = offset_yield()
    eps_bf = SIGMA_FRACTURE_BRITTLE / E_BRITTLE
    print(f"0.2 % offset yield = {sy:.1f} MPa (model parameter {SIGMA_02:.0f} MPa)")
    print(
        f"UTS = {uts:.1f} MPa at engineering strain {eps_u:.4f} "
        f"(true strain {eps_u_true:.4f}, true stress {sig_u_true:.1f} MPa)"
    )
    print(
        f"toughness = {u_t:.1f} MJ/m^3, resilience = {sy**2 / (2 * E_DUCTILE):.3f} MJ/m^3"
    )
    print(
        f"brittle: fracture strain {eps_bf:.4f}, toughness "
        f"{0.5 * SIGMA_FRACTURE_BRITTLE * eps_bf:.3f} MJ/m^3"
    )
    for name, (modulus, density) in MATERIALS.items():
        print(
            f"{name}: E/rho = {modulus / density:.1f}, "
            f"E^(1/2)/rho = {modulus**0.5 / density:.2f}, "
            f"E^(1/3)/rho = {modulus ** (1 / 3) / density:.2f}"
        )
    figures = {
        "materials_stress_strain_curves.png": make_figure(),
        "materials_necking.png": plot_necking(),
        "materials_ashby_chart.png": plot_ashby(),
        "materials_rate_and_relaxation.png": plot_rate_and_time(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
