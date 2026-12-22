"""Integrating a surface pressure and shear field over boundary faces into forces.

A CFD solver reports pressure and wall shear stress on the faces of the body
surface; the force is the sum over faces of (-p n + tau_w) A and the moment
the sum of r x (-p n + tau_w) A. This script does that integration for a
circular cylinder represented by N flat faces, as on a CFD surface mesh, with
three pressure fields: potential flow (zero drag, d'Alembert's paradox),
potential flow with circulation (lift rho U Gamma, Kutta-Joukowski) and an
illustrative separated-flow model in which the potential-flow pressure is
cut off at a constant base pressure. It also integrates a hydrostatic field
(buoyancy) and shows how the face-sum converges with the number of faces.
Two further figures apply the same sum to surfaces that are not closed: the
curved face of a radial gate, and a cylinder from which one face has been
forgotten, which shows why gauge pressure should be integrated.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.patches import Polygon

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

RADIUS = 0.5  # cylinder radius a (m)
U_INF = 2.0  # free-stream speed along +x (m/s)
RHO = 1000.0  # fluid density (kg/m^3)
G = 9.81  # gravitational acceleration (m/s^2)
CIRCULATION_FRACTION = 0.5  # Gamma = -fraction * 2 pi a U (clockwise, lift up)
BASE_PRESSURE_COEFF = -1.2  # C_pb of the separated-flow model (-)
N_FIGURE = 36  # faces drawn in the surface panel
N_SEQUENCE = (8, 16, 32, 64, 128, 256, 512)  # faces in the convergence study

ATMOSPHERE = 101325.0  # absolute pressure far from the cylinder (Pa)
GATE_RADIUS = 6.0  # radius of the radial gate (m)
GATE_HALF_ANGLE = 30.0  # the gate spans +- this angle about its trunnion (degrees)
GATE_WIDTH = 8.0  # width of the gate across the channel (m)


def cylinder_faces(n, radius=RADIUS):
    """Flat faces of an n-gon inscribed in the circle.

    Returns vertices (n, 2), face centroids (n, 2), outward unit normals
    (n, 2) and face lengths (n,), i.e. areas per unit span.
    """
    phi = 2.0 * np.pi * np.arange(n + 1) / n
    vertices = radius * np.column_stack((np.cos(phi), np.sin(phi)))
    start, end = vertices[:-1], vertices[1:]
    centroids = 0.5 * (start + end)
    edge = end - start
    lengths = np.hypot(edge[:, 0], edge[:, 1])
    normals = np.column_stack((edge[:, 1], -edge[:, 0])) / lengths[:, None]
    return vertices[:-1], centroids, normals, lengths


def integrate_loads(centroids, normals, areas, pressure, shear=None, origin=(0.0, 0.0)):
    """Force (Fx, Fy) and moment Mz of the traction -p n + tau over the faces.

    ``pressure`` holds one value per face and ``shear`` an optional (n, 2)
    array of wall shear stress vectors. The moment is about ``origin``.
    """
    traction = -pressure[:, None] * normals
    if shear is not None:
        traction = traction + shear
    face_force = traction * areas[:, None]
    r = centroids - np.asarray(origin)
    moment = np.sum(r[:, 0] * face_force[:, 1] - r[:, 1] * face_force[:, 0])
    return face_force.sum(axis=0), moment


def potential_cp(phi, circulation=0.0, u_inf=U_INF, radius=RADIUS):
    """Surface C_p = 1 - (u_phi / U)^2 of potential flow past a cylinder.

    phi is measured counterclockwise from +x (the rear stagnation point
    without circulation) and u_phi = -2 U sin(phi) + Gamma / (2 pi a).
    """
    u_phi = -2.0 * u_inf * np.sin(phi) + circulation / (2.0 * np.pi * radius)
    return 1.0 - (u_phi / u_inf) ** 2


def separated_cp(phi, base_cp=BASE_PRESSURE_COEFF):
    """Illustrative separated flow: potential C_p, but never below C_pb.

    Once the potential-flow pressure on the front falls to the base pressure
    it stays there over the whole rear of the cylinder. The base pressure must
    lie between the potential-flow minimum of -3 and the stagnation value 1.
    """
    if not -3.0 <= base_cp <= 1.0:
        raise ValueError("base_cp must lie between -3 and 1")
    theta = np.pi - np.mod(phi, 2.0 * np.pi)  # angle from the front stagnation point
    theta = np.abs(np.mod(theta + np.pi, 2.0 * np.pi) - np.pi)
    theta_sep = np.arcsin(np.sqrt((1.0 - base_cp) / 4.0))
    cp = 1.0 - 4.0 * np.sin(theta) ** 2
    return np.where(theta < theta_sep, cp, base_cp)


def coefficients(force, u_inf=U_INF, radius=RADIUS, rho=RHO):
    """Drag and lift coefficients per unit span, F / (rho U^2 a)."""
    q = 0.5 * rho * u_inf**2
    return force[0] / (q * 2 * radius), force[1] / (q * 2 * radius)


def face_angles(centroids):
    return np.arctan2(centroids[:, 1], centroids[:, 0])


def loads_for(n, case):
    """Integrated force and moment on n faces for one named case."""
    _, c, nrm, area = cylinder_faces(n)
    phi = face_angles(c)
    q = 0.5 * RHO * U_INF**2
    gamma = -CIRCULATION_FRACTION * 2.0 * np.pi * RADIUS * U_INF
    if case == "potential":
        p = q * potential_cp(phi)
    elif case == "circulation":
        p = q * potential_cp(phi, gamma)
    elif case == "separated":
        p = q * separated_cp(phi)
    elif case == "hydrostatic":
        p = -RHO * G * c[:, 1]  # gauge pressure relative to the centre depth
    else:
        raise ValueError(case)
    return integrate_loads(c, nrm, area, p)


def separated_drag(base_cp=BASE_PRESSURE_COEFF):
    """Exact C_d of the separated model, s - 4 s^3 / 3 - C_pb s with s = sin(theta_s)."""
    s = np.sqrt((1.0 - base_cp) / 4.0)
    return s - 4.0 * s**3 / 3.0 - base_cp * s


def drag_without_face(n, reference=0.0):
    """C_d of the separated model on n faces when each face in turn is left out.

    ``reference`` is the pressure far away: 0 integrates gauge pressure,
    ATMOSPHERE absolute pressure. Returns (angle from the front, C_d), one
    entry per missing face.
    """
    _, c, normals, lengths = cylinder_faces(n)
    q = 0.5 * RHO * U_INF**2
    pressure = reference + q * separated_cp(face_angles(c))
    face_drag = -pressure * normals[:, 0] * lengths
    theta = np.degrees(np.pi - np.mod(face_angles(c), 2.0 * np.pi))
    return theta, (face_drag.sum() - face_drag) / (q * 2.0 * RADIUS)


def gate_faces(n=400, radius=GATE_RADIUS, half_angle=GATE_HALF_ANGLE):
    """Upstream face of a radial gate: centroids, normals into the water, lengths.

    The trunnion (centre of the arc) is the origin and the water lies on the
    side of negative x.
    """
    phi = np.radians(np.linspace(-half_angle, half_angle, n + 1))
    points = radius * np.column_stack((-np.cos(phi), np.sin(phi)))
    edge = np.diff(points, axis=0)
    lengths = np.hypot(edge[:, 0], edge[:, 1])
    normals = np.column_stack((-edge[:, 1], edge[:, 0])) / lengths[:, None]
    return 0.5 * (points[:-1] + points[1:]), normals, lengths


def gate_loads(n=400, width=GATE_WIDTH):
    """Force (N) and moment about the trunnion (N m) of water up to the gate's top."""
    centroids, normals, lengths = gate_faces(n)
    surface = GATE_RADIUS * np.sin(np.radians(GATE_HALF_ANGLE))
    pressure = RHO * G * (surface - centroids[:, 1])
    return integrate_loads(centroids, normals, lengths * width, pressure)


def gate_loads_exact(width=GATE_WIDTH):
    """Hand calculation: projected area for F_H, displaced segment for F_V (N)."""
    height = 2.0 * GATE_RADIUS * np.sin(np.radians(GATE_HALF_ANGLE))
    angle = 2.0 * np.radians(GATE_HALF_ANGLE)
    segment = 0.5 * GATE_RADIUS**2 * (angle - np.sin(angle))
    return 0.5 * RHO * G * height**2 * width, RHO * G * segment * width


def arrow(ax, start, end, color, lw=2.6):
    """Arrow from start to end in data coordinates."""
    props = {"arrowstyle": "-|>", "color": color, "lw": lw, "mutation_scale": 16}
    ax.annotate("", end, start, arrowprops=props | {"shrinkA": 0, "shrinkB": 0})


def make_figure(study):
    """Pressure distributions, face tractions and convergence of the face sums."""
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.9), width_ratios=(1.1, 1, 1.1))
    gamma = -CIRCULATION_FRACTION * 2.0 * np.pi * RADIUS * U_INF

    ax = axes[0]
    phi = np.linspace(0, 2 * np.pi, 720, endpoint=False)
    theta_deg = np.degrees(np.pi - phi)
    for cp, color, label in (
        (potential_cp(phi), C.blue, "potential"),
        (potential_cp(phi, gamma), C.aqua, "with circulation"),
        (separated_cp(phi), C.orange, "separated"),
    ):
        ax.plot(theta_deg, cp, color=color, label=label)
    ax.legend(loc="lower left", fontsize=11)
    ax.set(xlim=(-180, 180), ylim=(-6, 1.4), xticks=np.arange(-180, 181, 90))
    ax.set(xlabel="angle from the front [degrees]", ylabel="$C_p$")
    ax.set_title("Three pressure distributions")

    ax = axes[1]
    verts, c, nrm, _ = cylinder_faces(N_FIGURE)
    cp = separated_cp(face_angles(c))
    after = np.roll(verts, -1, axis=0)
    polys = np.stack((verts, after, 0.8 * after, 0.8 * verts), axis=1)
    coll = PolyCollection(polys, array=cp, cmap="RdBu_r", ec="white", lw=0.6)
    coll.set_clim(-1.5, 1.5)
    ax.add_collection(coll)
    push = -cp[:, None] * nrm * 0.22
    # Pressure (C_p > 0) arrows end on the face; suction arrows start on it.
    tails = np.where(cp[:, None] > 0, c - push, c)
    ax.quiver(
        *tails.T,
        *push.T,
        angles="xy",
        scale_units="xy",
        scale=1,
        width=5e-3,
        color=C.ink,
    )
    arrow(ax, (-1.35, 0), (-0.85, 0), C.gray)
    ax.text(-1.1, 0.07, r"$U_\infty$", color=C.gray, ha="center")
    bar = fig.colorbar(coll, ax=ax, orientation="horizontal", fraction=0.05, pad=0.04)
    bar.set_label("$C_p$ on each face")
    ax.set(xlim=(-1.4, 0.95), ylim=(-0.9, 0.9), aspect="equal")
    ax.axis("off")
    ax.set_title("The rear is pulled, not pushed")

    ax = axes[2]
    n = np.array(N_SEQUENCE, dtype=float)
    for key, marker, color, label in (
        ("buoyancy_err", "o-", C.blue, "buoyancy"),
        ("lift_err", "s-", C.aqua, "lift"),
        ("cd_err", "^-", C.orange, "drag, separated"),
    ):
        ax.loglog(n, study[key], marker, color=color, label=label)
    ax.loglog(n, 2.5 * n**-2.0, "--", color=C.gray, lw=1.3, label="slope $-2$")
    ax.set(xlabel="number of faces", ylabel="relative error of the face sum")
    ax.set_title("Twice the faces, a quarter of the error")
    ax.legend(loc="lower left", fontsize=11)
    fig.tight_layout()
    return fig


def make_gate_figure():
    """Water pressure on a radial gate, and the hinge moment error of the centroid."""
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.2), width_ratios=(1.25, 1))
    ax = axes[0]
    half = np.radians(GATE_HALF_ANGLE)
    top = GATE_RADIUS * np.sin(half)
    arc = np.linspace(-half, half, 80)
    x, y = -GATE_RADIUS * np.cos(arc), GATE_RADIUS * np.sin(arc)
    bed = -top - 1.0  # the gate stands on a sill
    sill = (-GATE_RADIUS * np.cos(half) - 0.4, -top)
    water = np.column_stack(
        (
            np.append(x, (-11, -11, sill[0], sill[0])),
            np.append(y, (top, bed, bed, sill[1])),
        )
    )
    ax.add_patch(Polygon(water, fc="#e3f0fd", ec="none"))
    ax.plot(x, y, color=C.ink, lw=5, solid_capstyle="butt")
    ax.plot([-11, sill[0], sill[0], 1.6], [bed, bed, -top, -top], color=C.gray, lw=3)
    for i in (0, -1):
        ax.plot([x[i], 0], [y[i], 0], color=C.gray, lw=1.6)
    ax.plot(0, 0, "o", color=C.ink, ms=9)
    ax.text(0.25, 0.3, "trunnion")
    centroids, normals, _ = gate_faces(12)
    for centre, normal in zip(centroids, normals):
        length = 1.9 * (top - centre[1]) / (2 * top)
        arrow(ax, centre + normal * length, centre, C.blue, 1.5)
    force, _ = gate_loads()
    unit = force / np.hypot(*force)
    arrow(ax, -unit * 10.6, -unit * 6.1, C.orange, 3.4)
    ax.plot([-unit[0] * 6, 0], [-unit[1] * 6, 0], ":", color=C.orange)
    ax.text(-10.9, -1.15, f"{np.hypot(*force) / 1e6:.2f} MN", color=C.orange)
    ax.text(-10.8, top - 0.5, "water", color=C.blue)
    ax.set(xlim=(-11, 2.4), ylim=(bed - 0.2, top + 0.6), aspect="equal")
    ax.axis("off")
    ax.set_title("The water force on a radial gate meets its hinge")

    ax = axes[1]
    depth = np.linspace(1.0, 10.0, 200)  # depth of the centre of a 2 m circular gate
    error = 100 * (1 - 1.0 / (1.0 + 0.25 / depth))
    ax.plot(depth, error, color=C.red)
    for d in (1.0, 5.0):
        e = 100 * (1 - 1.0 / (1.0 + 0.25 / d))
        ax.plot(d, e, "o", color=C.ink)
        ax.text(d + 0.2, e + 0.5, f"{e:.0f}% at {d:g} m")
    ax.set(xlim=(0, 10), ylim=(0, 24), xlabel="depth of the gate's centre [m]")
    ax.set(ylabel="hinge moment missed [%]")
    ax.set_title("Cost of putting the force at the centroid")
    fig.tight_layout()
    return fig


def make_missing_face_figure():
    """Drag computed with one face forgotten, from gauge and absolute pressure."""
    fig, ax = plt.subplots(figsize=(8, 4.6))
    for reference, color, label in (
        (ATMOSPHERE, C.red, "absolute pressure"),
        (0.0, C.blue, "gauge pressure"),
    ):
        theta, cd = drag_without_face(N_FIGURE, reference)
        order = np.argsort(theta)
        ax.plot(theta[order], cd[order], "o-", ms=4, color=color, label=label)
    ax.axhline(separated_drag(), color=C.gray, ls="--", lw=1.3, label="closed surface")
    ax.set(xlim=(-180, 180), xticks=np.arange(-180, 181, 60), ylabel="computed $C_d$")
    ax.set_xlabel("position of the forgotten face, angle from the front [degrees]")
    ax.set_title(f"One face of {N_FIGURE} is missing")
    ax.legend(loc="upper center")
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)

    gamma = -CIRCULATION_FRACTION * 2.0 * np.pi * RADIUS * U_INF
    lift_exact = -RHO * U_INF * gamma
    buoyancy_exact = RHO * G * np.pi * RADIUS**2
    n_fine = N_SEQUENCE[-1]
    cd_fine = coefficients(loads_for(n_fine, "separated")[0])[0]
    study = {"buoyancy_err": [], "lift_err": [], "cd_err": []}
    for n in N_SEQUENCE:
        fb, _ = loads_for(n, "hydrostatic")
        fl, ml = loads_for(n, "circulation")
        fp, _ = loads_for(n, "potential")
        fs, _ = loads_for(n, "separated")
        cd, cl = coefficients(fs)
        study["buoyancy_err"].append(abs(fb[1] - buoyancy_exact) / buoyancy_exact)
        study["lift_err"].append(abs(fl[1] - lift_exact) / lift_exact)
        study["cd_err"].append(abs(cd - cd_fine) / cd_fine)
        print(
            f"N = {n:4d}: buoyancy = {fb[1]:8.2f} N/m (exact {buoyancy_exact:.2f}), "
            f"potential drag = {fp[0]:+.1e} N/m, lift = {fl[1]:8.2f} N/m "
            f"(rho U |Gamma| = {lift_exact:.2f}), circulation drag = {fl[0]:+.1e}, "
            f"moment = {ml:+.1e} N, separated C_d = {cd:.4f}, C_l = {cl:+.1e}"
        )
    study = {k: np.array(v) for k, v in study.items()}
    study["cd_err"][-1] = np.nan  # the finest mesh is the reference
    print(
        f"separated-flow model: C_d = {cd_fine:.4f} with C_pb = {BASE_PRESSURE_COEFF}"
    )

    print(f"  exact integral: C_d = {separated_drag():.4f}")
    force, moment = gate_loads()
    print(
        f"radial gate: F_H = {force[0] / 1e6:.3f} MN, F_V = {force[1] / 1e6:.3f} MN "
        f"(by hand {gate_loads_exact()[0] / 1e6:.3f} and "
        f"{gate_loads_exact()[1] / 1e6:.3f}), moment about the trunnion = {moment:.1e} N m"
    )
    for name, reference in (("gauge", 0.0), ("absolute", ATMOSPHERE)):
        _, cd = drag_without_face(N_FIGURE, reference)
        print(f"one face missing, {name}: C_d from {cd.min():.2f} to {cd.max():.2f}")

    use_note_style()
    finish_figures(
        {
            "fluid_loading_surface_force_integration.png": make_figure(study),
            "radial_gate.png": make_gate_figure(),
            "missing_face.png": make_missing_face_figure(),
        },
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
