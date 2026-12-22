"""Lift, pressure, boundary layer and drag of a NACA section, and a light-aircraft polar.

Thin-airfoil theory gives the zero-lift angle, the lift slope 2*pi, the
quarter-chord moment and the chordwise load of a NACA 4-digit section. A
Hess-Smith panel method solves the inviscid flow around the real, thick
section; its velocity field also carries tracers past the wing to show that
the air above does not wait for the air below. An integral boundary-layer
calculation on the panel pressures (Thwaites, Michel, Head, Squire-Young)
finds transition, separation and profile drag. The last step is the parabolic
drag polar and the power curve of an 1100 kg light aircraft.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import cumulative_trapezoid, quad, solve_ivp
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

DEFAULT_CODE = "2412"  # 2 % camber at 40 % chord, 12 % thick
N_PANELS = 160  # panels around the airfoil (even number)
ALPHA_CP = 4.0  # deg, angle of attack of the pressure-distribution figure
ALPHA_RANGE = np.arange(-6.0, 12.01, 1.0)  # deg, lift-curve angles

# Representative four-seat light aircraft (sea level).
RHO = 1.225  # kg/m^3, air density
G = 9.81  # m/s^2
MASS = 1100.0  # kg
WING_AREA = 16.2  # m^2
SPAN = 11.0  # m
OSWALD = 0.80  # span efficiency factor e
CD0 = 0.027  # zero-lift drag coefficient of the whole aircraft
CL_MAX = 1.6  # clean-wing maximum lift coefficient (sets the stall speed)

# Integral boundary-layer method.
X_END = 0.98  # chord station where the boundary layers are handed to Squire-Young
LAMBDA_SEPARATION = -0.09  # Thwaites parameter at laminar separation
H_SEPARATION = 2.4  # shape factor taken as turbulent separation
X_TAIL = 0.90  # separation behind this station is small enough for a drag estimate
POLAR_REYNOLDS = (2e5, 1e6)

# Largest c_l/c_d of NACA 2412 listed by airfoiltools.com (XFOIL, Mach 0) for the
# Reynolds numbers of the site, with Ncrit = 9 (smooth) and Ncrit = 5 (disturbed).
SITE_REYNOLDS = (5e4, 1e5, 2e5, 5e5, 1e6)
SITE_BEST_RATIO = {
    9: (32.5, 50.0, 66.6, 87.3, 101.4),
    5: (34.6, 49.4, 62.6, 78.3, 87.0),
}

# XFOIL 6.9 results published on airfoiltools.com for NACA 2412, Mach 0, Ncrit 9:
# Reynolds number -> (alpha in deg, c_l, c_d). Used only for comparison.
XFOIL_2412 = {
    2e5: (
        (0, 0.2860, 0.01001),
        (2, 0.5193, 0.01005),
        (4, 0.7080, 0.01141),
        (6, 0.8911, 0.01338),
        (8, 1.0370, 0.01896),
        (10, 1.1606, 0.02701),
        (12, 1.2809, 0.03736),
        (14, 1.3198, 0.05245),
    ),
    1e6: (
        (-2, 0.0272, 0.00653),
        (0, 0.2442, 0.00568),
        (2, 0.4549, 0.00581),
        (4, 0.7153, 0.00711),
        (6, 0.9016, 0.00945),
        (8, 1.0885, 0.01270),
        (10, 1.2696, 0.01591),
        (12, 1.4114, 0.02015),
        (14, 1.5228, 0.02622),
    ),
}


# --------------------------------------------------------------------------
# Geometry
# --------------------------------------------------------------------------
def parse_naca4(code):
    """Return (m, p, t) as chord fractions from a 4-digit NACA code."""
    if len(code) != 4 or not code.isdigit():
        raise ValueError(f"expected a 4-digit NACA code, got {code!r}")
    if code[0] != "0" and code[1] == "0":
        raise ValueError(f"NACA {code}: camber needs a nonzero position digit")
    return int(code[0]) / 100, int(code[1]) / 10, int(code[2:]) / 100


def camber_slope(x, m, p):
    """Slope dz/dx of the NACA 4-digit mean camber line on a unit chord."""
    x = np.asarray(x, dtype=float)
    if m == 0 or p == 0:
        return np.zeros_like(x)
    return np.where(x < p, 2 * m / p**2 * (p - x), 2 * m / (1 - p) ** 2 * (p - x))


def camber_line(x, m, p):
    """Mean camber line z(x) of a NACA 4-digit section on a unit chord."""
    x = np.asarray(x, dtype=float)
    if m == 0 or p == 0:
        return np.zeros_like(x)
    return np.where(
        x < p,
        m / p**2 * (2 * p * x - x**2),
        m / (1 - p) ** 2 * ((1 - 2 * p) + 2 * p * x - x**2),
    )


def naca4_panels(code, n_panels=N_PANELS):
    """Panel end points, clockwise from the lower trailing edge, closed TE.

    Uses cosine spacing in x and the closed-trailing-edge thickness
    coefficient -0.1036 so that the first and last points coincide.
    """
    m, p, t = parse_naca4(code)
    if t == 0:
        raise ValueError("the panel method needs a section with some thickness")
    beta = np.linspace(0.0, np.pi, n_panels // 2 + 1)
    x = 0.5 * (1 - np.cos(beta))
    yt = (
        5
        * t
        * (
            0.2969 * np.sqrt(x)
            - 0.1260 * x
            - 0.3516 * x**2
            + 0.2843 * x**3
            - 0.1036 * x**4
        )
    )
    zc = camber_line(x, m, p)
    theta = np.arctan(camber_slope(x, m, p))
    xu, yu = x - yt * np.sin(theta), zc + yt * np.cos(theta)
    xl, yl = x + yt * np.sin(theta), zc - yt * np.cos(theta)
    xs = np.concatenate([xl[::-1], xu[1:]])
    ys = np.concatenate([yl[::-1], yu[1:]])
    return xs, ys


# --------------------------------------------------------------------------
# Thin-airfoil theory
# --------------------------------------------------------------------------
def _theta_p(p):
    return np.arccos(1 - 2 * p) if 0 < p < 1 else 0.0


def zero_lift_angle(code):
    """alpha_L0 = -(1/pi) int_0^pi dz/dx (cos(theta) - 1) dtheta, in radians."""
    m, p, _ = parse_naca4(code)

    def integrand(th):
        return camber_slope(0.5 * (1 - np.cos(th)), m, p) * (np.cos(th) - 1)

    value, _ = quad(integrand, 0.0, np.pi, points=[_theta_p(p)], limit=200)
    return -value / np.pi


def fourier_coefficients(code, alpha, n_terms=20):
    """Thin-airfoil coefficients A_0 ... A_n at angle of attack alpha (rad)."""
    m, p, _ = parse_naca4(code)

    def slope(th):
        return camber_slope(0.5 * (1 - np.cos(th)), m, p)

    pts = [_theta_p(p)]
    a = np.zeros(n_terms + 1)
    a[0] = alpha - quad(slope, 0, np.pi, points=pts, limit=200)[0] / np.pi
    for n in range(1, n_terms + 1):
        integral = quad(
            lambda th, n=n: slope(th) * np.cos(n * th),
            0,
            np.pi,
            points=pts,
            limit=200,
        )[0]
        a[n] = 2 / np.pi * integral
    return a


def thin_airfoil_coefficients(code, alpha):
    """Return (c_l, c_m about c/4) from thin-airfoil theory at alpha (rad)."""
    a = fourier_coefficients(code, alpha, n_terms=2)
    cl = np.pi * (2 * a[0] + a[1])
    cm_quarter = np.pi / 4 * (a[2] - a[1])
    return cl, cm_quarter


def thin_airfoil_loading(code, alpha, x):
    """Chordwise load Delta C_p = C_p,lower - C_p,upper from thin-airfoil theory."""
    a = fourier_coefficients(code, alpha)
    th = np.arccos(1 - 2 * np.asarray(x))
    dcp = a[0] * (1 + np.cos(th)) / np.sin(th)
    for n in range(1, len(a)):
        dcp = dcp + a[n] * np.sin(n * th)
    return 4 * dcp


# --------------------------------------------------------------------------
# Hess-Smith panel method
# --------------------------------------------------------------------------
def panel_influence(xs, ys):
    """Normal and tangential influence of unit sources and the unit vortex.

    Returns (An, At, Bn, Bt): An[i, j], At[i, j] are the normal and tangential
    velocities at control point i induced by a unit source density on panel j;
    Bn[i], Bt[i] those induced by a unit counter-clockwise vortex density on
    every panel. Also returns midpoints, unit tangents, normals and lengths.
    """
    xa, ya, xb, yb = xs[:-1], ys[:-1], xs[1:], ys[1:]
    length = np.hypot(xb - xa, yb - ya)
    tx, ty = (xb - xa) / length, (yb - ya) / length
    nx, ny = -ty, tx  # outward for a clockwise ordering
    xm, ym = 0.5 * (xa + xb), 0.5 * (ya + yb)

    # Control point i expressed in the local frame of panel j.
    dx, dy = xm[:, None] - xa[None, :], ym[:, None] - ya[None, :]
    xl = dx * tx[None, :] + dy * ty[None, :]
    yl = dx * nx[None, :] + dy * ny[None, :]
    r1 = np.hypot(xl, yl)
    r2 = np.hypot(xl - length[None, :], yl)
    beta = np.arctan2(yl, xl - length[None, :]) - np.arctan2(yl, xl)
    beta = np.where(beta > np.pi, beta - 2 * np.pi, beta)
    beta = np.where(beta < -np.pi, beta + 2 * np.pi, beta)
    np.fill_diagonal(beta, np.pi)
    log_term = np.log(r1 / r2)
    np.fill_diagonal(log_term, 0.0)

    # Local velocities of a unit source (us, vs) and a unit ccw vortex (uv, vv).
    us, vs = log_term / (2 * np.pi), beta / (2 * np.pi)
    uv, vv = -beta / (2 * np.pi), log_term / (2 * np.pi)

    def to_global(u, v):
        return u * tx[None, :] + v * nx[None, :], u * ty[None, :] + v * ny[None, :]

    usx, usy = to_global(us, vs)
    uvx, uvy = to_global(uv, vv)
    an = usx * nx[:, None] + usy * ny[:, None]
    at = usx * tx[:, None] + usy * ty[:, None]
    bn = (uvx * nx[:, None] + uvy * ny[:, None]).sum(axis=1)
    bt = (uvx * tx[:, None] + uvy * ty[:, None]).sum(axis=1)
    geometry = dict(xm=xm, ym=ym, tx=tx, ty=ty, nx=nx, ny=ny, length=length)
    return an, at, bn, bt, geometry


def solve_panels(xs, ys, alpha):
    """Solve the Hess-Smith system at alpha (rad) for unit free-stream speed.

    Returns a dict with the surface tangential speed, C_p, c_l from pressure
    integration, c_l from Kutta-Joukowski, c_m about the quarter chord and the
    clockwise circulation.
    """
    an, at, bn, bt, geo = panel_influence(xs, ys)
    n = len(geo["length"])
    ux, uy = np.cos(alpha), np.sin(alpha)
    a = np.zeros((n + 1, n + 1))
    rhs = np.zeros(n + 1)
    a[:n, :n] = an
    a[:n, n] = bn
    rhs[:n] = -(ux * geo["nx"] + uy * geo["ny"])
    # Kutta condition: equal speeds leaving the trailing edge on both sides.
    a[n, :n] = at[0] + at[-1]
    a[n, n] = bt[0] + bt[-1]
    rhs[n] = -(
        ux * (geo["tx"][0] + geo["tx"][-1]) + uy * (geo["ty"][0] + geo["ty"][-1])
    )
    sol = np.linalg.solve(a, rhs)
    q, gamma = sol[:n], sol[n]

    vt = at @ q + gamma * bt + ux * geo["tx"] + uy * geo["ty"]
    cp = 1 - vt**2
    fx = np.sum(-cp * geo["nx"] * geo["length"])
    fy = np.sum(-cp * geo["ny"] * geo["length"])
    cl_pressure = fy * np.cos(alpha) - fx * np.sin(alpha)
    # Pitching moment about (0.25, 0); nose-up is clockwise, so the sign flips.
    rx, ry = geo["xm"] - 0.25, geo["ym"]
    cm = np.sum(cp * geo["length"] * (rx * geo["ny"] - ry * geo["nx"]))
    circulation = -gamma * geo["length"].sum()  # clockwise positive
    return dict(
        x=geo["xm"],
        y=geo["ym"],
        cp=cp,
        vt=vt,
        cl=cl_pressure,
        cl_kj=2 * circulation,
        cm_quarter=cm,
        circulation=circulation,
        source_sum=np.sum(q * geo["length"]),
        q=q,
        gamma=gamma,
    )


def velocity_field(xs, ys, solution, alpha, x, y):
    """Velocity (u, v) at the points (x, y) outside the section, unit free stream."""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    length = np.hypot(np.diff(xs), np.diff(ys))
    tx, ty = np.diff(xs) / length, np.diff(ys) / length
    dx, dy = x[..., None] - xs[:-1], y[..., None] - ys[:-1]
    xl, yl = dx * tx + dy * ty, -dx * ty + dy * tx
    log_term = np.log(np.hypot(xl, yl) / np.hypot(xl - length, yl)) / (2 * np.pi)
    # Angle subtended by the panel; the atan2 of the cross and dot products of
    # the vectors to its two ends needs no unwrapping.
    beta = np.arctan2(yl * length, xl * (xl - length) + yl**2) / (2 * np.pi)
    ut = solution["q"] * log_term - solution["gamma"] * beta
    un = solution["q"] * beta + solution["gamma"] * log_term
    u = np.cos(alpha) + np.sum(ut * tx - un * ty, axis=-1)
    v = np.sin(alpha) + np.sum(ut * ty + un * tx, axis=-1)
    return u, v


def advect(xs, ys, solution, alpha, x0, y0, times):
    """Positions of fluid particles released at (x0, y0), shape (times, particles)."""
    n = len(x0)

    def rhs(_, state):
        u, v = velocity_field(xs, ys, solution, alpha, state[:n], state[n:])
        return np.concatenate([u, v])

    start = np.concatenate([x0, y0])
    span = (times[0], times[-1])
    path = solve_ivp(rhs, span, start, t_eval=times, rtol=1e-7, atol=1e-9).y
    return path[:n].T, path[n:].T


# --------------------------------------------------------------------------
# Integral boundary layer on the panel-method pressures
# --------------------------------------------------------------------------
def surface_speed(solution):
    """Edge speed along each surface: {side: (s, x, u_e)} from the stagnation point.

    s is the arc length in chords. The stagnation point is where the tangential
    speed of the panel solution changes sign.
    """
    x, y, vt = solution["x"], solution["y"], solution["vt"]
    k = np.flatnonzero((vt[:-1] < 0) & (vt[1:] >= 0))[0]
    w = vt[k] / (vt[k] - vt[k + 1])
    xs, ys = x[k] + w * (x[k + 1] - x[k]), y[k] + w * (y[k + 1] - y[k])
    sides = {}
    for side, part in (("upper", slice(k + 1, None)), ("lower", slice(k, None, -1))):
        px, py = np.r_[xs, x[part]], np.r_[ys, y[part]]
        s = np.r_[0.0, np.cumsum(np.hypot(np.diff(px), np.diff(py)))]
        sides[side] = (s, px, np.r_[0.0, np.abs(vt[part])])
    return sides


def thwaites_shape(lam):
    """Shape factor H and shear parameter l of Thwaites's method."""
    lam = np.clip(lam, LAMBDA_SEPARATION, 0.1)
    rising = lam >= 0
    h = np.where(
        rising, 2.61 - 3.75 * lam + 5.24 * lam**2, 2.088 + 0.0731 / (0.14 + lam)
    )
    shear = np.where(
        rising,
        0.22 + 1.57 * lam - 1.8 * lam**2,
        0.22 + 1.402 * lam + 0.018 * lam / (0.107 + lam),
    )
    return h, shear


def head_h1(h):
    """Entrainment shape factor H_1(H) of Head's method (Cebeci-Bradshaw fit)."""
    if h <= 1.6:
        return 3.3 + 0.8234 * max(h - 1.1, 1e-3) ** -1.287
    return 3.3 + 1.5501 * (h - 0.6778) ** -3.064


def head_h(h1):
    """Inverse of head_h1."""
    if h1 <= 3.31:
        return 4.0
    if h1 >= head_h1(1.6):
        return 1.1 + ((h1 - 3.3) / 0.8234) ** (-1 / 1.287)
    return 0.6778 + ((h1 - 3.3) / 1.5501) ** (-1 / 3.064)


def boundary_layer(s, x, ue, reynolds, trip=None):
    """Boundary layer on one surface; lengths in chords, speeds in free streams.

    Laminar part by Thwaites's integral, transition by Michel's criterion, at
    laminar separation, or at the station `trip`, whichever comes first;
    turbulent part by Head's entrainment method. Returns a dictionary with the
    chord stations of transition, laminar separation (if transition did not
    come first) and turbulent separation (None if absent), and the drag
    coefficient of this surface from the Squire-Young formula, which is None
    when the turbulent layer separates ahead of X_TAIL.
    """
    nu = 1.0 / reynolds
    speed = PchipInterpolator(s, ue)
    station = PchipInterpolator(s, x)
    # From the most forward point on, x grows with s.
    front = int(np.argmin(x))
    s_end = brentq(lambda a: station(a) - X_END, s[front], s[-1])
    fine = s_end * np.linspace(0, 1, 2001) ** 1.5
    u, du = speed(fine), speed.derivative()(fine)
    slope0 = ue[1] / s[1]
    integral = cumulative_trapezoid(u**5, fine, initial=0.0)
    theta2 = np.full_like(fine, 0.075 * nu / slope0)
    theta2[1:] = 0.45 * nu * integral[1:] / u[1:] ** 6
    # Close to the stagnation point the quotient is 0/0; use its limit there.
    near = fine < s[1]
    theta2[near] = 0.075 * nu / slope0
    lam = theta2 * du / nu
    re_theta = u * np.sqrt(theta2) / nu
    re_s = np.maximum(u * fine / nu, 1.0)
    michel = 1.174 * (1 + 22400 / re_s) * re_s**0.46
    along = station(fine)

    def first(condition):
        hits = np.flatnonzero(condition & ~near)
        return hits[0] if len(hits) else len(fine) - 1

    i_sep = first(lam <= LAMBDA_SEPARATION)
    i_tr = first(re_theta >= michel)
    if trip is not None:
        i_tr = min(i_tr, first((along >= trip) & (fine > s[front])))
    last = len(fine) - 1
    start = min(i_sep, i_tr)
    result = dict(
        x_transition=float(along[start]),
        x_laminar_separation=float(along[i_sep]) if i_sep < last else None,
        bubble=bool(i_sep < i_tr),
        x_turbulent_separation=None,
    )
    theta, h = np.sqrt(theta2[start]), float(thwaites_shape(lam[start])[0])
    if start < last:

        def rhs(a, state):
            th, mass = state
            v, dv = float(speed(a)), float(speed.derivative()(a))
            shape = head_h(mass / (v * th))
            friction = 0.246 * 10 ** (-0.678 * shape) * max(v * th / nu, 1.0) ** -0.268
            entrained = v * 0.0306 * max(mass / (v * th) - 3.0, 1e-6) ** -0.6169
            return [friction / 2 - (shape + 2) * th * dv / v, entrained]

        def separated(a, state):
            return head_h(state[1] / (float(speed(a)) * state[0])) - H_SEPARATION

        separated.terminal = True
        y0 = [theta, u[start] * theta * head_h1(1.4)]
        sol = solve_ivp(
            rhs, (fine[start], s_end), y0, rtol=1e-6, atol=1e-12, events=separated
        )
        theta = sol.y[0, -1]
        h = head_h(sol.y[1, -1] / (float(speed(sol.t[-1])) * theta))
        if sol.t_events[0].size:
            result["x_turbulent_separation"] = float(station(sol.t[-1]))
    result["theta_end"], result["h_end"] = float(theta), float(h)
    attached = result["x_turbulent_separation"] is None
    s_last = s_end if attached else sol.t[-1]
    attached = attached or result["x_turbulent_separation"] > X_TAIL
    drag = 2 * theta * float(speed(s_last)) ** ((h + 5) / 2)
    result["cd"] = float(drag) if attached else None
    return result


def section_drag(code, alpha_deg, reynolds, trip=None, n_panels=200):
    """Return (c_l, c_d, upper, lower); c_d is None where the flow separates."""
    xs, ys = naca4_panels(code, n_panels)
    solution = solve_panels(xs, ys, np.radians(alpha_deg))
    sides = {
        name: boundary_layer(*data, reynolds, trip)
        for name, data in surface_speed(solution).items()
    }
    parts = [side["cd"] for side in sides.values()]
    cd = None if None in parts else sum(parts)
    return solution["cl"], cd, sides["upper"], sides["lower"]


# --------------------------------------------------------------------------
# Finite wing and aircraft performance
# --------------------------------------------------------------------------
def aspect_ratio(span=SPAN, area=WING_AREA):
    return span**2 / area


def induced_drag_factor(ar, e=OSWALD):
    """k in C_D = C_D0 + k C_L^2."""
    return 1 / (np.pi * e * ar)


def finite_wing_slope(a2d, ar, e=OSWALD):
    """Lift-curve slope of a finite wing, a / (1 + a/(pi e AR)) per radian."""
    return a2d / (1 + a2d / (np.pi * e * ar))


def drag_polar(cl, cd0=CD0, k=None):
    k = induced_drag_factor(aspect_ratio()) if k is None else k
    return cd0 + k * cl**2


def max_lift_to_drag(cd0=CD0, k=None):
    """Return (C_L*, (L/D)_max) for a parabolic polar."""
    k = induced_drag_factor(aspect_ratio()) if k is None else k
    cl_star = np.sqrt(cd0 / k)
    return cl_star, 1 / (2 * np.sqrt(cd0 * k))


def level_flight_speed(cl, mass=MASS, rho=RHO, area=WING_AREA):
    """Speed at which lift equals weight for lift coefficient cl."""
    return np.sqrt(2 * mass * G / (rho * area * cl))


def power_required(speed, mass=MASS, rho=RHO, area=WING_AREA, cd0=CD0, k=None):
    """Power D V needed for steady level flight at the given speeds (W)."""
    k = induced_drag_factor(aspect_ratio()) if k is None else k
    q = 0.5 * rho * speed**2
    cl = mass * G / (q * area)
    return q * area * (cd0 + k * cl**2) * speed


# --------------------------------------------------------------------------
# Figures
# --------------------------------------------------------------------------
def plot_pressure(code, xs, ys, alpha_deg):
    """Surface pressure from the panel method and the chordwise load."""
    alpha = np.radians(alpha_deg)
    res = solve_panels(xs, ys, alpha)
    n_half = len(res["x"]) // 2
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6))

    ax = axes[0]
    upper, lower = slice(n_half, None), slice(None, n_half)
    ax.fill(res["x"], res["cp"], color=C.blue, alpha=0.08, lw=0)
    ax.plot(res["x"][upper], res["cp"][upper], color=C.blue)
    ax.plot(res["x"][lower], res["cp"][lower], color=C.orange)
    k = n_half + int(np.argmin(abs(res["x"][upper] - 0.3)))
    ax.text(0.33, res["cp"][k] - 0.08, "upper surface", color=C.blue)
    ax.text(0.33, 0.27, "lower surface", color=C.orange)
    ax.axhline(0, color=C.gray, lw=0.8)
    ax.set(xlabel="$x/c$", ylabel="$C_p$ (suction upward)")
    ax.set_title(f"NACA {code} at {alpha_deg:g}°: $c_l$ = {res['cl']:.2f}")
    ax.set_ylim(1.75, None)
    ax.set_ylim(1.75, min(res["cp"].min(), -0.5) - 0.2)
    ax.fill(xs, 1.4 - ys, color=C.light, ec=C.gray, lw=1)

    ax = axes[1]
    x_lower = res["x"][lower][::-1]
    cp_upper = np.interp(x_lower, res["x"][upper], res["cp"][upper])
    xt = np.linspace(0.005, 0.995, 400)
    thickness = parse_naca4(code)[2]
    label = f"panel method, {100 * thickness:.0f}% thick"
    ax.plot(x_lower, res["cp"][lower][::-1] - cp_upper, color=C.blue, label=label)
    load = thin_airfoil_loading(code, alpha, xt)
    ax.plot(xt, load, "--", color=C.orange, label="thin-airfoil theory")
    ax.set_ylim(0, 4)
    ax.set(xlabel="$x/c$", ylabel=r"load $C_{p,l} - C_{p,u}$")
    ax.set_title("Most of the load sits near the nose")
    ax.legend()
    fig.tight_layout()
    return fig, res


def plot_lift_and_polar(code, xs, ys):
    """Lift curves of section and wing, aircraft polar and power curve."""
    alpha = np.radians(ALPHA_RANGE)
    alpha_l0 = zero_lift_angle(code)
    cl_thin = 2 * np.pi * (alpha - alpha_l0)
    cl_panel = np.array([solve_panels(xs, ys, a)["cl"] for a in alpha])
    ar = aspect_ratio()
    a3d = finite_wing_slope(2 * np.pi, ar)
    slope, intercept = np.polyfit(alpha, cl_panel, 1)

    fig, axes = plt.subplots(1, 3, figsize=(14, 4.6))
    ax = axes[0]
    ax.plot(ALPHA_RANGE, cl_panel, "o", ms=5, color=C.blue, label="section, panels")
    ax.plot(ALPHA_RANGE, cl_thin, color=C.orange, label="section, thin airfoil")
    wing = a3d * (alpha - alpha_l0)
    ax.plot(ALPHA_RANGE, wing, color=C.aqua, label=f"wing, aspect ratio {ar:.1f}")
    ax.axhline(0, color=C.gray, lw=0.8)
    ax.set(xlabel=r"angle of attack $\alpha$ [deg]", ylabel="lift coefficient")
    ax.set_title("A finite wing lifts less")
    ax.legend(fontsize=10, loc="upper left")

    k = induced_drag_factor(ar)
    cl = np.linspace(-0.2, CL_MAX, 200)
    cl_star, ld_max = max_lift_to_drag(k=k)
    ax = axes[1]
    ax.plot(drag_polar(cl, k=k), cl, color=C.blue)
    reach = np.array([0, 0.1])
    ax.plot(reach, reach * ld_max, "--", color=C.gray, lw=1.2)
    ax.plot(2 * CD0, cl_star, "o", color=C.red, ms=8)
    text = f"$L/D$ = {ld_max:.1f}\nat $C_L$ = {cl_star:.2f}"
    ax.annotate(text, (2 * CD0, cl_star), (0.085, 0.55), color=C.red)
    ax.set_xlim(0, 0.18)
    ax.set(xlabel="$C_D$", ylabel="$C_L$", title="Best $L/D$ is a tangent")

    ax = axes[2]
    v_stall = level_flight_speed(CL_MAX)
    v = np.linspace(v_stall, 75, 300)
    q = 0.5 * RHO * v**2
    parasite = q * WING_AREA * CD0 * v / 1e3
    total = power_required(v, k=k) / 1e3
    ax.plot(v, total, color=C.blue, label="total")
    ax.plot(v, parasite, color=C.orange, lw=1.5, label="zero-lift drag")
    ax.plot(v, total - parasite, color=C.aqua, lw=1.5, label="induced drag")
    v_md = level_flight_speed(cl_star)
    v_mp = level_flight_speed(np.sqrt(3 * CD0 / k))
    marks = ((v_mp, "v", "least power"), (v_md, "o", "least drag"))
    for speed, marker, name in marks:
        height = power_required(speed, k=k) / 1e3
        label = f"{name}, {speed:.1f} m/s"
        ax.plot(speed, height, marker, color=C.red, ms=8, label=label)
    ax.set(ylim=(0, 125), xlabel="true airspeed [m/s]", ylabel="power [kW]")
    ax.set_title(f"Level flight from the stall, {v_stall:.0f} m/s")
    ax.legend(fontsize=10, loc="upper left")
    fig.tight_layout()
    return fig, dict(
        alpha_l0=alpha_l0,
        slope_panel=slope,
        alpha_l0_panel=-intercept / slope,
        a3d=a3d,
        k=k,
        cl_star=cl_star,
        ld_max=ld_max,
        v_md=v_md,
        v_mp=v_mp,
        v_stall=v_stall,
    )


def transit_columns(xs, ys, alpha, interval=0.25, n_columns=9):
    """Columns of air released upstream, all seen at one instant.

    Every column starts as a vertical line at x = -1 and is older than the next
    by `interval` (chords per free-stream speed). Returns the starting heights
    and the positions, shape (columns, particles), and the starting height that
    separates the air above from the air below the section.
    """
    solution = solve_panels(xs, ys, alpha)

    def passes_above(y0):
        _, y = advect(
            xs, ys, solution, alpha, np.array([-1.0]), np.array([y0]), [0, 1.3]
        )
        # After 1.3 chord times the particle is over or under the front part.
        return y[-1, 0] > 0.02

    low, high = -0.6, 0.4
    for _ in range(16):
        middle = 0.5 * (low + high)
        low, high = (low, middle) if passes_above(middle) else (middle, high)
    split = 0.5 * (low + high)
    offset = np.r_[0.004, 0.012, np.arange(0.03, 0.95, 0.03)]
    y0 = np.r_[split - offset[::-1], split + offset]
    times = interval * np.arange(1, n_columns + 1)
    x, y = advect(xs, ys, solution, alpha, np.full(len(y0), -1.0), y0, np.r_[0, times])
    return y0, x[1:], y[1:], split


def transit_times(xs, ys, alpha, offset=0.004):
    """Times at which neighbouring parcels above and below reach x = 1 (c/V)."""
    y0, *_, split = transit_columns(xs, ys, alpha, n_columns=1)
    solution = solve_panels(xs, ys, alpha)
    times = np.linspace(0, 4, 1601)
    start = np.array([split + offset, split - offset])
    x, _ = advect(xs, ys, solution, alpha, np.full(2, -1.0), start, times)
    nose = [np.interp(0.0, x[:, i], times) for i in range(2)]
    tail = [np.interp(1.0, x[:, i], times) for i in range(2)]
    return np.array(nose), np.array(tail), x, times


def plot_transit(code, xs, ys, alpha_deg):
    """Air columns before, on and behind a lifting section."""
    alpha = np.radians(alpha_deg)
    y0, x, y, split = transit_columns(xs, ys, alpha)
    fig, ax = plt.subplots(figsize=(10.5, 4.6))
    above = y0 > split
    for xi, yi in zip(x, y, strict=True):
        ax.plot(xi[above], yi[above], ".-", color=C.blue, ms=5, lw=1)
        ax.plot(xi[~above], yi[~above], ".-", color=C.orange, ms=5, lw=1)
    ax.fill(xs, ys, color=C.light, ec=C.ink, lw=1.2, zorder=3)
    ax.set_aspect("equal")
    ax.set(xlim=(-0.85, 1.85), ylim=(-0.55, 0.6))
    ax.set(xlabel="$x/c$", ylabel="$y/c$")
    ax.set_title("Columns of air that started straight: the upper half wins")
    ax.text(1.62, 0.3, "went above", color=C.blue, ha="center")
    ax.text(1.42, -0.3, "went below", color=C.orange, ha="center")
    fig.tight_layout()
    return fig


def center_of_pressure(cl, cm_quarter):
    """Chord fraction where the resultant acts, 1/4 - c_m,c/4 / c_l."""
    return 0.25 - cm_quarter / cl


def plot_center_of_pressure(code, xs, ys, angles=(0, 4, 8, 12)):
    """Pressure at several angles of attack and the travel of its centre."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.5, 4.6))
    for angle, color in zip(angles, (C.aqua, C.blue, C.violet, C.red), strict=True):
        res = solve_panels(xs, ys, np.radians(angle))
        half = len(res["x"]) // 2
        label = f"{angle}°, $c_l$ = {res['cl']:.2f}"
        left.plot(res["x"][half:], res["cp"][half:], color=color, label=label)
    left.invert_yaxis()
    left.axhline(0, color=C.gray, lw=0.8)
    left.set(xlabel="$x/c$", ylabel="upper-surface $C_p$ (suction upward)")
    left.set_title("The suction peak grows and sharpens")
    left.legend(title="angle of attack", fontsize=10)

    sweep = np.linspace(-1.5, 12, 55)
    out = [solve_panels(xs, ys, np.radians(a)) for a in sweep]
    cl = np.array([r["cl"] for r in out])
    cm = np.array([r["cm_quarter"] for r in out])
    right.plot(cl, center_of_pressure(cl, cm), color=C.blue, label="panel method")
    cm_thin = thin_airfoil_coefficients(code, 0.0)[1]
    thin = center_of_pressure(cl, cm_thin)
    right.plot(cl, thin, "--", color=C.orange, label="thin-airfoil theory")
    right.axhline(0.25, color=C.gray, lw=1)
    right.text(1.65, 0.222, "quarter chord", color=C.gray, ha="right", size=10)
    right.set(xlim=(0, 1.7), ylim=(0.2, 1.0))
    right.set(xlabel="$c_l$", ylabel="centre of pressure $x_{cp}/c$")
    right.set_title("The centre of pressure wanders")
    right.legend()
    fig.tight_layout()
    return fig


def crossover_reynolds(code, alpha_deg):
    """Reynolds number at which transition and laminar separation coincide."""
    solution = solve_panels(*naca4_panels(code, 200), np.radians(alpha_deg))
    s, x, ue = surface_speed(solution)["upper"]

    def margin(log_re):
        layer = boundary_layer(s, x, ue, 10**log_re)
        return -1.0 if layer["bubble"] else 1.0

    return 10 ** brentq(margin, 4.5, 7.5, xtol=1e-4)


def plot_regimes(code, alpha_deg):
    """Transition against laminar separation, and profile drag, over Re."""
    solution = solve_panels(*naca4_panels(code, 200), np.radians(alpha_deg))
    sides = surface_speed(solution)
    re = np.logspace(4.7, 7.5, 70)
    upper = [boundary_layer(*sides["upper"], r) for r in re]
    lower = [boundary_layer(*sides["lower"], r) for r in re]
    bubble = np.array([layer["bubble"] for layer in upper])
    x_tr = np.array([layer["x_transition"] for layer in upper])
    x_sep = upper[0]["x_laminar_separation"]
    re_cross = crossover_reynolds(code, alpha_deg)

    fig, (left, right) = plt.subplots(1, 2, figsize=(11.5, 4.6), sharex=True)
    left.semilogx(re[~bubble], x_tr[~bubble], color=C.blue)
    left.axhline(x_sep, color=C.red, ls="--", lw=1.5)
    left.semilogx(re[bubble], x_tr[bubble], color=C.red, lw=3)
    left.axvline(re_cross, color=C.gray, lw=1, ls=":")
    left.text(6e4, x_sep + 0.02, "laminar layer\nseparates first", color=C.red)
    left.text(3e6, 0.21, "transition\ncomes first", color=C.blue)
    left.set(ylim=(0, 0.6), ylabel="$x/c$ on the upper surface")
    left.set_title(f"NACA {code} at {alpha_deg:g}°: which comes first?")

    cd = np.array(
        [
            np.nan if None in (u["cd"], low["cd"]) else u["cd"] + low["cd"]
            for u, low in zip(upper, lower, strict=True)
        ]
    )
    ok = ~bubble
    right.loglog(re[ok], cd[ok], color=C.blue, label="section, computed")
    right.loglog(re, 2 * 1.328 / re**0.5, ":", color=C.aqua, label="plate, laminar")
    turbulent = 2 * 0.074 / re**0.2
    right.loglog(re, turbulent, "--", color=C.orange, label="plate, turbulent")
    right.set(ylim=(1e-3, 4e-2), ylabel="drag coefficient, both sides")
    right.set_title("The profile drag falls slowly")
    right.legend(fontsize=10)
    for ax in (left, right):
        ax.set_xlabel("chord Reynolds number")
    fig.tight_layout()
    return fig


def plot_section_polars(code="2412", compare=XFOIL_2412):
    """The plots of a polar page: this script's estimate against XFOIL's."""
    angles = np.arange(-2.0, 9.01, 0.5)
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.6))
    for re, color, name in (
        (POLAR_REYNOLDS[0], C.orange, "200 000"),
        (POLAR_REYNOLDS[1], C.blue, "1 000 000"),
    ):
        rows = [(a, *section_drag(code, a, re)[:2]) for a in angles]
        alpha, cl, cd = np.array([r for r in rows if r[2] is not None]).T
        a_x, cl_x, cd_x = np.array(compare[re]).T
        for ax, theirs, ours in (
            (axes[0], (cd_x, cl_x), (cd, cl)),
            (axes[1], (a_x, cl_x), (alpha, cl)),
            (axes[2], (a_x, cl_x / cd_x), (alpha, cl / cd)),
        ):
            ax.plot(*theirs, "o-", color=color, ms=5, label=f"XFOIL, $Re$ = {name}")
            ax.plot(*ours, "--", color=color, lw=1.4, label="integral method")
    axes[0].set(xlim=(0, 0.055), xlabel="$c_d$", ylabel="$c_l$", title="Drag polar")
    axes[1].set(xlabel=r"$\alpha$ [deg]", ylabel="$c_l$", title="Lift curve")
    axes[2].set(xlabel=r"$\alpha$ [deg]", ylabel="$c_l/c_d$", title="Section $L/D$")
    axes[0].legend(fontsize=10, loc="lower right")
    fig.tight_layout()
    return fig


def parse_args(argv=None):
    parser = create_parser(__doc__)
    parser.add_argument(
        "--naca",
        default=DEFAULT_CODE,
        metavar="CODE",
        help=f"four-digit NACA designation (default: {DEFAULT_CODE})",
    )
    return parser.parse_args(argv)


def wing_ratio(cl, cd, ar, e=0.9):
    """Lift-to-drag ratio of a bare wing whose sections have the polar (cl, cd)."""
    cl, cd = np.asarray(cl), np.asarray(cd)
    return cl / (cd + cl**2 / (np.pi * e * ar))


def plot_polar_to_wing():
    """Best section ratio against Reynolds number, and what a wing keeps of it."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(12, 4.6))
    for ncrit, color, name in ((9, C.blue, "smooth"), (5, C.orange, "disturbed")):
        label = f"{name}, $N_{{crit}}$ = {ncrit}"
        best = SITE_BEST_RATIO[ncrit]
        left.semilogx(SITE_REYNOLDS, best, "o-", color=color, label=label)
    left.set(ylim=(0, 115), xlabel="chord Reynolds number")
    left.set_ylabel("largest $c_l/c_d$ of the section")
    left.set_title("NACA 2412 gets better with size")
    left.legend(loc="lower right")

    _, cl, cd = np.array(XFOIL_2412[1e6]).T
    fine = np.linspace(cl[0], cl[-1], 200)
    drag = PchipInterpolator(cl, cd)(fine)
    right.plot(fine, fine / drag, color=C.gray, label="section")
    for ar, color in ((20.0, C.blue), (7.5, C.orange)):
        right.plot(
            fine, wing_ratio(fine, drag, ar), color=color, label=f"$AR$ = {ar:g}"
        )
    right.set(ylim=(0, 115), xlabel="lift coefficient", ylabel="lift over drag")
    right.set_title("A wing keeps less than half of it")
    right.legend()
    fig.tight_layout()
    return fig


def main(argv=None):
    args = parse_args(argv)
    use_note_style()
    code = args.naca
    xs, ys = naca4_panels(code)
    alpha = np.radians(ALPHA_CP)
    fig_cp, res = plot_pressure(code, xs, ys, ALPHA_CP)
    fig_cl, summary = plot_lift_and_polar(code, xs, ys)

    cl_thin, cm_thin = thin_airfoil_coefficients(code, alpha)
    print(f"NACA {code}, {len(xs) - 1} panels")
    print(
        f"  thin airfoil: alpha_L0 = {np.degrees(summary['alpha_l0']):.3f} deg, "
        f"c_l({ALPHA_CP:g} deg) = {cl_thin:.3f}, c_m,c/4 = {cm_thin:.4f}"
    )
    print(
        f"  panel method: alpha_L0 = {np.degrees(summary['alpha_l0_panel']):.3f} deg, "
        f"dc_l/dalpha = {summary['slope_panel']:.3f} /rad, c_l({ALPHA_CP:g} deg) = "
        f"{res['cl']:.3f} (K-J {res['cl_kj']:.3f}), c_m,c/4 = {res['cm_quarter']:.4f}"
    )
    nose, tail, *_ = transit_times(xs, ys, alpha)
    print(
        f"  nose to tail: {tail[0] - nose[0]:.2f} c/V above, "
        f"{tail[1] - nose[1]:.2f} c/V below"
    )
    print("  profile drag (free transition):")
    for re in POLAR_REYNOLDS:
        _, cd, upper, _ = section_drag(code, ALPHA_CP, re)
        text = "separated" if cd is None else f"{cd:.5f}"
        event = "laminar separation" if upper["bubble"] else "transition"
        x_event = upper["x_transition"]
        print(f"    Re = {re:.0e}: c_d = {text}, upper {event} at x/c = {x_event:.2f}")
    print(f"  finite wing: AR = {aspect_ratio():.2f}, a_3D = {summary['a3d']:.3f} /rad")
    print(
        f"  polar: k = {summary['k']:.4f}, C_L* = {summary['cl_star']:.3f}, "
        f"(L/D)max = {summary['ld_max']:.2f}"
    )
    print(
        f"  speeds: stall {summary['v_stall']:.1f} m/s, min power {summary['v_mp']:.1f} m/s, "
        f"min drag {summary['v_md']:.1f} m/s"
    )

    figures = {
        "airplane_airfoil_pressure.png": fig_cp,
        "airplane_lift_curve_and_polar.png": fig_cl,
        "airplane_transit_time.png": plot_transit(code, xs, ys, ALPHA_CP),
        "airplane_center_of_pressure.png": plot_center_of_pressure(code, xs, ys),
        "airplane_boundary_layer_regimes.png": plot_regimes(code, ALPHA_CP),
        "airplane_section_polars.png": plot_section_polars(),
        "airplane_polar_to_wing.png": plot_polar_to_wing(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
