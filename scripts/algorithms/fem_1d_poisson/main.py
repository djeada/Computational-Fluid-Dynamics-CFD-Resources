"""Galerkin finite elements for the 1D Poisson equation with linear (P1) and quadratic (P2) elements.

Solves -u'' = f on (0, 1) with u(0) = u(1) = 0 for the manufactured solution
u(x) = exp(x) sin(pi x). Element stiffness matrices and load vectors are built
on a reference element with Gauss quadrature and assembled into a sparse
global system. The L2 and H1 errors fall as h^(p+1) and h^p.

Four short experiments with linear elements show what the notes discuss:
a solution with a singular derivative on uniform and graded meshes, a wall of
two materials, steady convection-diffusion with and without streamline
upwinding, and heat conduction from a discontinuous initial state.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import solve_banded
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import spsolve

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

DOMAIN_LENGTH = 1.0  # L [-]
N_GAUSS = 6  # Gauss points per element, exact for polynomials of degree 11
N_COARSE = 4  # elements in the solution panels
N_SINGULAR = (4, 8, 16, 32, 64, 128, 256)  # elements for the singular solution
GRADING = 5.0  # mesh x_i = (i / n)^5, fine near x = 0
N_REFINE = (2, 4, 8, 16, 32, 64, 128)  # element counts of the convergence study

GAUSS_X, GAUSS_W = np.polynomial.legendre.leggauss(N_GAUSS)
GAUSS_XI = 0.5 * (GAUSS_X + 1.0)  # points on the reference element [0, 1]
GAUSS_WI = 0.5 * GAUSS_W  # weights on [0, 1]


def exact_solution(x):
    return np.exp(x) * np.sin(np.pi * x)


def exact_derivative(x):
    return np.exp(x) * (np.sin(np.pi * x) + np.pi * np.cos(np.pi * x))


def source(x):
    """f = -u'' for the manufactured solution."""
    return -np.exp(x) * (
        (1.0 - np.pi**2) * np.sin(np.pi * x) + 2.0 * np.pi * np.cos(np.pi * x)
    )


def shape_functions(xi, degree):
    """Lagrange shape functions and their xi-derivatives on [0, 1].

    Local nodes are xi = 0, 1 for degree 1 and xi = 0, 1/2, 1 for degree 2.
    Returns arrays of shape (degree + 1, len(xi)).
    """
    xi = np.asarray(xi, dtype=float)
    if degree == 1:
        n = np.array([1.0 - xi, xi])
        dn = np.array([-np.ones_like(xi), np.ones_like(xi)])
    elif degree == 2:
        n = np.array(
            [
                2.0 * (xi - 0.5) * (xi - 1.0),
                4.0 * xi * (1.0 - xi),
                2.0 * xi * (xi - 0.5),
            ]
        )
        dn = np.array([4.0 * xi - 3.0, 4.0 - 8.0 * xi, 4.0 * xi - 1.0])
    else:
        raise ValueError("degree must be 1 or 2")
    return n, dn


def element_matrices(xa, xb, degree, f=source):
    """Element stiffness matrix K^e and load vector F^e on [xa, xb]."""
    h = xb - xa
    n, dn = shape_functions(GAUSS_XI, degree)
    dphi = dn / h  # d/dx = (1/h) d/dxi
    x = xa + h * GAUSS_XI
    k_e = (dphi * GAUSS_WI) @ dphi.T * h
    f_e = (n * GAUSS_WI) @ f(x) * h
    return k_e, f_e


def mesh(n_elements, degree, length=DOMAIN_LENGTH):
    """Global node coordinates and element connectivity (local node order)."""
    vertices = np.linspace(0.0, length, n_elements + 1)
    if degree == 1:
        connectivity = np.column_stack(
            [np.arange(n_elements), np.arange(1, n_elements + 1)]
        )
        return vertices, vertices, connectivity
    nodes = np.linspace(0.0, length, 2 * n_elements + 1)
    e = np.arange(n_elements)
    connectivity = np.column_stack([2 * e, 2 * e + 1, 2 * e + 2])
    return vertices, nodes, connectivity


def assemble(n_elements, degree, f=source):
    """Assemble the global stiffness matrix and load vector."""
    vertices, nodes, connectivity = mesh(n_elements, degree)
    k = lil_matrix((nodes.size, nodes.size))
    rhs = np.zeros(nodes.size)
    for e, dofs in enumerate(connectivity):
        k_e, f_e = element_matrices(vertices[e], vertices[e + 1], degree, f)
        k[np.ix_(dofs, dofs)] += k_e
        rhs[dofs] += f_e
    return k.tocsr(), rhs, vertices, nodes, connectivity


def solve(n_elements, degree, f=source, left=0.0, right=0.0):
    """Solve with Dirichlet values u(0) = left, u(L) = right.

    The boundary unknowns are eliminated: their columns move to the
    right-hand side and their rows are dropped.
    """
    k, rhs, vertices, nodes, connectivity = assemble(n_elements, degree, f)
    u = np.zeros(nodes.size)
    u[0], u[-1] = left, right
    interior = np.arange(1, nodes.size - 1)
    rhs_i = rhs[interior] - k[interior][:, [0, nodes.size - 1]] @ u[[0, -1]]
    u[interior] = spsolve(k[interior][:, interior].tocsc(), rhs_i)
    return vertices, nodes, connectivity, u


def evaluate(vertices, connectivity, u, degree, points_per_element=40):
    """Sample u_h finely inside every element for plotting."""
    xi = np.linspace(0.0, 1.0, points_per_element)
    n, _ = shape_functions(xi, degree)
    xs, us = [], []
    for e, dofs in enumerate(connectivity):
        xs.append(vertices[e] + (vertices[e + 1] - vertices[e]) * xi)
        us.append(u[dofs] @ n)
    return np.concatenate(xs), np.concatenate(us)


def errors(vertices, connectivity, u, degree):
    """L2 norm of u - u_h and H1 seminorm of u - u_h by Gauss quadrature."""
    n, dn = shape_functions(GAUSS_XI, degree)
    l2, h1 = 0.0, 0.0
    for e, dofs in enumerate(connectivity):
        h = vertices[e + 1] - vertices[e]
        x = vertices[e] + h * GAUSS_XI
        uh = u[dofs] @ n
        duh = u[dofs] @ dn / h
        l2 += h * np.sum(GAUSS_WI * (uh - exact_solution(x)) ** 2)
        h1 += h * np.sum(GAUSS_WI * (duh - exact_derivative(x)) ** 2)
    return np.sqrt(l2), np.sqrt(h1)


def convergence(degree, n_values=N_REFINE):
    """Mesh sizes and (L2, H1) errors for a refinement sequence."""
    result = np.array(
        [errors(*_drop_nodes(solve(n, degree)), degree) for n in n_values]
    )
    return 1.0 / np.array(n_values), result[:, 0], result[:, 1]


def _drop_nodes(solution):
    vertices, _, connectivity, u = solution
    return vertices, connectivity, u


def observed_orders(h, err):
    return np.log(err[:-1] / err[1:]) / np.log(h[:-1] / h[1:])


# ------------------------------------------------ experiments with linear elements
def p1_matrices(x, kappa=1.0):
    """Bands (3, n) of the stiffness and mass matrices of linear elements.

    ``x`` holds the nodes, ``kappa`` one conductivity per element or a scalar.
    """
    h = np.diff(x)
    k = np.broadcast_to(kappa, h.shape) / h
    stiffness, mass = np.zeros((3, x.size)), np.zeros((3, x.size))
    for bands, diagonal, off in ((stiffness, k, -k), (mass, h / 3, h / 6)):
        bands[1, :-1] += diagonal
        bands[1, 1:] += diagonal
        bands[0, 1:] = off
        bands[2, :-1] = off
    return stiffness, mass


def band_product(bands, u):
    """Product of a tridiagonal matrix in band storage with u."""
    result = bands[1] * u
    result[:-1] += bands[0, 1:] * u[1:]
    result[1:] += bands[2, :-1] * u[:-1]
    return result


def fix_value(bands, rhs, node, value):
    """Replace the equation of the first (0) or last (-1) node by u = value."""
    bands[1, node] = 1.0
    if node == 0:
        bands[0, 1] = 0.0
    else:
        bands[2, -2] = 0.0
    rhs[node] = value


def singular_h1_error(n_elements, grading=1.0, alpha=0.75):
    """H1 error of linear elements for u = x^alpha - x on the mesh x_i = (i/n)^grading.

    For -u'' = f in 1D the finite element solution equals u at the nodes, so the
    error of each element is that of the chord, int u'^2 - (chord slope)^2 h.
    """
    x = (np.arange(n_elements + 1) / n_elements) ** grading
    a = 2.0 * alpha - 1.0
    energy = alpha**2 / a * np.diff(x**a)  # integral of (alpha x^(alpha - 1))^2
    chord = np.diff(x**alpha) ** 2 / np.diff(x)
    return float(np.sqrt(np.sum(energy - chord)))


def composite_wall(n_elements, k_left=1.0, k_right=5.0, interface=0.5):
    """Temperature in a wall of two materials, u(0) = 1 and u(1) = 0, linear elements.

    An element that contains the interface uses the mean conductivity, which is
    the exact integral of kappa over the element.
    """
    x = np.linspace(0.0, 1.0, n_elements + 1)
    share = np.clip((interface - x[:-1]) / np.diff(x), 0.0, 1.0)
    bands, _ = p1_matrices(x, share * k_left + (1.0 - share) * k_right)
    rhs = np.zeros(x.size)
    fix_value(bands, rhs, 0, 1.0)
    fix_value(bands, rhs, -1, 0.0)
    return x, solve_banded((1, 1), bands, rhs)


def composite_wall_exact(x, k_left=1.0, k_right=5.0, interface=0.5):
    """Equal heat flux on both sides of the interface: resistances in series."""
    flux = 1.0 / (interface / k_left + (1.0 - interface) / k_right)
    return np.where(x < interface, 1.0 - flux * x / k_left, flux * (1.0 - x) / k_right)


def convection(n_elements, peclet, supg=False):
    """Linear elements for Pe u' = u'' on (0, 1), u(0) = 1 and u(1) = 0.

    Streamline upwinding adds the diffusion Pe^2 tau with
    tau = h / (2 Pe) (coth q - 1/q), q = Pe h / 2.
    """
    x = np.linspace(0.0, 1.0, n_elements + 1)
    q = 0.5 * peclet / n_elements
    added = q / np.tanh(q) - 1.0 if supg else 0.0
    bands, _ = p1_matrices(x, 1.0 + added)
    bands[0, 1:] += 0.5 * peclet
    bands[2, :-1] -= 0.5 * peclet
    rhs = np.zeros(x.size)
    fix_value(bands, rhs, 0, 1.0)
    fix_value(bands, rhs, -1, 0.0)
    return x, solve_banded((1, 1), bands, rhs)


def convection_exact(x, peclet):
    return 1.0 - (np.exp(peclet * (x - 1.0)) - np.exp(-peclet)) / -np.expm1(-peclet)


def heat_steps(n_elements, dt, steps, theta=1.0, lumped=False, heated=False):
    """u_t = u_xx on (0, 1) with linear elements and the theta scheme.

    Insulated ends and u = 1 on the left half at the start, or, if ``heated``, a
    wall at u = 0 whose left face is raised to u = 1 in the first step.

    Returns the nodes and the temperatures at every time level.
    """
    x = np.linspace(0.0, 1.0, n_elements + 1)
    stiffness, mass = p1_matrices(x)
    if lumped:
        row_sums = band_product(mass, np.ones(x.size))
        mass = np.zeros_like(mass)
        mass[1] = row_sums
    history = [np.where(x < 0.5, 1.0, np.where(x > 0.5, 0.0, 0.5))]
    if heated:
        history = [np.zeros(x.size)]
    for _ in range(steps):
        rhs = band_product(mass - (1.0 - theta) * dt * stiffness, history[-1])
        bands = mass + theta * dt * stiffness
        if heated:
            fix_value(bands, rhs, 0, 1.0)
        history.append(solve_banded((1, 1), bands, rhs))
    return x, np.array(history)


# ---------------------------------------------------------------------- figures
def plot_solution(coarse):
    """Hat functions that add up to the solution, and P1 against P2."""
    fig, axes = plt.subplots(1, 2, figsize=(13, 5), constrained_layout=True)
    x = np.linspace(0.0, DOMAIN_LENGTH, 400)

    ax = axes[0]
    vertices, nodes, connectivity, u = coarse[1]
    for i in range(1, nodes.size - 1):
        hat = np.zeros(nodes.size)
        hat[i] = u[i]
        ax.fill_between(nodes, hat, color=C.orange, alpha=0.18, lw=0)
        ax.plot(nodes[i - 1 : i + 2], hat[i - 1 : i + 2], color=C.orange, lw=1.2)
    ax.plot(nodes, u, "o-", color=C.orange, lw=2.5, label="their sum, $u_h$")
    ax.plot(x, exact_solution(x), color=C.blue, label="exact")
    ax.set(title="Three scaled hats add up to the solution", xlabel="$x$", ylabel="$u$")
    ax.legend(loc="upper left")

    ax = axes[1]
    for degree, color, name in (
        (1, C.orange, "linear elements"),
        (2, C.aqua, "quadratic elements"),
    ):
        vertices, _, connectivity, u = coarse[degree]
        xs, us = evaluate(vertices, connectivity, u, degree)
        ax.plot(xs, us - exact_solution(xs), color=color, label=name)
    ax.plot(vertices, 0 * vertices, "o", color=C.gray, label="element ends")
    ax.set(
        title="The error vanishes at the nodes", xlabel="$x$", ylabel="error $u_h - u$"
    )
    ax.legend(loc="lower left")
    return fig


def plot_convergence(studies):
    fig, axes = plt.subplots(1, 2, figsize=(13, 5), constrained_layout=True)
    ax = axes[0]
    for (degree, (h, l2, h1)), color in zip(
        studies.items(), (C.orange, C.aqua), strict=True
    ):
        name = "linear" if degree == 1 else "quadratic"
        ax.loglog(1 / h, h1, "s--", color=color, label=f"{name}, slope of $u$")
        ax.loglog(1 / h, l2, "o-", color=color, label=f"{name}, $u$ itself")
    ax.set(
        title="Smooth solution: higher degree, steeper line",
        xlabel="number of elements", ylabel="RMS error",
    )  # fmt: skip
    ax.legend()

    ax = axes[1]
    n = np.array(N_SINGULAR)
    for grading, color, name in (
        (1.0, C.red, "equal elements"),
        (GRADING, C.blue, "elements graded towards $x = 0$"),
    ):
        error = np.array([singular_h1_error(k, grading) for k in n])
        ax.loglog(n, error, "o-", color=color, label=name)
        ax.loglog(n, error[-1] * (n[-1] / n) ** (0.25 if grading == 1 else 1),
                  ":", color=C.gray, lw=1.2)  # fmt: skip
    ax.set(
        title=r"Infinite slope at $x = 0$: the mesh matters more",
        xlabel="number of linear elements", ylabel="RMS error of the slope",
    )  # fmt: skip
    ax.legend(loc="lower left")
    return fig


def plot_convection(n=10, peclet=50.0):
    fig, ax = plt.subplots(figsize=(8.5, 4.6))
    fine = np.linspace(0.0, 1.0, 800)
    ax.plot(fine, convection_exact(fine, peclet), color=C.blue, label="exact")
    for supg, color, name in (
        (False, C.red, "plain Galerkin"),
        (True, C.orange, "with streamline upwinding"),
    ):
        x, u = convection(n, peclet, supg)
        ax.plot(x, u, "o--", color=color, lw=1.5, label=name)
    ax.set(
        title="Strong convection makes the plain method oscillate",
        xlabel="$x$", ylabel="$u$",
    )  # fmt: skip
    ax.legend(loc="lower left")
    return fig


def plot_composite():
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.8), constrained_layout=True)
    fine = np.linspace(0.0, 1.0, 801)
    ax = axes[0]
    ax.axvspan(0.5, 1.0, color=C.light, alpha=0.4, lw=0)
    ax.plot(fine, composite_wall_exact(fine), color=C.blue, lw=3, label="exact")
    for n, color, name in (
        (4, C.orange, "4 elements, node at the joint"),
        (5, C.red, "5 elements, joint inside one"),
    ):
        x, u = composite_wall(n)
        ax.plot(x, u, "o--", color=color, lw=1.5, label=name)
    ax.text(0.04, 0.08, r"$\kappa = 1$", fontsize=14)
    ax.text(0.86, 0.55, r"$\kappa = 5$", fontsize=14)
    ax.set(
        title="A wall of two materials has a kinked temperature",
        xlabel="$x$", ylabel="temperature $u$",
    )  # fmt: skip
    ax.legend(loc="upper right")

    ax = axes[1]
    for offset, color, name in (
        (0, C.orange, "node at the joint"),
        (1, C.red, "joint inside an element"),
    ):
        counts = np.array([4, 8, 16, 32, 64, 128]) + offset
        error = [wall_error(n) for n in counts]
        if offset:  # with a node at the joint the error is zero
            ax.loglog(counts, error, "o-", color=color, label=name)
        print(f"composite wall, {name}: largest nodal errors", np.array(error).round(6))
    ax.loglog(counts, error[-1] * counts[-1] / counts, ":", color=C.gray,
              label="first order")  # fmt: skip
    ax.set(
        title="Off the joint, linear elements drop to first order",
        xlabel="number of elements", ylabel="largest error at the nodes",
    )  # fmt: skip
    ax.legend()
    return fig


def wall_error(n):
    x, u = composite_wall(n)
    return float(np.max(np.abs(u - composite_wall_exact(x))))


def plot_heat(n=20):
    """Ringing of Crank-Nicolson, and undershoot after a very small time step."""
    h = 1.0 / n
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.8), constrained_layout=True)
    ax = axes[0]
    for theta, color, name in (
        (0.5, C.red, "Crank-Nicolson"),
        (1.0, C.orange, "backward Euler"),
    ):
        x, history = heat_steps(n, 10 * h**2, 3, theta)
        ax.plot(x, history[-1], "o-", color=color, label=name)
    reference_x, reference = heat_steps(400, 30 * h**2 / 1000, 1000, 1.0, True)
    ax.plot(reference_x, reference[-1], color=C.blue, label="fine solution")
    ax.set(
        title=r"Large steps, $\Delta t = 10h^2/D$: ringing",
        xlabel="$x$", ylabel="temperature $u$",
    )  # fmt: skip
    ax.legend()

    ax = axes[1]
    for lumped, color, name in (
        (False, C.red, "consistent mass matrix"),
        (True, C.orange, "lumped mass matrix"),
    ):
        x, history = heat_steps(n, 0.01 * h**2, 1, 1.0, lumped, heated=True)
        ax.plot(x, history[-1], "o-", color=color, label=name)
    ax.axhline(0.0, color=C.gray, lw=1, ls=":")
    ax.set(
        title=r"One tiny step, $\Delta t = 0.01h^2/D$: colder than cold",
        xlabel="$x$", ylabel="temperature $u$", xlim=(-0.01, 0.4),
    )  # fmt: skip
    ax.legend()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    use_note_style()

    for degree in (1, 2):
        k_e, _ = element_matrices(0.0, 1.0, degree, f=np.ones_like)
        print(f"P{degree} element stiffness matrix for h = 1:\n{np.round(k_e, 6)}")

    coarse = {degree: solve(N_COARSE, degree) for degree in (1, 2)}
    _, nodes, _, u = coarse[1]
    print(
        f"P1 on {N_COARSE} elements, max nodal error: "
        f"{np.max(np.abs(u - exact_solution(nodes))):.2e}"
    )
    studies = {degree: convergence(degree) for degree in (1, 2)}
    for degree, (h, l2, h1) in studies.items():
        print(f"P{degree}:")
        for n, a, b in zip(N_REFINE, l2, h1):
            print(f"  N = {n:4d}: L2 error {a:.3e}, H1 error {b:.3e}")
        print("  L2 orders:", " ".join(f"{p:.2f}" for p in observed_orders(h, l2)))
        print("  H1 orders:", " ".join(f"{p:.2f}" for p in observed_orders(h, h1)))

    for grading in (1.0, GRADING):
        values = " ".join(f"{singular_h1_error(n, grading):.4f}" for n in N_SINGULAR)
        print(f"u = x^0.75 - x, grading {grading:g}: H1 errors {values}")
    for supg in (False, True):
        _, u = convection(10, 50.0, supg)
        print(f"convection, SUPG {supg}: range {u.min():.4f} to {u.max():.4f}")
    figures = {
        "fem_1d_poisson.png": plot_solution(coarse),
        "fem_convergence.png": plot_convergence(studies),
        "fem_convection.png": plot_convection(),
        "fem_composite_wall.png": plot_composite(),
        "fem_heat_steps.png": plot_heat(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
