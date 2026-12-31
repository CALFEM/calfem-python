# -*- coding: utf-8 -*-
"""
CALFEM Plates module

Plate bending: slabs and raft foundations. It does not modify calfem.core.

Element functions (CALFEM style)
    platrs            section forces of the rectangular thin plate element platre
    plat4e, plat4s    4-node Mindlin quadrilateral (MITC4), thin and thick plates
Mesh functions
    rect_mesh         structured mesh of a rectangle
    slab_mesh         free mesh of a polygon with holes and hard points (GMSH)
Model
    Slab              supports, loads, elastic subgrade with optional uplift
Design
    wood_armer        reinforcement moments

Sign convention
---------------
z points DOWN: loads, deflections w and soil pressures are positive downwards.
Degrees of freedom per node, as in platre: w, rx = dw/dy, ry = -dw/dx.
Moments per unit length [Mx, My, Mxy]: Mx is the moment of the stresses sigma_x
(the one resisted by bars parallel to x). Positive moments give tension in the
bottom face. Mxy = -D(1-nu) d2w/dxdy.
Shear forces per unit length: Vx = dMx/dx + dMxy/dy, Vy = dMy/dy + dMxy/dx.
Any consistent set of units can be used.

References
----------
Bathe, K.J. and Dvorkin, E.N. (1985). A four-node plate bending element based on
Mindlin/Reissner plate theory and a mixed interpolation. IJNME 21, 367-383.
Wood, R.H. (1968). The reinforcement of slabs in accordance with a predetermined
field of moments. Concrete 2, 69-76.
"""

import numpy as np
from scipy.sparse import coo_matrix, csr_matrix, diags
from scipy.sparse.linalg import splu
from scipy.spatial import cKDTree

__all__ = ["platrs", "plat4e", "plat4s", "rect_mesh", "slab_mesh", "Slab",
           "SlabResult", "wood_armer"]

_XI = np.array([-1.0, 1.0, 1.0, -1.0])
_ETA = np.array([-1.0, -1.0, 1.0, 1.0])
_G = 1 / np.sqrt(3)
_GAUSS = [(-_G, -_G), (_G, -_G), (_G, _G), (-_G, _G)]


# ---------------------------------------------------------------------------
# Rectangular thin plate element: section forces
# ---------------------------------------------------------------------------

def platrs(ex, ey, ep, D, ed, nodes=False):
    """
    Section forces in a rectangular thin (Kirchhoff) plate element (platre).

    Parameters
    ----------
    ex, ey : array_like
        Element coordinates, counterclockwise from the lower left corner.
    ep : array_like
        Element properties [t].
    D : array_like
        Constitutive matrix for plane stress, hooke(1, E, v).
    ed : array_like
        Element displacements [w1, rx1, ry1, ..., w4, rx4, ry4].
    nodes : bool
        False: values at the element centre. True: values at the four nodes.

    Returns
    -------
    es : ndarray
        [Mx, My, Mxy, Vx, Vy], one row per point.
    et : ndarray
        Curvatures [-w,xx, -w,yy, -2w,xy], one row per point.
    """
    ex, ey = np.asarray(ex, float).ravel(), np.asarray(ey, float).ravel()
    xc, yc = ex.mean(), ey.mean()
    x, y = ex - xc, ey - yc
    a, b = np.ptp(ex) / 2, np.ptp(ey) / 2
    if not (np.allclose(np.abs(x), a) and np.allclose(np.abs(y), b)):
        raise ValueError("platrs: the element must be a rectangle parallel to the axes")

    # w = P(x, y) c, 12-term polynomial. Scaled coordinates keep C well conditioned.
    pw = np.array([(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2),
                   (3, 0), (2, 1), (1, 2), (0, 3), (3, 1), (1, 3)])

    def der(px, py, i, j):
        """d^(i+j) P / dx^i dy^j"""
        out = np.zeros(12)
        for k, (m, n) in enumerate(pw):
            if m >= i and n >= j:
                cm = np.prod(np.arange(m - i + 1, m + 1))
                cn = np.prod(np.arange(n - j + 1, n + 1))
                out[k] = cm * cn * (px / a)**(m - i) * (py / b)**(n - j) / a**i / b**j
        return out

    C = np.array([row for px, py in zip(x, y)
                  for row in (der(px, py, 0, 0), der(px, py, 0, 1), -der(px, py, 1, 0))])
    c = np.linalg.solve(C, np.asarray(ed, float).ravel())

    Db = ep[0]**3 / 12 * np.asarray(D, float)
    es, et = [], []
    for px, py in (zip(x, y) if nodes else [(0.0, 0.0)]):
        def kappa(i, j):
            return -np.array([der(px, py, 2 + i, j) @ c, der(px, py, i, 2 + j) @ c,
                              2 * der(px, py, 1 + i, 1 + j) @ c])
        k = kappa(0, 0)
        M, Mdx, Mdy = Db @ k, Db @ kappa(1, 0), Db @ kappa(0, 1)
        es.append([*M, Mdx[0] + Mdy[2], Mdy[1] + Mdx[2]])
        et.append(k)
    return np.array(es), np.array(et)


# ---------------------------------------------------------------------------
# MITC4 element. Internal functions work on many elements at once.
# ---------------------------------------------------------------------------

def _shape(xi, eta):
    N = (1 + _XI * xi) * (1 + _ETA * eta) / 4
    dN = np.array([_XI * (1 + _ETA * eta), _ETA * (1 + _XI * xi)]) / 4
    return N, dN


def _natural(X, p):
    """Natural coordinates (xi, eta) of the point p in the element X (4,2)"""
    s = np.zeros(2)
    for _ in range(20):
        n, dn = _shape(*s)
        ds = np.linalg.solve((dn @ X).T, p - n @ X)
        s = np.clip(s + ds, -3, 3)
        if np.abs(ds).max() < 1e-12:
            break
    return s


def _mitc4_B(X, xi, eta):
    """Bb (ne,3,12), Bs (ne,2,12), detJ (ne,) at (xi, eta). X: (ne,4,2)"""
    ne = len(X)
    _, dN = _shape(xi, eta)
    J = np.einsum("ai,eib->eab", dN, X)
    det = J[:, 0, 0] * J[:, 1, 1] - J[:, 0, 1] * J[:, 1, 0]
    if np.any(det <= 0):
        raise ValueError("Element with wrong node order or too distorted: "
                         "nodes must be counterclockwise and the quadrilateral convex")
    Ji = np.linalg.inv(J)
    dNx = np.einsum("eab,bi->eai", Ji, dN)

    # Section rotations: beta_x = ry, beta_y = -rx
    Bb = np.zeros((ne, 3, 12))
    Bb[:, 0, 2::3] = dNx[:, 0]
    Bb[:, 1, 1::3] = -dNx[:, 1]
    Bb[:, 2, 2::3] = dNx[:, 1]
    Bb[:, 2, 1::3] = -dNx[:, 0]

    def covariant(p, q, a):
        """Transverse shear strain along natural direction a at (p, q)"""
        N, dN = _shape(p, q)
        g = np.einsum("i,eib->eb", dN[a], X)
        B = np.zeros((ne, 12))
        B[:, 0::3] = dN[a]
        B[:, 1::3] = -g[:, 1:2] * N
        B[:, 2::3] = g[:, 0:1] * N
        return B

    Bn = np.stack([
        ((1 - eta) * covariant(0, -1, 0) + (1 + eta) * covariant(0, 1, 0)) / 2,
        ((1 - xi) * covariant(-1, 0, 1) + (1 + xi) * covariant(1, 0, 1)) / 2], axis=1)
    return Bb, Ji @ Bn, det


def _section_matrices(t, D, ks):
    D = np.asarray(D, float)
    if D.shape != (3, 3):
        raise ValueError("D must be the 3x3 plane stress matrix, hooke(1, E, v)")
    return t**3 / 12 * D, ks * t * D[2, 2] * np.eye(2)


def _mitc4_K(X, t, D, ks):
    """Stiffness (ne,12,12) and integrals of the shape functions (ne,4)"""
    Db, Ds = _section_matrices(t, D, ks)
    K = np.zeros((len(X), 12, 12))
    A = np.zeros((len(X), 4))
    for xi, eta in _GAUSS:
        Bb, Bs, det = _mitc4_B(X, xi, eta)
        K += np.einsum("eai,ab,ebj,e->eij", Bb, Db, Bb, det, optimize=True)
        K += np.einsum("eai,ab,ebj,e->eij", Bs, Ds, Bs, det, optimize=True)
        A += det[:, None] * _shape(xi, eta)[0]
    return K, A


def _ep(ep):
    ep = np.atleast_1d(np.asarray(ep, float))
    return ep[0], (ep[1] if len(ep) > 1 else 5 / 6)


def plat4e(ex, ey, ep, D, eq=None):
    """
    Stiffness matrix for a 4-node Mindlin plate element (MITC4).

    Valid for thin and thick plates; it does not lock in shear.

    Parameters
    ----------
    ex, ey : array_like
        Element coordinates [x1..x4], [y1..y4], counterclockwise.
    ep : array_like
        Element properties [t] or [t, ks]; ks is the shear factor, default 5/6.
    D : array_like
        Constitutive matrix for plane stress, hooke(1, E, v).
    eq : float, optional
        Load per unit area, positive downwards (direction of w).

    Returns
    -------
    Ke : ndarray, shape (12, 12)
    fe : ndarray, shape (12, 1), if eq is given
    """
    t, ks = _ep(ep)
    X = np.column_stack([np.ravel(ex), np.ravel(ey)]).astype(float)[None]
    K, A = _mitc4_K(X, t, D, ks)
    if eq is None:
        return K[0]
    fe = np.zeros((12, 1))
    fe[0::3, 0] = A[0] * float(np.ravel(eq)[0])
    return K[0], fe


def plat4s(ex, ey, ep, D, ed, gauss=False):
    """
    Section forces in a 4-node Mindlin plate element (plat4e).

    Parameters
    ----------
    ex, ey, ep, D : see plat4e
    ed : array_like
        Element displacements [w1, rx1, ry1, ..., w4, rx4, ry4].
    gauss : bool
        False: values at the centre, the most accurate point.
        True: values at the 2x2 Gauss points.

    Returns
    -------
    es : ndarray
        [Mx, My, Mxy, Vx, Vy], one row per point.
    et : ndarray
        [kx, ky, kxy, gxz, gyz], one row per point.
    """
    t, ks = _ep(ep)
    Db, Ds = _section_matrices(t, D, ks)
    X = np.column_stack([np.ravel(ex), np.ravel(ey)]).astype(float)[None]
    ed = np.asarray(ed, float).ravel()
    es, et = [], []
    for xi, eta in (_GAUSS if gauss else [(0.0, 0.0)]):
        Bb, Bs, _ = _mitc4_B(X, xi, eta)
        k, g = Bb[0] @ ed, Bs[0] @ ed
        es.append([*(Db @ k), *(Ds @ g)])
        et.append([*k, *g])
    return np.array(es), np.array(et)


# ---------------------------------------------------------------------------
# Meshes
# ---------------------------------------------------------------------------

def rect_mesh(Lx, Ly, nx, ny):
    """
    Structured mesh of the rectangle (0, Lx) x (0, Ly) with nx x ny elements.

    Returns
    -------
    coords : ndarray, shape (nnodes, 2)
    topo : ndarray, shape (nelements, 4), zero-based node indices
    """
    x, y = np.meshgrid(np.linspace(0, Lx, nx + 1), np.linspace(0, Ly, ny + 1))
    n = np.arange((nx + 1) * (ny + 1)).reshape(ny + 1, nx + 1)
    topo = np.stack([n[:-1, :-1], n[:-1, 1:], n[1:, 1:], n[1:, :-1]], axis=-1)
    return np.column_stack([x.ravel(), y.ravel()]), topo.reshape(-1, 4)


def _polygon_area(p):
    x, y = np.asarray(p, float).T
    return (x @ np.roll(y, -1) - y @ np.roll(x, -1)) / 2


def _clip(p, axis, limit, side):
    """Part of the convex polygon p with side*x[axis] <= side*limit"""
    out = []
    for a, b in zip(p, np.roll(p, -1, axis=0)):
        da, db = side * (a[axis] - limit), side * (b[axis] - limit)
        if da <= 0:
            out.append(a)
        if da * db < 0:
            out.append(a + (b - a) * da / (da - db))
    return np.array(out).reshape(-1, 2)


def slab_mesh(outline, size, holes=(), points=()):
    """
    Free quadrilateral mesh of a polygon, generated with GMSH.

    Parameters
    ----------
    outline : array_like, shape (n, 2)
        Vertices of the slab contour, without repeating the first one.
    size : float
        Approximate element size.
    holes : sequence of (n, 2) arrays
        Vertices of each hole.
    points : array_like, shape (n, 2)
        Interior points that must be nodes, for example columns.

    Returns
    -------
    coords, topo : see rect_mesh
    """
    import gmsh

    own = not gmsh.isInitialized()
    if own:
        gmsh.initialize(interruptible=False)
    opts = {"General.Terminal": 0, "Mesh.RecombinationAlgorithm": 1,
            "Mesh.SubdivisionAlgorithm": 1, "Mesh.ElementOrder": 1}
    old = {k: gmsh.option.getNumber(k) for k in opts}
    previous = None if own else gmsh.model.getCurrent()
    gmsh.model.add("calfem_slab")
    try:
        for k, v in opts.items():
            gmsh.option.setNumber(k, v)
        geo = gmsh.model.geo
        h = 2 * size  # the all-quad subdivision halves the elements

        def loop(poly):
            p = [geo.addPoint(x, y, 0, h) for x, y in np.asarray(poly, float)]
            return geo.addCurveLoop([geo.addLine(a, b) for a, b in zip(p, p[1:] + p[:1])])

        surface = geo.addPlaneSurface([loop(outline)] + [loop(q) for q in holes])
        inner = [geo.addPoint(x, y, 0, h) for x, y in points]
        geo.synchronize()
        if inner:
            gmsh.model.mesh.embed(0, inner, 2, surface)
        gmsh.model.mesh.setRecombine(2, surface)
        gmsh.model.mesh.generate(2)
        tags, xyz, _ = gmsh.model.mesh.getNodes()
        types, _, conn = gmsh.model.mesh.getElements(2, surface)
    finally:
        gmsh.model.remove()
        for k, v in old.items():
            gmsh.option.setNumber(k, v)
        if own:
            gmsh.finalize()
        elif previous:
            gmsh.model.setCurrent(previous)

    if list(types) != [3]:
        raise RuntimeError("GMSH did not produce an all-quadrilateral mesh; try another size")
    coords = xyz.reshape(-1, 3)[:, :2]
    index = np.zeros(int(tags.max()) + 1, int)
    index[tags.astype(int)] = np.arange(len(tags))
    topo = index[conn[0].astype(int)].reshape(-1, 4)

    used, topo = np.unique(topo, return_inverse=True)
    coords, topo = coords[used], topo.reshape(-1, 4)
    areas = np.array([_polygon_area(coords[e]) for e in topo])
    topo[areas < 0] = topo[areas < 0][:, ::-1]
    exact = abs(_polygon_area(outline)) - sum(abs(_polygon_area(q)) for q in holes)
    if not np.isclose(np.abs(areas).sum(), exact, rtol=1e-6):
        raise RuntimeError("The mesh does not cover the slab: check that holes are "
                           "inside the outline and do not overlap")
    return coords, topo


# ---------------------------------------------------------------------------
# Slab model
# ---------------------------------------------------------------------------

class Slab:
    """
    Linear elastic slab or raft of constant thickness, meshed with MITC4 elements.

    Parameters
    ----------
    coords : array_like, shape (nnodes, 2)
    topo : array_like, shape (nelements, 4)
        Zero-based node indices of each element, counterclockwise.
    t, E, nu : float
        Thickness, Young's modulus, Poisson's ratio.
    kw : float or array_like, optional
        Modulus of subgrade reaction (force/length^3), one value or one per element.
    ks : float
        Shear factor.
    """

    DOFS = {"w": 0, "rx": 1, "ry": 2}

    def __init__(self, coords, topo, t, E, nu, kw=None, ks=5/6):
        if not (t > 0 and E > 0 and -1 < nu < 0.5):
            raise ValueError("t and E must be positive and nu lower than 0.5")
        self.coords = np.asarray(coords, float)
        self.topo = np.asarray(topo, int)
        self.t, self.E, self.nu, self.ks = float(t), float(E), float(nu), ks
        self.D = E / (1 - nu**2) * np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1 - nu) / 2]])

        n, X = len(self.coords), self.coords[self.topo]
        if len(np.unique(self.topo)) != n:
            raise ValueError("There are nodes that do not belong to any element")
        Ke, self._N = _mitc4_K(X, self.t, self.D, ks)
        edof = (3 * self.topo[:, :, None] + np.arange(3)).reshape(-1, 12)
        self._edof = edof
        i, j = np.repeat(edof, 12, axis=1), np.tile(edof, (1, 12))
        self._K = coo_matrix((Ke.ravel(), (i.ravel(), j.ravel())), (3 * n, 3 * n)).tocsr()

        self.area = self._N.sum()
        self.f = np.zeros(3 * n)
        self._fixed = np.zeros(3 * n, bool)
        self._springs = csr_matrix((n, n))  # vertical springs, on w only
        kw = np.broadcast_to(np.asarray(0.0 if kw is None else kw, float), (len(self.topo),))
        if np.any(kw < 0):
            raise ValueError("kw cannot be negative")
        self.kw = kw
        # Lumped subgrade springs: they allow a contact condition per node
        self._soil = self._assemble_nodal(self._N * kw[:, None])
        self._recovery = None

    def _assemble_nodal(self, values):
        return np.bincount(self.topo.ravel(), np.ravel(values), len(self.coords))

    # -- selection of nodes ------------------------------------------------

    def node_at(self, x, y, tol=None):
        """Index of the node at (x, y)."""
        d = np.hypot(*(self.coords - [x, y]).T)
        i = int(d.argmin())
        tol = 1e-6 * np.ptp(self.coords, axis=0).max() if tol is None else tol
        if d[i] > tol:
            raise ValueError(f"There is no node at ({x}, {y}); the nearest one is at {d[i]:.3g}")
        return i

    def nodes_on(self, p1, p2):
        """Nodes on the segment p1-p2."""
        p1, p2 = np.asarray(p1, float), np.asarray(p2, float)
        L = np.hypot(*(p2 - p1))
        u, r = (p2 - p1) / L, self.coords - p1
        s, d = r @ u, r[:, 0] * u[1] - r[:, 1] * u[0]
        tol = 1e-6 * np.ptp(self.coords, axis=0).max()
        return np.flatnonzero((np.abs(d) < tol) & (s > -tol) & (s < L + tol))

    def nodes_in(self, x1, x2, y1, y2):
        """Nodes in a rectangle, edges included."""
        x, y = self.coords.T
        tol = 1e-6 * np.ptp(self.coords, axis=0).max()
        return np.flatnonzero((x > x1 - tol) & (x < x2 + tol) & (y > y1 - tol) & (y < y2 + tol))

    def boundary_nodes(self):
        """Nodes on the contour and on the edges of the holes."""
        edges = np.sort(np.stack([self.topo, np.roll(self.topo, -1, axis=1)], -1).reshape(-1, 2), 1)
        edges, count = np.unique(edges, axis=0, return_counts=True)
        return np.unique(edges[count == 1])

    # -- supports ----------------------------------------------------------

    @staticmethod
    def _nodes(nodes):
        nodes = np.atleast_1d(np.asarray(nodes, int))
        if nodes.size == 0:
            raise ValueError("The list of nodes is empty")
        return nodes

    def fix(self, nodes, dofs=("w",)):
        """
        Fix degrees of freedom ('w', 'rx', 'ry') of some nodes. Supports also
        prevent uplift.

        Simply supported edge: ("w",), or ("w", "rx") for an edge parallel to y
        and ("w", "ry") for an edge parallel to x if twisting is also prevented.
        Symmetry axis parallel to y: ("ry",). Symmetry axis parallel to x: ("rx",).
        """
        dofs = (dofs,) if isinstance(dofs, str) else dofs
        for d in dofs:
            self._fixed[3 * self._nodes(nodes) + self.DOFS[d]] = True

    def clamp(self, nodes):
        """Fix w and both rotations."""
        self.fix(nodes, ("w", "rx", "ry"))

    def add_springs(self, nodes, k):
        """Vertical springs of stiffness k (force/length) at EACH node; two-way."""
        if np.any(np.asarray(k) < 0):
            raise ValueError("k cannot be negative")
        nodes = self._nodes(nodes)
        k = np.broadcast_to(np.asarray(k, float), nodes.shape)
        self._springs = self._springs + csr_matrix((k, (nodes, nodes)), self._springs.shape)

    def add_column(self, x, y, k, bx=0.0, by=0.0):
        """
        Elastic vertical support of total stiffness k (E*A/h for a column) spread
        over a bx x by section. The mesh does not need to match the section.
        """
        if k < 0:
            raise ValueError("k cannot be negative")
        pts = self._grid(x, y, bx, by)
        el, N = self._locate(pts)
        if np.any(el < 0):
            raise ValueError("The column is partly outside the slab or over a hole")
        ks = k / len(pts) * N[:, :, None] * N[:, None, :]
        i, j = np.repeat(self.topo[el], 4, axis=1), np.tile(self.topo[el], (1, 4))
        self._springs = self._springs + csr_matrix((ks.ravel(), (i.ravel(), j.ravel())),
                                                   self._springs.shape)

    # -- loads -------------------------------------------------------------

    def _locate(self, pts):
        """Element and shape functions at each point; element -1 if outside."""
        pts = np.atleast_2d(np.asarray(pts, float))
        X = self.coords[self.topo]
        lo, hi = X.min(1), X.max(1)
        tree = cKDTree(X.mean(1))
        radius = np.hypot(*(hi - lo).T).max()
        el, N = np.full(len(pts), -1), np.zeros((len(pts), 4))
        tol = 1e-7
        for i, p in enumerate(pts):
            cand = np.array(tree.query_ball_point(p, radius), int)
            if cand.size == 0:
                continue
            box = 1e-9 * radius
            cand = cand[np.all((lo[cand] <= p + box) & (hi[cand] >= p - box), axis=1)]
            for e in cand:
                s = _natural(X[e], p)
                if np.abs(s).max() <= 1 + tol:
                    el[i], N[i] = e, _shape(*np.clip(s, -1, 1))[0]
                    break
        return el, N

    def _add_forces(self, pts, P, dof=0):
        el, N = self._locate(pts)
        if np.any(el < 0):
            raise ValueError("The load is partly outside the slab or over a hole")
        np.add.at(self.f, 3 * self.topo[el] + dof, N * np.reshape(P, (-1, 1)))

    def _grid(self, x, y, bx, by):
        h = np.sqrt(self.area / len(self.topo)) / 4
        axes = []
        for c, b in ((x, bx), (y, by)):
            m = int(np.ceil(b / h)) if b > 0 else 1
            axes.append(c + b * ((np.arange(m) + 0.5) / m - 0.5))
        return np.stack(np.meshgrid(*axes), -1).reshape(-1, 2)

    def load_area(self, q, region=None):
        """
        Load per unit area on the whole slab or on region = (x1, x2, y1, y2).

        Only the part of the region that is on the slab is loaded: nothing is
        applied over holes or outside the contour.
        """
        if region is None:
            self.f[0::3] += self._assemble_nodal(self._N * q)
            return
        x1, x2, y1, y2 = region
        if not (x2 > x1 and y2 > y1):
            raise ValueError("region must be (x1, x2, y1, y2) with x1 < x2 and y1 < y2")
        self.f[0::3] += self._assemble_nodal(self._region_integrals(x1, x2, y1, y2) * q)

    def _region_integrals(self, x1, x2, y1, y2):
        """
        Integrals of the shape functions (ne,4) over the part of each element in
        a rectangle. Elements that cross its edges are clipped.
        """
        X = self.coords[self.topo]
        lo, hi, p1, p2 = X.min(1), X.max(1), np.array([x1, y1]), np.array([x2, y2])
        tol = 1e-9 * np.ptp(self.coords, axis=0).max()
        inside = np.all((lo >= p1 - tol) & (hi <= p2 + tol), axis=1)
        crossed = np.all((lo < p2 - tol) & (hi > p1 + tol), axis=1) & ~inside
        out = np.where(inside[:, None], self._N, 0.0)
        for e in np.flatnonzero(crossed):
            p = X[e]
            for axis, limit, side in ((0, x1, -1), (0, x2, 1), (1, y1, -1), (1, y2, 1)):
                p = _clip(p, axis, limit, side)
            for b, c in zip(p[1:-1], p[2:]):    # triangles from the first vertex
                u, v = b - p[0], c - p[0]
                area = (u[0] * v[1] - u[1] * v[0]) / 2
                if area > 0:
                    for m in ((p[0] + b) / 2, (b + c) / 2, (c + p[0]) / 2):
                        out[e] += area / 3 * _shape(*_natural(X[e], m))[0]
        if not out.any():
            raise ValueError("The region is outside the slab or over a hole")
        return out

    def load_column(self, x, y, P, bx=0.0, by=0.0, Mx=0.0, My=0.0):
        """
        Vertical load P centred at (x, y), spread over a bx x by footprint.

        Mx and My are couples equal to P*ex and P*ey: positive if they push
        down the side of increasing x or y.
        """
        pts = self._grid(x, y, bx, by)
        self._add_forces(pts, np.full(len(pts), P / len(pts)))
        if Mx:
            self._add_forces(pts, np.full(len(pts), -Mx / len(pts)), 2)
        if My:
            self._add_forces(pts, np.full(len(pts), My / len(pts)), 1)

    def load_line(self, p1, p2, p):
        """Load p per unit length on the segment p1-p2."""
        p1, p2 = np.asarray(p1, float), np.asarray(p2, float)
        L = np.hypot(*(p2 - p1))
        m = int(np.ceil(4 * L / np.sqrt(self.area / len(self.topo))))
        s = (np.arange(m) + 0.5) / m
        self._add_forces(p1 + s[:, None] * (p2 - p1), np.full(m, p * L / m))

    # -- solution ----------------------------------------------------------

    def _solve(self, soil):
        s = (self._springs + diags(soil)).tocoo()
        Ks = coo_matrix((s.data, (3 * s.row, 3 * s.col)), self._K.shape)
        free = np.flatnonzero(~self._fixed)
        K = (self._K + Ks).tocsr()[free][:, free].tocsc()
        a = np.zeros(len(self.f))
        fail = "The slab is a mechanism: supports or soil contact are not enough"
        try:
            a[free] = splu(K).solve(self.f[free])
        except RuntimeError as err:
            raise ValueError(fail) from err
        residual = np.abs(K @ a[free] - self.f[free]).max()
        if not np.isfinite(residual) or residual > 1e-6 * np.abs(self.f).max():
            raise ValueError(fail)
        return a

    def solve(self, uplift=False, max_iter=100):
        """
        Solve the slab.

        Parameters
        ----------
        uplift : bool
            True: the soil takes no tension; the slab may separate from it.
            The problem is then non-linear: solve each load combination, do not
            add up results.

        Returns
        -------
        SlabResult
        """
        if not np.any(self.f):
            raise ValueError("The slab has no loads")
        active = self._soil > 0
        for it in range(1, max_iter + 1):
            soil = np.where(active, self._soil, 0.0)
            a = self._solve(soil)
            if not uplift:
                break
            new = (self._soil > 0) & (a[0::3] > 0)
            if np.array_equal(new, active):
                break
            active = new
        else:
            raise ValueError("Soil contact did not converge: the slab may be overturning")
        return SlabResult(self, a, soil, it)

    def _recovery_matrix(self):
        """
        Nodal values from element centre values: least squares plane over the
        patch of elements around each node (superconvergent patch recovery).
        """
        if self._recovery is not None:
            return self._recovery
        n = len(self.coords)
        centre = self.coords[self.topo].mean(1)
        around = [[] for _ in range(n)]
        for e, nodes in enumerate(self.topo):
            for i in nodes:
                around[i].append(e)
        boundary = np.zeros(n, bool)
        boundary[self.boundary_nodes()] = True
        rows, cols, vals = [], [], []
        for i in range(n):
            patch = np.array(around[i])
            for attempt in range(3):
                if attempt or boundary[i]:
                    patch = np.unique([e for m in np.unique(self.topo[patch]) for e in around[m]])
                d = centre[patch] - self.coords[i]
                d = d / np.abs(d).max()
                P = np.column_stack([np.ones(len(patch)), d])
                if len(patch) >= 3 and np.linalg.matrix_rank(P, 1e-3) == 3:
                    break
            rows += [i] * len(patch)
            cols += patch.tolist()
            vals += np.linalg.pinv(P, rcond=1e-6)[0].tolist()
        self._recovery = csr_matrix((vals, (rows, cols)), (n, len(self.topo)))
        return self._recovery


class SlabResult:
    """
    Results of a Slab.

    Attributes
    ----------
    w, rx, ry : ndarray (nnodes,)
        Deflection (positive downwards) and rotations.
    M_el, V_el : ndarray (nelements, 3), (nelements, 2)
        [Mx, My, Mxy] and [Vx, Vy] at the element centres.
    M, V : ndarray (nnodes, 3), (nnodes, 2)
        The same at the nodes, smoothed. Under point loads and at point supports
        the exact moment is infinite, and jumps of V across supports are smoothed.
    reactions : ndarray (nnodes,)
        Vertical force of the fixed supports on the slab, positive upwards.
    spring_forces : ndarray (nnodes,)
        The same for the springs and columns, as equivalent nodal forces.
    pressure : ndarray (nnodes,)
        Soil pressure, kw*w. Zero where the slab separates.
    contact : float
        Fraction of the area on elastic subgrade that remains in contact.
    iterations : int
    """

    def __init__(self, slab, a, soil, iterations):
        self.slab, self.a, self.iterations = slab, a, iterations
        self.w, self.rx, self.ry = a[0::3], a[1::3], a[2::3]
        X = slab.coords[slab.topo]
        Db, Ds = _section_matrices(slab.t, slab.D, slab.ks)
        Bb, Bs, _ = _mitc4_B(X, 0.0, 0.0)
        ed = a[slab._edof]
        self.M_el = np.einsum("ab,ebi,ei->ea", Db, Bb, ed)
        self.V_el = np.einsum("ab,ebi,ei->ea", Ds, Bs, ed)
        R = slab._recovery_matrix()
        self.M, self.V = R @ self.M_el, R @ self.V_el

        self.soil_forces = np.where(soil > 0, soil * self.w, 0.0)
        self.spring_forces = slab._springs @ self.w
        r = -(slab._K @ a - slab.f)[0::3] - self.soil_forces - self.spring_forces
        self.reactions = np.where(slab._fixed[0::3], r, 0.0)

        area = slab._assemble_nodal(slab._N * (slab.kw > 0)[:, None])
        on_soil = area > 0
        self.pressure = np.zeros(len(self.w))
        self.pressure[on_soil] = self.soil_forces[on_soil] / area[on_soil]
        self.contact = area[soil > 0].sum() / area.sum() if on_soil.any() else 0.0

    def reinforcement(self):
        """Wood-Armer moments at the nodes, see wood_armer."""
        return wood_armer(*self.M.T)

    def at(self, values, points):
        """Interpolate nodal values at points (n, 2); nan outside the slab."""
        el, N = self.slab._locate(points)
        v = np.asarray(values, float)
        out = np.einsum("ij,ij...->i...", N, v[self.slab.topo[el]])
        out[el < 0] = np.nan
        return out

    def mean_on_line(self, values, p1, p2, n=200):
        """
        Mean of nodal values along the segment p1-p2, to design a strip instead
        of using the peak at a column. Parts over holes are not counted.
        """
        s = ((np.arange(n) + 0.5) / n)[:, None]
        v = self.at(values, np.asarray(p1, float) + s * np.subtract(p2, p1))
        if np.all(np.isnan(v)):
            raise ValueError("The segment is outside the slab")
        return np.nanmean(v, axis=0)

    def plot(self, values, title="", ax=None, levels=15, cmap=None, mesh=True):
        """Filled contours of nodal values. Returns the matplotlib axes."""
        import matplotlib.pyplot as plt
        s = self.slab
        if ax is None:
            _, ax = plt.subplots()
        tri = np.vstack([s.topo[:, [0, 1, 2]], s.topo[:, [0, 2, 3]]])
        values = np.asarray(values, float)
        lo, hi = values.min(), values.max()
        top = max(-lo, hi) or 1.0
        if min(-lo, hi) > 0.05 * top:    # both signs matter: diverging, white at zero
            lim, auto = (-top, top), "RdBu_r"
        elif hi >= -lo:
            lim, auto = (min(lo, 0), hi or 1.0), "YlOrRd"
        else:
            lim, auto = (lo, max(hi, 0)), "YlGnBu_r"
        cs = ax.tricontourf(*s.coords.T, tri, values, levels=np.linspace(*lim, levels + 1),
                             cmap=cmap or auto, extend="both")
        ax.figure.colorbar(cs, ax=ax)
        if mesh:
            from matplotlib.collections import PolyCollection
            ax.add_collection(PolyCollection(s.coords[s.topo], facecolors="none",
                                             edgecolors="k", linewidths=0.2, alpha=0.5))
        ax.set_aspect("equal")
        ax.set_title(title)
        return ax


# ---------------------------------------------------------------------------
# Design moments
# ---------------------------------------------------------------------------

def wood_armer(Mx, My, Mxy):
    """
    Wood-Armer design moments for orthogonal reinforcement parallel to x and y.

    Returns
    -------
    bottom : ndarray (..., 2)
        [Mx*, My*] for the bottom bars, >= 0.
    top : ndarray (..., 2)
        [Mx*, My*] for the top bars, <= 0.
    """
    Mx, My, Mxy = np.broadcast_arrays(*(np.asarray(m, float) for m in (Mx, My, Mxy)))

    def bottom(mx, my):
        c = np.abs(Mxy)
        ax, ay = mx + c, my + c
        with np.errstate(divide="ignore", invalid="ignore"):
            only_y = my + np.where(mx != 0, Mxy**2 / np.abs(mx), 0)
            only_x = mx + np.where(my != 0, Mxy**2 / np.abs(my), 0)
        x = np.where(ax < 0, 0, np.where(ay < 0, only_x, ax))
        y = np.where(ay < 0, 0, np.where(ax < 0, only_y, ay))
        return np.stack([np.maximum(x, 0), np.maximum(y, 0)], axis=-1)

    return bottom(Mx, My), -bottom(-Mx, -My)
