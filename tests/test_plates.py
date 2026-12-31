# -*- coding: utf-8 -*-
"""Tests of calfem.plates against exact and published solutions."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

import numpy as np
import pytest
import calfem.core as cfc
import calfem.plates as cfp

E, NU = 30e6, 0.2


def D_plate(t, E=E, nu=NU):
    return E * t**3 / 12 / (1 - nu**2)


def navier(a, b, q, D, nu, n=199):
    """Simply supported rectangle, uniform load: w, Mx, My at the centre (thin plate)"""
    m, k = np.meshgrid(np.arange(1, n, 2), np.arange(1, n, 2))
    s = np.sin(m * np.pi / 2) * np.sin(k * np.pi / 2)
    A = 16 * q / (np.pi**6 * D * m * k * (m**2 / a**2 + k**2 / b**2)**2) * s
    kx, ky = (m * np.pi / a)**2, (k * np.pi / b)**2
    return A.sum(), D * (A * (kx + nu * ky)).sum(), D * (A * (ky + nu * kx)).sum()


def ss_slab(a, b, n, t, nu=NU, q=10.0):
    s = cfp.Slab(*cfp.rect_mesh(a, b, n, n), t, E, nu)
    for x in (0, a):
        s.fix(s.nodes_on((x, 0), (x, b)), ("w", "rx"))
    for y in (0, b):
        s.fix(s.nodes_on((0, y), (a, y)), ("w", "ry"))
    s.load_area(q)
    return s


# --- elements ----------------------------------------------------------------

# w, w,x, w,y of polynomial fields with constant curvature; z down
FIELDS = {
    "xx": (lambda x, y: x**2 / 2, lambda x, y: x, lambda x, y: 0 * x, (-1, 0, 0)),
    "yy": (lambda x, y: y**2 / 2, lambda x, y: 0 * x, lambda x, y: y, (0, -1, 0)),
    "xy": (lambda x, y: x * y, lambda x, y: y, lambda x, y: x, (0, 0, -2)),
    "rigid": (lambda x, y: 1 + 2*x - 3*y, lambda x, y: 2 + 0*x, lambda x, y: -3 + 0*x, (0, 0, 0)),
}


def nodal(field, x, y):
    w, wx, wy, _ = FIELDS[field]
    return np.column_stack([w(x, y), wy(x, y), -wx(x, y)])


@pytest.mark.parametrize("field", FIELDS)
def test_platrs_constant_curvature(field):
    ex, ey = np.array([1., 4, 4, 1]), np.array([2., 2, 4, 4])
    D = cfc.hooke(1, E, NU)
    for nodes in (False, True):
        es, et = cfp.platrs(ex, ey, [0.2], D, nodal(field, ex, ey), nodes)
        assert np.allclose(et, FIELDS[field][3], atol=1e-10)
        assert np.allclose(es[:, :3], np.asarray(D) @ FIELDS[field][3] * 0.2**3 / 12, atol=1e-7)
        assert np.allclose(es[:, 3:], 0, atol=1e-6)


def test_platrs_is_consistent_with_platre():
    """Constant moment states: the energy of platre is moment x curvature x area"""
    ex, ey = np.array([0., 3, 3, 0]), np.array([0., 0, 2, 2])
    D = cfc.hooke(1, E, NU)
    Ke = np.asarray(cfc.platre(ex, ey, [0.2], D))
    for field in ("xx", "yy", "xy"):
        a = nodal(field, ex, ey).ravel()
        es, et = cfp.platrs(ex, ey, [0.2], D, a)
        assert np.isclose(a @ Ke @ a, es[0, :3] @ et[0] * 6)
    assert np.allclose(Ke @ nodal("rigid", ex, ey).ravel(), 0, atol=1e-8 * np.abs(Ke).max())


@pytest.mark.parametrize("t", [0.001, 0.2, 2.0])
@pytest.mark.parametrize("field", ["xx", "yy", "xy"])
def test_mitc4_patch(field, t):
    """Distorted patch: constant moment must be reproduced exactly with imposed edges"""
    coords = np.array([[0, 0], [10, 0], [10, 10], [0, 10], [2, 2], [8, 3], [8, 7], [4, 7.]])
    topo = np.array([[0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7], [4, 5, 6, 7]])
    D = cfc.hooke(1, E, NU)
    K = np.zeros((24, 24))
    edof = (3 * topo[:, :, None] + np.arange(3)).reshape(-1, 12)
    for d, e in zip(edof, topo):
        K[np.ix_(d, d)] += cfp.plat4e(*coords[e].T, [t], D)
    exact = nodal(field, *coords.T).ravel()
    a = exact.copy()
    a[12:] = np.linalg.solve(K[12:, 12:], -K[12:, :12] @ exact[:12])
    M = np.asarray(D) @ FIELDS[field][3] * t**3 / 12
    for d, e in zip(edof, topo):
        es, _ = cfp.plat4s(*coords[e].T, [t], D, a[d], gauss=True)
        assert np.allclose(es[:, :3], M, atol=1e-6 * np.abs(M).max())
        # The equilibrium shear is zero (in thin plates, up to rounding)
        assert np.abs(es[:, 3:]).max() < 1e-4 * np.abs(M).max()


def test_mitc4_rank_and_symmetry():
    K, fe = cfp.plat4e([0, 2, 2.5, 0.3], [0, 0.2, 2, 1.5], [0.3], cfc.hooke(1, E, NU), 5.0)
    assert np.allclose(K, K.T)
    lam = np.linalg.eigvalsh(K)
    assert np.sum(lam < 1e-9 * lam.max()) == 3
    x, y = np.array([0, 2, 2.5, 0.3]), np.array([0, 0.2, 2, 1.5])
    area = abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1))) / 2
    assert fe.shape == (12, 1) and np.isclose(fe.sum(), 5 * area)


# --- slabs -------------------------------------------------------------------

def test_platre_platrs_navier():
    a, n, t, q = 6.0, 16, 0.2, 10.0
    coords, topo = cfp.rect_mesh(a, a, n, n)
    D = cfc.hooke(1, E, NU)
    ndof = 3 * len(coords)
    K, f = np.zeros((ndof, ndof)), np.zeros((ndof, 1))
    edof = (3 * topo[:, :, None] + np.arange(1, 4)).reshape(-1, 12)
    for d, e in zip(edof, topo):
        Ke, fe = cfc.platre(*coords[e].T, [t], D, q)
        cfc.assem(d, K, Ke, f, np.asarray(fe).reshape(12, 1))
    x, y = coords.T
    node = np.arange(len(coords)) * 3
    ex, ey = np.isclose(x % a, 0) | np.isclose(x, a), np.isclose(y % a, 0) | np.isclose(y, a)
    bc = np.unique(np.r_[node[ex | ey] + 1, node[ex] + 2, node[ey] + 3])
    disp, _ = cfc.solveq(K, f, bc)
    disp = np.asarray(disp).ravel()
    w, Mx, _ = navier(a, a, q, D_plate(t), NU)
    c = int(np.hypot(x - a/2, y - a/2).argmin())
    assert np.isclose(disp[3 * c], w, rtol=0.01)
    M = [cfp.platrs(*coords[e].T, [t], D, disp[d - 1], nodes=True)[0][list(e).index(c), 0]
         for d, e in zip(edof, topo) if c in e]
    assert np.isclose(np.mean(M), Mx, rtol=0.01)


@pytest.mark.parametrize("a, b", [(6, 6), (6, 9), (4, 10)])
def test_mitc4_navier(a, b):
    t = 0.01
    s = ss_slab(a, b, 32, t)
    r = s.solve()
    c = s.node_at(a/2, b/2)
    w, Mx, My = navier(a, b, 10.0, D_plate(t), NU)
    assert np.isclose(r.w[c], w, rtol=0.005)
    assert np.allclose(r.M[c, :2], [Mx, My], rtol=0.01)
    assert np.isclose(r.reactions.sum(), 10 * a * b)


def test_no_shear_locking():
    """The error must not depend on slenderness"""
    ratios = []
    for t in (0.06, 0.006, 0.0006):
        r = ss_slab(6, 6, 8, t).solve()
        ratios.append(r.w.max() / navier(6, 6, 10.0, D_plate(t), NU)[0])
    assert np.allclose(ratios, 1, atol=0.02)


def test_thick_plate_shear_deflection():
    """Hard simple support: w Mindlin = w Kirchhoff + M_kirchhoff / (ks G t), M = (Mx+My)/(1+nu)"""
    a, t, q = 6.0, 1.2, 10.0
    r = ss_slab(a, a, 40, t).solve()
    w, Mx, My = navier(a, a, q, D_plate(t), NU)
    G = E / 2 / (1 + NU)
    assert np.isclose(r.w.max(), w + (Mx + My) / (1 + NU) / (5/6 * G * t), rtol=0.003)


def test_clamped_square():
    """Timoshenko, table 35, nu = 0.3: 0.00126, 0.0231 at centre, -0.0513 at edge"""
    a, t, q, nu = 6.0, 0.02, 10.0, 0.3
    s = cfp.Slab(*cfp.rect_mesh(a, a, 40, 40), t, E, nu)
    s.clamp(s.boundary_nodes())
    s.load_area(q)
    r = s.solve()
    c, e = s.node_at(a/2, a/2), s.node_at(0, a/2)
    assert np.isclose(r.w[c], 0.001265 * q * a**4 / D_plate(t, nu=nu), rtol=0.01)
    assert np.isclose(r.M[c, 0], 0.0229 * q * a**2, rtol=0.015)
    assert np.isclose(r.M[e, 0], -0.0513 * q * a**2, rtol=0.02)


def test_flat_slab_interior_panel():
    """Timoshenko, panel of a flat slab on point columns, nu = 0.2: 0.00581, 0.0331"""
    a, t, q = 6.0, 0.05, 10.0
    s = cfp.Slab(*cfp.rect_mesh(a, a, 40, 40), t, E, 0.2)
    for x in (0, a):
        s.fix(s.nodes_on((x, 0), (x, a)), "ry")
        s.fix(s.nodes_on((0, x), (a, x)), "rx")
    s.fix([s.node_at(x, y) for x in (0, a) for y in (0, a)])
    s.load_area(q)
    r = s.solve()
    c = s.node_at(a/2, a/2)
    assert np.isclose(r.w[c], 0.00581 * q * a**4 / D_plate(t), rtol=0.01)
    assert np.isclose(r.M[c, 0], 0.0331 * q * a**2, rtol=0.02)


def test_clamped_circle_free_mesh():
    R, t, q = 3.0, 0.05, 10.0
    ang = np.linspace(0, 2 * np.pi, 72, endpoint=False)
    mesh = cfp.slab_mesh(np.column_stack([R * np.cos(ang), R * np.sin(ang)]), 0.2, points=[(0, 0)])
    s = cfp.Slab(*mesh, t, E, NU)
    s.clamp(s.boundary_nodes())
    s.load_area(q)
    r = s.solve()
    c = s.node_at(0, 0)
    assert np.isclose(r.w[c], q * R**4 / 64 / D_plate(t), rtol=0.015)
    assert np.allclose(r.M[c, :2], q * R**2 * (1 + NU) / 16, rtol=0.02)
    e = s.node_at(R, 0)
    assert np.isclose(r.M[e, 0], -q * R**2 / 8, rtol=0.04)


def test_slab_mesh_with_hole_and_columns():
    cols = [(2, 2), (6, 4.5)]
    coords, topo = cfp.slab_mesh([(0, 0), (8, 0), (8, 3), (10, 3), (10, 6), (0, 6)], 0.4,
                                 holes=[[(3, 3), (4, 3), (4, 5), (3, 5)]], points=cols)
    s = cfp.Slab(coords, topo, 0.25, E, NU)
    assert np.isclose(s.area, 54 - 2)
    for p in cols:
        s.node_at(*p)
    assert not len(s.nodes_in(3.1, 3.9, 3.1, 4.9))
    with pytest.raises(ValueError):
        s.load_column(3.5, 4, 100)
    with pytest.raises(RuntimeError):
        cfp.slab_mesh([(0, 0), (4, 0), (4, 4), (0, 4)], 0.5, holes=[[(5, 5), (6, 5), (6, 6), (5, 6)]])


def test_loads_keep_resultant():
    coords, topo = cfp.slab_mesh([(0, 0), (7, 0), (9, 5), (1, 6)], 0.5)
    s = cfp.Slab(coords, topo, 0.3, E, NU, kw=1e4)
    s.load_column(3, 2, 500, 0.4, 0.6, Mx=70, My=-20)
    s.load_area(5, (2, 4, 1, 3.5))
    s.load_line((1, 1), (5, 4), 12)
    P = np.array([500, 5 * 5, 12 * 5])
    f = s.f.reshape(-1, 3)
    assert np.isclose(f[:, 0].sum(), P.sum())
    # Moments about the axes: rotations rx = dw/dy, ry = -dw/dx
    assert np.isclose(f[:, 0] @ coords[:, 0] - f[:, 2].sum(), P @ [3, 3, 3] + 70)
    assert np.isclose(f[:, 0] @ coords[:, 1] + f[:, 1].sum(), P @ [2, 2.25, 2.5] - 20)


def test_load_area_only_loads_the_slab():
    """The part of the region over a hole or outside the contour is not loaded"""
    s = cfp.Slab(*cfp.slab_mesh([(0, 0), (8, 0), (8, 6), (0, 6)], 0.4,
                                holes=[[(1, 1), (2, 1), (2, 3), (1, 3)]]), 0.25, E, NU)
    x, y = s.coords.T

    def load(region):
        s.f[:] = 0
        s.load_area(5, region)
        assert not s.f[1::3].any() and not s.f[2::3].any()
        w = s.f[0::3]
        return w.sum(), w @ x, w @ y

    # (area, x and y of the centroid) of the region minus those of the hole in it
    assert np.allclose(load((0.3, 4.1, 0, 3.7)),
                       5 * (3.8 * 3.7 * np.array([1, 2.2, 1.85]) - 2 * np.array([1, 1.5, 2])))
    assert np.allclose(load((1.5, 9, -1, 2)),
                       5 * (6.5 * 2 * np.array([1, 4.75, 1]) - 0.5 * np.array([1, 1.75, 1.5])))
    load((-1, 9, -1, 7))
    f = s.f.copy()
    s.f[:] = 0
    s.load_area(5)
    assert np.allclose(f, s.f)
    for region in ((1.2, 1.8, 1.2, 2.8), (9, 10, 0, 1)):
        with pytest.raises(ValueError):
            s.load_area(5, region)


def test_load_area_is_exact_for_a_strip():
    """Consistent loads: a strip that cuts elements gives the exact w of a cantilever"""
    L, a, t, q = 4.0, 1.37, 0.05, 10.0
    s = cfp.Slab(*cfp.rect_mesh(L, 1, 60, 4), t, E, 0.0)
    s.clamp(s.nodes_on((0, 0), (0, 1)))
    s.load_area(q, (0, a, 0, 1))
    w = s.solve().w[s.node_at(L, 0.5)]
    assert np.isclose(w, q * a**3 * (4 * L - a) / 24 / D_plate(t, nu=0), rtol=0.005)


# --- elastic subgrade ----------------------------------------------------------

def test_westergaard_interior_load():
    """Infinite thin plate, point load: w0 = P / (8 sqrt(kw D)); far away, kei function"""
    from scipy.special import kei
    t, le, P = 0.02, 0.8, 1.0   # le/t = 40: negligible shear deflection
    D = D_plate(t)
    kw = D / le**4
    s = cfp.Slab(*cfp.rect_mesh(14 * le, 14 * le, 80, 80), t, E, NU, kw=kw)
    s.load_column(7 * le, 7 * le, P)
    r = s.solve()
    assert np.isclose(r.w.max(), P / 8 / np.sqrt(kw * D), rtol=0.01)
    w2 = r.at(r.w, [(9 * le, 7 * le)])[0]
    assert np.isclose(w2, -P * le**2 / (2 * np.pi * D) * kei(2.0), rtol=0.01)


def test_strip_matches_beam2we():
    """With nu = 0 a strip is a beam on elastic foundation"""
    L, b, t, kw, P, n = 10.0, 1.0, 0.4, 3e4, 200.0, 80
    s = cfp.Slab(*cfp.rect_mesh(L, b, n, 4), t, E, 0.0, kw=kw)
    s.load_line((3, 0), (3, b), P / b)
    r = s.solve()
    x = np.linspace(0, L, n + 1)
    K, f = np.zeros((3 * n + 3,) * 2), np.zeros((3 * n + 3, 1))
    ep = [E, b * t, b * t**3 / 12, 0.0, kw * b]
    for i in range(n):
        cfc.assem(np.arange(3*i + 1, 3*i + 7), K, cfc.beam2we(x[i:i+2], [0, 0], ep))
    f[3 * 24 + 1] = -P
    a, _ = cfc.solveq(K, f, np.array([1]))
    a = np.asarray(a).ravel()
    line = s.nodes_on((0, b/2), (L, b/2))
    line = line[np.argsort(s.coords[line, 0])]
    assert np.allclose(r.w[line], -a[1::3], atol=0.03 * np.abs(a[1::3]).max())


@pytest.mark.parametrize("e", [0.0, 0.3, 1.0, 1.4])
def test_rigid_footing_eccentric_load(e):
    """Navier (e < B/6) and triangular (e > B/6) pressure under a rigid footing"""
    B, L, N = 4.0, 3.0, 1000.0
    s = cfp.Slab(*cfp.rect_mesh(B, L, 80, 6), 3.0, 1e12, NU, kw=1e4)
    s.load_column(B/2, L/2, N, Mx=N * e)
    r = s.solve(uplift=True)
    assert np.isclose(r.soil_forces.sum(), N)
    assert np.isclose(r.soil_forces @ s.coords[:, 0], N * (B/2 + e))
    if e < B / 6:
        assert np.isclose(r.pressure.max(), N / B / L * (1 + 6 * e / B), rtol=0.01)
        assert r.contact == 1
    else:
        width = 3 * (B/2 - e)
        assert np.isclose(r.pressure.max(), 2 * N / (width * L), rtol=0.03)
        assert np.isclose(r.contact, width / B, atol=0.03)
    assert r.pressure.min() >= 0


def test_overturning_is_detected():
    s = cfp.Slab(*cfp.rect_mesh(4, 3, 20, 6), 1.0, E, NU, kw=1e4)
    s.load_column(2, 1.5, 1000, Mx=2500)
    with pytest.raises(ValueError):
        s.solve(uplift=True)


def test_mechanism_is_detected():
    s = cfp.Slab(*cfp.rect_mesh(4, 3, 8, 6), 0.3, E, NU)
    s.load_area(10)
    s.fix(s.nodes_on((0, 0), (0, 3)))
    with pytest.raises(ValueError):
        s.solve()


def test_springs_and_equilibrium():
    s = cfp.Slab(*cfp.rect_mesh(6, 6, 12, 12), 0.3, E, NU, kw=1e3)
    piles = [s.node_at(x, y) for x in (1, 5) for y in (1, 5)]
    s.add_springs(piles, 5e4)
    s.fix(s.node_at(3, 3))
    s.load_area(20)
    r = s.solve()
    assert np.isclose(r.spring_forces.sum() + r.soil_forces.sum() + r.reactions.sum(), 720)
    assert np.allclose(r.spring_forces[piles], 5e4 * r.w[piles])


def test_column_support_does_not_depend_on_mesh():
    w = []
    for n in (15, 30, 60):
        s = cfp.Slab(*cfp.rect_mesh(6, 6, n, n), 0.3, E, NU)
        for x in (0.65, 5.35):
            for y in (0.65, 5.35):
                s.add_column(x, y, 1e6, 0.4, 0.4)
        s.load_area(10)
        r = s.solve()
        assert np.isclose(r.spring_forces.sum(), 360)
        w.append(r.w.max())
    assert np.allclose(w, w[-1], rtol=0.02)


def test_variable_kw_and_strip_mean():
    coords, topo = cfp.rect_mesh(6, 6, 12, 12)
    kw = np.where(coords[topo].mean(1)[:, 0] < 3, 2e4, 1e4)
    s = cfp.Slab(coords, topo, 0.5, E, NU, kw=kw)
    s.load_area(30)
    r = s.solve()
    assert r.w[s.node_at(0, 3)] < r.w[s.node_at(6, 3)]
    assert np.isclose(r.mean_on_line(coords[:, 0], (1, 2), (5, 2)), 3)
    assert np.isnan(r.at(r.w, [(7, 7)])[0])


# --- Wood-Armer ----------------------------------------------------------------

def test_wood_armer_known_values():
    bottom, top = cfp.wood_armer([10, 10, -10, -10], [5, -8, 2, -10], [2, 4, 5, 3])
    assert np.allclose(bottom, [[12, 7], [12, 0], [0, 4.5], [0, 0]])
    assert np.allclose(top, [[0, 0], [0, -9.6], [-15, -3], [-13, -13]])


def test_wood_armer_is_safe_in_every_direction():
    rng = np.random.default_rng(0)
    M = rng.normal(size=(500, 3)) * 10
    bottom, top = cfp.wood_armer(*M.T)
    for th in np.linspace(0, np.pi, 91):
        c, s = np.cos(th), np.sin(th)
        Mn = M[:, 0] * c**2 + M[:, 1] * s**2 + 2 * M[:, 2] * s * c
        assert np.all(bottom @ [c**2, s**2] >= Mn - 1e-9)
        assert np.all(top @ [c**2, s**2] <= Mn + 1e-9)


# --- examples --------------------------------------------------------------------

@pytest.mark.parametrize("name", ["exs_slab.py", "exs_raft.py"])
def test_examples_run(name):
    import os
    import subprocess
    root = Path(__file__).parent.parent
    env = {**os.environ, "MPLBACKEND": "Agg", "PYTHONIOENCODING": "utf-8",
           "PYTHONPATH": str(root / "src")}
    p = subprocess.run([sys.executable, str(root / "examples" / name)], env=env,
                       capture_output=True, text=True, encoding="utf-8")
    assert p.returncode == 0, p.stderr
