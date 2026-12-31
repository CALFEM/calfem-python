# -*- coding: utf-8 -*-
"""
Tests for calfem.check and the template for own elements.
"""

import re
import sys
from pathlib import Path

import numpy as np
import pytest

root_dir = Path(__file__).parent.parent
sys.path.insert(0, str(root_dir / "src"))

import calfem.check as cfck
import calfem.core as cfc

# A skewed element and a square that hides mistakes
SKEWED = [0, 2, 3, 0], [0, 0, 2, 2]
SQUARE = [0, 2, 2, 0], [0, 0, 2, 2]
TRIANGLE = [0, 2, 0.5], [0, 0.3, 2]
EIGHT = [0, 2, 3, 0, 1, 2.5, 1.5, 0], [0, 0, 2, 2, 0, 1, 2, 1]
BRICK = (np.array([[0, 0, 0], [2, 0, 0], [2, 2, 0], [0, 2, 0], [0, 0, 2], [2, 0, 2], [2, 2, 2], [0, 2, 2]])
         + np.random.default_rng(0).uniform(-0.2, 0.2, (8, 3))).T

T = 0.5
D_FLOW = np.array([[4.0, 1.0], [1.0, 3.0]])
D_FLOW_3D = np.array([[4.0, 1.0, 0.0], [1.0, 3.0, 0.5], [0.0, 0.5, 2.0]])
D_PLANE = cfc.hooke(1, 10, 0.3)
D_SOLID = cfc.hooke(4, 10, 0.3)

SYMMETRIC = "Ke is symmetric"
NO_FORCES = "gives no"
SIGN = "No negative"
STIFFNESS = "All other"
KNOWN = "Known solution"


def wrong(capsys):
    """The text of the checks that failed."""
    return [line[9:] for line in capsys.readouterr().out.splitlines() if line.startswith("  WRONG")]


def assert_wrong(capsys, expected):
    found = wrong(capsys)
    assert len(found) == len(expected), found
    for text, part in zip(found, expected):
        assert part in text


def own_element(kind, ex, ey, t, ir, mistake=""):
    """A 4 node heat flow or plane stress element, with a mistake."""
    coords = np.array([ex, ey], dtype=float).T
    D = D_FLOW if kind == "flow" else D_PLANE
    n = 4 if kind == "flow" else 8
    Ke = np.zeros((n, n))

    for xsi, eta, w in cfc.gauss_points(ir, 2):
        N, dNr = cfc.shape2i4(xsi, eta)
        if mistake == "sign in dNr":
            dNr[1, 1] *= -1

        JT = dNr @ coords
        detJ = np.linalg.det(JT)
        dNx = {"no inv(JT)": dNr, "JT not inverted": JT @ dNr,
               "JT transposed": np.linalg.inv(JT.T) @ dNr}.get(mistake, np.linalg.inv(JT) @ dNr)

        B = dNx
        if kind == "plane":
            B = np.zeros((3, 8))
            B[0, 0::2] = dNx[0]
            B[1, 1::2] = dNx[1]
            B[2, 0::2] = dNx[0 if mistake == "gamxy" else 1]
            B[2, 1::2] = dNx[1 if mistake == "gamxy" else 0]

        K = B.T @ D @ B
        K = K*(1 if mistake == "no t" else t)*(1 if mistake == "no detJ" else detJ)*(1 if mistake == "no w" else w)
        Ke = K if mistake == "= instead of +=" else Ke + K

    return Ke, D


@pytest.mark.parametrize("name, args, Ke", [
    ("flw2te", (*TRIANGLE, D_FLOW, T), cfc.flw2te(*TRIANGLE, T, D_FLOW)),
    ("flw2qe", (*SKEWED, D_FLOW, T), cfc.flw2qe(*SKEWED, T, D_FLOW)),
    ("flw2i4e", (*SKEWED, D_FLOW, T), cfc.flw2i4e(*SKEWED, [T, 2], D_FLOW)),
    ("flw2i8e", (*EIGHT, D_FLOW, T), cfc.flw2i8e(*EIGHT, [T, 3], D_FLOW)),
    ("flw3i8e", (*BRICK[:2], D_FLOW_3D, None, BRICK[2]), cfc.flw3i8e(*BRICK, 2, D_FLOW_3D)),
    ("plante", (*TRIANGLE, D_PLANE, T), cfc.plante(*TRIANGLE, [1, T], D_PLANE)),
    ("planqe", (*SKEWED, D_PLANE, T), cfc.planqe(*SKEWED, [1, T], D_PLANE)),
    ("plani4e", (*SKEWED, D_PLANE, T), cfc.plani4e(*SKEWED, [1, T, 2], D_PLANE)),
    ("soli8e", (*BRICK[:2], D_SOLID, None, BRICK[2]), cfc.soli8e(*BRICK, 2, D_SOLID)),
])
def test_calfem_elements_are_ok(name, args, Ke, capsys):
    assert cfck.check_element(Ke, *args) is True
    out = capsys.readouterr().out
    assert out.count("  ok  ") == 5 and "WRONG" not in out and "Note" not in out

    # Far from the origin and with other units
    ex, ey, D, t, *ez = args
    move = [np.asarray(e) + 100 for e in (ex, ey, *ez)]
    assert cfck.check_element(1e9*Ke, *move[:2], 1e9*D, t, *move[2:]) is True


@pytest.mark.parametrize("ir", [2, 3])
@pytest.mark.parametrize("kind, mistake, expected", [
    ("flow", "", []),
    ("flow", "no inv(JT)", [KNOWN]),
    ("flow", "JT not inverted", [KNOWN]),
    ("flow", "JT transposed", [KNOWN]),
    ("flow", "no detJ", [KNOWN]),
    ("flow", "no t", [KNOWN]),
    ("flow", "= instead of +=", [STIFFNESS, KNOWN]),
    ("plane", "", []),
    ("plane", "no inv(JT)", [NO_FORCES, KNOWN]),
    ("plane", "JT not inverted", [NO_FORCES, KNOWN]),
    ("plane", "JT transposed", [NO_FORCES, KNOWN]),
    ("plane", "no detJ", [KNOWN]),
    ("plane", "no t", [KNOWN]),
    ("plane", "= instead of +=", [STIFFNESS, KNOWN]),
    ("plane", "gamxy", [STIFFNESS, KNOWN]),
])
def test_mistakes(kind, mistake, expected, ir, capsys):
    Ke, D = own_element(kind, *SKEWED, T, ir, mistake)
    assert cfck.check_element(Ke, *SKEWED, D, T) is (not expected)
    assert_wrong(capsys, expected)


@pytest.mark.parametrize("kind", ["flow", "plane"])
def test_mistakes_with_gauss_points_and_nodes(kind, capsys):
    # A wrong sign in dNr can also give other errors
    Ke, D = own_element(kind, *SKEWED, T, 2, "sign in dNr")
    assert cfck.check_element(Ke, *SKEWED, D, T) is False
    assert NO_FORCES in wrong(capsys)[0]

    # All weights are 1 with ir = 2
    for ir, expected in [(2, []), (3, [KNOWN])]:
        Ke, D = own_element(kind, *SKEWED, T, ir, "no w")
        cfck.check_element(Ke, *SKEWED, D, T)
        assert_wrong(capsys, expected)

    Ke, D = own_element(kind, *SKEWED, T, 1)
    cfck.check_element(Ke, *SKEWED, D, T)
    assert_wrong(capsys, [STIFFNESS])

    clockwise = SKEWED[0][::-1], SKEWED[1][::-1]
    Ke, D = own_element(kind, *clockwise, T, 2)
    cfck.check_element(Ke, *clockwise, D, T)
    assert_wrong(capsys, [SIGN, KNOWN])


def test_not_symmetric(capsys):
    Ke = cfc.flw2i4e(*SKEWED, [T, 2], D_FLOW)
    Ke[0, 1] += 1
    assert cfck.check_element(Ke, *SKEWED, D_FLOW, T) is False
    assert SYMMETRIC in wrong(capsys)[0]

    # Ke should not be symmetric when D is not
    D = np.array([[4.0, 1.0], [0.0, 3.0]])
    assert cfck.check_element(cfc.flw2i4e(*SKEWED, [T, 2], D), *SKEWED, D, T) is True
    assert SYMMETRIC not in capsys.readouterr().out


def test_notes_about_elements_that_hide_mistakes(capsys):
    for ex_ey, t, notes in [(SQUARE, 1, 2), (SQUARE, T, 1), (SKEWED, 1, 1), (SKEWED, T, 0)]:
        for kind in ("flow", "plane"):
            Ke, D = own_element(kind, *ex_ey, t, 2)
            assert cfck.check_element(Ke, *ex_ey, D, t)
            assert capsys.readouterr().out.count("Note:") == notes

    # The reason for the notes
    Ke, D = own_element("flow", *SQUARE, 1, 2, "no inv(JT)")
    assert cfck.check_element(Ke, *SQUARE, D, 1)


@pytest.mark.parametrize("args, message", [
    ((np.eye(6), [0, 1], [0, 1], D_FLOW, 1), "3, 4 or 8 nodes"),
    ((np.eye(12), *SQUARE, D_PLANE, 1), "Ke must be 4x4"),
    ((np.ones((4, 3)), *SQUARE, D_FLOW, 1), "Ke must be 4x4"),
    ((np.full((4, 4), np.nan), *SQUARE, D_FLOW, 1), "nan"),
    ((np.eye(4), [0, 1, 1], SQUARE[1], D_FLOW, 1), "same number"),
    ((np.eye(4), *SQUARE, D_PLANE, 1), "D must be 2x2"),
    ((np.eye(8), *SQUARE, cfc.hooke(2, 1, 0.3), 1), "np.ix_"),
    ((np.eye(4), *SQUARE, D_FLOW), "t must be"),
    ((np.eye(4), *SQUARE, D_FLOW, 0), "t must be"),
    ((np.eye(8), *BRICK[:2], D_FLOW_3D, 1, BRICK[2]), "only used in 2D"),
])
def test_invalid_input(args, message):
    with pytest.raises(ValueError, match=re.escape(message)):
        cfck.check_element(*args)


def test_template(capsys):
    code = (root_dir / "examples/exs_own_element.py").read_text(encoding="utf-8")

    # Before anything is written
    exec(code, {})
    assert wrong(capsys) == ["Ke is zero"]*2

    for comment, lines in [
        ("the Jacobian", ["JT = dNr @ coords", "detJ = np.linalg.det(JT)"]),
        ("B, the derivatives", ["B = np.linalg.inv(JT) @ dNr"]),
        ("add the contribution", ["Ke += B.T @ D @ B * t*detJ*w"]),
    ]:
        code, n = re.subn(r"( +)# Write: %s.*\n" % comment,
                          lambda m: "".join(m[1] + line + "\n" for line in lines), code)
        assert n == 1

    exec(code, {})
    out = capsys.readouterr().out
    assert out.count("  ok  ") == 10 and "WRONG" not in out
