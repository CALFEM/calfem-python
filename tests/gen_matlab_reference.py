# -*- coding: utf-8 -*-
"""
Create tests/matlab_reference.json, the reference values from MATLAB CALFEM.

The tests only read the JSON file. Run this script when a case is added. It needs
MATLAB and a copy of https://github.com/CALFEM/calfem-matlab:

    python tests/gen_matlab_reference.py <path to calfem-matlab>
"""

import json
import subprocess
import sys
import tempfile
from pathlib import Path

TESTS = Path(__file__).parent

# Geometry without symmetry, so that mixed up nodes or directions show
X2, Y2, Z2 = [1.0, 4.0], [0.5, 4.5], [0.2, 1.4]
X3, Y3 = [0.0, 1.0, 0.2], [0.0, 0.1, 1.0]
X4, Y4 = [0.0, 2.0, 2.1, 0.1], [0.0, 0.1, 1.0, 1.2]
XR, YR = [0.0, 2.0, 2.0, 0.0], [0.0, 0.0, 1.0, 1.0]
X8 = X4 + [1.0, 2.1, 1.1, 0.0]
Y8 = Y4 + [0.0, 0.55, 1.15, 0.6]
XB = [0.0, 2.2, 1.9, 0.0, 0.1, 2.0, 2.3, -0.1]
YB = [0.1, 0.0, 1.2, 1.0, 0.0, -0.1, 1.0, 1.1]
ZB = [0.0, 0.1, 0.0, -0.2, 3.3, 3.0, 3.1, 3.0]
# MATLAB CALFEM needs eo perpendicular to the beam: 3*0.4 + 4*0.6 - 1.2*3 = 0
EO = [0.4, 0.6, -3.0]

ED = [0.12, -0.31, 0.44, 0.27, 0.15, -0.52, 0.36, 0.61, -0.18, 0.09, 0.33, -0.25,
      0.41, 0.07, -0.14, 0.55, -0.38, 0.22, 0.49, -0.11, 0.29, 0.05, -0.47, 0.16]

K2 = [[2.0, 0.5], [0.5, 3.0]]
K3 = [[2.0, 0.5, 0.0], [0.5, 3.0, 0.2], [0.0, 0.2, 4.0]]


def hooke(ptype, E=210.0, v=0.3):
    """D for plane stress (1), or plane strain and 3D (2 and 4)."""
    if ptype == 1:
        c = E/(1-v**2)
        return [[c, c*v, 0.0], [c*v, c, 0.0], [0.0, 0.0, c*(1-v)/2]]
    c = E/(1+v)/(1-2*v)
    n = 4 if ptype == 2 else 6
    D = [[0.0]*n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i < 3 and j < 3:
                D[i][j] = c*(1-v) if i == j else c*v
            elif i == j:
                D[i][j] = c*(1-2*v)/2
    return D


def matlab(value):
    """Write a number, a row vector or a matrix in MATLAB syntax."""
    if not isinstance(value, list):
        return repr(value)
    rows = value if isinstance(value[0], list) else [value]
    return "[" + "; ".join(" ".join(repr(v) for v in row) for row in rows) + "]"


def cases():
    result = []

    def add(func, *args, nout=1, matlab_func=None, matlab_args=None):
        """matlab_func and matlab_args are given when MATLAB needs other input."""
        call = "%s(%s)" % (matlab_func or func,
                           ", ".join(matlab(a) for a in matlab_args or args))
        result.append({"func": func, "args": list(args), "nout": nout, "matlab": call})

    def stiffness(func, *args, eq, column=False):
        """column is True when the load is a column in MATLAB."""
        add(func, *args)
        load = [[v] for v in eq] if column else eq
        add(func, *args, eq, nout=2, matlab_args=[*args, load])

    def forces(func, *args, eq, first=1):
        """first is the number of results before edi and eci."""
        zero = 0.0 if isinstance(eq, float) else [0.0]*len(eq)
        add(func, *args, nout=first)
        add(func, *args, eq, nout=first)
        add(func, *args, zero, 5, nout=first+2)
        add(func, *args, eq, 5, nout=first+2)

    for ptype in (1, 2, 3, 4):
        add("hooke", ptype, 210.0, 0.3)

    # Springs and bars
    add("spring1e", 2.0)
    add("spring1s", 2.0, ED[:2])
    stiffness("bar1e", X2, [2.0, 1.5], eq=0.7)
    # bar1s.m stops with an error (qx and qX), so use bar2s along the x axis
    u1, u2 = ED[:2]
    for load, nout in (([], 1), ([0.7], 1), ([0.0, 5], 3), ([0.7, 5], 3)):
        add("bar1s", X2, [2.0, 1.5], [u1, u2], *load, nout=nout, matlab_func="bar2s",
            matlab_args=[X2, [0.0, 0.0], [2.0, 1.5], [u1, 0.0, u2, 0.0], *load])
    stiffness("bar1we", X2, [2.0, 1.5, 0.4], eq=0.7)
    forces("bar1ws", X2, [2.0, 1.5, 0.4], ED[:2], eq=0.7)
    stiffness("bar2e", X2, Y2, [2.0, 1.5], eq=0.7)
    forces("bar2s", X2, Y2, [2.0, 1.5], ED[:4], eq=0.7)
    stiffness("bar3e", X2, Y2, Z2, [2.0, 1.5], eq=0.7)
    forces("bar3s", X2, Y2, Z2, [2.0, 1.5], ED[:6], eq=0.7)
    add("bar2ge", X2, Y2, [2.0, 1.5], 0.3)
    add("bar2gs", X2, Y2, [2.0, 1.5], ED[:4], nout=2)
    add("bar2gs", X2, Y2, [2.0, 1.5], ED[:4], 5, nout=4)

    # Beams
    stiffness("beam1e", X2, [2.0, 1.3], eq=0.7)
    forces("beam1s", X2, [2.0, 1.3], ED[:4], eq=0.7)
    stiffness("beam1we", X2, [2.0, 1.3, 0.4], eq=0.7)
    forces("beam1ws", X2, [2.0, 1.3, 0.4], ED[:4], eq=0.7)
    ep = [2.0, 1.5, 1.3]
    for name, prop in (("beam2", ep), ("beam2w", ep + [0.4, 0.6]),
                       ("beam2t", [2.0, 0.8, 1.5, 1.3, 0.85])):
        stiffness(name + "e", X2, Y2, prop, eq=[0.7, -1.1])
        forces(name + "s", X2, Y2, prop, ED[:6], eq=[0.7, -1.1])
    for name in ("beam2g", "beam2gx"):
        for QX in (0.3, -0.2, 0.0):
            stiffness(name + "e", X2, Y2, ep, QX, eq=0.7)
            forces(name + "s", X2, Y2, ep, ED[:6], QX, eq=0.7, first=2)
    for prop in (ep + [0.9], ep + [0.9, 0.1, 0.2]):
        add("beam2de", X2, Y2, prop, nout=2 if len(prop) == 4 else 3)
        add("beam2ds", X2, Y2, prop, ED[:6], ED[6:12], ED[12:18])
    ep3 = [2.0, 0.8, 1.5, 1.3, 1.1, 0.7]
    eq3 = [0.7, -1.1, 0.4, 0.2]
    stiffness("beam3e", X2, Y2, Z2, EO, ep3, eq=eq3)
    forces("beam3s", X2, Y2, Z2, EO, ep3, ED[:12], eq=eq3)

    # Heat flow
    stiffness("flw2te", X3, Y3, 0.5, K2, eq=0.7)
    add("flw2ts", X3, Y3, K2, ED[:3], nout=2)
    stiffness("flw2qe", X4, Y4, 0.5, K2, eq=0.7)
    add("flw2qs", X4, Y4, 0.5, K2, ED[:4], nout=2)
    add("flw2qs", X4, Y4, 0.5, K2, ED[:4], 0.7, nout=2)
    for ir in (1, 2, 3):
        stiffness("flw2i4e", X4, Y4, [0.5, ir], K2, eq=0.7)
        add("flw2i4s", X4, Y4, [0.5, ir], K2, ED[:4], nout=3)
        stiffness("flw2i8e", X8, Y8, [0.5, ir], K2, eq=0.7)
        add("flw2i8s", X8, Y8, [0.5, ir], K2, ED[:8], nout=3)
    for ir in (2, 3):
        stiffness("flw3i8e", XB, YB, ZB, ir, K3, eq=0.7)
        add("flw3i8s", XB, YB, ZB, ir, K3, ED[:8], nout=3)

    # Solids. Plane strain with a 3x3 and a 4x4 D
    D4 = hooke(2)
    D3 = [[D4[i][j] for j in (0, 1, 3)] for i in (0, 1, 3)]
    for ptype, D in ((1, hooke(1)), (2, D3), (2, D4)):
        ep = [ptype, 0.5]
        b = [0.7, -1.1]
        stiffness("plante", X3, Y3, ep, D, eq=b)
        add("plants", X3, Y3, ep, D, ED[:6], nout=2)
        add("plants", [X3, X4[:3]], [Y3, Y4[:3]], ep, D, [ED[:6], ED[6:12]], nout=2)
        add("plantf", X3, Y3, ep, [1.0, -2.0, 0.5] if len(D) == 3 else [1.0, -2.0, 0.3, 0.5])
        stiffness("planqe", X4, Y4, ep, D, eq=b)
        add("planqs", X4, Y4, ep, D, ED[:8], nout=2)
        add("planqs", X4, Y4, ep, D, ED[:8], b, nout=2)
        for ir in (1, 2, 3):
            stiffness("plani4e", X4, Y4, ep + [ir], D, eq=b, column=True)
            add("plani4s", X4, Y4, ep + [ir], D, ED[:8], nout=3)
    stiffness("platre", XR, YR, 0.1, hooke(1), eq=0.7)
    # soli8e.m and soli8s.m stop with an error for ir = 1
    for ir in (2, 3):
        stiffness("soli8e", XB, YB, ZB, ir, hooke(4), eq=[0.7, -1.1, 0.4], column=True)
        add("soli8s", XB, YB, ZB, ir, hooke(4), ED, nout=3)
    return result


def main(calfem_matlab):
    source = Path(calfem_matlab).resolve()
    commit = subprocess.run(["git", "-C", str(source), "rev-parse", "HEAD"],
                            capture_output=True, text=True, check=True).stdout.strip()
    all_cases = cases()
    with tempfile.TemporaryDirectory() as tmp:
        case_file, result_file = Path(tmp)/"cases.json", Path(tmp)/"results.json"
        case_file.write_text(json.dumps(
            [{"call": c["matlab"], "nout": c["nout"]} for c in all_cases]))
        paths = [(source/"fem").as_posix(), case_file.as_posix(), result_file.as_posix()]
        command = "cd('%s'); gen_matlab_reference('%s', '%s', '%s')" % (
            TESTS.resolve().as_posix(), *paths)
        subprocess.run(["matlab", "-batch", command], check=True)
        results = json.loads(result_file.read_text())

    assert len(results) == len(all_cases)
    errors = [c["matlab"] + ": " + r for c, r in zip(all_cases, results)
              if isinstance(r, str)]
    if errors:
        sys.exit("\n".join(errors))
    lines = [json.dumps({**case, "result": result})
             for case, result in zip(all_cases, results)]
    with open(TESTS/"matlab_reference.json", "w", newline="\n") as f:
        f.write('{"source": "https://github.com/CALFEM/calfem-matlab",\n')
        f.write('"commit": "%s",\n"cases": [\n%s\n]}\n' % (commit, ",\n".join(lines)))
    print(len(lines), "cases written")


if __name__ == "__main__":
    main(sys.argv[1])
