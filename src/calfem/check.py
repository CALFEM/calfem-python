# -*- coding: utf-8 -*-
"""
Checks for elements that you write yourself.

The functions look at a finished matrix. They do not calculate anything that is
needed in an analysis, so a script gives the same result without them.
"""

import numpy as np
import calfem.core as cfc


def check_element(Ke, ex, ey, D, t=None, ez=None):
    """
    Check that a matrix behaves like the stiffness matrix of an element.

    The function prints one line per check. If something is wrong it also tells what was
    found and where to look. The matrix can come from a heat flow element, with one dof
    per node, or a solid element, with two dofs per node in 2D and three in 3D.

    Use an element without right angles and a thickness that is not 1. Many mistakes
    can not be seen in a square with side 2 and thickness 1. Check an element with Gauss
    points with ir = 3 too, since all weights are 1 when ir = 2.

    Parameters
    ----------
    Ke : array_like
        The matrix to check, with the dofs in the same order as in the CALFEM elements.
    ex : array_like
        Element node x-coordinates, 3, 4 or 8 nodes in 2D and 8 nodes in 3D.
    ey : array_like
        Element node y-coordinates.
    D : array_like
        Constitutive matrix that was used for Ke. In 2D it is 2x2 for heat flow and 3x3
        for a solid element.
    t : float, optional
        Thickness. Needed in 2D.
    ez : array_like, optional
        Element node z-coordinates. Needed in 3D.

    Returns
    -------
    ok : bool
        True if nothing wrong was found.

    Raises
    ------
    ValueError
        If the element is of another type, or the arrays do not fit together.

    Examples
    --------
    The thickness has been left out in this element, which should have t = 0.5:

    >>> import numpy as np
    >>> import calfem.core as cfc
    >>> import calfem.check as cfck
    >>> ex, ey = [0, 2, 3, 0], [0, 0, 2, 2]
    >>> D = 4*np.eye(2)
    >>> Ke = np.zeros((4, 4))
    >>> for xsi, eta, w in cfc.gauss_points(2, dim=2):
    ...     N, dNr = cfc.shape2i4(xsi, eta)
    ...     JT = dNr @ np.array([ex, ey]).T
    ...     B = np.linalg.inv(JT) @ dNr
    ...     Ke += B.T @ D @ B * np.linalg.det(JT)*w
    >>> ok = cfck.check_element(Ke, ex, ey, D, 0.5)
    Heat flow element with 4 nodes
      ok     Ke is symmetric
      ok     The same temperature in all nodes gives no heat flow
      ok     No negative eigenvalues
      ok     All other temperatures give a heat flow
      WRONG  Known solution
             T = x should give a.T @ Ke @ a = 10, but gives 20.
             Look at B, detJ, the thickness and the weights.
    """
    Ke, D, coords, t = _check_input(Ke, ex, ey, ez, D, t)
    n, dim = coords.shape
    heat = len(Ke) == n

    print("%s element with %d nodes" % ("Heat flow" if heat else "Solid", n))

    size = np.abs(Ke).max()
    if size == 0:
        _wrong("Ke is zero", "Nothing has been added to it yet.")
        return False

    ok = True

    # ----- Symmetry

    if np.allclose(D, D.T):
        error = np.abs(Ke - Ke.T)
        if error.max() > 1e-6*size:
            i, j = np.unravel_index(error.argmax(), error.shape)
            ok = _wrong("Ke is symmetric",
                        "Ke[%d, %d] is %.6g, but Ke[%d, %d] is %.6g." % (i, j, Ke[i, j], j, i, Ke[j, i]),
                        "Look at the product of B and D.")
        else:
            _right("Ke is symmetric")

    # ----- No forces when the element is not deformed

    if heat:
        text = "The same temperature in all nodes gives no heat flow"
        where = "Look at the derivatives of the shape functions."
    else:
        text = "Moving and rotating the element gives no forces"
        where = "Look at the derivatives of the shape functions, JT and the rows in B."

    motions = _motions(coords, heat)
    for name, a in motions:
        force = np.abs(Ke @ a).max()
        if force > 1e-6*size*np.abs(a).max():
            ok = _wrong(text, "%s should give Ke @ a = 0, but the largest value is %.6g." % (name, force), where)
            break
    else:
        _right(text)

    # ----- Eigenvalues

    eigenvalues = np.linalg.eigvalsh((Ke + Ke.T)/2)
    limit = 1e-9*np.abs(eigenvalues).max()

    if eigenvalues[0] < -limit:
        ok = _wrong("No negative eigenvalues",
                    "The smallest eigenvalue is %.6g." % eigenvalues[0],
                    "Look at the order of the nodes, which should be counterclockwise, and at detJ.")
    else:
        _right("No negative eigenvalues")

    if heat:
        text = "All other temperatures give a heat flow"
    else:
        text = "All other displacements give forces"

    zeros = np.sum(np.abs(eigenvalues) <= limit)
    if zeros > len(motions):
        ok = _wrong(text,
                    "Ke has %d zero eigenvalues, but should have %d." % (zeros, len(motions)),
                    "Look at the number of Gauss points, how they are added, and the rows in B.")
    else:
        _right(text)

    # ----- Fields with constant gradient or strain, where a.T @ Ke @ a is known

    volume = _volume(coords)*t
    names, fields = _linear_fields(coords, heat)
    result = fields @ Ke @ fields.T
    expected = D*volume

    error = np.abs(result - expected)
    if error.max() > 1e-6*np.abs(expected).max():
        # Show a field on its own if possible, otherwise two combined
        i = j = error.diagonal().argmax()
        if error[i, j] <= 1e-6*np.abs(expected).max():
            i, j = np.unravel_index(error.argmax(), error.shape)
        if i == j:
            what = "%s should give a.T @ Ke @ a" % names[i]
        else:
            what = "a1 from %s and a2 from %s should give a1.T @ Ke @ a2" % (names[i], names[j])
        where = "Look at B, detJ, the thickness and the weights." if dim == 2 else "Look at B, detJ and the weights."
        ok = _wrong("Known solution",
                    "%s = %.6g, but gives %.6g." % (what, expected[i, j], result[i, j]), where)
    else:
        _right("Known solution")

    # ----- Elements that hide mistakes

    if ok and _right_angles(coords):
        print("  Note: mistakes in JT can be hidden when the sides are parallel to the axes.")
        print("        Check a skewed element too.")
    if ok and dim == 2 and t == 1:
        print("  Note: a missing thickness can not be seen when t = 1. Check another value too.")

    return ok


def _right(text):
    print("  ok     " + text)


def _wrong(text, *lines):
    print("  WRONG  " + text)
    for line in lines:
        print("         " + line)
    return False


def _check_input(Ke, ex, ey, ez, D, t):
    """Return Ke, D, the node coordinates (one row per node) and the thickness."""
    Ke = np.asarray(Ke, dtype=float)
    D = np.asarray(D, dtype=float)

    coords = [np.asarray(e, dtype=float).reshape(-1) for e in (ex, ey, ez) if e is not None]
    if len({len(c) for c in coords}) != 1:
        raise ValueError("ex, ey and ez must have the same number of values")
    coords = np.column_stack(coords)
    n, dim = coords.shape

    if (n, dim) not in [(3, 2), (4, 2), (8, 2), (8, 3)]:
        raise ValueError("ex, ey: the element must have 3, 4 or 8 nodes in 2D or 8 nodes in 3D, "
                         "but has %d nodes in %dD" % (n, dim))

    if Ke.ndim != 2 or Ke.shape[0] != Ke.shape[1] or len(Ke) not in (n, dim*n):
        raise ValueError("Ke must be %dx%d for heat flow or %dx%d for a solid element, but has "
                         "shape %s" % (n, n, dim*n, dim*n, Ke.shape))
    if not np.isfinite(Ke).all():
        raise ValueError("Ke contains values that are not numbers (nan or inf)")

    size = dim if len(Ke) == n else 3*(dim - 1)
    if D.shape != (size, size):
        text = "D must be %dx%d, but has shape %s" % (size, size, D.shape)
        if size == 3 and D.shape in [(4, 4), (6, 6)]:
            text += ". Use the rows and columns for sigx, sigy and tauxy: D[np.ix_([0, 1, 3], [0, 1, 3])]"
        raise ValueError(text)

    if dim == 3:
        if t is not None:
            raise ValueError("t is only used in 2D")
        return Ke, D, coords, 1.0

    if np.size(t) != 1 or t is None or not np.ravel(t)[0] > 0:
        raise ValueError("t must be the thickness, a number larger than 0")
    return Ke, D, coords, float(np.ravel(t)[0])


def _motions(coords, heat):
    """The temperatures or displacements that should not give any forces."""
    n, dim = coords.shape
    if heat:
        return [("T = 1", np.ones(n))]

    motions = []
    for i, name in enumerate("uvw"[:dim]):
        a = np.zeros((n, dim))
        a[:, i] = 1
        motions.append((name + " = 1", a.ravel()))

    # Small rotation around the middle of the element
    x = coords - coords.mean(axis=0)
    axes = [(0, 1, "z")] if dim == 2 else [(0, 1, "z"), (1, 2, "x"), (2, 0, "y")]
    for i, j, axis in axes:
        a = np.zeros((n, dim))
        a[:, i] = -x[:, j]
        a[:, j] = x[:, i]
        name = "A small rotation" if dim == 2 else "A small rotation around the %s-axis" % axis
        motions.append((name, a.ravel()))

    return motions


def _linear_fields(coords, heat):
    """Fields where one gradient or strain is 1 and the others 0, one row each."""
    n, dim = coords.shape
    if heat:
        return ["T = " + x for x in "xyz"[:dim]], coords.T

    # Displacement and coordinate for epsx, epsy, gamxy or epsx, epsy, epsz, gamxy, gamxz, gamyz
    strains = [(i, i) for i in range(dim)]
    strains += [(0, 1)] if dim == 2 else [(0, 1), (0, 2), (1, 2)]

    names, fields = [], []
    for i, j in strains:
        a = np.zeros((n, dim))
        a[:, i] = coords[:, j]
        names.append("%s = %s" % ("uvw"[i], "xyz"[j]))
        fields.append(a.ravel())
    return names, np.array(fields)


def _shape(coords):
    return {(4, 2): cfc.shape2i4, (8, 2): cfc.shape2i8, (8, 3): cfc.shape3i8}[coords.shape]


def _volume(coords):
    """Area in 2D and volume in 3D."""
    n, dim = coords.shape
    if n == 3:
        return abs(np.linalg.det(np.column_stack((np.ones(3), coords))))/2

    volume = 0.0
    for *point, w in cfc.gauss_points(3, dim):
        N, dNr = _shape(coords)(*point)
        volume += np.linalg.det(dNr @ coords)*w
    return abs(volume)


def _right_angles(coords):
    """True if JT is diagonal, as in a rectangle with sides parallel to the axes."""
    n, dim = coords.shape
    if n == 3:
        return False

    for *point, w in cfc.gauss_points(2, dim):
        N, dNr = _shape(coords)(*point)
        JT = dNr @ coords
        if np.abs(JT - np.diag(np.diag(JT))).max() > 1e-6*np.abs(JT).max():
            return False
    return True
