# -*- coding: iso-8859-15 -*-
"""
CALFEM Core module

Contains all the functions implementing CALFEM standard functionality.

Copyright (c) Division of Structural Mechanics and
Division of Solid Mechanics, Lund University.
"""

from __future__ import annotations
from typing import Optional, Tuple, Union

from scipy.sparse.linalg import LinearOperator, onenormest, splu, spsolve
from scipy.sparse import csc_matrix, csr_matrix, diags, identity, issparse, linalg, lil_matrix
from scipy.linalg import eig, get_lapack_funcs, lu
import numpy as np
from numpy.typing import ArrayLike, NDArray

import logging as cflog
import sys

def disable_friendly_errors():
    """
    Disable friendly error logging and restore the previous exception hook.
    """
    sys.excepthook = __prev_exception_hook

def enable_friendly_errors():
    """
    Enable friendly error logging by setting a custom exception hook.
    """
    def __friendly_exception_hook(exc_type, exc_value, exc_traceback):
        if issubclass(exc_type, KeyboardInterrupt):
            sys.__excepthook__(exc_type, exc_value, exc_traceback)
            return
        cflog.error("Uncaught exception", exc_info=(exc_type, exc_value, exc_traceback))
        sys.exit(1)

    global __prev_exception_hook
    __prev_exception_hook = sys.excepthook
    sys.excepthook = __friendly_exception_hook


easy_on = enable_friendly_errors
easy_off = disable_friendly_errors


def check_list_array(v, error_string):
    """
    Check if the input is a list or numpy array, raise TypeError if not.

    Parameters
    ----------
    v : object
        Object to check.
    error_string : str
        Error message to display if check fails.
    """
    fname = sys._getframe(1).f_code.co_name
    if (type(v) != list) and (type(v) != np.ndarray):
        raise TypeError("%s (%s)" % (error_string, fname))


def check_length(v, length, error_string):
    """
    Check if the input has the specified length, raise ValueError if not.

    Parameters
    ----------
    v : object
        Object to check (must support len()).
    """

    fname = sys._getframe(1).f_code.co_name

    if len(v) != length:
        raise ValueError("%s (%s)" % (error_string, fname))

def _one_value(value, name):
    """
    Return value as a float. A number, or a list or array with one value, is
    accepted.
    """
    if np.size(value) != 1:
        raise ValueError("%s must be one value, but has %d values" % (name, np.size(value)))

    return float(np.asarray(value).item())


def _values(values, name, parts):
    """
    Return the values, if there are as many as there should be.

    parts is the names of the values, such as "E, A", or how many there should be. An array
    is returned in the second case.
    """
    names = parts if isinstance(parts, str) else ""
    n = names.count(",") + 1 if names else parts

    try:
        shape = np.shape(values)
    except ValueError:              # lists of different lengths
        raise ValueError("%s must have %d numbers, but has %s" % (name, n, values)) from None

    if shape == (n,):
        return values if names else np.asarray(values)

    if np.size(values) != n:
        raise ValueError("%s must have %d value%s%s, but has %d%s" % (
            name, n, "" if n == 1 else "s", ", " + names if names else "", np.size(values),
            ". Give one element at a time" if len(shape) == 2 and shape[0] > 1 and shape[1] == n else ""))

    return np.asarray(values).reshape(-1)       # a row or a column


def _rows(values, name, n):
    """Return an array with n columns, and one row for each solution."""
    values = np.asarray(values, dtype=float)
    if values.size == n and n in values.shape:
        return values.reshape(1, n)
    if values.ndim != 2 or values.shape[1] != n:
        raise ValueError("%s must have %d values, or one row with %d values for each solution, but has "
                         "the shape %s" % (name, n, n, values.shape))
    return values


def _matrix(D, name, *sizes):
    """Return D as an array, if it is a square matrix with one of the sizes."""
    D = np.asarray(D, dtype=float)
    if D.shape not in [(n, n) for n in sizes]:
        raise ValueError("%s must have the shape %s, but %s" % (
            name, " or ".join("(%d, %d)" % (n, n) for n in sizes),
            "is one number" if D.ndim == 0 else "has the shape %s" % (D.shape,)))
    return D


_LENGTH_ERROR = "The length of the element is zero, since both nodes have the same coordinates"


def user_warning(msg: str) -> None:
    """
    Print a user warning message.

    Parameters
    ----------

    msg : str
        Warning message to display.
    """
    fname = sys._getframe(1).f_code.co_name
    print("Warning: %s (%s)" % (msg, fname))

def error(msg: str) -> None:
    """
    Log an error message.

    Parameters
    ----------

    msg : str
        Error message to log.
    """
    cflog.error(" calfem.core: "+msg)

def info(msg: str) -> None:
    """
    Log an informational message.

    Parameters
    ----------
    msg : str
        Informational message to log.
    """
    cflog.info(" calfem.core: "+msg)        
    
def spring1e(ep: ArrayLike) -> NDArray[np.floating]:
    """
    Compute the element stiffness matrix for a spring.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/spring1e.html

    Parameters
    ----------
    ep : float or array_like
        Spring stiffness k.

    Returns
    -------
    Ke : ndarray
        Element stiffness matrix, shape (2, 2).

    Raises
    ------
    ValueError
        If ep has more than one value.

    See Also
    --------
    spring1s : Force in the spring.

    Examples
    --------
    A spring with stiffness 100:

    >>> import calfem.core as cfc
    >>> print(cfc.spring1e(100))
    [[ 100. -100.]
     [-100.  100.]]

    History
    -------
    LAST MODIFIED: P-E Austrell 1994-11-02
                   O Dahlblom   2022-11-15 (Python version)
    """
    k = _one_value(ep, "ep")

    Ke = k * np.array([
        [1, -1],
        [-1, 1]
    ])

    return Ke


def spring1s(ep: ArrayLike, ed: ArrayLike) -> float:
    """
    Compute the force in a spring.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/spring1s.html

    Parameters
    ----------
    ep : float or array_like
        Spring stiffness k.
    ed : array_like
        Element displacements [u1, u2].

    Returns
    -------
    es : float
        Spring force. Positive in tension.

    Raises
    ------
    ValueError
        If ep has more than one value.

    See Also
    --------
    spring1e : Stiffness matrix of the spring.

    Examples
    --------
    A spring with stiffness 100 that is 0.5 longer than before:

    >>> import calfem.core as cfc
    >>> print(cfc.spring1s(100, [0, 0.5]))
    50.0

    History
    -------
    LAST MODIFIED: P-E Austrell 1994-11-02
                   O Dahlblom   2022-11-14 (Python version)
    """
    k = _one_value(ep, "ep")
    u1, u2 = _values(ed, "ed", 2)

    return k*(u2 - u1)


def bar1e(ex: ArrayLike, ep: ArrayLike, eq: Optional[ArrayLike] = None) -> Union[NDArray[np.floating], Tuple[NDArray[np.floating], NDArray[np.floating]]]:
    """
    Compute the element stiffness matrix for a 1D bar.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/bar1e.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2].
    ep : array_like
        Element properties [E, A], where E is Young's modulus and A is the
        cross-sectional area.
    eq : float or array_like, optional
        Distributed load qX along the bar, force per unit length.

    Returns
    -------
    Ke : ndarray
        Element stiffness matrix, shape (2, 2).
    fe : ndarray, optional
        Element load vector, shape (2, 1), if eq is given.

    Raises
    ------
    ValueError
        If eq has more than one value.

    See Also
    --------
    bar1s : Normal force in the bar.

    Examples
    --------
    A bar with EA = 4 and length 2. Each node carries half of the load 3*2:

    >>> import calfem.core as cfc
    >>> Ke, fe = cfc.bar1e([0, 2], [4, 1], 3)
    >>> print(Ke)
    [[ 2. -2.]
     [-2.  2.]]
    >>> print(fe)
    [[3.]
     [3.]]

    History
    -------
    LAST MODIFIED: O Dahlblom   2015-10-22
                   O Dahlblom   2022-11-14 (Python version)
    """
    E, A = _values(ep, "ep", "E, A")
    DEA = E*A

    qX = 0.0 if eq is None else _one_value(eq, "eq")

    # Length
    x1, x2 = _values(ex, "ex", "x1, x2")
    dx = x2 - x1
    L = abs(dx)
    if L == 0:
        raise ValueError(_LENGTH_ERROR)

    Ke = DEA/L*np.array([
        [1, -1],
        [-1, 1]
    ])

    fe = qX*L*np.array([1/2, 1/2]).reshape(2, 1)

    if eq is None:
        return Ke
    return Ke, fe


def bar1s(ex, ep, ed, eq=None, nep=None):
    """
    Compute the normal force in a 1D bar.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/bar1s.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2].
    ep : array_like
        Element properties [E, A], where E is Young's modulus and A is the
        cross-sectional area.
    ed : array_like
        Element displacements [u1, u2].
    eq : float or array_like, optional
        Distributed load qX along the bar, force per unit length.
    nep : int, optional
        Number of evaluation points along the bar. Only the ends if left out.

    Returns
    -------
    es : ndarray
        Normal force N in the evaluation points, shape (nep, 1). Positive in
        tension.
    edi : ndarray, optional
        Displacement u along the bar in the evaluation points, shape (nep, 1), if
        nep is given.
    eci : ndarray, optional
        Evaluation points on the local x-axis, shape (nep, 1), if nep is given.

    Raises
    ------
    ValueError
        If eq has more than one value.

    See Also
    --------
    bar1e : Stiffness matrix of the bar.

    Examples
    --------
    A bar with EA = 4 and length 2 that is 1 longer than before. The load 3 per unit
    length reduces N by 6 from one end to the other:

    >>> import calfem.core as cfc
    >>> es, edi, eci = cfc.bar1s([0, 2], [4, 1], [0, 1], 3, nep=3)
    >>> print(es)
    [[ 5.]
     [ 2.]
     [-1.]]

    History
    -------
    LAST MODIFIED: O Dahlblom  2021-02-25
                   O Dahlblom  2022-11-14 (Python version)
    """
    E, A = _values(ep, "ep", "E, A")
    DEA = E*A

    qX = 0.0 if eq is None else _one_value(eq, "eq")

    ne = 2 if nep is None else nep

    # Length
    x1, x2 = _values(ex, "ex", "x1, x2")
    dx = x2 - x1
    L = abs(dx)
    if L == 0:
        raise ValueError(_LENGTH_ERROR)

    a1 = _values(ed, "ed", 2).reshape(2, 1)

    C1 = np.array([
        [   1,   0],
        [-1/L, 1/L]
    ])

    C1a = C1 @ a1

    # Points along the element
    X = np.linspace(0, L, ne).reshape(ne, 1)
    zero = np.zeros((ne, 1))
    one = np.ones((ne, 1))

    # Axial displacement u and its derivative
    u = np.hstack((one, X)) @ C1a
    du = np.hstack((zero, one)) @ C1a

    if DEA != 0:
        u = u - (X**2 - L*X)*qX/(2*DEA)
        du = du - (2*X - L)*qX/(2*DEA)

    # Section forces
    N = DEA*du
    es = N
    edi = u
    eci = X

    if nep is None:
        return es
    return es, edi, eci


def bar1we(ex, ep, eq=None):
    """
    Compute the element stiffness matrix for a 1D bar on axial springs.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/bar1we.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2].
    ep : array_like
        Element properties [E, A, kX], where E is Young's modulus, A is the
        cross-sectional area and kX is the stiffness of the axial springs per unit
        length.
    eq : float or array_like, optional
        Distributed load qX along the bar, force per unit length.

    Returns
    -------
    Ke : ndarray
        Element stiffness matrix, shape (2, 2).
    fe : ndarray, optional
        Element load vector, shape (2, 1), if eq is given.

    Raises
    ------
    ValueError
        If eq has more than one value.

    See Also
    --------
    bar1ws : Normal force in the bar.

    Examples
    --------
    A bar with EA = 4 and length 2 on springs with stiffness 3 per unit length:

    >>> import calfem.core as cfc
    >>> print(cfc.bar1we([0, 2], [4, 1, 3]))
    [[ 4. -1.]
     [-1.  4.]]

    History
    -------
    LAST MODIFIED: O Dahlblom   2015-12-17
                   O Dahlblom   2022-10-19 (Python version)
    """
    E, A, kX = _values(ep, "ep", "E, A, kX")
    DEA = E*A

    qX = 0.0 if eq is None else _one_value(eq, "eq")

    # Length
    x1, x2 = _values(ex, "ex", "x1, x2")
    dx = x2 - x1
    L = abs(dx)
    if L == 0:
        raise ValueError(_LENGTH_ERROR)

    K0 = DEA/L*np.array([
        [1, -1],
        [-1, 1]
    ])

    Ks = kX*L/6*np.array([
        [2,  1],
        [1,  2]
    ])

    Ke = K0 + Ks

    fe = qX*L*np.array([1/2, 1/2]).reshape(2, 1)

    if eq is None:
        return Ke
    return Ke, fe


def bar1ws(ex, ep, ed, eq=None, nep=None):
    """
    Compute the normal force in a 1D bar on axial springs.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/bar1ws.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2].
    ep : array_like
        Element properties [E, A, kX], where E is Young's modulus, A is the
        cross-sectional area and kX is the stiffness of the axial springs per unit
        length.
    ed : array_like
        Element displacements [u1, u2].
    eq : float or array_like, optional
        Distributed load qX along the bar, force per unit length.
    nep : int, optional
        Number of evaluation points along the bar. Only the ends if left out.

    Returns
    -------
    es : ndarray
        Normal force N in the evaluation points, shape (nep, 1). Positive in
        tension.
    edi : ndarray, optional
        Displacement u along the bar in the evaluation points, shape (nep, 1), if
        nep is given.
    eci : ndarray, optional
        Evaluation points on the local x-axis, shape (nep, 1), if nep is given.

    Raises
    ------
    ValueError
        If eq has more than one value.

    See Also
    --------
    bar1we : Stiffness matrix of the bar.

    Examples
    --------
    A bar that moves 1 without getting longer. The force 3*2 from the springs is
    shared by the two ends:

    >>> import calfem.core as cfc
    >>> print(cfc.bar1ws([0, 2], [4, 1, 3], [1, 1]))
    [[-3.]
     [ 3.]]

    History
    -------
    LAST MODIFIED: O Dahlblom  2021-02-25
                   O Dahlblom  2022-11-14 (Python version)
    """
    E, A, kX = _values(ep, "ep", "E, A, kX")
    DEA = E*A

    qX = 0.0 if eq is None else _one_value(eq, "eq")

    ne = 2 if nep is None else nep

    # Length
    x1, x2 = _values(ex, "ex", "x1, x2")
    dx = x2 - x1
    L = abs(dx)
    if L == 0:
        raise ValueError(_LENGTH_ERROR)

    a1 = _values(ed, "ed", 2).reshape(2, 1)

    C1 = np.array([
        [   1,   0],
        [-1/L, 1/L]
    ])

    C1a = C1 @ a1

    # Points along the element
    X = np.linspace(0, L, ne).reshape(ne, 1)
    zero = np.zeros((ne, 1))
    one = np.ones((ne, 1))

    # Axial displacement u and its derivative
    u = np.hstack((one, X)) @ C1a
    du = np.hstack((zero, one)) @ C1a

    if DEA != 0:
        u = u + kX/DEA*np.hstack(((X**2 - L*X)/2, (X**3 - L**2*X)/6)) @ C1a - (X**2 - L*X)*qX/(2*DEA)
        du = du + kX/DEA*np.hstack(((2*X - L)/2, (3*X**2 - L**2)/6)) @ C1a - (2*X - L)*qX/(2*DEA)

    # Section forces
    N = DEA*du
    es = N
    edi = u
    eci = X

    if nep is None:
        return es
    return es, edi, eci


def bar2e(ex, ey, ep, eq=None):
    """
    Compute the element stiffness matrix for a 2D bar.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/bar2e.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2].
    ey : array_like
        Element node y-coordinates [y1, y2].
    ep : array_like
        Element properties [E, A], where E is Young's modulus and A is the
        cross-sectional area.
    eq : float or array_like, optional
        Distributed load qX along the bar, force per unit length.

    Returns
    -------
    Ke : ndarray
        Element stiffness matrix, shape (4, 4).
    fe : ndarray, optional
        Element load vector, shape (4, 1), if eq is given.

    Raises
    ------
    ValueError
        If eq has more than one value.

    See Also
    --------
    bar2s : Normal force in the bar.

    Examples
    --------
    A bar with EA = 125 and length 5, in the direction (0.6, 0.8):

    >>> import calfem.core as cfc
    >>> print(cfc.bar2e([0, 3], [0, 4], [125, 1]))
    [[  9.  12.  -9. -12.]
     [ 12.  16. -12. -16.]
     [ -9. -12.   9.  12.]
     [-12. -16.  12.  16.]]

    History
    -------
    LAST MODIFIED: O Dahlblom   2015-10-20
                   O Dahlblom   2022-11-16 (Python version)
    """
    E, A = _values(ep, "ep", "E, A")
    DEA = E*A

    qX = 0.0 if eq is None else _one_value(eq, "eq")

    # Length and direction of the element
    x1, x2 = _values(ex, "ex", "x1, x2")
    y1, y2 = _values(ey, "ey", "y1, y2")
    dx = x2 - x1
    dy = y2 - y1
    L = np.sqrt(dx**2 + dy**2)
    if L == 0:
        raise ValueError(_LENGTH_ERROR)

    Kle = DEA/L*np.array([
        [1, -1],
        [-1, 1]
    ])

    fle = qX*L*np.array([1/2, 1/2]).reshape(2, 1)

    # Transformation from global to local directions
    nxX = dx/L
    nyX = dy/L
    G = np.array([
        [nxX, nyX,   0,   0],
        [  0,   0, nxX, nyX]
    ])

    Ke = G.T @ Kle @ G
    fe = G.T @ fle

    if eq is None:
        return Ke
    return Ke, fe


def bar2s(ex, ey, ep, ed, eq=None, nep=None):
    """
    Compute the normal force in a 2D bar.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/bar2s.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2].
    ey : array_like
        Element node y-coordinates [y1, y2].
    ep : array_like
        Element properties [E, A], where E is Young's modulus and A is the
        cross-sectional area.
    ed : array_like
        Element displacements [u1, ..., u4].
    eq : float or array_like, optional
        Distributed load qX along the bar, force per unit length.
    nep : int, optional
        Number of evaluation points along the bar. Only the ends if left out.

    Returns
    -------
    es : ndarray
        Normal force N in the evaluation points, shape (nep, 1). Positive in
        tension.
    edi : ndarray, optional
        Displacement u along the bar in the evaluation points, shape (nep, 1), if
        nep is given.
    eci : ndarray, optional
        Evaluation points on the local x-axis, shape (nep, 1), if nep is given.

    Raises
    ------
    ValueError
        If eq has more than one value.

    See Also
    --------
    bar2e : Stiffness matrix of the bar.

    Examples
    --------
    A bar with EA = 125 and length 5. The second node moves 1 along the bar, so
    N = 125/5*1:

    >>> import calfem.core as cfc
    >>> print(cfc.bar2s([0, 3], [0, 4], [125, 1], [0, 0, 0.6, 0.8]))
    [[25.]
     [25.]]

    History
    -------
    LAST MODIFIED: O Dahlblom  2015-12-04
                   O Dahlblom  2022-11-16 (Python version)
    """
    E, A = _values(ep, "ep", "E, A")
    DEA = E*A

    qX = 0.0 if eq is None else _one_value(eq, "eq")

    ne = 2 if nep is None else nep

    # Length and direction of the element
    x1, x2 = _values(ex, "ex", "x1, x2")
    y1, y2 = _values(ey, "ey", "y1, y2")
    dx = x2 - x1
    dy = y2 - y1
    L = np.sqrt(dx**2 + dy**2)
    if L == 0:
        raise ValueError(_LENGTH_ERROR)

    # Transformation from global to local directions
    nxX = dx/L
    nyX = dy/L

    G = np.array([
        [nxX, nyX,   0,   0],
        [  0,   0, nxX, nyX]
    ])

    a1 = G @ _values(ed, "ed", 4).reshape(4, 1)

    C1 = np.array([
        [   1,   0],
        [-1/L, 1/L]
    ])

    C1a = C1 @ a1

    # Points along the element
    X = np.linspace(0, L, ne).reshape(ne, 1)
    zero = np.zeros((ne, 1))
    one = np.ones((ne, 1))

    # Axial displacement u and its derivative
    u = np.hstack((one, X)) @ C1a
    du = np.hstack((zero, one)) @ C1a

    if DEA != 0:
        u = u - (X**2 - L*X)*qX/(2*DEA)
        du = du - (2*X - L)*qX/(2*DEA)

    # Section forces
    N = DEA*du
    es = N
    edi = u
    eci = X

    if nep is None:
        return es
    return es, edi, eci


def bar2ge(ex, ey, ep, QX):
    """
    Compute the element stiffness matrix for a 2D bar with geometric nonlinearity.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/bar2ge.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2].
    ey : array_like
        Element node y-coordinates [y1, y2].
    ep : array_like
        Element properties [E, A], where E is Young's modulus and A is the
        cross-sectional area.
    QX : float
        Axial force in the bar. Positive in tension.

    Returns
    -------
    Ke : ndarray
        Element stiffness matrix, shape (4, 4).

    See Also
    --------
    bar2gs : Normal force and axial force in the bar.

    Examples
    --------
    A horizontal bar with EA = 4 and length 2. The axial force 6 gives the bar
    stiffness 6/2 in the y-direction:

    >>> import calfem.core as cfc
    >>> print(cfc.bar2ge([0, 2], [0, 0], [4, 1], 6))
    [[ 2.  0. -2.  0.]
     [ 0.  3.  0. -3.]
     [-2.  0.  2.  0.]
     [ 0. -3.  0.  3.]]

    History
    -------
    LAST MODIFIED: O Dahlblom   2015-12-17
                   O Dahlblom   2022-11-16 (Python version)
    """
    E, A = _values(ep, "ep", "E, A")
    DEA = E*A

    QX = _one_value(QX, "QX")

    # Length and direction of the element
    x1, x2 = _values(ex, "ex", "x1, x2")
    y1, y2 = _values(ey, "ey", "y1, y2")
    dx = x2 - x1
    dy = y2 - y1
    L = np.sqrt(dx**2 + dy**2)
    if L == 0:
        raise ValueError(_LENGTH_ERROR)

    K0 = DEA/L*np.array([
        [ 1,  0, -1,  0],
        [ 0,  0,  0,  0],
        [-1,  0,  1,  0],
        [ 0,  0,  0,  0]
    ])

    Ks = QX/L*np.array([
        [ 0,  0,  0,  0],
        [ 0,  1,  0, -1],
        [ 0,  0,  0,  0],
        [ 0, -1,  0,  1]
    ])

    Kle = K0 + Ks

    # Transformation from global to local directions
    nxX = dx/L
    nyX = dy/L
    nxY = -dy/L
    nyY = dx/L

    G = np.array([
        [nxX, nyX,   0,   0],
        [nxY, nyY,   0,   0],
        [  0,   0, nxX, nyX],
        [  0,   0, nxY, nyY]
    ])

    Ke = G.T @ Kle @ G

    return Ke


def bar2gs(ex, ey, ep, ed, nep=None):
    """
    Compute the normal force and axial force in a 2D bar with geometric nonlinearity.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/bar2gs.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2].
    ey : array_like
        Element node y-coordinates [y1, y2].
    ep : array_like
        Element properties [E, A], where E is Young's modulus and A is the
        cross-sectional area.
    ed : array_like
        Element displacements [u1, ..., u4].
    nep : int, optional
        Number of evaluation points along the bar. Only the ends if left out.

    Returns
    -------
    es : ndarray
        Normal force N in the evaluation points, shape (nep, 1). Positive in
        tension.
    QX : ndarray
        Axial force to use in bar2ge in the next iteration, shape (1,).
    edi : ndarray, optional
        Displacement u along the bar in the evaluation points, shape (nep, 1), if
        nep is given.
    eci : ndarray, optional
        Evaluation points on the local x-axis, shape (nep, 1), if nep is given.

    See Also
    --------
    bar2ge : Stiffness matrix of the bar.

    Examples
    --------
    A bar with EA = 4 and length 2 that is 1 longer than before:

    >>> import calfem.core as cfc
    >>> es, QX = cfc.bar2gs([0, 2], [0, 0], [4, 1], [0, 0, 1, 0])
    >>> print(es)
    [[2.]
     [2.]]
    >>> print(QX)
    [2.]

    History
    -------
    LAST MODIFIED: O Dahlblom  2015-10-20
                   O Dahlblom  2022-11-16 (Python version)
    """
    E, A = _values(ep, "ep", "E, A")
    DEA = E*A

    ne = 2 if nep is None else nep

    # Length and direction of the element
    x1, x2 = _values(ex, "ex", "x1, x2")
    y1, y2 = _values(ey, "ey", "y1, y2")
    dx = x2 - x1
    dy = y2 - y1
    L = np.sqrt(dx**2 + dy**2)
    if L == 0:
        raise ValueError(_LENGTH_ERROR)

    # Transformation from global to local directions
    nxX = dx/L
    nyX = dy/L
    nxY = -dy/L
    nyY = dx/L

    G = np.array([
        [nxX, nyX,   0,   0],
        [nxY, nyY,   0,   0],
        [  0,   0, nxX, nyX],
        [  0,   0, nxY, nyY]
    ])

    edl = G @ _values(ed, "ed", 4).reshape(4, 1)
    a1 = edl[[0, 2]]

    C1 = np.array([
        [   1,   0],
        [-1/L, 1/L]
    ])
    C1a = C1 @ a1

    # Points along the element
    X = np.linspace(0, L, ne).reshape(ne, 1)
    zero = np.zeros((ne, 1))
    one = np.ones((ne, 1))

    # Axial displacement u and its derivative
    u = np.hstack((one, X)) @ C1a
    du = np.hstack((zero, one)) @ C1a

    # Section forces
    N = DEA*du
    QX = N[0]
    es = N
    edi = u
    eci = X

    if nep is None:
        return es, QX
    return es, QX, edi, eci


def bar3e(ex, ey, ez, ep, eq=None):
    """
    Compute the element stiffness matrix for a 3D bar.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/bar3e.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2].
    ey : array_like
        Element node y-coordinates [y1, y2].
    ez : array_like
        Element node z-coordinates [z1, z2].
    ep : array_like
        Element properties [E, A], where E is Young's modulus and A is the
        cross-sectional area.
    eq : float or array_like, optional
        Distributed load qX along the bar, force per unit length.

    Returns
    -------
    Ke : ndarray
        Element stiffness matrix, shape (6, 6).
    fe : ndarray, optional
        Element load vector, shape (6, 1), if eq is given.

    Raises
    ------
    ValueError
        If eq has more than one value.

    See Also
    --------
    bar3s : Normal force in the bar.

    Examples
    --------
    A bar with EA = 27 and length 3, in the direction (1, 2, 2)/3. The part for the
    first node:

    >>> import calfem.core as cfc
    >>> Ke = cfc.bar3e([0, 1], [0, 2], [0, 2], [27, 1])
    >>> print(Ke[0:3, 0:3])
    [[1. 2. 2.]
     [2. 4. 4.]
     [2. 4. 4.]]

    History
    -------
    LAST MODIFIED: O Dahlblom   2015-10-19
                   O Dahlblom   2022-11-18 (Python version)
    """
    E, A = _values(ep, "ep", "E, A")
    DEA = E*A

    qX = 0.0 if eq is None else _one_value(eq, "eq")

    # Length and direction of the element
    x1, x2 = _values(ex, "ex", "x1, x2")
    y1, y2 = _values(ey, "ey", "y1, y2")
    z1, z2 = _values(ez, "ez", "z1, z2")
    dx = x2 - x1
    dy = y2 - y1
    dz = z2 - z1
    L = np.sqrt(dx**2 + dy**2 + dz**2)
    if L == 0:
        raise ValueError(_LENGTH_ERROR)

    Kle = DEA/L*np.array([
        [1, -1],
        [-1, 1]
    ])

    fle = qX*L*np.array([1/2, 1/2]).reshape(2, 1)

    # Transformation from global to local directions
    nxX = dx/L
    nyX = dy/L
    nzX = dz/L
    G = np.array([
        [nxX, nyX, nzX,  0,   0,   0],
        [  0,   0,   0, nxX, nyX, nzX]
    ])

    Ke = G.T @ Kle @ G
    fe = G.T @ fle

    if eq is None:
        return Ke
    return Ke, fe


def bar3s(ex, ey, ez, ep, ed, eq=None, nep=None):
    """
    Compute the normal force in a 3D bar.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/bar3s.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2].
    ey : array_like
        Element node y-coordinates [y1, y2].
    ez : array_like
        Element node z-coordinates [z1, z2].
    ep : array_like
        Element properties [E, A], where E is Young's modulus and A is the
        cross-sectional area.
    ed : array_like
        Element displacements [u1, ..., u6].
    eq : float or array_like, optional
        Distributed load qX along the bar, force per unit length.
    nep : int, optional
        Number of evaluation points along the bar. Only the ends if left out.

    Returns
    -------
    es : ndarray
        Normal force N in the evaluation points, shape (nep, 1). Positive in
        tension.
    edi : ndarray, optional
        Displacement u along the bar in the evaluation points, shape (nep, 1), if
        nep is given.
    eci : ndarray, optional
        Evaluation points on the local x-axis, shape (nep, 1), if nep is given.

    Raises
    ------
    ValueError
        If eq has more than one value.

    See Also
    --------
    bar3e : Stiffness matrix of the bar.

    Examples
    --------
    A bar with EA = 27 and length 3. The second node moves 3 along the bar, so
    N = 27/3*3:

    >>> import calfem.core as cfc
    >>> print(cfc.bar3s([0, 1], [0, 2], [0, 2], [27, 1], [0, 0, 0, 1, 2, 2]))
    [[27.]
     [27.]]

    History
    -------
    LAST MODIFIED: O Dahlblom  2021-09-01
                   O Dahlblom  2022-11-18 (Python version)
    """
    E, A = _values(ep, "ep", "E, A")
    DEA = E*A

    qX = 0.0 if eq is None else _one_value(eq, "eq")

    ne = 2 if nep is None else nep

    # Length and direction of the element
    x1, x2 = _values(ex, "ex", "x1, x2")
    y1, y2 = _values(ey, "ey", "y1, y2")
    z1, z2 = _values(ez, "ez", "z1, z2")
    dx = x2 - x1
    dy = y2 - y1
    dz = z2 - z1
    L = np.sqrt(dx**2 + dy**2 + dz**2)
    if L == 0:
        raise ValueError(_LENGTH_ERROR)

    # Transformation from global to local directions
    nxX = dx/L
    nyX = dy/L
    nzX = dz/L

    G = np.array([
        [nxX, nyX, nzX,   0,   0,   0],
        [  0,   0,   0, nxX, nyX, nzX]
    ])

    a1 = G @ _values(ed, "ed", 6).reshape(6, 1)

    C1 = np.array([
        [   1,   0],
        [-1/L, 1/L]
    ])

    C1a = C1 @ a1

    # Points along the element
    X = np.linspace(0, L, ne).reshape(ne, 1)
    zero = np.zeros((ne, 1))
    one = np.ones((ne, 1))

    # Axial displacement u and its derivative
    u = np.hstack((one, X)) @ C1a
    du = np.hstack((zero, one)) @ C1a

    if DEA != 0:
        u = u - (X**2 - L*X)*qX/(2*DEA)
        du = du - (2*X - L)*qX/(2*DEA)

    # Section forces
    N = DEA*du
    es = N
    edi = u
    eci = X

    if nep is None:
        return es
    return es, edi, eci


def beam1e(ex, ep, eq=None):
    """
    Compute the element stiffness matrix for a 1D beam.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/beam1e.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2].
    ep : array_like
        Element properties [E, I], where E is Young's modulus and I is the moment of inertia.
    eq : float or array_like, optional
        Distributed load qY across the beam, force per unit length.

    Returns
    -------
    Ke : ndarray
        Element stiffness matrix, shape (4, 4).
    fe : ndarray, optional
        Element load vector, shape (4, 1), if eq is given.

    Raises
    ------
    ValueError
        If eq has more than one value.

    See Also
    --------
    beam1s : Section forces in the beam.

    Examples
    --------
    A beam with EI = 8 and length 2, so EI/L**3 = 1. The load 3 per unit length acts
    downwards:

    >>> import calfem.core as cfc
    >>> Ke, fe = cfc.beam1e([0, 2], [8, 1], -3)
    >>> print(Ke)
    [[ 12.  12. -12.  12.]
     [ 12.  16. -12.   8.]
     [-12. -12.  12. -12.]
     [ 12.   8. -12.  16.]]
    >>> print(fe.T)
    [[-3. -1. -3.  1.]]

    History
    -------
    LAST MODIFIED: O Dahlblom   2019-01-09
                   O Dahlblom   2022-10-25 (Python version)
    """
    E, I = _values(ep, "ep", "E, I")
    DEI = E*I

    qY = 0.0 if eq is None else _one_value(eq, "eq")

    # Length
    x1, x2 = _values(ex, "ex", "x1, x2")
    dx = x2 - x1
    L = abs(dx)
    if L == 0:
        raise ValueError(_LENGTH_ERROR)

    Ke = DEI/L**3*np.array([
        [12, 6*L, -12, 6*L],
        [6*L,  4*L**2, -6*L,  2*L**2],
        [-12, -6*L,  12, -6*L],
        [6*L,  2*L**2,  -6*L, 4*L**2]
    ])

    fe = qY*np.array([L/2, L**2/12, L/2, -L**2/12]).reshape(4, 1)

    if eq is None:
        return Ke
    return Ke, fe


def beam1s(ex, ep, ed, eq=None, nep=None):
    """
    Compute the section forces in a 1D beam.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/beam1s.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2].
    ep : array_like
        Element properties [E, I], where E is Young's modulus and I is the moment of inertia.
    ed : array_like
        Element displacements [u1, u2, u3, u4], with v and the rotation in each node.
    eq : float or array_like, optional
        Distributed load qY across the beam, force per unit length.
    nep : int, optional
        Number of evaluation points along the beam. Only the ends if left out.

    Returns
    -------
    es : ndarray
        Section forces [V, M], one row for each evaluation point, shape (nep, 2).
    edi : ndarray, optional
        Deflection v, one row for each evaluation point, shape (nep, 1), if
        nep is given.
    eci : ndarray, optional
        Evaluation points on the local x-axis, shape (nep, 1), if nep is given.

    Raises
    ------
    ValueError
        If eq has more than one value.

    See Also
    --------
    beam1e : Stiffness matrix of the beam.

    Examples
    --------
    A clamped beam with length 2 and the load 12 per unit length downwards. First
    V and M at the ends, then M at the ends and in the middle:

    >>> import calfem.core as cfc
    >>> es = cfc.beam1s([0, 2], [8, 1], [0, 0, 0, 0], -12)
    >>> print(es)
    [[-12.  -4.]
     [ 12.  -4.]]
    >>> es, edi, eci = cfc.beam1s([0, 2], [8, 1], [0, 0, 0, 0], -12, nep=3)
    >>> print(es[:, 1])
    [-4.  2. -4.]

    History
    -------
    LAST MODIFIED: O Dahlblom  2021-09-01
                   O Dahlblom  2022-10-25 (Python version)
    """
    E, I = _values(ep, "ep", "E, I")
    DEI = E*I

    qY = 0.0 if eq is None else _one_value(eq, "eq")

    ne = 2 if nep is None else nep

    # Length
    x1, x2 = _values(ex, "ex", "x1, x2")
    dx = x2 - x1
    L = abs(dx)
    if L == 0:
        raise ValueError(_LENGTH_ERROR)

    a2 = _values(ed, "ed", 4).reshape(4, 1)

    C2 = np.array([
        [      1,       0,       0,       0],
        [      0,       1,       0,       0],
        [-3/L**2,    -2/L,  3/L**2,    -1/L],
        [ 2/L**3,  1/L**2, -2/L**3,  1/L**2]
    ])

    C2a = C2 @ a2

    # Points along the element
    X = np.linspace(0, L, ne).reshape(ne, 1)
    zero = np.zeros((ne, 1))
    one = np.ones((ne, 1))

    # Deflection v and its derivatives
    v = np.hstack((one, X, X**2, X**3)) @ C2a
    d2v = np.hstack((zero, zero, 2*one, 6*X)) @ C2a
    d3v = np.hstack((zero, zero, zero, 6*one)) @ C2a

    if DEI != 0:
        v = v + (X**4 - 2*L*X**3 + L**2*X**2)*qY/(24*DEI)
        d2v = d2v + (6*X**2 - 6*L*X + L**2)*qY/(12*DEI)
        d3v = d3v + (2*X - L)*qY/(2*DEI)

    # Section forces
    M = DEI*d2v
    V = -DEI*d3v
    es = np.hstack((V, M))
    edi = v
    eci = X

    if nep is None:
        return es
    return es, edi, eci


def beam1we(ex, ep, eq=None):
    """
    Compute the element stiffness matrix for a 1D beam on elastic foundation.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/beam1we.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2].
    ep : array_like
        Element properties [E, I, kY], where E is Young's modulus, I is the moment of
        inertia and kY is the stiffness of the foundation per unit length.
    eq : float or array_like, optional
        Distributed load qY across the beam, force per unit length.

    Returns
    -------
    Ke : ndarray
        Element stiffness matrix, shape (4, 4).
    fe : ndarray, optional
        Element load vector, shape (4, 1), if eq is given.

    Raises
    ------
    ValueError
        If eq has more than one value.

    See Also
    --------
    beam1ws : Section forces in the beam.

    Examples
    --------
    The beam from beam1e on a foundation with stiffness 210 per unit length:

    >>> import calfem.core as cfc
    >>> print(cfc.beam1we([0, 2], [8, 1, 210]))
    [[168.  56.  42. -14.]
     [ 56.  32.  14.  -4.]
     [ 42.  14. 168. -56.]
     [-14.  -4. -56.  32.]]

    History
    -------
    LAST MODIFIED: O Dahlblom   2016-02-17
                   O Dahlblom   2022-10-18 (Python version)
    """
    E, I, kY = _values(ep, "ep", "E, I, kY")
    DEI = E*I

    qY = 0.0 if eq is None else _one_value(eq, "eq")

    # Length
    x1, x2 = _values(ex, "ex", "x1, x2")
    dx = x2 - x1
    L = abs(dx)
    if L == 0:
        raise ValueError(_LENGTH_ERROR)

    K0 = DEI/L**3*np.array([
        [12,  6*L,    -12,  6*L],
        [6*L, 4*L**2, -6*L, 2*L**2],
        [-12, -6*L,   12,   -6*L],
        [6*L, 2*L**2, -6*L, 4*L**2]
    ])

    Ks = kY*L/420*np.array([
        [156,   22*L,    54,   -13*L],
        [22*L,  4*L**2,  13*L, -3*L**2],
        [54,    13*L,    156,  -22*L],
        [-13*L, -3*L**2, -22*L, 4*L**2]
    ])

    Ke = K0 + Ks

    fe = qY*np.array([L/2, L**2/12, L/2, -L**2/12]).reshape(4, 1)
    if eq is None:
        return Ke
    return Ke, fe


def beam1ws(ex, ep, ed, eq=None, nep=None):
    """
    Compute the section forces in a 1D beam on elastic foundation.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/beam1ws.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2].
    ep : array_like
        Element properties [E, I, kY], where E is Young's modulus, I is the moment of
        inertia and kY is the stiffness of the foundation per unit length.
    ed : array_like
        Element displacements [u1, u2, u3, u4], with v and the rotation in each node.
    eq : float or array_like, optional
        Distributed load qY across the beam, force per unit length.
    nep : int, optional
        Number of evaluation points along the beam. Only the ends if left out.

    Returns
    -------
    es : ndarray
        Section forces [V, M], one row for each evaluation point, shape (nep, 2).
    edi : ndarray, optional
        Deflection v, one row for each evaluation point, shape (nep, 1), if
        nep is given.
    eci : ndarray, optional
        Evaluation points on the local x-axis, shape (nep, 1), if nep is given.

    Raises
    ------
    ValueError
        If eq has more than one value.

    See Also
    --------
    beam1we : Stiffness matrix of the beam.

    Examples
    --------
    A beam that moves 1 without bending. The force 3*2 from the foundation is shared
    by the two ends:

    >>> import calfem.core as cfc
    >>> print(cfc.beam1ws([0, 2], [8, 1, 3], [1, 0, 1, 0]))
    [[-3. -1.]
     [ 3. -1.]]

    History
    -------
    LAST MODIFIED: O Dahlblom  2021-09-01
                   O Dahlblom  2022-10-18 (Python version)
    """
    E, I, kY = _values(ep, "ep", "E, I, kY")
    DEI = E*I

    qY = 0.0 if eq is None else _one_value(eq, "eq")

    ne = 2 if nep is None else nep

    # Length
    x1, x2 = _values(ex, "ex", "x1, x2")
    dx = x2 - x1
    L = abs(dx)
    if L == 0:
        raise ValueError(_LENGTH_ERROR)

    a2 = _values(ed, "ed", 4).reshape(4, 1)

    C2 = np.array([
        [      1,       0,       0,       0],
        [      0,       1,       0,       0],
        [-3/L**2,    -2/L,  3/L**2,    -1/L],
        [ 2/L**3,  1/L**2, -2/L**3,  1/L**2]
    ])

    C2a = C2 @ a2

    # Points along the element
    X = np.linspace(0, L, ne).reshape(ne, 1)
    zero = np.zeros((ne, 1))
    one = np.ones((ne, 1))

    # Deflection v and its derivatives
    v = np.hstack((one, X, X**2, X**3)) @ C2a
    d2v = np.hstack((zero, zero, 2*one, 6*X)) @ C2a
    d3v = np.hstack((zero, zero, zero, 6*one)) @ C2a

    if DEI != 0:
        v = (v + qY/(24*DEI)*(X**4 - 2*L*X**3 + L**2*X**2)
             - kY/DEI*np.hstack((
                 (X**4 - 2*L*X**3 + L**2*X**2)/24,
                 (X**5 - 3*L**2*X**3 + 2*L**3*X**2)/120,
                 (X**6 - 4*L**3*X**3 + 3*L**4*X**2)/360,
                 (X**7 - 5*L**4*X**3 + 4*L**5*X**2)/840)) @ C2a)
        d2v = (d2v + qY/(12*DEI)*(6*X**2 - 6*L*X + L**2)
               - kY/DEI*np.hstack((
                   (6*X**2 - 6*L*X + L**2)/12,
                   (10*X**3 - 9*L**2*X + 2*L**3)/60,
                   (5*X**4 - 4*L**3*X + L**4)/60,
                   (21*X**5 - 15*L**4*X + 4*L**5)/420)) @ C2a)
        d3v = (d3v + qY/(2*DEI)*(2*X - L)
               - kY/DEI*np.hstack((
                   (2*X - L)/2,
                   (10*X**2 - 3*L**2)/20,
                   (5*X**3 - L**3)/15,
                   (7*X**4 - L**4)/28)) @ C2a)

    # Section forces
    M = DEI*d2v
    V = -DEI*d3v
    es = np.hstack((V, M))
    edi = v
    eci = X

    if nep is None:
        return es
    return es, edi, eci


def beam2e(ex: ArrayLike, ey: ArrayLike, ep: ArrayLike, eq: Optional[ArrayLike] = None) -> Union[NDArray[np.floating], Tuple[NDArray[np.floating], NDArray[np.floating]]]:
    """
    Compute the element stiffness matrix for a 2D beam.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/beam2e.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2].
    ey : array_like
        Element node y-coordinates [y1, y2].
    ep : array_like
        Element properties [E, A, I], where E is Young's modulus, A is the cross-sectional
        area and I is the moment of inertia.
    eq : array_like, optional
        Distributed loads [qX, qY] along and across the beam, in local directions,
        force per unit length.

    Returns
    -------
    Ke : ndarray
        Element stiffness matrix, shape (6, 6).
    fe : ndarray, optional
        Element load vector, shape (6, 1), if eq is given.

    See Also
    --------
    beam2s : Section forces in the beam.

    Examples
    --------
    A horizontal beam with EA = EI = 8 and length 2, so EA/L = 4 and EI/L**3 = 1:

    >>> import calfem.core as cfc
    >>> print(cfc.beam2e([0, 2], [0, 0], [8, 1, 1]))
    [[  4.   0.   0.  -4.   0.   0.]
     [  0.  12.  12.   0. -12.  12.]
     [  0.  12.  16.   0. -12.   8.]
     [ -4.   0.   0.   4.   0.   0.]
     [  0. -12. -12.   0.  12. -12.]
     [  0.  12.   8.   0. -12.  16.]]

    History
    -------
    LAST MODIFIED: O Dahlblom   2015-08-17
                   O Dahlblom   2022-11-21 (Python version)
    """
    E, A, I = _values(ep, "ep", "E, A, I")
    DEA = E*A
    DEI = E*I

    qX, qY = (0.0, 0.0) if eq is None else _values(eq, "eq", "qX, qY")

    # Length and direction of the element
    x1, x2 = _values(ex, "ex", "x1, x2")
    y1, y2 = _values(ey, "ey", "y1, y2")
    dx = x2 - x1
    dy = y2 - y1
    L = np.sqrt(dx**2 + dy**2)
    if L == 0:
        raise ValueError(_LENGTH_ERROR)

    Kle = np.array([
        [ DEA/L,           0.,          0., -DEA/L,           0.,          0.],
        [    0.,  12*DEI/L**3,  6*DEI/L**2,     0., -12*DEI/L**3,  6*DEI/L**2],
        [    0.,   6*DEI/L**2,     4*DEI/L,     0.,  -6*DEI/L**2,     2*DEI/L],
        [-DEA/L,           0.,          0.,  DEA/L,           0.,          0.],
        [    0., -12*DEI/L**3, -6*DEI/L**2,     0.,  12*DEI/L**3, -6*DEI/L**2],
        [    0.,   6*DEI/L**2,     2*DEI/L,     0.,  -6*DEI/L**2,     4*DEI/L]
    ])

    fle = L*np.array([qX/2, qY/2, qY*L/12, qX/2, qY/2, -qY*L/12]).reshape(6, 1)

    # Transformation from global to local directions
    nxX = dx/L
    nyX = dy/L
    nxY = -dy/L
    nyY = dx/L
    G = np.array([
        [nxX, nyX,   0,   0,   0,   0],
        [nxY, nyY,   0,   0,   0,   0],
        [  0,   0,   1,   0,   0,   0],
        [  0,   0,   0, nxX, nyX,   0],
        [  0,   0,   0, nxY, nyY,   0],
        [  0,   0,   0,   0,   0,   1]
    ])

    Ke = G.T @ Kle @ G
    fe = G.T @ fle

    if eq is None:
        return Ke
    return Ke, fe


def beam2s(ex, ey, ep, ed, eq=None, nep=None):
    """
    Compute the section forces in a 2D beam.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/beam2s.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2].
    ey : array_like
        Element node y-coordinates [y1, y2].
    ep : array_like
        Element properties [E, A, I], where E is Young's modulus, A is the cross-sectional
        area and I is the moment of inertia.
    ed : array_like
        Element displacements [u1, ..., u6], with the x- and y-displacement and the
        rotation in each node.
    eq : array_like, optional
        Distributed loads [qX, qY] along and across the beam, in local directions,
        force per unit length.
    nep : int, optional
        Number of evaluation points along the beam. Only the ends if left out.

    Returns
    -------
    es : ndarray
        Section forces [N, V, M], one row for each evaluation point, shape (nep, 3).
    edi : ndarray, optional
        Local displacements [u, v], one row for each evaluation point, shape (nep, 2), if
        nep is given.
    eci : ndarray, optional
        Evaluation points on the local x-axis, shape (nep, 1), if nep is given.

    See Also
    --------
    beam2e : Stiffness matrix of the beam.

    Examples
    --------
    A clamped beam with length 2 and the load 12 per unit length downwards. First
    N, V and M at the ends, then M at the ends and in the middle:

    >>> import calfem.core as cfc
    >>> ed = [0, 0, 0, 0, 0, 0]
    >>> es = cfc.beam2s([0, 2], [0, 0], [8, 1, 1], ed, [0, -12])
    >>> print(es)
    [[  0. -12.  -4.]
     [  0.  12.  -4.]]
    >>> es, edi, eci = cfc.beam2s([0, 2], [0, 0], [8, 1, 1], ed, [0, -12], nep=3)
    >>> print(es[:, 2])
    [-4.  2. -4.]

    History
    -------
    LAST MODIFIED: O Dahlblom   2015-08-17
                   O Dahlblom   2022-11-21 (Python version)
    """
    E, A, I = _values(ep, "ep", "E, A, I")
    DEA = E*A
    DEI = E*I

    qX, qY = (0.0, 0.0) if eq is None else _values(eq, "eq", "qX, qY")

    ne = 2 if nep is None else nep

    # Length and direction of the element
    x1, x2 = _values(ex, "ex", "x1, x2")
    y1, y2 = _values(ey, "ey", "y1, y2")
    dx = x2 - x1
    dy = y2 - y1
    L = np.sqrt(dx**2 + dy**2)
    if L == 0:
        raise ValueError(_LENGTH_ERROR)

    # Transformation from global to local directions
    nxX = dx/L
    nyX = dy/L
    nxY = -dy/L
    nyY = dx/L
    G = np.array([
        [nxX, nyX,   0,   0,   0,   0],
        [nxY, nyY,   0,   0,   0,   0],
        [  0,   0,   1,   0,   0,   0],
        [  0,   0,   0, nxX, nyX,   0],
        [  0,   0,   0, nxY, nyY,   0],
        [  0,   0,   0,   0,   0,   1]
    ])

    edl = G @ _values(ed, "ed", 6).reshape(6, 1)

    a1 = edl[[0, 3]]
    C1 = np.array([
        [   1,   0],
        [-1/L, 1/L]
    ])
    C1a = C1 @ a1

    a2 = edl[[1, 2, 4, 5]]
    C2 = np.array([
        [      1,       0,       0,       0],
        [      0,       1,       0,       0],
        [-3/L**2,    -2/L,  3/L**2,    -1/L],
        [ 2/L**3,  1/L**2, -2/L**3,  1/L**2]
    ])
    C2a = C2 @ a2

    # Points along the element
    X = np.linspace(0, L, ne).reshape(ne, 1)
    zero = np.zeros((ne, 1))
    one = np.ones((ne, 1))

    # Axial displacement u and its derivative
    u = np.hstack((one, X)) @ C1a
    du = np.hstack((zero, one)) @ C1a
    if DEA != 0:
        u = u - (X**2 - L*X)*qX/(2*DEA)
        du = du - (2*X - L)*qX/(2*DEA)

    # Deflection v and its derivatives
    v = np.hstack((one, X, X**2, X**3)) @ C2a
    d2v = np.hstack((zero, zero, 2*one, 6*X)) @ C2a
    d3v = np.hstack((zero, zero, zero, 6*one)) @ C2a
    if DEI != 0:
        v = v + (X**4 - 2*L*X**3 + L**2*X**2)*qY/(24*DEI)
        d2v = d2v + (6*X**2 - 6*L*X + L**2)*qY/(12*DEI)
        d3v = d3v + (2*X - L)*qY/(2*DEI)

    # Section forces
    N = DEA*du
    M = DEI*d2v
    V = -DEI*d3v
    es = np.hstack((N, V, M))
    edi = np.hstack((u, v))
    eci = X

    if nep is None:
        return es
    return es, edi, eci


def beam2we(ex, ey, ep, eq=None):
    """
    Compute the element stiffness matrix for a 2D beam on elastic foundation.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/beam2we.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2].
    ey : array_like
        Element node y-coordinates [y1, y2].
    ep : array_like
        Element properties [E, A, I, kX, kY], where E is Young's modulus, A is the
        cross-sectional area, I is the moment of inertia, and kX and kY are the
        stiffness of the foundation per unit length along and across the beam.
    eq : array_like, optional
        Distributed loads [qX, qY] along and across the beam, in local directions,
        force per unit length.

    Returns
    -------
    Ke : ndarray
        Element stiffness matrix, shape (6, 6).
    fe : ndarray, optional
        Element load vector, shape (6, 1), if eq is given.

    See Also
    --------
    beam2ws : Section forces in the beam.

    Examples
    --------
    The beam from beam2e on a foundation with stiffness 6 along and 210 across the
    beam, per unit length:

    >>> import calfem.core as cfc
    >>> print(cfc.beam2we([0, 2], [0, 0], [8, 1, 1, 6, 210]))
    [[  8.   0.   0.  -2.   0.   0.]
     [  0. 168.  56.   0.  42. -14.]
     [  0.  56.  32.   0.  14.  -4.]
     [ -2.   0.   0.   8.   0.   0.]
     [  0.  42.  14.   0. 168. -56.]
     [  0. -14.  -4.   0. -56.  32.]]

    History
    -------
    LAST MODIFIED: O Dahlblom   2015-08-07
                   O Dahlblom   2022-11-21 (Python version)
    """
    E, A, I, kX, kY = _values(ep, "ep", "E, A, I, kX, kY")
    DEA = E*A
    DEI = E*I

    qX, qY = (0.0, 0.0) if eq is None else _values(eq, "eq", "qX, qY")

    # Length and direction of the element
    x1, x2 = _values(ex, "ex", "x1, x2")
    y1, y2 = _values(ey, "ey", "y1, y2")
    dx = x2 - x1
    dy = y2 - y1
    L = np.sqrt(dx**2 + dy**2)
    if L == 0:
        raise ValueError(_LENGTH_ERROR)

    K0 = np.array([
        [ DEA/L,           0.,          0., -DEA/L,           0.,          0.],
        [    0.,  12*DEI/L**3,  6*DEI/L**2,     0., -12*DEI/L**3,  6*DEI/L**2],
        [    0.,   6*DEI/L**2,     4*DEI/L,     0.,  -6*DEI/L**2,     2*DEI/L],
        [-DEA/L,           0.,          0.,  DEA/L,           0.,          0.],
        [    0., -12*DEI/L**3, -6*DEI/L**2,     0.,  12*DEI/L**3, -6*DEI/L**2],
        [     0.,  6*DEI/L**2.,     2*DEI/L,     0.,  -6*DEI/L**2,     4*DEI/L]
    ])

    Ks = L/420*np.array([
        [140*kX, 0,       0,          70*kX,  0,       0],
        [0,      156*kY,  22*kY*L,    0,      54*kY,  -13*kY*L],
        [0,      22*kY*L, 4*kY*L**2,  0,      13*kY*L, -3*kY*L**2],
        [70*kX,  0,       0,          140*kX, 0,       0],
        [0,      54*kY,   13*kY*L,    0,      156*kY, -22*kY*L],
        [0,     -13*kY*L, -3*kY*L**2, 0,     -22*kY*L, 4*kY*L**2]
    ])

    Kle = K0 + Ks

    fle = L*np.array([qX/2, qY/2, qY*L/12, qX/2, qY/2, -qY*L/12]).reshape(6, 1)

    # Transformation from global to local directions
    nxX = dx/L
    nyX = dy/L
    nxY = -dy/L
    nyY = dx/L
    G = np.array([
        [nxX, nyX,   0,   0,   0,   0],
        [nxY, nyY,   0,   0,   0,   0],
        [  0,   0,   1,   0,   0,   0],
        [  0,   0,   0, nxX, nyX,   0],
        [  0,   0,   0, nxY, nyY,   0],
        [  0,   0,   0,   0,   0,   1]
    ])

    Ke = G.T @ Kle @ G
    fe = G.T @ fle

    if eq is None:
        return Ke
    return Ke, fe


def beam2ws(ex, ey, ep, ed, eq=None, nep=None):
    """
    Compute the section forces in a 2D beam on elastic foundation.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/beam2ws.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2].
    ey : array_like
        Element node y-coordinates [y1, y2].
    ep : array_like
        Element properties [E, A, I, kX, kY], where E is Young's modulus, A is the
        cross-sectional area, I is the moment of inertia, and kX and kY are the
        stiffness of the foundation per unit length along and across the beam.
    ed : array_like
        Element displacements [u1, ..., u6], with the x- and y-displacement and the
        rotation in each node.
    eq : array_like, optional
        Distributed loads [qX, qY] along and across the beam, in local directions,
        force per unit length.
    nep : int, optional
        Number of evaluation points along the beam. Only the ends if left out.

    Returns
    -------
    es : ndarray
        Section forces [N, V, M], one row for each evaluation point, shape (nep, 3).
    edi : ndarray, optional
        Local displacements [u, v], one row for each evaluation point, shape (nep, 2), if
        nep is given.
    eci : ndarray, optional
        Evaluation points on the local x-axis, shape (nep, 1), if nep is given.

    See Also
    --------
    beam2we : Stiffness matrix of the beam.

    Examples
    --------
    A beam that moves 1 in the y-direction without bending. The force 3*2 from the
    foundation is shared by the two ends:

    >>> import calfem.core as cfc
    >>> ed = [0, 1, 0, 0, 1, 0]
    >>> print(cfc.beam2ws([0, 2], [0, 0], [8, 1, 1, 0, 3], ed))
    [[ 0. -3. -1.]
     [ 0.  3. -1.]]

    History
    -------
    LAST MODIFIED: O Dahlblom   2022-09-30
                   O Dahlblom   2022-11-21 (Python version)
    """
    E, A, I, kX, kY = _values(ep, "ep", "E, A, I, kX, kY")
    DEA = E*A
    DEI = E*I

    qX, qY = (0.0, 0.0) if eq is None else _values(eq, "eq", "qX, qY")

    # Length and direction of the element
    x1, x2 = _values(ex, "ex", "x1, x2")
    y1, y2 = _values(ey, "ey", "y1, y2")
    dx = x2 - x1
    dy = y2 - y1
    L = np.sqrt(dx**2 + dy**2)
    if L == 0:
        raise ValueError(_LENGTH_ERROR)

    ne = 2 if nep is None else nep

    # Transformation from global to local directions
    nxX = dx/L
    nyX = dy/L
    nxY = -dy/L
    nyY = dx/L
    G = np.array([
        [nxX, nyX,   0,   0,   0,   0],
        [nxY, nyY,   0,   0,   0,   0],
        [  0,   0,   1,   0,   0,   0],
        [  0,   0,   0, nxX, nyX,   0],
        [  0,   0,   0, nxY, nyY,   0],
        [  0,   0,   0,   0,   0,   1]
    ])

    edl = G @ _values(ed, "ed", 6).reshape(6, 1)

    a1 = edl[[0, 3]]
    C1 = np.array([
        [   1,   0],
        [-1/L, 1/L]
    ])
    C1a = C1 @ a1

    a2 = edl[[1, 2, 4, 5]]
    C2 = np.array([
        [      1,       0,       0,       0],
        [      0,       1,       0,       0],
        [-3/L**2,    -2/L,  3/L**2,    -1/L],
        [ 2/L**3,  1/L**2, -2/L**3,  1/L**2]
    ])
    C2a = C2 @ a2

    # Points along the element
    X = np.linspace(0, L, ne).reshape(ne, 1)
    zero = np.zeros((ne, 1))
    one = np.ones((ne, 1))

    # Axial displacement u and its derivative
    u = np.hstack((one, X)) @ C1a
    du = np.hstack((zero, one)) @ C1a
    if DEA != 0:
        u = u + kX/DEA*np.hstack(((X**2 - L*X)/2, (X**3 - L**2*X)/6)) @ C1a - (X**2 - L*X)*qX/(2*DEA)
        du = du + kX/DEA*np.hstack(((2*X - L)/2, (3*X**2 - L**2)/6)) @ C1a - (2*X - L)*qX/(2*DEA)

    # Deflection v and its derivatives
    v = np.hstack((one, X, X**2, X**3)) @ C2a
    d2v = np.hstack((zero, zero, 2*one, 6*X)) @ C2a
    d3v = np.hstack((zero, zero, zero, 6*one)) @ C2a
    if DEI != 0:
        v = (v + qY/(24*DEI)*(X**4 - 2*L*X**3 + L**2*X**2)
             - kY/DEI*np.hstack((
                 (X**4 - 2*L*X**3 + L**2*X**2)/24,
                 (X**5 - 3*L**2*X**3 + 2*L**3*X**2)/120,
                 (X**6 - 4*L**3*X**3 + 3*L**4*X**2)/360,
                 (X**7 - 5*L**4*X**3 + 4*L**5*X**2)/840)) @ C2a)
        d2v = (d2v + qY/(12*DEI)*(6*X**2 - 6*L*X + L**2)
               - kY/DEI*np.hstack((
                   (6*X**2 - 6*L*X + L**2)/12,
                   (10*X**3 - 9*L**2*X + 2*L**3)/60,
                   (5*X**4 - 4*L**3*X + L**4)/60,
                   (21*X**5 - 15*L**4*X + 4*L**5)/420)) @ C2a)
        d3v = (d3v + qY/(2*DEI)*(2*X - L)
               - kY/DEI*np.hstack((
                   (2*X - L)/2,
                   (10*X**2 - 3*L**2)/20,
                   (5*X**3 - L**3)/15,
                   (7*X**4 - L**4)/28)) @ C2a)

    # Section forces
    N = DEA*du
    M = DEI*d2v
    V = -DEI*d3v
    es = np.hstack((N, V, M))
    edi = np.hstack((u, v))
    eci = X

    if nep is None:
        return es
    return es, edi, eci


def beam2ge(ex, ey, ep, QX, eq=None):
    """
    Compute the element stiffness matrix for a 2D beam with geometric nonlinearity.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/beam2ge.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2].
    ey : array_like
        Element node y-coordinates [y1, y2].
    ep : array_like
        Element properties [E, A, I], where E is Young's modulus, A is the cross-sectional
        area and I is the moment of inertia.
    QX : float
        Axial force in the beam. Positive in tension.
    eq : float or array_like, optional
        Distributed load qY across the beam, force per unit length.

    Returns
    -------
    Ke : ndarray
        Element stiffness matrix, shape (6, 6).
    fe : ndarray, optional
        Element load vector, shape (6, 1), if eq is given.

    Raises
    ------
    ValueError
        If eq has more than one value.

    See Also
    --------
    beam2gs : Section forces in the beam.
    beam2gxe : The same element with the exact solution.

    Examples
    --------
    The beam from beam2e with a tensile force. The force makes the beam stiffer in
    bending:

    >>> import calfem.core as cfc
    >>> print(cfc.beam2ge([0, 2], [0, 0], [8, 1, 1], 60))
    [[  4.   0.   0.  -4.   0.   0.]
     [  0.  48.  18.   0. -48.  18.]
     [  0.  18.  32.   0. -18.   4.]
     [ -4.   0.   0.   4.   0.   0.]
     [  0. -48. -18.   0.  48. -18.]
     [  0.  18.   4.   0. -18.  32.]]

    History
    -------
    LAST MODIFIED: O Dahlblom   2015-12-17
                   O Dahlblom   2022-12-08 (Python version)
    """
    E, A, I = _values(ep, "ep", "E, A, I")
    DEA = E*A
    DEI = E*I

    qY = 0.0 if eq is None else _one_value(eq, "eq")

    QX = _one_value(QX, "QX")

    # Length and direction of the element
    x1, x2 = _values(ex, "ex", "x1, x2")
    y1, y2 = _values(ey, "ey", "y1, y2")
    dx = x2 - x1
    dy = y2 - y1
    L = np.sqrt(dx**2 + dy**2)
    if L == 0:
        raise ValueError(_LENGTH_ERROR)

    K0 = np.array([
        [ DEA/L,           0.,          0., -DEA/L,           0.,          0.],
        [    0.,  12*DEI/L**3,  6*DEI/L**2,     0., -12*DEI/L**3,  6*DEI/L**2],
        [    0.,   6*DEI/L**2,     4*DEI/L,     0.,  -6*DEI/L**2,     2*DEI/L],
        [-DEA/L,           0.,          0.,  DEA/L,           0.,          0.],
        [    0., -12*DEI/L**3, -6*DEI/L**2,     0.,  12*DEI/L**3, -6*DEI/L**2],
        [    0.,   6*DEI/L**2,     2*DEI/L,     0.,  -6*DEI/L**2,     4*DEI/L]
    ])

    Ks = QX/(30*L)*np.array([
        [   0.,   0.,     0.,   0.,   0.,     0.],
        [   0.,  36.,    3*L,   0., -36.,    3*L],
        [   0.,  3*L, 4*L**2,   0., -3*L,  -L**2],
        [   0.,   0.,     0.,   0.,   0.,     0.],
        [   0., -36.,   -3*L,   0.,  36.,   -3*L],
        [   0.,  3*L,  -L**2,   0., -3*L, 4*L**2]
    ])

    fle = qY*L*np.array([0, 1/2, L/12, 0, 1/2, -L/12]).reshape(6, 1)

    # Transformation from global to local directions
    nxX = dx/L
    nyX = dy/L
    nxY = -dy/L
    nyY = dx/L
    G = np.array([
        [nxX, nyX,   0,   0,   0,   0],
        [nxY, nyY,   0,   0,   0,   0],
        [  0,   0,   1,   0,   0,   0],
        [  0,   0,   0, nxX, nyX,   0],
        [  0,   0,   0, nxY, nyY,   0],
        [  0,   0,   0,   0,   0,   1]
    ])

    Kle = K0 + Ks
    Ke = G.T @ Kle @ G
    fe = G.T @ fle

    if eq is None:
        return Ke
    return Ke, fe


def beam2gs(ex, ey, ep, ed, QX, eq=None, nep=None):
    """
    Compute the section forces in a 2D beam with geometric nonlinearity.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/beam2gs.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2].
    ey : array_like
        Element node y-coordinates [y1, y2].
    ep : array_like
        Element properties [E, A, I], where E is Young's modulus, A is the cross-sectional
        area and I is the moment of inertia.
    ed : array_like
        Element displacements [u1, ..., u6], with the x- and y-displacement and the
        rotation in each node.
    QX : float
        Axial force in the beam. Positive in tension.
    eq : float or array_like, optional
        Distributed load qY across the beam, force per unit length.
    nep : int, optional
        Number of evaluation points along the beam. Only the ends if left out.

    Returns
    -------
    es : ndarray
        Section forces [N, V, M], one row for each evaluation point, shape (nep, 3).
    QX : float
        Axial force to use in the next iteration.
    edi : ndarray, optional
        Local displacements [u, v], one row for each evaluation point, shape (nep, 2), if
        nep is given.
    eci : ndarray, optional
        Evaluation points on the local x-axis, shape (nep, 1), if nep is given.

    Raises
    ------
    ValueError
        If eq has more than one value.

    See Also
    --------
    beam2ge : Stiffness matrix of the beam.

    Examples
    --------
    A clamped beam with EA = 8 and length 2 that is 1 longer than before, with the
    load 12 per unit length downwards:

    >>> import calfem.core as cfc
    >>> ed = [0, 0, 0, 1, 0, 0]
    >>> es, QX = cfc.beam2gs([0, 2], [0, 0], [8, 1, 1], ed, 4, -12)
    >>> print(es)
    [[  4. -12.  -4.]
     [  4.  12.  -4.]]
    >>> print(QX)
    4.0

    History
    -------
    LAST MODIFIED: O Dahlblom   2021-09-01
                   O Dahlblom   2022-12-06 (Python version)
    """
    E, A, I = _values(ep, "ep", "E, A, I")
    DEA = E*A
    DEI = E*I

    qY = 0.0 if eq is None else _one_value(eq, "eq")

    QX = _one_value(QX, "QX")

    # Length and direction of the element
    x1, x2 = _values(ex, "ex", "x1, x2")
    y1, y2 = _values(ey, "ey", "y1, y2")
    dx = x2 - x1
    dy = y2 - y1
    L = np.sqrt(dx**2 + dy**2)
    if L == 0:
        raise ValueError(_LENGTH_ERROR)

    ne = 2 if nep is None else nep

    # Transformation from global to local directions
    nxX = dx/L
    nyX = dy/L
    nxY = -dy/L
    nyY = dx/L
    G = np.array([
        [nxX, nyX,   0,   0,   0,   0],
        [nxY, nyY,   0,   0,   0,   0],
        [  0,   0,   1,   0,   0,   0],
        [  0,   0,   0, nxX, nyX,   0],
        [  0,   0,   0, nxY, nyY,   0],
        [  0,   0,   0,   0,   0,   1]
    ])

    edl = G @ _values(ed, "ed", 6).reshape(6, 1)

    a1 = edl[[0, 3]]
    C1 = np.array([
        [   1,   0],
        [-1/L, 1/L]
    ])
    C1a = C1 @ a1

    a2 = edl[[1, 2, 4, 5]]
    C2 = np.array([
        [      1,       0,       0,       0],
        [      0,       1,       0,       0],
        [-3/L**2,    -2/L,  3/L**2,    -1/L],
        [ 2/L**3,  1/L**2, -2/L**3,  1/L**2]
    ])
    C2a = C2 @ a2

    # Points along the element
    X = np.linspace(0, L, ne).reshape(ne, 1)
    zero = np.zeros((ne, 1))
    one = np.ones((ne, 1))

    # Axial displacement u and its derivative
    u = np.hstack((one, X)) @ C1a
    du = np.hstack((zero, one)) @ C1a

    # Deflection v and its derivatives
    v = np.hstack((one, X, X**2, X**3)) @ C2a
    dv = np.hstack((zero, one, 2*X, 3*X**2)) @ C2a
    d2v = np.hstack((zero, zero, 2*one, 6*X)) @ C2a
    d3v = np.hstack((zero, zero, zero, 6*one)) @ C2a
    if DEI != 0:
        v = (v + qY/(24*DEI)*(X**4 - 2*L*X**3 + L**2*X**2)
             + QX/DEI*np.hstack((
                 zero, zero,
                 (X**4 - 2*L*X**3 + L**2*X**2)/12,
                 (X**5 - 3*L**2*X**3 + 2*L**3*X**2)/20)) @ C2a)
        dv = (dv + qY/(12*DEI)*(2*X**3 - 3*L*X**2 + L**2*X)
              + QX/DEI*np.hstack((
                  zero, zero,
                  (2*X**3 - 3*L*X**2 + L**2*X)/6,
                  (5*X**4 - 9*L**2*X**2 + 4*L**3*X)/20)) @ C2a)
        d2v = (d2v + qY/(12*DEI)*(6*X**2 - 6*L*X + L**2)
               + QX/DEI*np.hstack((
                   zero, zero,
                   (6*X**2 - 6*L*X + L**2)/6,
                   (10*X**3 - 9*L**2*X + 2*L**3)/10)) @ C2a)
        d3v = (d3v + qY/(2*DEI)*(2*X - L)
               + QX/DEI*np.hstack((
                   zero, zero,
                   2*X - L,
                   (30*X**2 - 9*L**2)/10)) @ C2a)

    # Section forces
    QX = DEA*du.item(0)
    M = DEI*d2v
    V = -DEI*d3v
    N = QX + dv*V
    es = np.hstack((N, V, M))
    edi = np.hstack((u, v))
    eci = X

    if nep is None:
        return es, QX
    return es, QX, edi, eci


def beam2gxe(ex, ey, ep, QX, eq=None):
    """
    Compute the element stiffness matrix for a 2D beam with geometric nonlinearity,
    using the exact solution of the differential equation.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/beam2gxe.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2].
    ey : array_like
        Element node y-coordinates [y1, y2].
    ep : array_like
        Element properties [E, A, I], where E is Young's modulus, A is the cross-sectional
        area and I is the moment of inertia.
    QX : float
        Axial force in the beam. Positive in tension.
    eq : float or array_like, optional
        Distributed load qY across the beam, force per unit length.

    Returns
    -------
    Ke : ndarray
        Element stiffness matrix, shape (6, 6).
    fe : ndarray, optional
        Element load vector, shape (6, 1), if eq is given.

    Raises
    ------
    ValueError
        If eq has more than one value.

    See Also
    --------
    beam2gxs : Section forces in the beam.
    beam2ge : The same element with an approximate solution.

    Examples
    --------
    The rotational stiffness is 4*EI/L = 16 without axial force, and lower in
    compression:

    >>> import calfem.core as cfc
    >>> Ke = cfc.beam2gxe([0, 2], [0, 0], [8, 1, 1], 0)
    >>> print(Ke[2, 2])
    16.0
    >>> Ke = cfc.beam2gxe([0, 2], [0, 0], [8, 1, 1], -10)
    >>> print(Ke[2, 2].round(2))
    13.14

    History
    -------
    LAST MODIFIED: O Dahlblom   2021-06-21
                   O Dahlblom   2022-12-06 (Python version)
    """
    E, A, I = _values(ep, "ep", "E, A, I")
    DEA = E*A
    DEI = E*I

    qY = 0.0 if eq is None else _one_value(eq, "eq")

    QX = _one_value(QX, "QX")

    # Length and direction of the element
    x1, x2 = _values(ex, "ex", "x1, x2")
    y1, y2 = _values(ey, "ey", "y1, y2")
    dx = x2 - x1
    dy = y2 - y1
    L = np.sqrt(dx**2 + dy**2)
    if L == 0:
        raise ValueError(_LENGTH_ERROR)

    eps = 1e-12

    if QX < -eps*DEI/L**2:
        kL = np.sqrt(-QX/DEI)*L
        f1 = (kL/2)/np.tan(kL/2)
        f2 = kL**2/(12*(1-f1))
        f3 = f1/4+3*f2/4
        f4 = -f1/2+3*f2/2
        f5 = f1*f2
        h = 6*(2/kL**2-(1+np.cos(kL))/(kL*np.sin(kL)))
    elif QX > eps*DEI/L**2:
        kL = np.sqrt(QX/DEI)*L
        f1 = (kL/2)/np.tanh(kL/2)
        f2 = -(1/12.)*kL**2/(1-f1)
        f3 = f1/4+3*f2/4
        f4 = -f1/2+3*f2/2
        f5 = f1*f2
        h = -6*(2/kL**2-(1+np.cosh(kL))/(kL*np.sinh(kL)))
    else:
        f1 = f2 = f3 = f4 = f5 = h = 1

    Kle = np.array([
        [ DEA/L,              0.,             0., -DEA/L,              0.,             0.],
        [    0.,  12*DEI*f5/L**3,  6*DEI*f2/L**2,     0., -12*DEI*f5/L**3,  6*DEI*f2/L**2],
        [    0.,   6*DEI*f2/L**2,     4*DEI*f3/L,     0.,  -6*DEI*f2/L**2,     2*DEI*f4/L],
        [-DEA/L,              0.,             0.,  DEA/L,              0.,             0.],
        [    0., -12*DEI*f5/L**3, -6*DEI*f2/L**2,     0.,  12*DEI*f5/L**3, -6*DEI*f2/L**2],
        [    0.,   6*DEI*f2/L**2,     2*DEI*f4/L,     0.,  -6*DEI*f2/L**2,     4*DEI*f3/L]
    ])

    fle = qY*L*np.array([0., 1/2., L*h/12, 0., 1/2., -L*h/12]).reshape(6, 1)

    # Transformation from global to local directions
    nxX = dx/L
    nyX = dy/L
    nxY = -dy/L
    nyY = dx/L
    G = np.array([
        [nxX, nyX,   0,   0,   0,   0],
        [nxY, nyY,   0,   0,   0,   0],
        [  0,   0,   1,   0,   0,   0],
        [  0,   0,   0, nxX, nyX,   0],
        [  0,   0,   0, nxY, nyY,   0],
        [  0,   0,   0,   0,   0,   1]
    ])

    Ke = G.T @ Kle @ G
    fe = G.T @ fle

    if eq is None:
        return Ke
    return Ke, fe


def beam2gxs(ex, ey, ep, ed, QX, eq=None, nep=None):
    """
    Compute the section forces in a 2D beam with geometric nonlinearity, using the
    exact solution of the differential equation.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/beam2gxs.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2].
    ey : array_like
        Element node y-coordinates [y1, y2].
    ep : array_like
        Element properties [E, A, I], where E is Young's modulus, A is the cross-sectional
        area and I is the moment of inertia.
    ed : array_like
        Element displacements [u1, ..., u6], with the x- and y-displacement and the
        rotation in each node.
    QX : float
        Axial force in the beam. Positive in tension.
    eq : float or array_like, optional
        Distributed load qY across the beam, force per unit length.
    nep : int, optional
        Number of evaluation points along the beam. Only the ends if left out.

    Returns
    -------
    es : ndarray
        Section forces [N, V, M], one row for each evaluation point, shape (nep, 3).
    QX : float
        Axial force to use in the next iteration.
    edi : ndarray, optional
        Local displacements [u, v], one row for each evaluation point, shape (nep, 2), if
        nep is given.
    eci : ndarray, optional
        Evaluation points on the local x-axis, shape (nep, 1), if nep is given.

    Raises
    ------
    ValueError
        If eq has more than one value.

    See Also
    --------
    beam2gxe : Stiffness matrix of the beam.

    Examples
    --------
    A clamped beam with EA = 8 and length 2 that is 1 longer than before, with the
    load 12 per unit length downwards:

    >>> import calfem.core as cfc
    >>> ed = [0, 0, 0, 1, 0, 0]
    >>> es, QX = cfc.beam2gxs([0, 2], [0, 0], [8, 1, 1], ed, 4, -12)
    >>> print(es.round(2))
    [[  4.   -12.    -3.87]
     [  4.    12.    -3.87]]
    >>> print(QX)
    4.0

    History
    -------
    LAST MODIFIED: O Dahlblom   2021-06-21
                   O Dahlblom   2022-12-06 (Python version)
    """
    E, A, I = _values(ep, "ep", "E, A, I")
    DEA = E*A
    DEI = E*I

    qY = 0.0 if eq is None else _one_value(eq, "eq")

    QX = _one_value(QX, "QX")

    # Length and direction of the element
    x1, x2 = _values(ex, "ex", "x1, x2")
    y1, y2 = _values(ey, "ey", "y1, y2")
    dx = x2 - x1
    dy = y2 - y1
    L = np.sqrt(dx**2 + dy**2)
    if L == 0:
        raise ValueError(_LENGTH_ERROR)

    ne = 2 if nep is None else nep

    # Transformation from global to local directions
    nxX = dx/L
    nyX = dy/L
    nxY = -dy/L
    nyY = dx/L
    G = np.array([
        [nxX, nyX,   0,   0,   0,   0],
        [nxY, nyY,   0,   0,   0,   0],
        [  0,   0,   1,   0,   0,   0],
        [  0,   0,   0, nxX, nyX,   0],
        [  0,   0,   0, nxY, nyY,   0],
        [  0,   0,   0,   0,   0,   1]
    ])

    edl = G @ _values(ed, "ed", 6).reshape(6, 1)

    # Points along the element
    X = np.linspace(0, L, ne).reshape(ne, 1)
    zero = np.zeros((ne, 1))
    one = np.ones((ne, 1))

    a1 = edl[[0, 3]]
    C1 = np.array([
        [   1,   0],
        [-1/L, 1/L]
    ])
    C1a = C1 @ a1

    # Axial displacement u and its derivative
    u = np.hstack((one, X)) @ C1a
    du = np.hstack((zero, one)) @ C1a

    a2 = edl[[1, 2, 4, 5]]

    # Deflection v and its derivatives
    eps = 1e-12

    if QX < -eps*DEI/L**2:
        # Compression
        k = np.sqrt(-QX/DEI)
        kL = k*L
        C2 = 1/(k*(-2*(1-np.cos(kL))+kL*np.sin(kL)))*np.array([
            [k*(kL*np.sin(kL)+np.cos(kL)-1), -kL*np.cos(kL)+np.sin(kL), -k*(1-np.cos(kL)), -np.sin(kL)+kL],
            [-(k**2)*np.sin(kL), -k*(1-np.cos(kL)), (k**2)*np.sin(kL), -k*(1-np.cos(kL))],
            [-k*(1-np.cos(kL)), kL*np.cos(kL)-np.sin(kL),  k*(1-np.cos(kL)), np.sin(kL)-kL],
            [k*np.sin(kL), (kL*np.sin(kL)+np.cos(kL)-1), -k*np.sin(kL), (1-np.cos(kL))]
        ])

        C2a = C2 @ a2
        v = np.hstack((one, X, np.cos(k*X), np.sin(k*X))) @ C2a
        dv = np.hstack((zero, one, -k*np.sin(k*X), k*np.cos(k*X))) @ C2a
        d2v = np.hstack((zero, zero, -k**2*np.cos(k*X), -k**2*np.sin(k*X))) @ C2a
        d3v = np.hstack((zero, zero, k**3*np.sin(k*X), -k**3*np.cos(k*X))) @ C2a
        if DEI != 0:
            v = v + qY*L**4/(2*DEI)*((1+np.cos(kL))/(kL**3*np.sin(kL))*(-1+np.cos(k*X))+np.sin(k*X)/kL**3+X*(-1+X/L)/(kL**2*L))
            dv = dv + qY*L**3/(2*DEI)*((1+np.cos(kL))/(kL**2*np.sin(kL))*(-np.sin(k*X))+np.cos(k*X)/kL**2+(-1+2*X/L)/kL**2)
            d2v = d2v + qY*L**2/(2*DEI)*((1+np.cos(kL))/(kL*np.sin(kL))*(-np.cos(k*X))-np.sin(k*X)/kL+2/(kL**2))
            d3v = d3v + qY*L/(2*DEI)*((1+np.cos(kL))/np.sin(kL)*(np.sin(k*X))-np.cos(k*X))
    elif QX > eps*DEI/L**2:
        # Tension
        k = np.sqrt(QX/DEI)
        kL = k*L
        C2 = 1/(k*(-2*(1-np.cosh(kL))-kL*np.sinh(kL)))*np.array([
            [k*(-kL*np.sinh(kL)+np.cosh(kL)-1), -kL*np.cosh(kL)+np.sinh(kL), -k*(1-np.cosh(kL)), -np.sinh(kL)+kL],
            [(k**2)*np.sinh(kL), -k*(1-np.cosh(kL)), -(k**2)*np.sinh(kL), -k*(1-np.cosh(kL))],
            [-k*(1-np.cosh(kL)), kL*np.cosh(kL)-np.sinh(kL),  k*(1-np.cosh(kL)), np.sinh(kL)-kL],
            [-k*np.sinh(kL), (-kL*np.sinh(kL)+np.cosh(kL)-1), k*np.sinh(kL), (1-np.cosh(kL))]
        ])
        C2a = C2 @ a2
        v = np.hstack((one, X, np.cosh(k*X), np.sinh(k*X))) @ C2a
        dv = np.hstack((zero, one, k*np.sinh(k*X), k*np.cosh(k*X))) @ C2a
        d2v = np.hstack((zero, zero, k**2*np.cosh(k*X), k**2*np.sinh(k*X))) @ C2a
        d3v = np.hstack((zero, zero, k**3*np.sinh(k*X), k**3*np.cosh(k*X))) @ C2a
        if DEI != 0:
            v = v + qY*L**4/(2*DEI)*((1+np.cosh(kL))/(kL**3*np.sinh(kL))*(-1+np.cosh(k*X))-np.sinh(k*X)/kL**3+X*(1-X/L)/(kL**2*L))
            dv = dv + qY*L**3/(2*DEI)*((1+np.cosh(kL))/(kL**2*np.sinh(kL))*(np.sinh(k*X))-np.cosh(k*X)/kL**2+(1-2*X/L)/kL**2)
            d2v = d2v + qY*L**2/(2*DEI)*((1+np.cosh(kL))/(kL*np.sinh(kL))*(np.cosh(k*X))-np.sinh(k*X)/kL-2/(kL**2))
            d3v = d3v + qY*L/(2*DEI)*((1+np.cosh(kL))/np.sinh(kL)*(np.sinh(k*X))-np.cosh(k*X))
    else:
        # No axial force, the same as beam2s
        C2 = np.array([
            [      1,       0,       0,       0],
            [      0,       1,       0,       0],
            [-3/L**2,    -2/L,  3/L**2,    -1/L],
            [ 2/L**3,  1/L**2, -2/L**3,  1/L**2]
        ])
        C2a = C2 @ a2
        v = np.hstack((one, X, X**2, X**3)) @ C2a
        dv = np.hstack((zero, one, 2*X, 3*X**2)) @ C2a
        d2v = np.hstack((zero, zero, 2*one, 6*X)) @ C2a
        d3v = np.hstack((zero, zero, zero, 6*one)) @ C2a
        if DEI != 0:
            v = v + (X**4 - 2*L*X**3 + L**2*X**2)*qY/(24*DEI)
            dv = dv + (2*X**3 - 3*L*X**2 + L**2*X)*qY/(12*DEI)
            d2v = d2v + (6*X**2 - 6*L*X + L**2)*qY/(12*DEI)
            d3v = d3v + (2*X - L)*qY/(2*DEI)

    # Section forces
    QX = DEA*du.item(0)
    M = DEI*d2v
    V = -DEI*d3v
    N = QX + dv*V
    es = np.hstack((N, V, M))
    edi = np.hstack((u, v))
    eci = X

    if nep is None:
        return es, QX
    return es, QX, edi, eci


def beam2te(ex, ey, ep, eq=None):
    """
    Compute the element stiffness matrix for a 2D Timoshenko beam, which also deforms in
    shear.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/beam2te.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2].
    ey : array_like
        Element node y-coordinates [y1, y2].
    ep : array_like
        Element properties [E, G, A, I, ks], where E is Young's modulus, G is the shear
        modulus, A is the cross-sectional area, I is the moment of inertia and ks
        is the shear correction factor.
    eq : array_like, optional
        Distributed loads [qX, qY] along and across the beam, in local directions,
        force per unit length.

    Returns
    -------
    Ke : ndarray
        Element stiffness matrix, shape (6, 6).
    fe : ndarray, optional
        Element load vector, shape (6, 1), if eq is given.

    See Also
    --------
    beam2ts : Section forces in the beam.

    Examples
    --------
    The beam from beam2e with the shear stiffness G*A*ks = 24. It is softer than
    in beam2e:

    >>> import calfem.core as cfc
    >>> print(cfc.beam2te([0, 2], [0, 0], [8, 24, 1, 1, 1]))
    [[ 4.  0.  0. -4.  0.  0.]
     [ 0.  6.  6.  0. -6.  6.]
     [ 0.  6. 10.  0. -6.  2.]
     [-4.  0.  0.  4.  0.  0.]
     [ 0. -6. -6.  0.  6. -6.]
     [ 0.  6.  2.  0. -6. 10.]]

    History
    -------
    LAST MODIFIED: O Dahlblom   2021-11-05
                   O Dahlblom   2022-12-08 (Python version)
    """
    E, Gm, A, I, ks = _values(ep, "ep", "E, Gm, A, I, ks")
    DEA = E*A
    DEI = E*I
    DGAks = Gm*A*ks

    qX, qY = (0.0, 0.0) if eq is None else _values(eq, "eq", "qX, qY")

    # Length and direction of the element
    x1, x2 = _values(ex, "ex", "x1, x2")
    y1, y2 = _values(ey, "ey", "y1, y2")
    dx = x2 - x1
    dy = y2 - y1
    L = np.sqrt(dx**2 + dy**2)
    if L == 0:
        raise ValueError(_LENGTH_ERROR)
    m = (12*DEI)/(L**2*DGAks)
    f1 = 1/(1+m)
    f2 = f1*(1+m/4)
    f3 = f1*(1-m/2)

    Kle = np.array([
        [ DEA/L,              0.,             0., -DEA/L,              0.,              0.],
        [    0.,  12*DEI*f1/L**3,  6*DEI*f1/L**2,     0., -12*DEI*f1/L**3,   6*DEI*f1/L**2],
        [    0.,   6*DEI*f1/L**2,     4*DEI*f2/L,     0.,  -6*DEI*f1/L**2,      2*DEI*f3/L],
        [-DEA/L,              0.,             0.,  DEA/L,              0.,              0.],
        [    0., -12*DEI*f1/L**3, -6*DEI*f1/L**2,     0.,   12*DEI*f1/L**3, -6*DEI*f1/L**2],
        [    0.,   6*DEI*f1/L**2,     2*DEI*f3/L,     0.,   -6*DEI*f1/L**2,     4*DEI*f2/L]
    ])

    fle = L*np.array([qX/2, qY/2, qY*L/12, qX/2, qY/2, -qY*L/12]).reshape(6, 1)

    # Transformation from global to local directions
    nxX = dx/L
    nyX = dy/L
    nxY = -dy/L
    nyY = dx/L
    G = np.array([
        [nxX, nyX,   0,   0,   0,   0],
        [nxY, nyY,   0,   0,   0,   0],
        [  0,   0,   1,   0,   0,   0],
        [  0,   0,   0, nxX, nyX,   0],
        [  0,   0,   0, nxY, nyY,   0],
        [  0,   0,   0,   0,   0,   1]
    ])

    Ke = G.T @ Kle @ G
    fe = G.T @ fle

    if eq is None:
        return Ke
    return Ke, fe


def beam2ts(ex, ey, ep, ed, eq=None, nep=None):
    """
    Compute the section forces in a 2D Timoshenko beam.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/beam2ts.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2].
    ey : array_like
        Element node y-coordinates [y1, y2].
    ep : array_like
        Element properties [E, G, A, I, ks], where E is Young's modulus, G is the shear
        modulus, A is the cross-sectional area, I is the moment of inertia and ks
        is the shear correction factor.
    ed : array_like
        Element displacements [u1, ..., u6], with the x- and y-displacement and the
        rotation in each node.
    eq : array_like, optional
        Distributed loads [qX, qY] along and across the beam, in local directions,
        force per unit length.
    nep : int, optional
        Number of evaluation points along the beam. Only the ends if left out.

    Returns
    -------
    es : ndarray
        Section forces [N, V, M], one row for each evaluation point, shape (nep, 3).
    edi : ndarray, optional
        Local displacements [u, v] and rotation of the cross-section, one row for
        each evaluation point, shape (nep, 3), if nep is given. The rotation is not
        equal to dv/dx, since the beam also deforms in shear.
    eci : ndarray, optional
        Evaluation points on the local x-axis, shape (nep, 1), if nep is given.

    See Also
    --------
    beam2te : Stiffness matrix of the beam.

    Examples
    --------
    A clamped beam with length 2 and the load 12 per unit length downwards. The
    deflection in the middle is 0.0625 from bending and 0.25 from shear:

    >>> import calfem.core as cfc
    >>> ed = [0, 0, 0, 0, 0, 0]
    >>> es, edi, eci = cfc.beam2ts([0, 2], [0, 0], [8, 24, 1, 1, 1], ed, [0, -12], nep=3)
    >>> print(es)
    [[  0. -12.  -4.]
     [  0.   0.   2.]
     [  0.  12.  -4.]]
    >>> print(edi[1, 1])
    -0.3125

    History
    -------
    LAST MODIFIED: O Dahlblom   2021-11-05
                   O Dahlblom   2022-12-08 (Python version)
    """
    E, Gm, A, I, ks = _values(ep, "ep", "E, Gm, A, I, ks")
    DEA = E*A
    DEI = E*I
    DGAks = Gm*A*ks
    alpha = DEI/DGAks

    qX, qY = (0.0, 0.0) if eq is None else _values(eq, "eq", "qX, qY")

    ne = 2 if nep is None else nep

    # Length and direction of the element
    x1, x2 = _values(ex, "ex", "x1, x2")
    y1, y2 = _values(ey, "ey", "y1, y2")
    dx = x2 - x1
    dy = y2 - y1
    L = np.sqrt(dx**2 + dy**2)
    if L == 0:
        raise ValueError(_LENGTH_ERROR)

    # Transformation from global to local directions
    nxX = dx/L
    nyX = dy/L
    nxY = -dy/L
    nyY = dx/L
    G = np.array([
        [nxX, nyX,   0,   0,   0,   0],
        [nxY, nyY,   0,   0,   0,   0],
        [  0,   0,   1,   0,   0,   0],
        [  0,   0,   0, nxX, nyX,   0],
        [  0,   0,   0, nxY, nyY,   0],
        [  0,   0,   0,   0,   0,   1]
    ])

    edl = G @ _values(ed, "ed", 6).reshape(6, 1)

    a1 = edl[[0, 3]]
    C1 = np.array([
        [   1,   0],
        [-1/L, 1/L]
    ])
    C1a = C1 @ a1

    a2 = edl[[1, 2, 4, 5]]
    C2 = 1/(L**2+12*alpha)*np.array([
        [L**2+12*alpha,             0.,         0.,           0.],
        [  -12*alpha/L,   L**2+6*alpha, 12*alpha/L,     -6*alpha],
        [          -3., -2*L-6*alpha/L,         3., -L+6*alpha/L],
        [          2/L,             1.,       -2/L,           1.]
    ])
    C2a = C2 @ a2

    # Points along the element
    X = np.linspace(0, L, ne).reshape(ne, 1)
    zero = np.zeros((ne, 1))
    one = np.ones((ne, 1))

    # Axial displacement u and its derivative
    u = np.hstack((one, X)) @ C1a
    du = np.hstack((zero, one)) @ C1a
    if DEA != 0:
        u = u - (X**2 - L*X)*qX/(2*DEA)
        du = du - (2*X - L)*qX/(2*DEA)

    # Deflection v and its derivatives
    v = np.hstack((one, X, X**2, X**3)) @ C2a
    dv = np.hstack((zero, one, 2*X, 3*X**2)) @ C2a
    theta = np.hstack((zero, one, 2*X, 3*X**2+6*alpha)) @ C2a
    dtheta = np.hstack((zero, zero, 2*one, 6*X)) @ C2a
    if DEI != 0:
        v = v + (X**4 - 2*L*X**3 + L**2*X**2)*qY/(24*DEI)+(-X**2/2+L*X/2)*qY/DGAks
        dv = dv + (2*X**3 - 3*L*X**2 + L**2*X)*qY/(12*DEI)+(-X+L/2)*qY/DGAks
        theta = theta + (2*X**3-3*L*X**2+L**2*X)*qY/(12*DEI)
        dtheta = dtheta + (6*X**2-6*L*X+L**2)*qY/(12*DEI)

    # Section forces
    N = DEA*du
    M = DEI*dtheta
    V = DGAks*(dv-theta)
    es = np.hstack((N, V, M))
    edi = np.hstack((u, v, theta))
    eci = X

    if nep is None:
        return es
    return es, edi, eci


def beam2de(ex, ey, ep):
    """
    Compute the element stiffness, mass and damping matrices for a 2D beam.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/beam2de.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2].
    ey : array_like
        Element node y-coordinates [y1, y2].
    ep : array_like
        Element properties [E, A, I, m] or [E, A, I, m, a, b], where E is Young's modulus,
        A is the cross-sectional area, I is the moment of inertia, m is the mass
        per unit length, and a and b give the damping Ce = a*Me + b*Ke.

    Returns
    -------
    Ke : ndarray
        Element stiffness matrix, shape (6, 6).
    Me : ndarray
        Element mass matrix, shape (6, 6).
    Ce : ndarray, optional
        Element damping matrix, shape (6, 6), if ep has a and b.

    Raises
    ------
    ValueError
        If ep does not have 4 or 6 values.

    See Also
    --------
    beam2ds : Forces at the ends of the beam.

    Examples
    --------
    The mass matrix of a beam with length 2 and mass 210 per unit length:

    >>> import calfem.core as cfc
    >>> Ke, Me = cfc.beam2de([0, 2], [0, 0], [8, 1, 1, 210])
    >>> print(Me)
    [[140.   0.   0.  70.   0.   0.]
     [  0. 156.  44.   0.  54. -26.]
     [  0.  44.  16.   0.  26. -12.]
     [ 70.   0.   0. 140.   0.   0.]
     [  0.  54.  26.   0. 156. -44.]
     [  0. -26. -12.   0. -44.  16.]]

    History
    -------
    LAST MODIFIED: K Persson    1995-08-23
                   O Dahlblom   2022-12-08 (Python version)
    """
    if np.size(ep) == 4:
        E, A, I, m = np.ravel(ep)
        a, b = 0.0, 0.0
    elif np.size(ep) == 6:
        E, A, I, m, a, b = np.ravel(ep)
    else:
        raise ValueError("ep must have 4 or 6 values, but has %d" % np.size(ep))

    # Length and direction of the element
    x1, x2 = _values(ex, "ex", "x1, x2")
    y1, y2 = _values(ey, "ey", "y1, y2")
    dx = x2 - x1
    dy = y2 - y1
    L = np.sqrt(dx**2 + dy**2)
    if L == 0:
        raise ValueError(_LENGTH_ERROR)

    Kle = np.array([
        [ E*A/L,            0,           0, -E*A/L,            0,           0],
        [     0,  12*E*I/L**3,  6*E*I/L**2,      0, -12*E*I/L**3,  6*E*I/L**2],
        [     0,   6*E*I/L**2,     4*E*I/L,      0,  -6*E*I/L**2,     2*E*I/L],
        [-E*A/L,            0,           0,  E*A/L,            0,           0],
        [     0, -12*E*I/L**3, -6*E*I/L**2,      0,  12*E*I/L**3, -6*E*I/L**2],
        [     0,   6*E*I/L**2,     2*E*I/L,      0,  -6*E*I/L**2,     4*E*I/L]
    ])

    Mle = m*L/420*np.array([
        [140,     0,       0,  70,     0,       0],
        [  0,   156,    22*L,   0,    54,   -13*L],
        [  0,  22*L,  4*L**2,   0,  13*L, -3*L**2],
        [ 70,     0,       0, 140,     0,       0],
        [  0,    54,    13*L,   0,   156,   -22*L],
        [  0, -13*L, -3*L**2,   0, -22*L,  4*L**2]
    ])

    # Rayleigh damping
    Cle = a*Mle + b*Kle

    # Transformation from global to local directions
    nxX = dx/L
    nyX = dy/L
    nxY = -dy/L
    nyY = dx/L
    G = np.array([
        [nxX, nyX,   0,   0,   0,   0],
        [nxY, nyY,   0,   0,   0,   0],
        [  0,   0,   1,   0,   0,   0],
        [  0,   0,   0, nxX, nyX,   0],
        [  0,   0,   0, nxY, nyY,   0],
        [  0,   0,   0,   0,   0,   1]
    ])

    Ke = G.T @ Kle @ G
    Me = G.T @ Mle @ G
    Ce = G.T @ Cle @ G

    if np.size(ep) == 4:
        return Ke, Me
    return Ke, Me, Ce


def beam2ds(ex, ey, ep, ed, ev, ea):
    """
    Compute the forces at the ends of a 2D beam in dynamic analysis.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/beam2ds.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2].
    ey : array_like
        Element node y-coordinates [y1, y2].
    ep : array_like
        Element properties [E, A, I, m] or [E, A, I, m, a, b], where E is Young's modulus,
        A is the cross-sectional area, I is the moment of inertia, m is the mass
        per unit length, and a and b give the damping Ce = a*Me + b*Ke.
    ed : array_like
        Element displacements [u1, ..., u6], or one such row for each time step.
    ev : array_like
        Element velocities, same shape as ed.
    ea : array_like
        Element accelerations, same shape as ed.

    Returns
    -------
    es : ndarray
        Forces [-N1, -V1, -M1, N2, V2, M2] in local directions, one row for each
        time step, shape (nt, 6).

    Raises
    ------
    ValueError
        If ep does not have 4 or 6 values.

    See Also
    --------
    beam2de : Stiffness, mass and damping matrices of the beam.

    Examples
    --------
    A beam with length 2 and mass 3 per unit length has the acceleration 1 in the
    y-direction. The ends share the force 3*2*1:

    >>> import calfem.core as cfc
    >>> ed = ev = [0, 0, 0, 0, 0, 0]
    >>> ea = [0, 1, 0, 0, 1, 0]
    >>> print(cfc.beam2ds([0, 2], [0, 0], [8, 1, 1, 3], ed, ev, ea))
    [[ 0.  3.  1.  0.  3. -1.]]

    History
    -------
    LAST MODIFIED: K Persson    1995-08-23
                   O Dahlblom   2022-12-08 (Python version)
    """
    if np.size(ep) == 4:
        E, A, I, m = np.ravel(ep)
        a, b = 0.0, 0.0
    elif np.size(ep) == 6:
        E, A, I, m, a, b = np.ravel(ep)
    else:
        raise ValueError("ep must have 4 or 6 values, but has %d" % np.size(ep))

    # Length and direction of the element
    x1, x2 = _values(ex, "ex", "x1, x2")
    y1, y2 = _values(ey, "ey", "y1, y2")
    dx = x2 - x1
    dy = y2 - y1
    L = np.sqrt(dx**2 + dy**2)
    if L == 0:
        raise ValueError(_LENGTH_ERROR)

    Kle = np.array([
        [ E*A/L,            0,           0, -E*A/L,            0,           0],
        [     0,  12*E*I/L**3,  6*E*I/L**2,      0, -12*E*I/L**3,  6*E*I/L**2],
        [     0,   6*E*I/L**2,     4*E*I/L,      0,  -6*E*I/L**2,     2*E*I/L],
        [-E*A/L,            0,           0,  E*A/L,            0,           0],
        [     0, -12*E*I/L**3, -6*E*I/L**2,      0,  12*E*I/L**3, -6*E*I/L**2],
        [     0,   6*E*I/L**2,     2*E*I/L,      0,  -6*E*I/L**2,     4*E*I/L]
    ])

    Mle = m*L/420*np.array([
        [140,     0,       0,  70,     0,       0],
        [  0,   156,    22*L,   0,    54,   -13*L],
        [  0,  22*L,  4*L**2,   0,  13*L, -3*L**2],
        [ 70,     0,       0, 140,     0,       0],
        [  0,    54,    13*L,   0,   156,   -22*L],
        [  0, -13*L, -3*L**2,   0, -22*L,  4*L**2]
    ])

    # Rayleigh damping
    Cle = a*Mle + b*Kle

    # Transformation from global to local directions
    nxX = dx/L
    nyX = dy/L
    nxY = -dy/L
    nyY = dx/L
    G = np.array([
        [nxX, nyX,   0,   0,   0,   0],
        [nxY, nyY,   0,   0,   0,   0],
        [  0,   0,   1,   0,   0,   0],
        [  0,   0,   0, nxX, nyX,   0],
        [  0,   0,   0, nxY, nyY,   0],
        [  0,   0,   0,   0,   0,   1]
    ])

    ed = _rows(ed, "ed", 6)
    ev = _rows(ev, "ev", 6)
    ea = _rows(ea, "ea", 6)
    if not len(ed) == len(ev) == len(ea):
        raise ValueError("ed, ev and ea must have the same number of rows, but have %d, %d and %d"
                         % (len(ed), len(ev), len(ea)))

    es = np.zeros((len(ed), 6))
    for i in range(len(ed)):
        es[i] = Kle @ G @ ed[i] + Cle @ G @ ev[i] + Mle @ G @ ea[i]

    return es


def beam3e(ex, ey, ez, eo, ep, eq=None):
    """
    Compute the element stiffness matrix for a 3D beam.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/beam3e.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2].
    ey : array_like
        Element node y-coordinates [y1, y2].
    ez : array_like
        Element node z-coordinates [z1, z2].
    eo : array_like
        Global vector [xz, yz, zz] in the direction of the local z-axis. Only the
        part perpendicular to the beam is used.
    ep : array_like
        Element properties [E, G, A, Iy, Iz, Kv], where E is Young's modulus, G is the
        shear modulus, A is the cross-sectional area, Iy and Iz are the moments of
        inertia about the local y- and z-axis, and Kv is Saint-Venant's torsion
        constant.
    eq : array_like, optional
        Distributed loads [qX, qY, qZ, qW] in local directions, force per unit
        length. qW is the torque per unit length.

    Returns
    -------
    Ke : ndarray
        Element stiffness matrix, shape (12, 12).
    fe : ndarray, optional
        Element load vector, shape (12, 1), if eq is given.

    See Also
    --------
    beam3s : Section forces in the beam.

    Examples
    --------
    A beam along the x-axis with length 2. The part for the first node, with
    stiffness for tension, bending in two directions, and torsion:

    >>> import calfem.core as cfc
    >>> Ke = cfc.beam3e([0, 2], [0, 0], [0, 0], [0, 0, 1], [8, 4, 1, 1, 2, 1])
    >>> print(Ke[0:6, 0:6])
    [[  4.   0.   0.   0.   0.   0.]
     [  0.  24.   0.   0.   0.  24.]
     [  0.   0.  12.   0. -12.   0.]
     [  0.   0.   0.   2.   0.   0.]
     [  0.   0. -12.   0.  16.   0.]
     [  0.  24.   0.   0.   0.  32.]]

    History
    -------
    LAST MODIFIED: O Dahlblom   2015-10-19
                   O Dahlblom   2022-11-21 (Python version)
    """
    E, Gm, A, Iy, Iz, Kv = _values(ep, "ep", "E, Gm, A, Iy, Iz, Kv")
    DEA = E*A
    DEIz = E*Iz
    DEIy = E*Iy
    DGK = Gm*Kv

    qX, qY, qZ, qW = (0.0, 0.0, 0.0, 0.0) if eq is None else _values(eq, "eq", "qX, qY, qZ, qW")

    # Length and direction of the element
    x1, x2 = _values(ex, "ex", "x1, x2")
    y1, y2 = _values(ey, "ey", "y1, y2")
    z1, z2 = _values(ez, "ez", "z1, z2")
    dx = x2 - x1
    dy = y2 - y1
    dz = z2 - z1
    L = np.sqrt(dx**2 + dy**2 + dz**2)
    if L == 0:
        raise ValueError(_LENGTH_ERROR)

    a = DEA/L
    b = 12*DEIz/L**3
    c = 6*DEIz/L**2
    d = 12*DEIy/L**3
    e = 6*DEIy/L**2
    f = DGK/L
    g = 2*DEIy/L
    h = 2*DEIz/L

    Kle = np.array([
        [  a,   0,   0,   0,   0,   0,  -a,   0,   0,   0,   0,   0],
        [  0,   b,   0,   0,   0,   c,   0,  -b,   0,   0,   0,   c],
        [  0,   0,   d,   0,  -e,   0,   0,   0,  -d,   0,  -e,   0],
        [  0,   0,   0,   f,   0,   0,   0,   0,   0,  -f,   0,   0],
        [  0,   0,  -e,   0, 2*g,   0,   0,   0,   e,   0,   g,   0],
        [  0,   c,   0,   0,   0, 2*h,   0,  -c,   0,   0,   0,   h],
        [ -a,   0,   0,   0,   0,   0,   a,   0,   0,   0,   0,   0],
        [  0,  -b,   0,   0,   0,  -c,   0,   b,   0,   0,   0,  -c],
        [  0,   0,  -d,   0,   e,   0,   0,   0,   d,   0,   e,   0],
        [  0,   0,   0,  -f,   0,   0,   0,   0,   0,   f,   0,   0],
        [  0,   0,  -e,   0,   g,   0,   0,   0,   e,   0, 2*g,   0],
        [  0,   c,   0,   0,   0,   h,   0,  -c,   0,   0,   0, 2*h]
    ])

    fle = L/2*np.array([qX, qY, qZ, qW, -qZ*L/6, qY*L/6,
                     qX, qY, qZ, qW, qZ*L/6, -qY*L/6]).reshape(12, 1)

    # Local directions: n1 along the element, n2 perpendicular to n1 and eo
    eo = _values(eo, "eo", 3)
    n1 = np.array([dx, dy, dz])/L
    n2 = np.cross(eo, n1)
    if np.sqrt(n2 @ n2) <= 1e-10*np.sqrt(eo @ eo):
        raise ValueError("eo must not be zero or parallel to the element, since it gives the "
                         "direction of the local z-axis")
    n2 = n2/np.sqrt(n2 @ n2)
    n3 = np.cross(n1, n2)

    # Transformation from global to local directions, for the displacements and
    # rotations in each node
    G = np.zeros((12, 12))
    for i in (0, 3, 6, 9):
        G[i, i:i+3] = n1
        G[i+1, i:i+3] = n2
        G[i+2, i:i+3] = n3

    Ke = G.T @ Kle @ G
    fe = G.T @ fle

    if eq is None:
        return Ke
    return Ke, fe


def beam3s(ex, ey, ez, eo, ep, ed, eq=None, nep=None):
    """
    Compute the section forces in a 3D beam.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/beam3s.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2].
    ey : array_like
        Element node y-coordinates [y1, y2].
    ez : array_like
        Element node z-coordinates [z1, z2].
    eo : array_like
        Global vector [xz, yz, zz] in the direction of the local z-axis. Only the
        part perpendicular to the beam is used.
    ep : array_like
        Element properties [E, G, A, Iy, Iz, Kv], where E is Young's modulus, G is the
        shear modulus, A is the cross-sectional area, Iy and Iz are the moments of
        inertia about the local y- and z-axis, and Kv is Saint-Venant's torsion
        constant.
    ed : array_like
        Element displacements [u1, ..., u12], with three displacements and three
        rotations in each node.
    eq : array_like, optional
        Distributed loads [qX, qY, qZ, qW] in local directions, force per unit
        length. qW is the torque per unit length.
    nep : int, optional
        Number of evaluation points along the beam. Only the ends if left out.

    Returns
    -------
    es : ndarray
        Section forces [N, Vy, Vz, T, My, Mz], one row for each evaluation point,
        shape (nep, 6).
    edi : ndarray, optional
        Local displacements [u, v, w] and rotation around the beam, one row for
        each evaluation point, shape (nep, 4), if nep is given.
    eci : ndarray, optional
        Evaluation points on the local x-axis, shape (nep, 1), if nep is given.

    See Also
    --------
    beam3e : Stiffness matrix of the beam.

    Examples
    --------
    A beam along the x-axis with length 2, where the second node moves 1 along the
    beam and rotates 1 around it, so N = EA/L = 4 and T = G*Kv/L = 2. The loads 12
    per unit length act against the local y- and z-axis:

    >>> import calfem.core as cfc
    >>> ed = [0, 0, 0, 0, 0, 0, 1, 0, 0, 1, 0, 0]
    >>> es = cfc.beam3s([0, 2], [0, 0], [0, 0], [0, 0, 1], [8, 4, 1, 1, 2, 1], ed, [0, -12, -12, 0])
    >>> print(es)
    [[  4. -12. -12.   2.   4.  -4.]
     [  4.  12.  12.   2.   4.  -4.]]

    History
    -------
    LAST MODIFIED: O Dahlblom   2015-10-19
                   O Dahlblom   2022-11-23 (Python version)
    """
    E, Gm, A, Iy, Iz, Kv = _values(ep, "ep", "E, Gm, A, Iy, Iz, Kv")
    DEA = E*A
    DEIz = E*Iz
    DEIy = E*Iy
    DGK = Gm*Kv

    qX, qY, qZ, qW = (0.0, 0.0, 0.0, 0.0) if eq is None else _values(eq, "eq", "qX, qY, qZ, qW")

    ne = 2 if nep is None else nep

    # Length and direction of the element
    x1, x2 = _values(ex, "ex", "x1, x2")
    y1, y2 = _values(ey, "ey", "y1, y2")
    z1, z2 = _values(ez, "ez", "z1, z2")
    dx = x2 - x1
    dy = y2 - y1
    dz = z2 - z1
    L = np.sqrt(dx**2 + dy**2 + dz**2)
    if L == 0:
        raise ValueError(_LENGTH_ERROR)

    # Local directions: n1 along the element, n2 perpendicular to n1 and eo
    eo = _values(eo, "eo", 3)
    n1 = np.array([dx, dy, dz])/L
    n2 = np.cross(eo, n1)
    if np.sqrt(n2 @ n2) <= 1e-10*np.sqrt(eo @ eo):
        raise ValueError("eo must not be zero or parallel to the element, since it gives the "
                         "direction of the local z-axis")
    n2 = n2/np.sqrt(n2 @ n2)
    n3 = np.cross(n1, n2)

    # Transformation from global to local directions, for the displacements and
    # rotations in each node
    G = np.zeros((12, 12))
    for i in (0, 3, 6, 9):
        G[i, i:i+3] = n1
        G[i+1, i:i+3] = n2
        G[i+2, i:i+3] = n3

    edl = G @ _values(ed, "ed", 12).reshape(12, 1)

    a1 = edl[[0, 6]]
    C1 = np.array([
        [   1,   0],
        [-1/L, 1/L]
    ])
    C1a = C1 @ a1

    a2 = edl[[1, 5, 7, 11]]
    C2 = np.array([
        [      1,       0,       0,       0],
        [      0,       1,       0,       0],
        [-3/L**2,    -2/L,  3/L**2,    -1/L],
        [ 2/L**3,  1/L**2, -2/L**3,  1/L**2]
    ])
    C2a = C2 @ a2

    a3 = np.array([
        edl[2],
        -edl[4],
        edl[8],
        -edl[10]
    ])
    C3 = C2
    C3a = C3 @ a3

    a4 = edl[[3, 9]]
    C4 = C1
    C4a = C4 @ a4

    # Points along the element
    X = np.linspace(0, L, ne).reshape(ne, 1)
    zero = np.zeros((ne, 1))
    one = np.ones((ne, 1))

    # Axial displacement u and its derivative
    u = np.hstack((one, X)) @ C1a
    du = np.hstack((zero, one)) @ C1a
    if DEA != 0:
        u = u - (X**2 - L*X)*qX/(2*DEA)
        du = du - (2*X - L)*qX/(2*DEA)

    # Deflection v and its derivatives
    v = np.hstack((one, X, X**2, X**3)) @ C2a
    d2v = np.hstack((zero, zero, 2*one, 6*X)) @ C2a
    d3v = np.hstack((zero, zero, zero, 6*one)) @ C2a
    if DEIz != 0:
        v = v + (X**4 - 2*L*X**3 + L**2*X**2)*qY/(24*DEIz)
        d2v = d2v + (6*X**2 - 6*L*X + L**2)*qY/(12*DEIz)
        d3v = d3v + (2*X - L)*qY/(2*DEIz)

    # Deflection w and its derivatives
    w = np.hstack((one, X, X**2, X**3)) @ C3a
    d2w = np.hstack((zero, zero, 2*one, 6*X)) @ C3a
    d3w = np.hstack((zero, zero, zero, 6*one)) @ C3a
    if DEIy != 0:
        w = w + (X**4 - 2*L*X**3 + L**2*X**2)*qZ/(24*DEIy)
        d2w = d2w + (6*X**2 - 6*L*X + L**2)*qZ/(12*DEIy)
        d3w = d3w + (2*X - L)*qZ/(2*DEIy)

    # Rotation fi around the element and its derivative
    fi = np.hstack((one, X)) @ C4a
    dfi = np.hstack((zero, one)) @ C4a
    if DGK != 0:
        fi = fi - (X**2 - L*X)*qW/(2*DGK)
        dfi = dfi - (2*X - L)*qW/(2*DGK)

    # Section forces
    N = DEA*du
    Mz = DEIz*d2v
    Vy = -DEIz*d3v
    My = -DEIy*d2w
    Vz = -DEIy*d3w
    T = DGK*dfi
    es = np.hstack((N, Vy, Vz, T, My, Mz))
    edi = np.hstack((u, v, w, fi))
    eci = X

    if nep is None:
        return es
    return es, edi, eci


_DETJ_ERROR = ("ex, ey: detJ is not positive. Number the nodes counterclockwise (in 3D: bottom "
               "face first, then the top face), and check that the element is not too distorted")


_AREA_ERROR = ("ex, ey: the area is not positive. Number the nodes counterclockwise, and "
               "check that the element is not too distorted")


def gauss_points(ir, dim):
    """
    Return the Gauss points and weights for a line, a square or a cube with side 2.

    The points come in the same order as the rows in es, et and eci from the element
    functions: xsi varies fastest, then eta, then zet. The exception is a cube with
    ir = 2, where the points have the same order as the nodes of the 8 node element.

    Parameters
    ----------
    ir : int
        Number of Gauss points in each direction: 1, 2 or 3.
    dim : int
        1 for a line, 2 for a square and 3 for a cube.

    Returns
    -------
    points : ndarray
        One row per Gauss point: [xsi, w], [xsi, eta, w] or [xsi, eta, zet, w], where
        w is the weight.

    Raises
    ------
    ValueError
        If ir or dim is not 1, 2 or 3.

    See Also
    --------
    shape2i4 : Shape functions of a 4 node element.
    shape2i8 : Shape functions of an 8 node element.
    shape3i8 : Shape functions of an 8 node solid element.

    Examples
    --------
    The integral of xsi**2 from -1 to 1 is 2/3:

    >>> import calfem.core as cfc
    >>> total = 0
    >>> for xsi, w in cfc.gauss_points(2, dim=1):
    ...     total += xsi**2 * w
    >>> print(total.round(3))
    0.667

    The points of a square:

    >>> print(cfc.gauss_points(2, dim=2).round(3))
    [[-0.577 -0.577  1.   ]
     [ 0.577 -0.577  1.   ]
     [-0.577  0.577  1.   ]
     [ 0.577  0.577  1.   ]]
    """
    if ir == 1:
        x = [0.0]
        w = [2.0]
    elif ir == 2:
        x = [-1/np.sqrt(3), 1/np.sqrt(3)]
        w = [1.0, 1.0]
    elif ir == 3:
        x = [-np.sqrt(3/5), 0.0, np.sqrt(3/5)]
        w = [5/9, 8/9, 5/9]
    else:
        raise ValueError("ir must be 1, 2 or 3, but is %s" % ir)

    n = len(x)

    if dim == 1:
        return np.array([[x[i], w[i]] for i in range(n)])

    if dim == 2:
        # xsi varies fastest, then eta
        return np.array([[x[i], x[j], w[i]*w[j]] for j in range(n) for i in range(n)])

    if dim != 3:
        raise ValueError("dim must be 1, 2 or 3, but is %s" % dim)

    if ir == 2:
        # The same order as the nodes of the 8 node element
        g = x[1]
        return np.array([
            [-g, -g, -g, 1.0], [g, -g, -g, 1.0], [g, g, -g, 1.0], [-g, g, -g, 1.0],
            [-g, -g,  g, 1.0], [g, -g,  g, 1.0], [g, g,  g, 1.0], [-g, g,  g, 1.0]
        ])

    # xsi varies fastest, then eta, then zet
    return np.array([[x[i], x[j], x[k], w[i]*w[j]*w[k]]
                     for k in range(n) for j in range(n) for i in range(n)])


def shape2i4(xsi, eta):
    """
    Return the shape functions of a 4 node isoparametric element in one point.

    The element functions flw2i4e and plani4e use the same shape functions.

    Parameters
    ----------
    xsi, eta : float
        Coordinates of the point, from -1 to 1. The nodes are in (-1, -1), (1, -1),
        (1, 1) and (-1, 1).

    Returns
    -------
    N : ndarray
        Shape functions [[N1, N2, N3, N4]], shape (1, 4).
    dNr : ndarray
        Derivatives of N with respect to xsi in the first row and eta in the second,
        shape (2, 4).

    See Also
    --------
    gauss_points : Points and weights for the integration.
    flw2i4e : Heat flow element with these shape functions.
    plani4e : Plane stress and plane strain element with these shape functions.

    Examples
    --------
    In the middle of the element all nodes have the same weight:

    >>> import calfem.core as cfc
    >>> N, dNr = cfc.shape2i4(0, 0)
    >>> print(N)
    [[0.25 0.25 0.25 0.25]]
    >>> print(dNr)
    [[-0.25  0.25  0.25 -0.25]
     [-0.25 -0.25  0.25  0.25]]

    The point has the coordinates N @ coords in an element with side 2:

    >>> print(N @ [[0, 0], [2, 0], [2, 2], [0, 2]])
    [[1. 1.]]
    """
    N = np.array([[
        (1-xsi)*(1-eta), (1+xsi)*(1-eta),
        (1+xsi)*(1+eta), (1-xsi)*(1+eta)
    ]])/4
    dNr = np.array([
        [-(1-eta),   1-eta,  1+eta, -(1+eta)],
        [-(1-xsi), -(1+xsi), 1+xsi,   1-xsi ]
    ])/4

    return N, dNr


def shape2i8(xsi, eta):
    """
    Return the shape functions of an 8 node isoparametric element in one point.

    The element function flw2i8e uses the same shape functions.

    Parameters
    ----------
    xsi, eta : float
        Coordinates of the point, from -1 to 1. Nodes 1-4 are in the corners (-1, -1),
        (1, -1), (1, 1) and (-1, 1). Nodes 5-8 are in the middle of the sides 1-2, 2-3,
        3-4 and 4-1.

    Returns
    -------
    N : ndarray
        Shape functions [[N1, N2, ..., N8]], shape (1, 8).
    dNr : ndarray
        Derivatives of N with respect to xsi in the first row and eta in the second,
        shape (2, 8).

    See Also
    --------
    gauss_points : Points and weights for the integration.
    flw2i8e : Heat flow element with these shape functions.

    Examples
    --------
    In the middle of the element the shape functions of the corners are negative. The
    sum is still 1:

    >>> import calfem.core as cfc
    >>> N, dNr = cfc.shape2i8(0, 0)
    >>> print(N)
    [[-0.25 -0.25 -0.25 -0.25  0.5   0.5   0.5   0.5 ]]
    """
    N = np.array([[
        -(1-xsi)*(1-eta)*(1+xsi+eta)/4,
        -(1+xsi)*(1-eta)*(1-xsi+eta)/4,
        -(1+xsi)*(1+eta)*(1-xsi-eta)/4,
        -(1-xsi)*(1+eta)*(1+xsi-eta)/4,
        (1-xsi**2)*(1-eta)/2,
        (1+xsi)*(1-eta**2)/2,
        (1-xsi**2)*(1+eta)/2,
        (1-xsi)*(1-eta**2)/2
    ]])
    dNr = np.array([
        [(1-eta)*(2*xsi+eta)/4, (1-eta)*(2*xsi-eta)/4,
         (1+eta)*(2*xsi+eta)/4, (1+eta)*(2*xsi-eta)/4,
         -xsi*(1-eta), (1-eta**2)/2, -xsi*(1+eta), -(1-eta**2)/2],
        [(1-xsi)*(2*eta+xsi)/4, (1+xsi)*(2*eta-xsi)/4,
         (1+xsi)*(2*eta+xsi)/4, (1-xsi)*(2*eta-xsi)/4,
         -(1-xsi**2)/2, -eta*(1+xsi), (1-xsi**2)/2, -eta*(1-xsi)]
    ])

    return N, dNr


def shape3i8(xsi, eta, zet):
    """
    Return the shape functions of an 8 node isoparametric solid element in one point.

    The element functions flw3i8e and soli8e use the same shape functions.

    Parameters
    ----------
    xsi, eta, zet : float
        Coordinates of the point, from -1 to 1. Nodes 1-4 are in the corners (-1, -1),
        (1, -1), (1, 1) and (-1, 1) of the bottom face, zet = -1. Nodes 5-8 are above
        them in the top face, zet = 1.

    Returns
    -------
    N : ndarray
        Shape functions [[N1, N2, ..., N8]], shape (1, 8).
    dNr : ndarray
        Derivatives of N with respect to xsi, eta and zet, one row each, shape (3, 8).

    See Also
    --------
    gauss_points : Points and weights for the integration.
    flw3i8e : Heat flow element with these shape functions.
    soli8e : Solid element with these shape functions.

    Examples
    --------
    In the middle of the bottom face only its four nodes have a weight:

    >>> import calfem.core as cfc
    >>> N, dNr = cfc.shape3i8(0, 0, -1)
    >>> print(N)
    [[0.25 0.25 0.25 0.25 0.   0.   0.   0.  ]]
    """
    N = np.array([[
        (1-xsi)*(1-eta)*(1-zet), (1+xsi)*(1-eta)*(1-zet),
        (1+xsi)*(1+eta)*(1-zet), (1-xsi)*(1+eta)*(1-zet),
        (1-xsi)*(1-eta)*(1+zet), (1+xsi)*(1-eta)*(1+zet),
        (1+xsi)*(1+eta)*(1+zet), (1-xsi)*(1+eta)*(1+zet)
    ]])/8
    dNr = np.array([
        [-(1-eta)*(1-zet),  (1-eta)*(1-zet),  (1+eta)*(1-zet), -(1+eta)*(1-zet),
         -(1-eta)*(1+zet),  (1-eta)*(1+zet),  (1+eta)*(1+zet), -(1+eta)*(1+zet)],
        [-(1-xsi)*(1-zet), -(1+xsi)*(1-zet),  (1+xsi)*(1-zet),  (1-xsi)*(1-zet),
         -(1-xsi)*(1+zet), -(1+xsi)*(1+zet),  (1+xsi)*(1+zet),  (1-xsi)*(1+zet)],
        [-(1-xsi)*(1-eta), -(1+xsi)*(1-eta), -(1+xsi)*(1+eta), -(1-xsi)*(1+eta),
          (1-xsi)*(1-eta),  (1+xsi)*(1-eta),  (1+xsi)*(1+eta),  (1-xsi)*(1+eta)]
    ])/8

    return N, dNr


def _plane_D(D, ptype):
    """
    Return the 3x3 constitutive matrix for sigx, sigy and tauxy.

    A larger D also contains sigz. It is reduced with sigz = 0 for plane stress
    (ptype=1) and epsz = 0 for plane strain (ptype=2).
    """
    if ptype not in (1, 2):
        raise ValueError("ptype must be 1 (plane stress) or 2 (plane strain), but is %s" % ptype)

    D = _matrix(D, "D", 3, 4, 6)
    if len(D) == 3:
        return D

    xy = np.ix_([0, 1, 3], [0, 1, 3])
    if ptype == 1:
        C = np.linalg.inv(D)
        return np.linalg.inv(C[xy])
    return D[xy]


def flw2te(ex, ey, ep, D, eq=None):
    """
    Compute the element conductivity matrix for a triangular heat flow element.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/flw2te.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2, x3], counterclockwise.
    ey : array_like
        Element node y-coordinates [y1, y2, y3].
    ep : float or array_like
        Thickness t.
    D : array_like
        Conductivity [[kxx, kxy], [kyx, kyy]].
    eq : float or array_like, optional
        Heat supply per unit volume.

    Returns
    -------
    Ke : ndarray
        Element conductivity matrix, shape (3, 3).
    fe : ndarray, optional
        Element load vector, shape (3, 1), if eq is given.

    Raises
    ------
    ValueError
        If the nodes are numbered clockwise, the element is too distorted, or eq has
        more than one value.

    See Also
    --------
    flw2ts : Heat flow and gradients in the element.

    Examples
    --------
    A triangle with area 0.5 and thickness 1. Each node gets a third of the heat 6*0.5:

    >>> import calfem.core as cfc
    >>> D = [[2, 0], [0, 2]]
    >>> Ke, fe = cfc.flw2te([0, 1, 0], [0, 0, 1], 1, D, 6)
    >>> print(Ke)
    [[ 2. -1. -1.]
     [-1.  1.  0.]
     [-1.  0.  1.]]
    >>> print(fe.T)
    [[1. 1. 1.]]
    """
    t = np.ravel(ep)[0]
    D = _matrix(D, "D", 2)

    x1, x2, x3 = _values(ex, "ex", "x1, x2, x3")
    y1, y2, y3 = _values(ey, "ey", "y1, y2, y3")

    # T at the nodes from T = c1 + c2*x + c3*y
    C = np.array([
        [1, x1, y1],
        [1, x2, y2],
        [1, x3, y3]
    ])

    # Area of the triangle
    A = 0.5*np.linalg.det(C)
    if A <= 0:
        raise ValueError(_AREA_ERROR)

    # Derivatives with respect to x and y
    B = np.array([
        [0, 1, 0],
        [0, 0, 1]
    ]) @ np.linalg.inv(C)

    Ke = B.T @ D @ B * t*A

    if eq is None:
        return Ke

    q = _one_value(eq, "eq")
    fe = q*t*A/3 * np.ones((3, 1))

    return Ke, fe


def _element_rows(ex, ey, ed, n_nodes, n_dofs):
    """
    Return ex, ey and ed as arrays with one row per element.

    The shape of ex decides. If ex is [x1, x2, ...] the input is one element. If
    ex has one row per element, ey and ed must have the same number of rows.

    Parameters
    ----------
    ex, ey : array_like
        Element node coordinates, shape (n_nodes,) or (nel, n_nodes).
    ed : array_like
        Element nodal values, shape (n_dofs,) or (nel, n_dofs).
    n_nodes : int
        Number of nodes in the element.
    n_dofs : int
        Number of dofs in the element.

    Returns
    -------
    ex, ey, ed : ndarray
        Arrays with shape (nel, n_nodes), (nel, n_nodes) and (nel, n_dofs).
    """
    ex = np.atleast_2d(np.asarray(ex, dtype=float))
    ey = np.asarray(ey, dtype=float)
    ed = np.asarray(ed, dtype=float)

    if ex.ndim != 2 or ex.shape[1] != n_nodes:
        raise ValueError(
            "ex must have shape (%d,) for one element or (nel, %d) for several "
            "elements, but has shape %s" % (n_nodes, n_nodes, ex.shape))

    nel = ex.shape[0]

    # For one element ey and ed can also be 1D arrays or columns

    if nel == 1 and ey.size == n_nodes:
        ey = ey.reshape(1, n_nodes)
    if nel == 1 and ed.size == n_dofs:
        ed = ed.reshape(1, n_dofs)

    if ey.shape != (nel, n_nodes):
        raise ValueError(
            "ex describes %d element(s), so ey must have shape %s, but has shape %s"
            % (nel, (nel, n_nodes), ey.shape))
    if ed.shape != (nel, n_dofs):
        raise ValueError(
            "ex describes %d element(s), so ed must have shape %s, but has shape %s"
            % (nel, (nel, n_dofs), ed.shape))

    return ex, ey, ed


def flw2ts(ex, ey, D, ed):
    """
    Compute the heat flow and temperature gradient in a triangular heat flow element.

    The shape of ex decides if the input is one or several elements.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/flw2ts.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2, x3], or one such row per element.
    ey : array_like
        Element node y-coordinates [y1, y2, y3], or one such row per element.
    D : array_like
        Conductivity [[kxx, kxy], [kyx, kyy]].
    ed : array_like
        Temperatures in the nodes [T1, T2, T3], or one such row per element.

    Returns
    -------
    es : ndarray
        Heat flow [qx, qy] per unit area, one row per element, shape (nel, 2).
    et : ndarray
        Temperature gradient [dT/dx, dT/dy], one row per element, shape (nel, 2).

    See Also
    --------
    flw2te : Conductivity matrix of the element.

    Examples
    --------
    The temperature is T = x + 3*y and the conductivity is 2:

    >>> import calfem.core as cfc
    >>> D = [[2, 0], [0, 2]]
    >>> es, et = cfc.flw2ts([0, 1, 0], [0, 0, 1], D, [0, 1, 3])
    >>> print(et)
    [[1. 3.]]
    >>> print(es)
    [[-2. -6.]]
    """
    ex, ey, ed = _element_rows(ex, ey, ed, 3, 3)
    D = _matrix(D, "D", 2)

    nel = len(ex)
    es = np.zeros((nel, 2))
    et = np.zeros((nel, 2))

    for i in range(nel):
        x1, x2, x3 = ex[i]
        y1, y2, y3 = ey[i]

        # T at the nodes from T = c1 + c2*x + c3*y
        C = np.array([
            [1, x1, y1],
            [1, x2, y2],
            [1, x3, y3]
        ])

        # Derivatives with respect to x and y
        B = np.array([
            [0, 1, 0],
            [0, 0, 1]
        ]) @ np.linalg.inv(C)

        et[i] = B @ ed[i]
        es[i] = -D @ B @ ed[i]

    return es, et


def flw2qe(ex, ey, ep, D, eq=None):
    """
    Compute the element conductivity matrix for a quadrilateral heat flow element.

    The element is made of four triangles that meet in the middle.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/flw2qe.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2, x3, x4], counterclockwise.
    ey : array_like
        Element node y-coordinates [y1, y2, y3, y4].
    ep : float or array_like
        Thickness t.
    D : array_like
        Conductivity [[kxx, kxy], [kyx, kyy]].
    eq : float or array_like, optional
        Heat supply per unit volume.

    Returns
    -------
    Ke : ndarray
        Element conductivity matrix, shape (4, 4).
    fe : ndarray, optional
        Element load vector, shape (4, 1), if eq is given.

    Raises
    ------
    ValueError
        If the nodes are numbered clockwise, the element is too distorted, or eq has
        more than one value.

    See Also
    --------
    flw2qs : Heat flow and gradients in the element.
    flw2te : The triangles in the element.

    Examples
    --------
    A square with side 2 and thickness 1. Each node gets a quarter of the heat 3*4:

    >>> import calfem.core as cfc
    >>> ex, ey = [0, 2, 2, 0], [0, 0, 2, 2]
    >>> D = [[4, 0], [0, 4]]
    >>> Ke, fe = cfc.flw2qe(ex, ey, 1, D, 3)
    >>> print(Ke.round(3))
    [[ 3. -1. -1. -1.]
     [-1.  3. -1. -1.]
     [-1. -1.  3. -1.]
     [-1. -1. -1.  3.]]
    >>> print(fe.T.round(3))
    [[3. 3. 3. 3.]]
    """
    q = 0.0 if eq is None else eq

    # Four triangles that meet in an extra node 5 in the middle
    ex = _values(ex, "ex", 4)
    ex = np.append(ex, np.mean(ex))
    ey = _values(ey, "ey", 4)
    ey = np.append(ey, np.mean(ey))
    triangles = np.array([[1, 2, 5], [2, 3, 5], [3, 4, 5], [4, 1, 5]])

    K = np.zeros((5, 5))
    f = np.zeros((5, 1))

    for nodes in triangles:
        i = nodes - 1
        Kt, ft = flw2te(ex[i], ey[i], ep, D, q)
        K, f = assem(nodes, K, Kt, f, ft)

    # Remove node 5
    Ke, fe = statcon(K, f, np.array([5]))

    if eq is None:
        return Ke
    return Ke, fe


def flw2qs(ex, ey, ep, D, ed, eq=None):
    """
    Compute the heat flow and temperature gradient in a quadrilateral heat flow element.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/flw2qs.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2, x3, x4], counterclockwise.
    ey : array_like
        Element node y-coordinates [y1, y2, y3, y4].
    ep : float or array_like
        Thickness t.
    D : array_like
        Conductivity [[kxx, kxy], [kyx, kyy]].
    ed : array_like
        Temperatures in the nodes [T1, T2, T3, T4].
    eq : float or array_like, optional
        Heat supply per unit volume.

    Returns
    -------
    es : ndarray
        Heat flow [qx, qy] per unit area, mean value in the element, shape (1, 2).
    et : ndarray
        Temperature gradient [dT/dx, dT/dy], mean value in the element, shape
        (1, 2).

    Raises
    ------
    ValueError
        If the nodes are numbered clockwise, the element is too distorted, or eq has
        more than one value.

    See Also
    --------
    flw2qe : Conductivity matrix of the element.

    Examples
    --------
    The temperature is T = x + 3*y and the conductivity is 2:

    >>> import calfem.core as cfc
    >>> ex, ey = [0, 2, 2, 0], [0, 0, 2, 2]
    >>> D = [[2, 0], [0, 2]]
    >>> es, et = cfc.flw2qs(ex, ey, 1, D, [0, 2, 8, 6])
    >>> print(et.round(3))
    [[1. 3.]]
    >>> print(es.round(3))
    [[-2. -6.]]
    """
    q = 0.0 if eq is None else eq
    ed = _values(ed, "ed", 4)

    # Four triangles that meet in an extra node 5 in the middle
    ex = _values(ex, "ex", 4)
    ex = np.append(ex, np.mean(ex))
    ey = _values(ey, "ey", 4)
    ey = np.append(ey, np.mean(ey))
    triangles = np.array([[1, 2, 5], [2, 3, 5], [3, 4, 5], [4, 1, 5]])

    K = np.zeros((5, 5))
    f = np.zeros((5, 1))

    for nodes in triangles:
        i = nodes - 1
        Kt, ft = flw2te(ex[i], ey[i], ep, D, q)
        K, f = assem(nodes, K, Kt, f, ft)

    # The value in node 5 when nodes 1-4 have the values in ed
    a, r = solveq(K, f, np.array([1, 2, 3, 4]), ed, check=False)

    # Mean value of the four triangles
    es = np.zeros((1, 2))
    et = np.zeros((1, 2))

    for nodes in triangles:
        i = nodes - 1
        est, ett = flw2ts(ex[i], ey[i], D, a[i])
        es += est/4
        et += ett/4

    return es, et


def flw2i4e(ex, ey, ep, D, eq=None):
    """
    Compute the element conductivity matrix for a 4 node isoparametric heat flow element.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/flw2i4e.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2, x3, x4], counterclockwise.
    ey : array_like
        Element node y-coordinates [y1, y2, y3, y4].
    ep : array_like
        Element properties [t, ir], where t is the thickness and ir is the number of
        Gauss points in each direction: 1, 2 or 3.
    D : array_like
        Conductivity [[kxx, kxy], [kyx, kyy]].
    eq : float or array_like, optional
        Heat supply per unit volume.

    Returns
    -------
    Ke : ndarray
        Element conductivity matrix, shape (4, 4).
    fe : ndarray, optional
        Element load vector, shape (4, 1), if eq is given.

    Raises
    ------
    ValueError
        If the nodes are numbered clockwise, the element is too distorted, ir is
        not allowed, or eq has more than one value.

    See Also
    --------
    flw2i4s : Heat flow and gradients in the element.

    Examples
    --------
    A square with side 2 and thickness 1. Each node gets a quarter of the heat 3*4:

    >>> import calfem.core as cfc
    >>> ex, ey = [0, 2, 2, 0], [0, 0, 2, 2]
    >>> D = [[6, 0], [0, 6]]
    >>> Ke, fe = cfc.flw2i4e(ex, ey, [1, 2], D, 3)
    >>> print(Ke.round(3))
    [[ 4. -1. -2. -1.]
     [-1.  4. -1. -2.]
     [-2. -1.  4. -1.]
     [-1. -2. -1.  4.]]
    >>> print(fe.T.round(3))
    [[3. 3. 3. 3.]]
    """
    t, ir = _values(ep, "ep", "t, ir")
    D = _matrix(D, "D", 2)
    q = 0.0 if eq is None else _one_value(eq, "eq")
    coords = np.array([_values(ex, "ex", 4), _values(ey, "ey", 4)]).T

    Ke = np.zeros((4, 4))
    fe = np.zeros((4, 1))

    for xsi, eta, w in gauss_points(ir, 2):
        # Shape functions and their derivatives with respect to xsi and eta
        N = np.array([[
            (1-xsi)*(1-eta), (1+xsi)*(1-eta),
            (1+xsi)*(1+eta), (1-xsi)*(1+eta)
        ]])/4
        dNr = np.array([
            [-(1-eta),   1-eta,  1+eta, -(1+eta)],
            [-(1-xsi), -(1+xsi), 1+xsi,   1-xsi ]
        ])/4

        JT = dNr @ coords
        detJ = np.linalg.det(JT)
        if detJ <= 0:
            raise ValueError(_DETJ_ERROR)

        # Derivatives with respect to x and y
        B = np.linalg.inv(JT) @ dNr

        Ke += B.T @ D @ B * t*detJ*w
        fe += N.T * q * t*detJ*w

    if eq is None:
        return Ke
    return Ke, fe


def flw2i4s(ex, ey, ep, D, ed):
    """
    Compute the heat flow and temperature gradient in a 4 node isoparametric heat flow
    element.

    es has ngp rows for each row in ed, where ngp is the number of Gauss points.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/flw2i4s.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2, x3, x4], counterclockwise.
    ey : array_like
        Element node y-coordinates [y1, y2, y3, y4].
    ep : array_like
        Element properties [t, ir], where t is the thickness and ir is the number of
        Gauss points in each direction: 1, 2 or 3.
    D : array_like
        Conductivity [[kxx, kxy], [kyx, kyy]].
    ed : array_like
        Temperatures in the nodes [T1, T2, T3, T4], or one such row for each
        solution, for example each time step.

    Returns
    -------
    es : ndarray
        Heat flow [qx, qy] per unit area in each Gauss point, shape (ngp, 2).
    et : ndarray
        Temperature gradient [dT/dx, dT/dy] in each Gauss point, same
        shape as es.
    eci : ndarray
        Coordinates of the Gauss points [x, y], shape (ngp, 2).

    Raises
    ------
    ValueError
        If the nodes are numbered clockwise, the element is too distorted, or ir is
        not allowed.

    See Also
    --------
    flw2i4e : Conductivity matrix of the element.

    Examples
    --------
    The temperature is T = x + 3*y and the conductivity is 2:

    >>> import calfem.core as cfc
    >>> ex, ey = [0, 2, 2, 0], [0, 0, 2, 2]
    >>> D = [[2, 0], [0, 2]]
    >>> es, et, eci = cfc.flw2i4s(ex, ey, [1, 2], D, [0, 2, 8, 6])
    >>> print(es.round(3))
    [[-2. -6.]
     [-2. -6.]
     [-2. -6.]
     [-2. -6.]]
    >>> print(eci.round(3))
    [[0.423 0.423]
     [1.577 0.423]
     [0.423 1.577]
     [1.577 1.577]]
    """
    t, ir = _values(ep, "ep", "t, ir")
    D = _matrix(D, "D", 2)
    coords = np.array([_values(ex, "ex", 4), _values(ey, "ey", 4)]).T
    ed = _rows(ed, "ed", 4)    # One row for each solution

    points = gauss_points(ir, 2)
    ngp = len(points)
    es = np.zeros((len(ed)*ngp, 2))
    et = np.zeros((len(ed)*ngp, 2))
    eci = np.zeros((ngp, 2))

    for i, (xsi, eta, w) in enumerate(points):
        # Shape functions and their derivatives with respect to xsi and eta
        N = np.array([[
            (1-xsi)*(1-eta), (1+xsi)*(1-eta),
            (1+xsi)*(1+eta), (1-xsi)*(1+eta)
        ]])/4
        dNr = np.array([
            [-(1-eta),   1-eta,  1+eta, -(1+eta)],
            [-(1-xsi), -(1+xsi), 1+xsi,   1-xsi ]
        ])/4

        JT = dNr @ coords
        detJ = np.linalg.det(JT)
        if detJ <= 0:
            raise ValueError(_DETJ_ERROR)

        # Derivatives with respect to x and y
        B = np.linalg.inv(JT) @ dNr

        eci[i] = N @ coords
        for j, a in enumerate(ed):
            et[j*ngp + i] = B @ a
            es[j*ngp + i] = -D @ B @ a

    return es, et, eci


def flw2i8e(ex, ey, ep, D, eq=None):
    """
    Compute the element conductivity matrix for an 8 node isoparametric heat flow element.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/flw2i8e.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, ..., x8]. First the corners
        counterclockwise, then the nodes in the middle of the sides 1-2, 2-3, 3-4
        and 4-1.
    ey : array_like
        Element node y-coordinates [y1, ..., y8].
    ep : array_like
        Element properties [t, ir], where t is the thickness and ir is the number of
        Gauss points in each direction: 1, 2 or 3.
    D : array_like
        Conductivity [[kxx, kxy], [kyx, kyy]].
    eq : float or array_like, optional
        Heat supply per unit volume.

    Returns
    -------
    Ke : ndarray
        Element conductivity matrix, shape (8, 8).
    fe : ndarray, optional
        Element load vector, shape (8, 1), if eq is given.

    Raises
    ------
    ValueError
        If the nodes are numbered clockwise, the element is too distorted, ir is
        not allowed, or eq has more than one value.

    See Also
    --------
    flw2i8s : Heat flow and gradients in the element.

    Examples
    --------
    The heat 3*4 in a square with side 2 and thickness 1 is not shared equally. The
    corners get -1 and the nodes in the middle of the sides 4:

    >>> import calfem.core as cfc
    >>> ex, ey = [0, 2, 2, 0, 1, 2, 1, 0], [0, 0, 2, 2, 0, 1, 2, 1]
    >>> D = [[6, 0], [0, 6]]
    >>> Ke, fe = cfc.flw2i8e(ex, ey, [1, 2], D, 3)
    >>> print(fe.T.round(3))
    [[-1. -1. -1. -1.  4.  4.  4.  4.]]
    """
    t, ir = _values(ep, "ep", "t, ir")
    D = _matrix(D, "D", 2)
    q = 0.0 if eq is None else _one_value(eq, "eq")
    coords = np.array([_values(ex, "ex", 8), _values(ey, "ey", 8)]).T

    Ke = np.zeros((8, 8))
    fe = np.zeros((8, 1))

    for xsi, eta, w in gauss_points(ir, 2):
        # Shape functions and their derivatives with respect to xsi and eta
        N = np.array([[
            -(1-xsi)*(1-eta)*(1+xsi+eta)/4,
            -(1+xsi)*(1-eta)*(1-xsi+eta)/4,
            -(1+xsi)*(1+eta)*(1-xsi-eta)/4,
            -(1-xsi)*(1+eta)*(1+xsi-eta)/4,
            (1-xsi**2)*(1-eta)/2,
            (1+xsi)*(1-eta**2)/2,
            (1-xsi**2)*(1+eta)/2,
            (1-xsi)*(1-eta**2)/2
        ]])
        dNr = np.array([
            [(1-eta)*(2*xsi+eta)/4, (1-eta)*(2*xsi-eta)/4,
             (1+eta)*(2*xsi+eta)/4, (1+eta)*(2*xsi-eta)/4,
             -xsi*(1-eta), (1-eta**2)/2, -xsi*(1+eta), -(1-eta**2)/2],
            [(1-xsi)*(2*eta+xsi)/4, (1+xsi)*(2*eta-xsi)/4,
             (1+xsi)*(2*eta+xsi)/4, (1-xsi)*(2*eta-xsi)/4,
             -(1-xsi**2)/2, -eta*(1+xsi), (1-xsi**2)/2, -eta*(1-xsi)]
        ])

        JT = dNr @ coords
        detJ = np.linalg.det(JT)
        if detJ <= 0:
            raise ValueError(_DETJ_ERROR)

        # Derivatives with respect to x and y
        B = np.linalg.inv(JT) @ dNr

        Ke += B.T @ D @ B * t*detJ*w
        fe += N.T * q * t*detJ*w

    if eq is None:
        return Ke
    return Ke, fe


def flw2i8s(ex, ey, ep, D, ed):
    """
    Compute the heat flow and temperature gradient in an 8 node isoparametric heat flow
    element.

    es has ngp rows for each row in ed, where ngp is the number of Gauss points.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/flw2i8s.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, ..., x8]. First the corners
        counterclockwise, then the nodes in the middle of the sides 1-2, 2-3, 3-4
        and 4-1.
    ey : array_like
        Element node y-coordinates [y1, ..., y8].
    ep : array_like
        Element properties [t, ir], where t is the thickness and ir is the number of
        Gauss points in each direction: 1, 2 or 3.
    D : array_like
        Conductivity [[kxx, kxy], [kyx, kyy]].
    ed : array_like
        Temperatures in the nodes [T1, ..., T8], or one such row for each
        solution, for example each time step.

    Returns
    -------
    es : ndarray
        Heat flow [qx, qy] per unit area in each Gauss point, shape (ngp, 2).
    et : ndarray
        Temperature gradient [dT/dx, dT/dy] in each Gauss point, same
        shape as es.
    eci : ndarray
        Coordinates of the Gauss points [x, y], shape (ngp, 2).

    Raises
    ------
    ValueError
        If the nodes are numbered clockwise, the element is too distorted, or ir is
        not allowed.

    See Also
    --------
    flw2i8e : Conductivity matrix of the element.

    Examples
    --------
    With the temperature T = x**2 the gradient dT/dx is 2*x in each Gauss point:

    >>> import calfem.core as cfc
    >>> ex, ey = [0, 2, 2, 0, 1, 2, 1, 0], [0, 0, 2, 2, 0, 1, 2, 1]
    >>> D = [[2, 0], [0, 2]]
    >>> es, et, eci = cfc.flw2i8s(ex, ey, [1, 2], D, [0, 4, 4, 0, 1, 4, 1, 0])
    >>> print(eci[:, 0].round(3))
    [0.423 1.577 0.423 1.577]
    >>> print(et[:, 0].round(3))
    [0.845 3.155 0.845 3.155]
    """
    t, ir = _values(ep, "ep", "t, ir")
    D = _matrix(D, "D", 2)
    coords = np.array([_values(ex, "ex", 8), _values(ey, "ey", 8)]).T
    ed = _rows(ed, "ed", 8)    # One row for each solution

    points = gauss_points(ir, 2)
    ngp = len(points)
    es = np.zeros((len(ed)*ngp, 2))
    et = np.zeros((len(ed)*ngp, 2))
    eci = np.zeros((ngp, 2))

    for i, (xsi, eta, w) in enumerate(points):
        # Shape functions and their derivatives with respect to xsi and eta
        N = np.array([[
            -(1-xsi)*(1-eta)*(1+xsi+eta)/4,
            -(1+xsi)*(1-eta)*(1-xsi+eta)/4,
            -(1+xsi)*(1+eta)*(1-xsi-eta)/4,
            -(1-xsi)*(1+eta)*(1+xsi-eta)/4,
            (1-xsi**2)*(1-eta)/2,
            (1+xsi)*(1-eta**2)/2,
            (1-xsi**2)*(1+eta)/2,
            (1-xsi)*(1-eta**2)/2
        ]])
        dNr = np.array([
            [(1-eta)*(2*xsi+eta)/4, (1-eta)*(2*xsi-eta)/4,
             (1+eta)*(2*xsi+eta)/4, (1+eta)*(2*xsi-eta)/4,
             -xsi*(1-eta), (1-eta**2)/2, -xsi*(1+eta), -(1-eta**2)/2],
            [(1-xsi)*(2*eta+xsi)/4, (1+xsi)*(2*eta-xsi)/4,
             (1+xsi)*(2*eta+xsi)/4, (1-xsi)*(2*eta-xsi)/4,
             -(1-xsi**2)/2, -eta*(1+xsi), (1-xsi**2)/2, -eta*(1-xsi)]
        ])

        JT = dNr @ coords
        detJ = np.linalg.det(JT)
        if detJ <= 0:
            raise ValueError(_DETJ_ERROR)

        # Derivatives with respect to x and y
        B = np.linalg.inv(JT) @ dNr

        eci[i] = N @ coords
        for j, a in enumerate(ed):
            et[j*ngp + i] = B @ a
            es[j*ngp + i] = -D @ B @ a

    return es, et, eci


def flw3i8e(ex, ey, ez, ep, D, eq=None):
    """
    Compute the element conductivity matrix for an 8 node isoparametric heat flow element
    in 3D.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/flw3i8e.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, ..., x8]. First the bottom face
        counterclockwise, then the nodes above them in the top face.
    ey : array_like
        Element node y-coordinates [y1, ..., y8].
    ez : array_like
        Element node z-coordinates [z1, ..., z8].
    ep : int or array_like
        Number of Gauss points ir in each direction: 2 or 3.
    D : array_like
        Conductivity [[kxx, kxy, kxz], [kyx, kyy, kyz], [kzx, kzy, kzz]].
    eq : float or array_like, optional
        Heat supply per unit volume.

    Returns
    -------
    Ke : ndarray
        Element conductivity matrix, shape (8, 8).
    fe : ndarray, optional
        Element load vector, shape (8, 1), if eq is given.

    Raises
    ------
    ValueError
        If the nodes are numbered clockwise, the element is too distorted, ir is
        not allowed, or eq has more than one value.

    See Also
    --------
    flw3i8s : Heat flow and gradients in the element.

    Examples
    --------
    A cube with side 2. Each node gets an eighth of the heat 3*8:

    >>> import calfem.core as cfc
    >>> ex, ey = [0, 2, 2, 0, 0, 2, 2, 0], [0, 0, 2, 2, 0, 0, 2, 2]
    >>> ez = [0, 0, 0, 0, 2, 2, 2, 2]
    >>> D = [[3, 0, 0], [0, 3, 0], [0, 0, 3]]
    >>> Ke, fe = cfc.flw3i8e(ex, ey, ez, 2, D, 3)
    >>> print(fe.T.round(3))
    [[3. 3. 3. 3. 3. 3. 3. 3.]]
    >>> print(Ke[0, 0].round(3))
    2.0
    """
    ir = np.ravel(ep)[0]
    if ir == 1:
        raise ValueError("ir must be 2 or 3, but is 1")
    D = _matrix(D, "D", 3)
    q = 0.0 if eq is None else _one_value(eq, "eq")
    coords = np.array([_values(ex, "ex", 8), _values(ey, "ey", 8), _values(ez, "ez", 8)]).T

    Ke = np.zeros((8, 8))
    fe = np.zeros((8, 1))

    for xsi, eta, zet, w in gauss_points(ir, 3):
        # Shape functions and their derivatives with respect to xsi, eta and zet
        N = np.array([[
            (1-xsi)*(1-eta)*(1-zet), (1+xsi)*(1-eta)*(1-zet),
            (1+xsi)*(1+eta)*(1-zet), (1-xsi)*(1+eta)*(1-zet),
            (1-xsi)*(1-eta)*(1+zet), (1+xsi)*(1-eta)*(1+zet),
            (1+xsi)*(1+eta)*(1+zet), (1-xsi)*(1+eta)*(1+zet)
        ]])/8
        dNr = np.array([
            [-(1-eta)*(1-zet),  (1-eta)*(1-zet),  (1+eta)*(1-zet), -(1+eta)*(1-zet),
             -(1-eta)*(1+zet),  (1-eta)*(1+zet),  (1+eta)*(1+zet), -(1+eta)*(1+zet)],
            [-(1-xsi)*(1-zet), -(1+xsi)*(1-zet),  (1+xsi)*(1-zet),  (1-xsi)*(1-zet),
             -(1-xsi)*(1+zet), -(1+xsi)*(1+zet),  (1+xsi)*(1+zet),  (1-xsi)*(1+zet)],
            [-(1-xsi)*(1-eta), -(1+xsi)*(1-eta), -(1+xsi)*(1+eta), -(1-xsi)*(1+eta),
              (1-xsi)*(1-eta),  (1+xsi)*(1-eta),  (1+xsi)*(1+eta),  (1-xsi)*(1+eta)]
        ])/8

        JT = dNr @ coords
        detJ = np.linalg.det(JT)
        if detJ <= 0:
            raise ValueError(_DETJ_ERROR)

        # Derivatives with respect to x, y and z
        B = np.linalg.inv(JT) @ dNr

        Ke += B.T @ D @ B * detJ*w
        fe += N.T * q * detJ*w

    if eq is None:
        return Ke
    return Ke, fe


def flw3i8s(ex, ey, ez, ep, D, ed):
    """
    Compute the heat flow and temperature gradient in an 8 node isoparametric heat flow
    element in 3D.

    es has ngp rows for each row in ed, where ngp is the number of Gauss points.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/flw3i8s.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, ..., x8]. First the bottom face
        counterclockwise, then the nodes above them in the top face.
    ey : array_like
        Element node y-coordinates [y1, ..., y8].
    ez : array_like
        Element node z-coordinates [z1, ..., z8].
    ep : int or array_like
        Number of Gauss points ir in each direction: 2 or 3.
    D : array_like
        Conductivity [[kxx, kxy, kxz], [kyx, kyy, kyz], [kzx, kzy, kzz]].
    ed : array_like
        Temperatures in the nodes [T1, ..., T8], or one such row for each
        solution, for example each time step.

    Returns
    -------
    es : ndarray
        Heat flow [qx, qy, qz] per unit area in each Gauss point, shape (ngp, 3).
    et : ndarray
        Temperature gradient [dT/dx, dT/dy, dT/dz] in each Gauss point, same
        shape as es.
    eci : ndarray
        Coordinates of the Gauss points [x, y, z], shape (ngp, 3).

    Raises
    ------
    ValueError
        If the nodes are numbered clockwise, the element is too distorted, or ir is
        not allowed.

    See Also
    --------
    flw3i8e : Conductivity matrix of the element.

    Examples
    --------
    The temperature is T = x + 3*y + 2*z and the conductivity is 2. The flow in the
    first of the 8 Gauss points:

    >>> import calfem.core as cfc
    >>> ex, ey = [0, 2, 2, 0, 0, 2, 2, 0], [0, 0, 2, 2, 0, 0, 2, 2]
    >>> ez = [0, 0, 0, 0, 2, 2, 2, 2]
    >>> D = [[2, 0, 0], [0, 2, 0], [0, 0, 2]]
    >>> ed = [0, 2, 8, 6, 4, 6, 12, 10]
    >>> es, et, eci = cfc.flw3i8s(ex, ey, ez, 2, D, ed)
    >>> print(es.shape)
    (8, 3)
    >>> print(es[0].round(3))
    [-2. -6. -4.]
    """
    ir = np.ravel(ep)[0]
    if ir == 1:
        raise ValueError("ir must be 2 or 3, but is 1")
    D = _matrix(D, "D", 3)
    coords = np.array([_values(ex, "ex", 8), _values(ey, "ey", 8), _values(ez, "ez", 8)]).T
    ed = _rows(ed, "ed", 8)    # One row for each solution

    points = gauss_points(ir, 3)
    ngp = len(points)
    es = np.zeros((len(ed)*ngp, 3))
    et = np.zeros((len(ed)*ngp, 3))
    eci = np.zeros((ngp, 3))

    for i, (xsi, eta, zet, w) in enumerate(points):
        # Shape functions and their derivatives with respect to xsi, eta and zet
        N = np.array([[
            (1-xsi)*(1-eta)*(1-zet), (1+xsi)*(1-eta)*(1-zet),
            (1+xsi)*(1+eta)*(1-zet), (1-xsi)*(1+eta)*(1-zet),
            (1-xsi)*(1-eta)*(1+zet), (1+xsi)*(1-eta)*(1+zet),
            (1+xsi)*(1+eta)*(1+zet), (1-xsi)*(1+eta)*(1+zet)
        ]])/8
        dNr = np.array([
            [-(1-eta)*(1-zet),  (1-eta)*(1-zet),  (1+eta)*(1-zet), -(1+eta)*(1-zet),
             -(1-eta)*(1+zet),  (1-eta)*(1+zet),  (1+eta)*(1+zet), -(1+eta)*(1+zet)],
            [-(1-xsi)*(1-zet), -(1+xsi)*(1-zet),  (1+xsi)*(1-zet),  (1-xsi)*(1-zet),
             -(1-xsi)*(1+zet), -(1+xsi)*(1+zet),  (1+xsi)*(1+zet),  (1-xsi)*(1+zet)],
            [-(1-xsi)*(1-eta), -(1+xsi)*(1-eta), -(1+xsi)*(1+eta), -(1-xsi)*(1+eta),
              (1-xsi)*(1-eta),  (1+xsi)*(1-eta),  (1+xsi)*(1+eta),  (1-xsi)*(1+eta)]
        ])/8

        JT = dNr @ coords
        detJ = np.linalg.det(JT)
        if detJ <= 0:
            raise ValueError(_DETJ_ERROR)

        # Derivatives with respect to x, y and z
        B = np.linalg.inv(JT) @ dNr

        eci[i] = N @ coords
        for j, a in enumerate(ed):
            et[j*ngp + i] = B @ a
            es[j*ngp + i] = -D @ B @ a

    return es, et, eci


def plante(ex, ey, ep, D, eq=None):
    """
    Calculate the stiffness matrix for a triangular plane stress or plane strain element.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/plante.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2, x3], counterclockwise.
    ey : array_like
        Element node y-coordinates [y1, y2, y3].
    ep : array_like
        Element properties [ptype, t], where ptype is 1 for plane stress and
        2 for plane strain, and t is the thickness.
    D : array_like
        Constitutive matrix from hooke, 3x3, or 4x4 or 6x6 with sigz included.
    eq : array_like, optional
        Body force [bx, by], force per unit volume.

    Returns
    -------
    Ke : ndarray
        Element stiffness matrix, shape (6, 6).
    fe : ndarray, optional
        Element load vector, shape (6, 1), if eq is given.

    Raises
    ------
    ValueError
        If the nodes are numbered clockwise, or ptype is not 1 or 2.

    See Also
    --------
    plants : Stresses and strains in the element.
    plantf : Internal forces from the stresses.

    Examples
    --------
    A triangle with area 0.5, thickness 1 and weight 6 per unit volume. Each node
    carries a third of the total weight 3:

    >>> import calfem.core as cfc
    >>> ex = [0, 1, 0]
    >>> ey = [0, 0, 1]
    >>> D = cfc.hooke(1, 8, 0)
    >>> Ke, fe = cfc.plante(ex, ey, [1, 1], D, [0, -6])
    >>> print(Ke)
    [[ 6.  2. -4. -2. -2.  0.]
     [ 2.  6.  0. -2. -2. -4.]
     [-4.  0.  4.  0.  0.  0.]
     [-2. -2.  0.  2.  2.  0.]
     [-2. -2.  0.  2.  2.  0.]
     [ 0. -4.  0.  0.  0.  4.]]
    >>> print(fe.T)
    [[ 0. -1.  0. -1.  0. -1.]]
    """
    ptype, t = _values(ep, "ep", "ptype, t")
    D = _plane_D(D, ptype)

    x1, x2, x3 = _values(ex, "ex", "x1, x2, x3")
    y1, y2, y3 = _values(ey, "ey", "y1, y2, y3")

    # Area of the triangle
    A = 0.5*np.linalg.det([
        [1, x1, y1],
        [1, x2, y2],
        [1, x3, y3]
    ])
    if A <= 0:
        raise ValueError(_AREA_ERROR)

    # u and v at the nodes from u = c1 + c2*x + c3*y, v = c4 + c5*x + c6*y
    C = np.array([
        [1, x1, y1, 0,  0,  0],
        [0,  0,  0, 1, x1, y1],
        [1, x2, y2, 0,  0,  0],
        [0,  0,  0, 1, x2, y2],
        [1, x3, y3, 0,  0,  0],
        [0,  0,  0, 1, x3, y3]
    ])

    # Strains epsx, epsy and gamxy
    B = np.array([
        [0, 1, 0, 0, 0, 0],
        [0, 0, 0, 0, 0, 1],
        [0, 0, 1, 0, 1, 0]
    ]) @ np.linalg.inv(C)

    Ke = B.T @ D @ B * t*A

    if eq is None:
        return Ke

    bx, by = _values(eq, "eq", "bx, by")
    fe = t*A/3 * np.array([bx, by, bx, by, bx, by]).reshape(6, 1)

    return Ke, fe


def plants(ex, ey, ep, D, ed):
    """
    Calculate stresses and strains in a triangular plane stress or plane strain element.

    The shape of ex decides if the input is one or several elements.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/plants.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2, x3], or one such row per element.
    ey : array_like
        Element node y-coordinates [y1, y2, y3], or one such row per element.
    ep : array_like
        Element properties [ptype, t], where ptype is 1 for plane stress and
        2 for plane strain, and t is the thickness.
    D : array_like
        Constitutive matrix from hooke, 3x3, or 4x4 or 6x6 with sigz included.
    ed : array_like
        Displacements [u1, u2, ..., u6], or one such row per element.

    Returns
    -------
    es : ndarray
        Stresses, one row per element. A row is [sigx, sigy, tauxy] if D is
        3x3 and [sigx, sigy, sigz, tauxy] if D is 4x4. A 6x6 D adds two zeros.
    et : ndarray
        Strains, same shape as es. A row is [epsx, epsy, gamxy] or
        [epsx, epsy, epsz, gamxy].

    Raises
    ------
    ValueError
        If ptype is not 1 or 2, or the arrays do not have the same number of elements.

    See Also
    --------
    plante : Stiffness matrix of the element.
    plantf : Internal forces from the stresses.

    Examples
    --------
    Node 2 moves 0.1 in the x-direction, so the strain epsx is 0.1. In plane strain the
    4x4 D also gives the stress sigz:

    >>> import calfem.core as cfc
    >>> D = cfc.hooke(2, 10, 0.25)
    >>> es, et = cfc.plants([0, 1, 0], [0, 0, 1], [2, 1], D, [0, 0, 0.1, 0, 0, 0])
    >>> print(et.round(3))
    [[0.1 0.  0.  0. ]]
    >>> print(es.round(3))
    [[1.2 0.4 0.4 0. ]]
    """
    ptype = np.ravel(ep)[0]
    D = _matrix(D, "D", 3, 4, 6)
    Dm = _plane_D(D, ptype)
    ex, ey, ed = _element_rows(ex, ey, ed, 3, 6)

    nel = len(ex)
    es = np.zeros((nel, len(D)))
    et = np.zeros((nel, len(D)))

    for i in range(nel):
        x1, x2, x3 = ex[i]
        y1, y2, y3 = ey[i]

        # u and v at the nodes from u = c1 + c2*x + c3*y, v = c4 + c5*x + c6*y
        C = np.array([
            [1, x1, y1, 0,  0,  0],
            [0,  0,  0, 1, x1, y1],
            [1, x2, y2, 0,  0,  0],
            [0,  0,  0, 1, x2, y2],
            [1, x3, y3, 0,  0,  0],
            [0,  0,  0, 1, x3, y3]
        ])

        # Strains epsx, epsy and gamxy
        B = np.array([
            [0, 1, 0, 0, 0, 0],
            [0, 0, 0, 0, 0, 1],
            [0, 0, 1, 0, 1, 0]
        ]) @ np.linalg.inv(C)

        strain = B @ ed[i]
        stress = Dm @ B @ ed[i]

        if len(D) == 3:
            et[i] = strain
            es[i] = stress
        elif ptype == 1:
            # Plane stress: sigz = 0, and epsz follows from the stresses
            es[i, [0, 1, 3]] = stress
            et[i] = np.linalg.inv(D) @ es[i]
        else:
            # Plane strain: epsz = 0, and sigz follows from the strains
            et[i, [0, 1, 3]] = strain
            es[i] = D @ et[i]

    return es, et


def plantf(ex, ey, ep, es):
    """
    Compute the internal forces in a triangular plane stress or plane strain element.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/plantf.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2, x3], counterclockwise.
    ey : array_like
        Element node y-coordinates [y1, y2, y3].
    ep : array_like
        Element properties [ptype, t], where ptype is 1 for plane stress and
        2 for plane strain, and t is the thickness.
    es : array_like
        Stresses from plants, [sigx, sigy, tauxy] or [sigx, sigy, sigz, tauxy].

    Returns
    -------
    fe : ndarray
        Internal forces [[f1], [f2], ..., [f6]], shape (6, 1).

    Raises
    ------
    ValueError
        If the nodes are numbered clockwise, ptype is not 1 or 2, or es does
        not have 3 or 4 values.

    See Also
    --------
    plants : Stresses and strains in the element.
    plante : Stiffness matrix of the element.

    Examples
    --------
    The stress sigx = 4 on the vertical side with length 1 and thickness 1 gives the
    force -4, shared by nodes 1 and 3. Node 2 balances them:

    >>> import calfem.core as cfc
    >>> fe = cfc.plantf([0, 1, 0], [0, 0, 1], [1, 1], [4, 0, 0])
    >>> print(fe[0::2].T)
    [[-2.  2.  0.]]
    """
    ptype, t = _values(ep, "ep", "ptype, t")
    if ptype not in (1, 2):
        raise ValueError("ptype must be 1 (plane stress) or 2 (plane strain), but is %s" % ptype)

    stress = np.asarray(es, dtype=float).reshape(-1)
    if stress.size == 4:
        stress = stress[[0, 1, 3]]    # sigz does no work in the plane
    elif stress.size != 3:
        raise ValueError("es must contain 3 or 4 stress components")

    x1, x2, x3 = _values(ex, "ex", "x1, x2, x3")
    y1, y2, y3 = _values(ey, "ey", "y1, y2, y3")

    # Area of the triangle
    A = 0.5*np.linalg.det([
        [1, x1, y1],
        [1, x2, y2],
        [1, x3, y3]
    ])
    if A <= 0:
        raise ValueError(_AREA_ERROR)

    # u and v at the nodes from u = c1 + c2*x + c3*y, v = c4 + c5*x + c6*y
    C = np.array([
        [1, x1, y1, 0,  0,  0],
        [0,  0,  0, 1, x1, y1],
        [1, x2, y2, 0,  0,  0],
        [0,  0,  0, 1, x2, y2],
        [1, x3, y3, 0,  0,  0],
        [0,  0,  0, 1, x3, y3]
    ])

    # Strains epsx, epsy and gamxy
    B = np.array([
        [0, 1, 0, 0, 0, 0],
        [0, 0, 0, 0, 0, 1],
        [0, 0, 1, 0, 1, 0]
    ]) @ np.linalg.inv(C)

    return B.T @ stress.reshape(3, 1) * t*A


def platre(ex, ey, ep, D, eq=None):
    """
    Calculate the stiffness matrix for a rectangular plate element.

    The sides of the element must be parallel to the x- and y-axis. The degrees of freedom
    in each node are the deflection and the rotations about the x- and y-axis.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/platre.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2, x3, x4], counterclockwise from the lower
        left corner.
    ey : array_like
        Element node y-coordinates [y1, y2, y3, y4].
    ep : float or array_like
        Thickness t.
    D : array_like
        Constitutive matrix for plane stress from hooke, 3x3, with D13 = D23 = 0.
    eq : float or array_like, optional
        Load qz per unit area.

    Returns
    -------
    Ke : ndarray
        Element stiffness matrix, shape (12, 12).
    fe : ndarray, optional
        Element load vector, shape (12, 1), if eq is given.

    Raises
    ------
    ValueError
        If the element is not a rectangle with sides parallel to the axes, the nodes
        are in the wrong order, D13 or D23 is not zero, or eq has more than one
        value.

    See Also
    --------
    hooke : Constitutive matrix D.

    Examples
    --------
    A square with side 2 and the load 3. Each node carries a quarter of the total load 12
    and two moments:

    >>> import calfem.core as cfc
    >>> ex, ey = [0, 2, 2, 0], [0, 0, 2, 2]
    >>> D = cfc.hooke(1, 12, 0)
    >>> Ke, fe = cfc.platre(ex, ey, 1, D, 3)
    >>> print(Ke.shape)
    (12, 12)
    >>> print(fe.reshape(4, 3))
    [[ 3.  1. -1.]
     [ 3.  1.  1.]
     [ 3. -1.  1.]
     [ 3. -1. -1.]]
    """
    x1, x2, x3, x4 = _values(ex, "ex", "x1, x2, x3, x4")
    y1, y2, y3, y4 = _values(ey, "ey", "y1, y2, y3, y4")
    t = np.ravel(ep)[0]

    # Length of the sides
    Lx = x3 - x1
    Ly = y3 - y1

    tol = 1e-6*max(abs(Lx), abs(Ly))
    if not np.allclose([x4 - x1, x3 - x2, y2 - y1, y4 - y3], 0, atol=tol) or Lx*Ly <= 0:
        raise ValueError("ex, ey: the element must be a rectangle with sides parallel to the x- and "
                         "y-axis. Number the nodes counterclockwise from the lower left corner")

    # Bending stiffness of the plate
    D = t**3/12*_matrix(D, "D", 3)
    D11, D22, D12, D33 = D[0, 0], D[1, 1], D[0, 1], D[2, 2]

    if np.abs(D[[0, 1, 2, 2], [2, 2, 0, 1]]).max() > 1e-9*np.abs(D).max():
        raise ValueError("D must have D13 = D23 = 0, which the closed formula assumes")

    # The integral of B.T @ D @ B in the manual, calculated by hand, has only these
    # 21 different terms. tests/test_platre.py compares it with Gauss points
    A1 = Ly/(Lx**3)
    A2 = Lx/(Ly**3)
    A3 = 1/Lx/Ly
    A4 = Ly/(Lx**2)
    A5 = Lx/(Ly**2)
    A6 = 1/Lx
    A7 = 1/Ly
    A8 = Ly/Lx
    A9 = Lx/Ly

    C1 = 4*A1*D11 + 4*A2*D22 + 2*A3*D12 + 5.6*A3*D33
    C2 = -4*A1*D11 + 2*A2*D22 - 2*A3*D12 - 5.6*A3*D33
    C3 = 2*A1*D11 - 4*A2*D22 - 2*A3*D12 - 5.6*A3*D33
    C4 = -2*A1*D11 - 2*A2*D22 + 2*A3*D12 + 5.6*A3*D33
    C5 = 2*A5*D22 + A6*D12 + 0.4*A6*D33
    C6 = 2*A4*D11 + A7*D12 + 0.4*A7*D33

    C7 = 2*A5*D22 + 0.4*A6*D33
    C8 = 2*A4*D11 + 0.4*A7*D33
    C9 = A5*D22 - A6*D12 - 0.4*A6*D33
    C10 = A4*D11 - A7*D12 - 0.4*A7*D33
    C11 = A5*D22 - 0.4*A6*D33
    C12 = A4*D11 - 0.4*A7*D33

    C13 = 4/3.*A9*D22 + 8/15.*A8*D33
    C14 = 4/3.*A8*D11 + 8/15.*A9*D33
    C15 = 2/3.*A9*D22 - 8/15.*A8*D33
    C16 = 2/3.*A8*D11 - 8/15.*A9*D33
    C17 = 2/3.*A9*D22 - 2/15.*A8*D33
    C18 = 2/3.*A8*D11 - 2/15.*A9*D33
    C19 = 1/3.*A9*D22 + 2/15.*A8*D33
    C20 = 1/3.*A8*D11 + 2/15.*A9*D33
    C21 = D12

    # Upper half of the matrix
    Keq = np.zeros((12, 12))
    Keq[0, 0:] = C1, C5, -C6, C2, C9, -C8, C4, C11, -C12, C3, C7, -C10
    Keq[1, 1:] = C13, -C21, C9, C15, 0, -C11, C19, 0, -C7, C17, 0
    Keq[2, 2:] = C14, C8, 0, C18, C12, 0, C20, -C10, 0, C16
    Keq[3, 3:] = C1, C5, C6, C3, C7, C10, C4, C11, C12
    Keq[4, 4:] = C13, C21, -C7, C17, 0, -C11, C19, 0
    Keq[5, 5:] = C14, C10, 0, C16, -C12, 0, C20
    Keq[6, 6:] = C1, -C5, C6, C2, -C9, C8
    Keq[7, 7:] = C13, -C21, -C9, C15, 0
    Keq[8, 8:] = C14, -C8, 0, C18
    Keq[9, 9:] = C1, -C5, -C6
    Keq[10, 10:] = C13, C21
    Keq[11, 11] = C14

    # The matrix is symmetric
    Keq = Keq + Keq.T - np.diag(np.diag(Keq))

    if eq is None:
        return Keq

    q = _one_value(eq, "eq")

    # Each node carries a quarter of the load, and moments from the clamped edges
    R1 = q*Lx*Ly/4
    R2 = q*Lx*Ly**2/24
    R3 = q*Ly*Lx**2/24

    feq = np.array([R1, R2, -R3, R1, R2, R3, R1, -R2, R3, R1, -R2, -R3]).reshape(12, 1)

    return Keq, feq


def planqe(ex, ey, ep, D, eq=None):
    """
    Calculate the stiffness matrix for a quadrilateral plane stress or plane strain element.

    The element is made of four triangles that meet in the middle.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/planqe.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2, x3, x4], counterclockwise.
    ey : array_like
        Element node y-coordinates [y1, y2, y3, y4].
    ep : array_like
        Element properties [ptype, t], where ptype is 1 for plane stress and
        2 for plane strain, and t is the thickness.
    D : array_like
        Constitutive matrix from hooke, 3x3, or 4x4 or 6x6 with sigz included.
    eq : array_like, optional
        Body force [bx, by], force per unit volume.

    Returns
    -------
    Ke : ndarray
        Element stiffness matrix, shape (8, 8).
    fe : ndarray, optional
        Element load vector, shape (8, 1), if eq is given.

    Raises
    ------
    ValueError
        If the nodes are numbered clockwise, or ptype is not 1 or 2.

    See Also
    --------
    planqs : Stresses and strains in the element.
    plante : The triangles in the element.

    Examples
    --------
    A square with side 2, thickness 1 and weight 3 per unit volume. Each node carries a
    quarter of the total weight 12. The small horizontal forces add up to zero:

    >>> import calfem.core as cfc
    >>> ex, ey = [0, 2, 2, 0], [0, 0, 2, 2]
    >>> D = cfc.hooke(1, 8, 0)
    >>> Ke, fe = cfc.planqe(ex, ey, [1, 1], D, [0, -3])
    >>> print(Ke[0].round(3))
    [ 4.333  1.    -2.333 -1.    -1.667 -1.    -0.333  1.   ]
    >>> print(fe.T.round(3))
    [[-0.333 -3.     0.333 -3.    -0.333 -3.     0.333 -3.   ]]
    """
    b = [0.0, 0.0] if eq is None else eq

    # Four triangles that meet in an extra node 5 in the middle
    ex = _values(ex, "ex", 4)
    ex = np.append(ex, np.mean(ex))
    ey = _values(ey, "ey", 4)
    ey = np.append(ey, np.mean(ey))
    triangles = np.array([[1, 2, 5], [2, 3, 5], [3, 4, 5], [4, 1, 5]])
    edof = np.array([
        [1, 2, 3, 4, 9, 10],
        [3, 4, 5, 6, 9, 10],
        [5, 6, 7, 8, 9, 10],
        [7, 8, 1, 2, 9, 10]
    ])

    K = np.zeros((10, 10))
    f = np.zeros((10, 1))

    for nodes, dofs in zip(triangles, edof):
        i = nodes - 1
        Kt, ft = plante(ex[i], ey[i], ep, D, b)
        K, f = assem(dofs, K, Kt, f, ft)

    # Remove node 5
    Ke, fe = statcon(K, f, np.array([9, 10]))

    if eq is None:
        return Ke
    return Ke, fe


def planqs(ex, ey, ep, D, ed, eq=None):
    """
    Calculate stresses and strains in a quadrilateral plane stress or plane strain element.

    The result is the mean value of the four triangles in the element.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/planqs.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2, x3, x4], counterclockwise.
    ey : array_like
        Element node y-coordinates [y1, y2, y3, y4].
    ep : array_like
        Element properties [ptype, t], where ptype is 1 for plane stress and
        2 for plane strain, and t is the thickness.
    D : array_like
        Constitutive matrix from hooke, 3x3, or 4x4 or 6x6 with sigz included.
    ed : array_like
        Displacements [u1, u2, ..., u8].
    eq : array_like, optional
        Body force [bx, by], force per unit volume.

    Returns
    -------
    es : ndarray
        Stresses, one row. A row is [sigx, sigy, tauxy] if D is
        3x3 and [sigx, sigy, sigz, tauxy] if D is 4x4. A 6x6 D adds two zeros.
    et : ndarray
        Strains, same shape as es. A row is [epsx, epsy, gamxy] or
        [epsx, epsy, epsz, gamxy].

    Raises
    ------
    ValueError
        If the nodes are numbered clockwise, ptype is not 1 or 2, or ex, ey or
        ed has the wrong number of values.

    See Also
    --------
    planqe : Stiffness matrix of the element.

    Examples
    --------
    A square with side 2 is stretched 0.2 in the x-direction, so epsx is 0.1.
    The stresses are sigx, sigy and sigz:

    >>> import calfem.core as cfc
    >>> ex, ey = [0, 2, 2, 0], [0, 0, 2, 2]
    >>> D = cfc.hooke(2, 10, 0.25)
    >>> ed = [0, 0, 0.2, 0, 0.2, 0, 0, 0]
    >>> es, et = cfc.planqs(ex, ey, [2, 1], D, ed)
    >>> print(et[0, 0].round(3))
    0.1
    >>> print(es[0, :3].round(3))
    [1.2 0.4 0.4]
    """
    b = [0.0, 0.0] if eq is None else eq
    ed = _values(ed, "ed", 8)

    # Four triangles that meet in an extra node 5 in the middle
    ex = _values(ex, "ex", 4)
    ex = np.append(ex, np.mean(ex))
    ey = _values(ey, "ey", 4)
    ey = np.append(ey, np.mean(ey))
    triangles = np.array([[1, 2, 5], [2, 3, 5], [3, 4, 5], [4, 1, 5]])
    edof = np.array([
        [1, 2, 3, 4, 9, 10],
        [3, 4, 5, 6, 9, 10],
        [5, 6, 7, 8, 9, 10],
        [7, 8, 1, 2, 9, 10]
    ])

    K = np.zeros((10, 10))
    f = np.zeros((10, 1))

    for nodes, dofs in zip(triangles, edof):
        i = nodes - 1
        Kt, ft = plante(ex[i], ey[i], ep, D, b)
        K, f = assem(dofs, K, Kt, f, ft)

    # The displacements in node 5 when nodes 1-4 have the displacements in ed
    a, r = solveq(K, f, np.arange(1, 9), ed, check=False)

    # Mean value of the four triangles, weighted with their areas
    es = np.zeros((1, len(D)))
    et = np.zeros((1, len(D)))
    A = 0.0

    for nodes, dofs in zip(triangles, edof):
        i = nodes - 1
        At = 0.5*np.linalg.det(np.column_stack((np.ones(3), ex[i], ey[i])))
        est, ett = plants(ex[i], ey[i], ep, D, a[dofs - 1])
        es += est*At
        et += ett*At
        A += At

    return es/A, et/A


def plani4e(ex, ey, ep, D, eq=None):
    """
    Calculate the stiffness matrix for a 4 node isoparametric plane stress or plane strain
    element.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/plani4e.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2, x3, x4], counterclockwise.
    ey : array_like
        Element node y-coordinates [y1, y2, y3, y4].
    ep : array_like
        Element properties [ptype, t, ir], where ptype is 1 for plane stress and
        2 for plane strain, t is the thickness and ir is the number of Gauss points
        in each direction: 1, 2 or 3.
    D : array_like
        Constitutive matrix from hooke, 3x3, or 4x4 or 6x6 with sigz included.
    eq : array_like, optional
        Body force [bx, by], force per unit volume.

    Returns
    -------
    Ke : ndarray
        Element stiffness matrix, shape (8, 8).
    fe : ndarray, optional
        Element load vector, shape (8, 1), if eq is given.

    Raises
    ------
    ValueError
        If the nodes are numbered clockwise, the element is too distorted, or ptype or
        ir is not allowed.

    See Also
    --------
    plani4s : Stresses and strains in the element.

    Examples
    --------
    A square with side 2, thickness 1 and weight 3 per unit volume. Each node carries a
    quarter of the total weight 12:

    >>> import calfem.core as cfc
    >>> ex, ey = [0, 2, 2, 0], [0, 0, 2, 2]
    >>> D = cfc.hooke(2, 21.6, 0.2)
    >>> Ke, fe = cfc.plani4e(ex, ey, [2, 1, 2], D, [0, -3])
    >>> print(Ke[0].round(3))
    [11.    3.75 -6.5  -0.75 -5.5  -3.75  1.    0.75]
    >>> print(fe.T.round(3))
    [[ 0. -3.  0. -3.  0. -3.  0. -3.]]
    """
    ptype, t, ir = _values(ep, "ep", "ptype, t, ir")
    D = _plane_D(D, ptype)
    b = np.zeros((2, 1)) if eq is None else _values(eq, "eq", 2).reshape(2, 1)
    coords = np.array([_values(ex, "ex", 4), _values(ey, "ey", 4)]).T

    Ke = np.zeros((8, 8))
    fe = np.zeros((8, 1))

    for xsi, eta, w in gauss_points(ir, 2):
        # Shape functions and their derivatives with respect to xsi and eta
        Ni = np.array([
            (1-xsi)*(1-eta), (1+xsi)*(1-eta),
            (1+xsi)*(1+eta), (1-xsi)*(1+eta)
        ])/4
        dNr = np.array([
            [-(1-eta),   1-eta,  1+eta, -(1+eta)],
            [-(1-xsi), -(1+xsi), 1+xsi,   1-xsi ]
        ])/4

        JT = dNr @ coords
        detJ = np.linalg.det(JT)
        if detJ <= 0:
            raise ValueError(_DETJ_ERROR)

        # Derivatives with respect to x and y
        dNx = np.linalg.inv(JT) @ dNr

        # Strains epsx, epsy and gamxy
        B = np.zeros((3, 8))
        B[0, 0::2] = dNx[0]
        B[1, 1::2] = dNx[1]
        B[2, 0::2] = dNx[1]
        B[2, 1::2] = dNx[0]

        # Displacements in x and y
        N = np.zeros((2, 8))
        N[0, 0::2] = Ni
        N[1, 1::2] = Ni

        Ke += B.T @ D @ B * t*detJ*w
        fe += N.T @ b * t*detJ*w

    if eq is None:
        return Ke
    return Ke, fe


def plani4s(ex, ey, ep, D, ed):
    """
    Calculate stresses and strains in a 4 node isoparametric plane stress or plane strain
    element.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/plani4s.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, x2, x3, x4], counterclockwise.
    ey : array_like
        Element node y-coordinates [y1, y2, y3, y4].
    ep : array_like
        Element properties [ptype, t, ir], where ptype is 1 for plane stress and
        2 for plane strain, t is the thickness and ir is the number of Gauss points
        in each direction: 1, 2 or 3.
    D : array_like
        Constitutive matrix from hooke, 3x3, or 4x4 or 6x6 with sigz included.
    ed : array_like
        Displacements [u1, u2, ..., u8].

    Returns
    -------
    es : ndarray
        Stresses, one row per Gauss point. A row is [sigx, sigy, tauxy] if D is
        3x3 and [sigx, sigy, sigz, tauxy] if D is 4x4. A 6x6 D adds two zeros.
    et : ndarray
        Strains, same shape as es. A row is [epsx, epsy, gamxy] or
        [epsx, epsy, epsz, gamxy].
    eci : ndarray
        Coordinates of the Gauss points [x, y], shape (ngp, 2), where ngp is the
        number of Gauss points.

    Raises
    ------
    ValueError
        If the nodes are numbered clockwise, the element is too distorted, or ptype or
        ir is not allowed.

    See Also
    --------
    plani4e : Stiffness matrix of the element.

    Examples
    --------
    Bending of a square with side 2. The strain epsx varies with y and is zero in the
    middle, y = 1:

    >>> import calfem.core as cfc
    >>> ex, ey = [0, 2, 2, 0], [0, 0, 2, 2]
    >>> D = cfc.hooke(1, 10, 0)
    >>> ed = [0.1, 0, -0.1, 0, 0.1, 0, -0.1, 0]
    >>> es, et, eci = cfc.plani4s(ex, ey, [1, 1, 2], D, ed)
    >>> print(eci[:, 1].round(3))
    [0.423 0.423 1.577 1.577]
    >>> print(et[:, 0].round(3))
    [-0.058 -0.058  0.058  0.058]
    >>> print(es[:, 0].round(3))
    [-0.577 -0.577  0.577  0.577]
    """
    ptype, t, ir = _values(ep, "ep", "ptype, t, ir")
    D = _matrix(D, "D", 3, 4, 6)
    Dm = _plane_D(D, ptype)
    coords = np.array([_values(ex, "ex", 4), _values(ey, "ey", 4)]).T
    a = _values(ed, "ed", 8)

    points = gauss_points(ir, 2)
    ngp = len(points)
    es = np.zeros((ngp, 3))
    et = np.zeros((ngp, 3))
    eci = np.zeros((ngp, 2))

    for i, (xsi, eta, w) in enumerate(points):
        # Shape functions and their derivatives with respect to xsi and eta
        Ni = np.array([
            (1-xsi)*(1-eta), (1+xsi)*(1-eta),
            (1+xsi)*(1+eta), (1-xsi)*(1+eta)
        ])/4
        dNr = np.array([
            [-(1-eta),   1-eta,  1+eta, -(1+eta)],
            [-(1-xsi), -(1+xsi), 1+xsi,   1-xsi ]
        ])/4

        JT = dNr @ coords
        detJ = np.linalg.det(JT)
        if detJ <= 0:
            raise ValueError(_DETJ_ERROR)

        # Derivatives with respect to x and y
        dNx = np.linalg.inv(JT) @ dNr

        # Strains epsx, epsy and gamxy
        B = np.zeros((3, 8))
        B[0, 0::2] = dNx[0]
        B[1, 1::2] = dNx[1]
        B[2, 0::2] = dNx[1]
        B[2, 1::2] = dNx[0]

        eci[i] = Ni @ coords
        et[i] = B @ a
        es[i] = Dm @ B @ a

    if len(D) == 3:
        return es, et, eci

    # A larger D also gives sigz and epsz
    es_all = np.zeros((ngp, len(D)))
    et_all = np.zeros((ngp, len(D)))

    if ptype == 1:
        # Plane stress: sigz = 0, and the strains follow from the stresses
        es_all[:, [0, 1, 3]] = es
        et_all = es_all @ np.linalg.inv(D).T
    else:
        # Plane strain: epsz = 0, and the stresses follow from the strains
        et_all[:, [0, 1, 3]] = et
        es_all = et_all @ D.T

    return es_all, et_all, eci


def soli8e(ex, ey, ez, ep, D, eq=None):
    """
    Calculate the stiffness matrix for an 8 node isoparametric solid element.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/soli8e.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, ..., x8]. First the bottom face
        counterclockwise, then the nodes above them in the top face.
    ey : array_like
        Element node y-coordinates [y1, ..., y8].
    ez : array_like
        Element node z-coordinates [z1, ..., z8].
    ep : int or array_like
        Number of Gauss points ir in each direction: 1, 2 or 3.
    D : array_like
        Constitutive matrix from hooke, 6x6.
    eq : array_like, optional
        Body force [bx, by, bz], force per unit volume.

    Returns
    -------
    Ke : ndarray
        Element stiffness matrix, shape (24, 24).
    fe : ndarray, optional
        Element load vector, shape (24, 1), if eq is given.

    Raises
    ------
    ValueError
        If the nodes are numbered clockwise, the element is too distorted, or ir is
        not allowed.

    See Also
    --------
    soli8s : Stresses and strains in the element.

    Examples
    --------
    A cube with side 2 and weight 3 per unit volume. Each node carries an eighth of the
    total weight 24. The forces in the first two nodes:

    >>> import calfem.core as cfc
    >>> ex, ey = [0, 2, 2, 0, 0, 2, 2, 0], [0, 0, 2, 2, 0, 0, 2, 2]
    >>> ez = [0, 0, 0, 0, 2, 2, 2, 2]
    >>> D = cfc.hooke(4, 10, 0.25)
    >>> Ke, fe = cfc.soli8e(ex, ey, ez, 2, D, [0, 0, -3])
    >>> print(Ke.shape)
    (24, 24)
    >>> print(fe[:6].T.round(3))
    [[ 0.  0. -3.  0.  0. -3.]]

    History
    -------
    LAST MODIFIED: M Ristinmaa   1995-10-25
                   J Lindemann   2022-01-24 (Python version)
    """
    ir = np.ravel(ep)[0]
    D = _matrix(D, "D", 6)
    b = np.zeros((3, 1)) if eq is None else _values(eq, "eq", 3).reshape(3, 1)
    coords = np.array([_values(ex, "ex", 8), _values(ey, "ey", 8), _values(ez, "ez", 8)]).T

    Ke = np.zeros((24, 24))
    fe = np.zeros((24, 1))

    for xsi, eta, zet, w in gauss_points(ir, 3):
        # Shape functions and their derivatives with respect to xsi, eta and zet
        Ni = np.array([
            (1-xsi)*(1-eta)*(1-zet), (1+xsi)*(1-eta)*(1-zet),
            (1+xsi)*(1+eta)*(1-zet), (1-xsi)*(1+eta)*(1-zet),
            (1-xsi)*(1-eta)*(1+zet), (1+xsi)*(1-eta)*(1+zet),
            (1+xsi)*(1+eta)*(1+zet), (1-xsi)*(1+eta)*(1+zet)
        ])/8
        dNr = np.array([
            [-(1-eta)*(1-zet),  (1-eta)*(1-zet),  (1+eta)*(1-zet), -(1+eta)*(1-zet),
             -(1-eta)*(1+zet),  (1-eta)*(1+zet),  (1+eta)*(1+zet), -(1+eta)*(1+zet)],
            [-(1-xsi)*(1-zet), -(1+xsi)*(1-zet),  (1+xsi)*(1-zet),  (1-xsi)*(1-zet),
             -(1-xsi)*(1+zet), -(1+xsi)*(1+zet),  (1+xsi)*(1+zet),  (1-xsi)*(1+zet)],
            [-(1-xsi)*(1-eta), -(1+xsi)*(1-eta), -(1+xsi)*(1+eta), -(1-xsi)*(1+eta),
              (1-xsi)*(1-eta),  (1+xsi)*(1-eta),  (1+xsi)*(1+eta),  (1-xsi)*(1+eta)]
        ])/8

        JT = dNr @ coords
        detJ = np.linalg.det(JT)
        if detJ <= 0:
            raise ValueError(_DETJ_ERROR)

        # Derivatives with respect to x, y and z
        dNx = np.linalg.inv(JT) @ dNr

        # Strains epsx, epsy, epsz, gamxy, gamxz and gamyz
        B = np.zeros((6, 24))
        B[0, 0::3] = dNx[0]
        B[1, 1::3] = dNx[1]
        B[2, 2::3] = dNx[2]
        B[3, 0::3] = dNx[1]
        B[3, 1::3] = dNx[0]
        B[4, 0::3] = dNx[2]
        B[4, 2::3] = dNx[0]
        B[5, 1::3] = dNx[2]
        B[5, 2::3] = dNx[1]

        # Displacements in x, y and z
        N = np.zeros((3, 24))
        N[0, 0::3] = Ni
        N[1, 1::3] = Ni
        N[2, 2::3] = Ni

        Ke += B.T @ D @ B * detJ*w
        fe += N.T @ b * detJ*w

    if eq is None:
        return Ke
    return Ke, fe


def soli8s(ex, ey, ez, ep, D, ed):
    """
    Calculate stresses and strains in an 8 node isoparametric solid element.

    The return order was (et, es, eci) before version 4.0.

    Theory: https://calfem-python-manual.readthedocs.io/en/latest/soli8s.html

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates [x1, ..., x8]. First the bottom face
        counterclockwise, then the nodes above them in the top face.
    ey : array_like
        Element node y-coordinates [y1, ..., y8].
    ez : array_like
        Element node z-coordinates [z1, ..., z8].
    ep : int or array_like
        Number of Gauss points ir in each direction: 1, 2 or 3.
    D : array_like
        Constitutive matrix from hooke, 6x6.
    ed : array_like
        Displacements [u1, u2, ..., u24].

    Returns
    -------
    es : ndarray
        Stresses [sigx, sigy, sigz, tauxy, tauxz, tauyz] in each Gauss point, shape
        (ngp, 6), where ngp is the number of Gauss points.
    et : ndarray
        Strains [epsx, epsy, epsz, gamxy, gamxz, gamyz], same shape as es.
    eci : ndarray
        Coordinates of the Gauss points [x, y, z], shape (ngp, 3).

    Raises
    ------
    ValueError
        If the nodes are numbered clockwise, the element is too distorted, or ir is
        not allowed.

    See Also
    --------
    soli8e : Stiffness matrix of the element.

    Examples
    --------
    A cube with side 2, where the top face moves up 0.2, so epsz is 0.1 everywhere.
    The strain epsz and the stresses sigx, sigy and sigz in the first of the 8 Gauss
    points:

    >>> import calfem.core as cfc
    >>> ex, ey = [0, 2, 2, 0, 0, 2, 2, 0], [0, 0, 2, 2, 0, 0, 2, 2]
    >>> ez = [0, 0, 0, 0, 2, 2, 2, 2]
    >>> D = cfc.hooke(4, 10, 0.25)
    >>> ed = [0, 0, 0]*4 + [0, 0, 0.2]*4
    >>> es, et, eci = cfc.soli8s(ex, ey, ez, 2, D, ed)
    >>> print(es.shape)
    (8, 6)
    >>> print(et[0, 2].round(3))
    0.1
    >>> print(es[0, :3].round(3))
    [0.4 0.4 1.2]

    History
    -------
    LAST MODIFIED: M Ristinmaa   1995-10-25
                   J Lindemann   2022-02-23 (Python version)
    """
    ir = np.ravel(ep)[0]
    D = _matrix(D, "D", 6)
    coords = np.array([_values(ex, "ex", 8), _values(ey, "ey", 8), _values(ez, "ez", 8)]).T
    a = _values(ed, "ed", 24)

    points = gauss_points(ir, 3)
    ngp = len(points)
    es = np.zeros((ngp, 6))
    et = np.zeros((ngp, 6))
    eci = np.zeros((ngp, 3))

    for i, (xsi, eta, zet, w) in enumerate(points):
        # Shape functions and their derivatives with respect to xsi, eta and zet
        Ni = np.array([
            (1-xsi)*(1-eta)*(1-zet), (1+xsi)*(1-eta)*(1-zet),
            (1+xsi)*(1+eta)*(1-zet), (1-xsi)*(1+eta)*(1-zet),
            (1-xsi)*(1-eta)*(1+zet), (1+xsi)*(1-eta)*(1+zet),
            (1+xsi)*(1+eta)*(1+zet), (1-xsi)*(1+eta)*(1+zet)
        ])/8
        dNr = np.array([
            [-(1-eta)*(1-zet),  (1-eta)*(1-zet),  (1+eta)*(1-zet), -(1+eta)*(1-zet),
             -(1-eta)*(1+zet),  (1-eta)*(1+zet),  (1+eta)*(1+zet), -(1+eta)*(1+zet)],
            [-(1-xsi)*(1-zet), -(1+xsi)*(1-zet),  (1+xsi)*(1-zet),  (1-xsi)*(1-zet),
             -(1-xsi)*(1+zet), -(1+xsi)*(1+zet),  (1+xsi)*(1+zet),  (1-xsi)*(1+zet)],
            [-(1-xsi)*(1-eta), -(1+xsi)*(1-eta), -(1+xsi)*(1+eta), -(1-xsi)*(1+eta),
              (1-xsi)*(1-eta),  (1+xsi)*(1-eta),  (1+xsi)*(1+eta),  (1-xsi)*(1+eta)]
        ])/8

        JT = dNr @ coords
        detJ = np.linalg.det(JT)
        if detJ <= 0:
            raise ValueError(_DETJ_ERROR)

        # Derivatives with respect to x, y and z
        dNx = np.linalg.inv(JT) @ dNr

        # Strains epsx, epsy, epsz, gamxy, gamxz and gamyz
        B = np.zeros((6, 24))
        B[0, 0::3] = dNx[0]
        B[1, 1::3] = dNx[1]
        B[2, 2::3] = dNx[2]
        B[3, 0::3] = dNx[1]
        B[3, 1::3] = dNx[0]
        B[4, 0::3] = dNx[2]
        B[4, 2::3] = dNx[0]
        B[5, 1::3] = dNx[2]
        B[5, 2::3] = dNx[1]

        eci[i] = Ni @ coords
        et[i] = B @ a
        es[i] = D @ B @ a

    return es, et, eci


def edge2f(ex, ey, q):
    """
    Compute the element load vector for an evenly distributed load along an element side.

    The side has 2 nodes in the 3 and 4 node elements, and 3 nodes in the 6 and 8 node
    elements.

    Parameters
    ----------
    ex : array_like
        x-coordinates of the nodes on the side, [x1, x2] or [x1, x2, x3], where node 3 is
        between node 1 and 2.
    ey : array_like
        y-coordinates of the nodes, [y1, y2] or [y1, y2, y3].
    q : float or array_like
        Load per unit length, with one value for each dof in a node: [qx, qy] for plane
        stress and plane strain, and the supplied heat for heat flow. For a load per unit
        area, multiply by the thickness.

    Returns
    -------
    fe : ndarray
        Element load vector, shape (n, 1), where n is the number of dofs on the side.

    Raises
    ------
    ValueError
        If the side does not have 2 or 3 nodes.

    See Also
    --------
    calfem.utils.boundary_edof : Dofs of the element sides on a boundary.
    calfem.utils.apply_edge_load : The same load on a whole boundary, in one call.

    Examples
    --------
    A side with length 2 and the load 6 in the x-direction. The nodes get half each:

    >>> import calfem.core as cfc
    >>> fe = cfc.edge2f([1, 1], [0, 2], [6, 0])
    >>> print(fe.T.round(3))
    [[6. 0. 6. 0.]]

    In a side with 3 nodes, the node in the middle gets 4/6 of the load:

    >>> fe = cfc.edge2f([1, 1, 1], [0, 2, 1], [6, 0])
    >>> print(fe.T.round(3))
    [[2. 0. 2. 0. 8. 0.]]

    With one dof per node, the load is a number:

    >>> print(cfc.edge2f([1, 1], [0, 2], 6).T.round(3))
    [[6. 6.]]
    """
    q = np.array(q, dtype=float).reshape(-1, 1)
    coords = np.array([ex, ey], dtype=float).reshape(2, -1).T

    n_nodes = len(coords)
    n_dofs = len(q)         # dofs per node

    if n_nodes not in [2, 3]:
        raise ValueError("ex and ey must have 2 or 3 nodes, but have %d" % n_nodes)

    fe = np.zeros((n_nodes*n_dofs, 1))

    for xsi, w in gauss_points(n_nodes, 1):
        # Shape functions and their derivatives with respect to xsi
        if n_nodes == 2:
            Ni = np.array([1-xsi, 1+xsi])/2
            dNr = np.array([-1, 1])/2
        else:
            Ni = np.array([xsi*(xsi-1)/2, xsi*(xsi+1)/2, 1-xsi**2])
            dNr = np.array([xsi-1/2, xsi+1/2, -2*xsi])

        # Length along the side for a step in xsi
        detJ = np.linalg.norm(dNr @ coords)

        # One row for each dof in a node
        N = np.zeros((n_dofs, n_nodes*n_dofs))
        for i in range(n_dofs):
            N[i, i::n_dofs] = Ni

        fe += N.T @ q * detJ*w

    return fe


def assem(edof: ArrayLike, K: Union[NDArray[np.floating], csr_matrix, csc_matrix, lil_matrix], Ke: ArrayLike, f: Optional[ArrayLike] = None, fe: Optional[ArrayLike] = None) -> Union[NDArray[np.floating], Tuple[NDArray[np.floating], NDArray[np.floating]]]:
    """
    Assemble element matrices Ke (and fe) into the global stiffness matrix K (and global force vector f).

    The number in row i and column j in Ke is added to K in the row and the column given by
    dofs i and j in edof.

    K and f are changed. The exceptions are lists and the sparse types csr_matrix and
    csc_matrix, where only the returned K is changed. Writing K = assem(edof, K, Ke) works
    for all types. Use lil_matrix for a sparse K.

    Parameters
    ----------
    edof : array_like
        Dof numbers of the element, where the first dof is 1. With several rows, Ke and fe
        are added for the element in each row.
    K : array_like or sparse matrix
        The global stiffness matrix, with decimal numbers, for example np.zeros((8, 8)).
    Ke : array_like
        Element stiffness matrix, with one row and one column for each dof in the element.
    f : array_like, optional
        The global force vector, as a column or with one dimension.
    fe : array_like, optional
        Element force vector, with one number for each dof in the element.

    Returns
    -------
    K : ndarray or sparse matrix
        The updated global stiffness matrix.
    f : ndarray, optional
        The updated global force vector, if f is provided.

    Raises
    ------
    ValueError
        If edof has a dof that is not in K, Ke or fe does not have the size given by edof,
        K or f has integers, or fe is given without f.

    See Also
    --------
    calfem.utils.disp_matrix : Display K, with the numbers that the element is added to.

    Examples
    --------
    >>> import numpy as np
    >>> import calfem.core as cfc
    >>> K = np.zeros((3, 3))
    >>> K = cfc.assem([1, 2], K, cfc.spring1e(10.0))
    >>> K = cfc.assem([2, 3], K, cfc.spring1e(20.0))
    >>> print(K)
    [[ 10. -10.   0.]
     [-10.  30. -20.]
     [  0. -20.  20.]]
    """
    edof = np.atleast_2d(edof)
    Ke = np.atleast_2d(Ke)
    n = edof.shape[1]           # number of dofs in the element

    if not issparse(K):
        K = np.asanyarray(K)
    elif K.format not in ("lil", "dok"):
        K = K.tolil()           # a type where single numbers can be changed

    if K.ndim != 2 or K.shape[0] != K.shape[1]:
        raise ValueError("K must be a square matrix, but has the shape %s" % (K.shape,))
    if K.dtype.kind not in "fc":
        raise ValueError("K has integers, so decimals would be lost. Create it with "
                         "np.zeros((%d, %d))" % K.shape)
    if edof.dtype.kind not in "iu":
        raise ValueError("edof must have integers")
    if edof.size > 0 and edof.min() < 1:
        raise ValueError("edof has dof %d, but the first dof is 1" % edof.min())
    if edof.size > 0 and edof.max() > K.shape[0]:
        raise ValueError("edof has dof %d, but K has only %d rows" % (edof.max(), K.shape[0]))
    if Ke.shape != (n, n):
        raise ValueError("Ke must have the shape (%d, %d), since edof has %d dofs for the element, "
                         "but has the shape %s" % (n, n, n, Ke.shape))

    if fe is not None:
        if f is None:
            raise ValueError("f must be given together with fe")
        f = np.asanyarray(f)
        fe = np.asarray(fe).flatten()
        if f.shape not in [(K.shape[0], 1), (K.shape[0],)]:
            raise ValueError("f must be a column with %d rows, as K, but has the shape %s"
                             % (K.shape[0], f.shape))
        if f.dtype.kind not in "fc":
            raise ValueError("f has integers, so decimals would be lost. Create it with "
                             "np.zeros((%d, 1))" % K.shape[0])
        if len(fe) != n:
            raise ValueError("fe must have %d numbers, since edof has %d dofs for the element, but "
                             "has %d" % (n, n, len(fe)))

    # Dof 1 is in row 0 of K and f
    for dofs in edof - 1:
        for i in range(n):
            for j in range(n):
                K[dofs[i], dofs[j]] += Ke[i, j]
            if fe is not None:
                f[dofs[i]] += fe[i]

    if f is None:
        return K
    else:
        return K, f

def red(A: ArrayLike, b: ArrayLike) -> NDArray[np.floating]:
    """
    Reduce the size of a square matrix by omitting rows and columns.
    
    Algorithm for reducing the size of a square matrix A by omitting 
    rows and columns defined by the matrix b.
    
    Parameters
    ----------
    A : array_like
        Unreduced square matrix, shape (nd, nd).
    b : array_like
        Boundary condition matrix containing DOF indices to remove,
        shape (nbc, 1) or (nbc,), where nbc is the number of constraints.
        
    Returns
    -------
    B : ndarray
        Reduced matrix with rows and columns removed.
        
    Examples
    --------
    >>> K = np.array([[1, 2, 3], [4, 5, 6], [7, 8, 9]])
    >>> bc = np.array([[2]])  # Remove row/column 2 (1-indexed)
    >>> K_red = red(K, bc)
    """
    A_arr = np.asarray(A)
    b_arr = np.asarray(b)
    
    nd = A_arr.shape[0]
    fdof = np.arange(1, nd + 1)
    
    # Extract prescribed DOFs from first column
    if b_arr.ndim == 1:
        pdof = b_arr
    else:
        pdof = b_arr[:, 0]
    
    # Remove prescribed DOFs from free DOFs (convert to 0-indexed)
    fdof = np.delete(fdof, pdof - 1)
    
    # Extract reduced matrix (convert back to 0-indexed for numpy)
    B = A_arr[np.ix_(fdof - 1, fdof - 1)]
    
    return B
    
def _dof_list(dofs, name, n, advice=""):
    """
    Return a list of dofs as integers in a 1-dim array. A column, and whole numbers that
    are stored as floats, are accepted. n is the number of rows in K.
    """
    dofs = np.asarray(dofs)
    if dofs.size != max(dofs.shape, default=1):
        raise ValueError(("%s must be a list of dofs, but has the shape %s. %s"
                          % (name, dofs.shape, advice)).strip())
    dofs = dofs.flatten()
    if dofs.dtype.kind not in "iuf" or np.any(dofs != np.floor(dofs)):
        raise ValueError("%s must have dof numbers, which are integers" % name)
    dofs = dofs.astype(int)
    if dofs.size > 0 and dofs.min() < 1:
        raise ValueError("%s has dof %d, but the first dof is 1" % (name, dofs.min()))
    if dofs.size > 0 and dofs.max() > n:
        raise ValueError("%s has dof %d, but K has only %d rows" % (name, dofs.max(), n))

    return dofs


def _square_matrix(A, name, n=None):
    """Return A as an array, if it is a square matrix that is not sparse, with n rows."""
    if issparse(A):
        raise ValueError("%s is a sparse matrix. Use %s.toarray()" % (name, name))
    A = np.asarray(A)
    if A.ndim != 2 or A.shape[0] != A.shape[1]:
        raise ValueError("%s must be a square matrix, but has the shape %s" % (name, A.shape))
    if n is not None and len(A) != n:
        raise ValueError("%s must have %d rows, as K, but has %d" % (name, n, len(A)))

    return A


def _check_system(K, f, bcPrescr, bcVal):
    """
    Check the input to a solver. Returns f as a column, and the prescribed dofs and their
    values without dofs that are given twice.
    """
    n = K.shape[0]

    if K.ndim != 2 or K.shape[1] != n:
        raise ValueError("K must be a square matrix, but has the shape %s" % (K.shape,))

    numbers = K.tocoo() if issparse(K) else K
    wrong = ~np.isfinite(numbers.data if issparse(K) else numbers)
    if wrong.any():
        row = (numbers.row[wrong] if issparse(K) else np.nonzero(wrong)[0]).min()
        raise ValueError("K has values that are not numbers (nan or inf), the first in the row of "
                         "dof %d. Check Ke for the elements that use it" % (row + 1))

    f = f.toarray() if issparse(f) else np.asarray(f)
    if f.shape not in [(n, 1), (n,)]:
        raise ValueError("f must be a column with %d rows, as K, but has the shape %s" % (n, f.shape))
    if not np.isfinite(f).all():
        raise ValueError("f has values that are not numbers (nan or inf), the first for dof %d"
                         % (np.nonzero(~np.isfinite(f))[0][0] + 1))

    # ----- Prescribed dofs

    dofs = _dof_list(bcPrescr, "bcPrescr", n, "The values are given in bcVal")

    values = np.zeros(len(dofs)) if bcVal is None else np.asarray(bcVal).flatten()
    if len(values) != len(dofs):
        raise ValueError("bcVal must have one value for each dof in bcPrescr, %d, but has %d"
                         % (len(dofs), len(values)))
    if not np.isfinite(values.astype(float)).all():
        raise ValueError("bcVal has values that are not numbers (nan or inf)")

    unique, first, index = np.unique(dofs, return_index=True, return_inverse=True)
    different = values != values[first][index]
    if different.any():
        i = np.argmax(different)
        raise ValueError("bcPrescr has dof %d twice, with the values %g and %g"
                         % (dofs[i], values[first][index][i], values[i]))

    return f.reshape(-1, 1), unique, values[first]


def _check_held(K, dofs):
    """
    Check that no part of the structure can move without resistance.

    K is the rows and columns of the free dofs, and dofs their numbers. If the structure can
    move K is singular, but because of rounding this is seldom seen when the equations are
    solved. The reciprocal condition number is then as small as the rounding errors.

    K is first scaled so that the diagonal is 1. The result does then not depend on the units,
    or on very different stiffnesses. Returns the LU factors of a sparse matrix.
    """
    if len(dofs) == 0:
        return None

    diagonal = np.sqrt(np.abs(K.diagonal()))
    diagonal[diagonal == 0] = 1
    lu_factors = None

    if issparse(K):
        scale = diags(1/diagonal)
        size = abs(scale @ K @ scale).sum(axis=0).max()
        try:
            lu_factors = splu(K.tocsc())
            # The inverse of the scaled matrix, times x
            def inverse(x, trans="N"):
                d = diagonal.reshape((-1,) + (1,)*(x.ndim - 1))
                return d*lu_factors.solve(np.asarray(d*x, dtype=K.dtype), trans)
            operator = LinearOperator(K.shape, dtype=K.dtype, matvec=inverse, matmat=inverse,
                                      rmatvec=lambda x: inverse(x, "H"),
                                      rmatmat=lambda x: inverse(x, "H"))
            with np.errstate(all="ignore"):
                rcond = 1/(onenormest(operator)*size)
        except RuntimeError:            # a pivot is exactly zero
            rcond = 0
    else:
        scaled = K/diagonal/diagonal[:, None]
        getrf, gecon = get_lapack_funcs(("getrf", "gecon"), (scaled,))
        size = np.abs(scaled).sum(axis=0).max()
        rcond = gecon(getrf(scaled)[0], size)[0]

    if not rcond > np.finfo(float).eps:
        raise np.linalg.LinAlgError(_describe_motion(csc_matrix(K), dofs, diagonal))

    return lu_factors


def _describe_motion(K, dofs, diagonal):
    """Text about the dofs that can move without resistance."""

    def numbers(d):
        text = ", ".join(str(i) for i in d[:4])
        return ("dof " if len(d) == 1 else "dofs ") + text + (", ..." if len(d) > 4 else "")

    empty = dofs[np.asarray(abs(K).sum(axis=0)).ravel() == 0]
    if len(empty) > 0:
        text = numbers(empty)
        return ("%s no stiffness. Check that an element in edof uses %s, or prescribe %s"
                % (text[0].upper() + text[1:] + (" has" if len(empty) == 1 else " have"),
                   *["it" if len(empty) == 1 else "them"]*2))

    # The motion that needs the smallest force, from inverse iteration
    scale = diags(1/diagonal)
    K = (scale @ K @ scale + 1e-10*identity(len(dofs))).tocsc()
    x = np.random.default_rng(0).normal(size=len(dofs))
    try:
        factors = splu(K)
        for _ in range(4):
            x = factors.solve(x.astype(K.dtype))
            x = x/np.abs(x).max()
    except RuntimeError:
        return "The structure can move without resistance. Check the prescribed dofs"
    x = np.abs(x/diagonal)
    moving = dofs[x > 1e-3*x.max()]

    return ("The structure can move without resistance: %d of %d free dofs can move, for example %s. "
            "Check that enough dofs are prescribed, and that the elements are connected"
            % (len(moving), len(dofs), numbers(moving).replace(", ...", "")))


def solveq(K, f, bcPrescr=None, bcVal=None, check=True):
    """
    Solve static FE-equations considering boundary conditions.
    
    Parameters
    ----------
    K : array_like
        Global stiffness matrix, shape (nd, nd).
    f : array_like
        Global load vector, shape (nd, 1).
    bcPrescr : array_like
        1-dim integer array containing prescribed dofs.
    bcVal : array_like, optional
        1-dim float array containing prescribed values.
        If not given all prescribed dofs are assumed 0.
    check : bool, optional
        Check that the structure can not move without resistance. False saves time when
        the equations are solved many times, but then the result can be wrong without
        an error.
        
    Returns
    -------
    a : ndarray
        Solution including boundary values, shape (nd, 1).
    r : ndarray
        Reaction force vector, shape (nd, 1). Not returned if bcPrescr is not given.

    Raises
    ------
    ValueError
        If the arrays do not fit together, or a dof does not exist.
    numpy.linalg.LinAlgError
        If the structure can move without resistance.

    Examples
    --------
    Two springs, where dof 1 is prescribed and dof 3 has a load:

    >>> import numpy as np
    >>> import calfem.core as cfc
    >>> K = np.array([[10, -10, 0], [-10, 20, -10], [0, -10, 10]])
    >>> f = np.array([[0], [0], [5]])
    >>> a, r = cfc.solveq(K, f, [1])
    >>> print(a.T)
    [[0.  0.5 1. ]]
    >>> print(r.T)
    [[-5.  0.  0.]]
    """

    if issparse(K):
        raise ValueError("K is a sparse matrix. Use spsolveq")
    K = np.asarray(K)

    if bcPrescr is None:
        _check_system(K, np.zeros(K.shape[0]), [], None)
        if check:
            _check_held(K, np.arange(K.shape[0]) + 1)
        return np.array(np.linalg.solve(K, f))

    f, bcPrescr, bcVal = _check_system(K, f, bcPrescr, bcVal)

    # Free and prescribed dofs. Dof 1 is in row 0
    nDofs = K.shape[0]
    pdof = bcPrescr - 1
    fdof = np.setdiff1d(np.arange(nDofs), pdof)

    Kff = K[np.ix_(fdof, fdof)]
    Kfp = K[np.ix_(fdof, pdof)]

    if check:
        _check_held(Kff, fdof + 1)

    a = np.zeros((nDofs, 1))
    a[pdof, 0] = bcVal
    a[fdof] = np.linalg.solve(Kff, f[fdof] - Kfp @ a[pdof])

    r = K @ a - f

    return a, r


def spsolveq(K, f, bcPrescr, bcVal=None, check=True):
    """
    Solve static FE-equations considering boundary conditions, with a sparse matrix.
    
    Parameters
    ----------
    K : sparse matrix
        Global stiffness matrix, shape (nd, nd).
    f : array_like
        Global load vector, shape (nd, 1).
    bcPrescr : array_like
        1-dim integer array containing prescribed dofs.
    bcVal : array_like, optional
        1-dim float array containing prescribed values.
        If not given all prescribed dofs are assumed 0.
    check : bool, optional
        Check that the structure can not move without resistance. False saves time when
        the equations are solved many times, but then the result can be wrong without
        an error.
        
    Returns
    -------
    a : ndarray
        Solution including boundary values, shape (nd, 1).
    r : ndarray
        Reaction force vector, shape (nd, 1).

    Raises
    ------
    ValueError
        If the arrays do not fit together, or a dof does not exist.
    numpy.linalg.LinAlgError
        If the structure can move without resistance.
    """

    if not issparse(K):
        raise ValueError("K is not a sparse matrix. Use solveq")
    K = K.tocsr()
    if K.dtype.kind not in "fc":
        K = K.astype(float)

    f, bcPrescr, bcVal = _check_system(K, f, bcPrescr, bcVal)

    # Free and prescribed dofs. Dof 1 is in row 0
    nDofs = K.shape[0]
    pdof = bcPrescr - 1
    fdof = np.setdiff1d(np.arange(nDofs), pdof)

    Kff = K[fdof][:, fdof]
    Kfp = K[fdof][:, pdof]

    a = np.zeros((nDofs, 1))
    a[pdof, 0] = bcVal
    ff = f[fdof] - Kfp @ a[pdof]

    if check and len(fdof) > 0:
        # The check needs the LU factors of Kff, so they are used here too
        a[fdof] = _check_held(Kff, fdof + 1).solve(ff)
    elif len(fdof) > 0:
        a[fdof, 0] = spsolve(Kff, ff)

    r = K @ a - f

    return a, r


def eigen(K: ArrayLike, M: ArrayLike, b: Optional[ArrayLike] = None) -> Tuple[NDArray[np.floating], NDArray[np.floating]]:
    """
    Solve the generalized eigenvalue problem |K-LM|X = 0, considering boundary conditions.

    Parameters
    ----------
    K : array_like
        Global stiffness matrix, shape (ndof, ndof).
    M : array_like
        Global mass matrix, shape (ndof, ndof).
    b : array_like, optional
        Prescribed dofs, shape (nbc,) or (nbc, 1).

    Returns
    -------
    L : ndarray
        Eigenvalue vector, shape (ndof-nbc,).
    X : ndarray
        Eigenvectors, shape (ndof, ndof-nbc).

    Raises
    ------
    ValueError
        If K or M is not a square matrix, or is sparse, or a dof in b does not exist.
    """
    K = _square_matrix(K, "K")
    nd = len(K)
    M = _square_matrix(M, "M", nd)

    if b is not None:
        b = _dof_list(b, "b", nd)
        fdof = np.setdiff1d(np.arange(nd), b-1)
        D, X1 = eig(K[np.ix_(fdof,fdof)], M[np.ix_(fdof,fdof)])
        D = np.real(D)
        nfdof, _ = X1.shape
        for j in range(nfdof):
            mnorm = np.sqrt(X1[:,j].T@M[np.ix_(fdof,fdof)]@X1[:,j])
            X1[:,j] /= mnorm
        s_order = np.argsort(D)
        L = np.sort(D)
        X2 = np.zeros(X1.shape)
        for ind,j in enumerate(s_order):
            X2[:,ind] = X1[:,j]
        X = np.zeros((nd,nfdof))
        X[fdof,:] = X2
        return L, X
    else:
        D, X1 = eig(K, M)
        D = np.real(D)
        for j in range(nd):
            mnorm = np.sqrt(X1[:,j].T@M@X1[:,j])
            X1[:,j] /= mnorm
        s_order = np.argsort(D)
        L = np.sort(D)
        X = np.copy(X1)
        for ind,j in enumerate(s_order):
            X[:,ind] = X1[:,j]
        return L, X


def gfunc(G,dt):
    """
    Form vector with function values at equally spaced points by linear interpolation.

    Parameters
    ----------
    G : array_like
        Time-function pairs [t_i, g_i], where t_i is time i and g_i is g(t_i), shape (np, 2).
    dt : float
        Time step.

    Returns
    -------
    t : ndarray
        1-D vector with equally spaced time points.
    g : ndarray
        1-D vector with corresponding function values.
    """
    ti = np.arange(G[0,0],G[-1,0]+dt,dt)
    g1 = np.interp(ti,G[:,0],G[:,1])
    return ti, g1


def step1(K,C,f,a0,bc,ip,times,dofs):
    """
    Algorithm for dynamic solution of first-order FE equations considering boundary conditions.

    Parameters
    ----------
    K : array_like
        Conductivity matrix, shape (ndof, ndof).
    C : array_like
        Capacity matrix, shape (ndof, ndof).
    f : array_like
        Load vector, shape (ndof, nstep + 1).
        If shape (ndof, 1), the values are kept constant during time integration.
    a0 : array_like
        Initial vector a(0), shape (ndof, 1).
    bc : array_like
        Boundary condition matrix, shape (nbc, nstep + 2).
        where nbc = number of prescribed degrees of freedom (either constant or time-dependent).
        The first column contains the numbers of the prescribed degrees of freedom
        and the subsequent columns contain the time history.
        If shape (nbc, 2), the values from the second column are kept constant
        during time integration.
    ip : array_like
        Array [dt, tottime, alpha], where
        dt is the size of the time increment,
        tottime is the total time,
        alpha is time integration constant.
        Frequently used values of alpha are:
        alpha=0: forward difference; forward Euler,
        alpha=1/2: trapezoidal rule; Crank-Nicholson
        alpha=1: backward difference; backward Euler
    times : array_like
        Array [t(i) ...] of times at which output should be written to a and da.
    dofs : array_like
        Array [dof(i) ...] of degree of freedom numbers for which history output
        should be written to ahist and dahist.

    Returns
    -------
    modelhist : dict
        Dictionary containing solution history for the whole model with keys:
        
        - 'a' : ndarray
            Values of a at all timesteps, alternatively at times specified in 'times',
            shape (ndof, nstep + 1) or (ndof, ntimes).
        - 'da' : ndarray
            Values of da at all timesteps, alternatively at times specified in 'times',
            shape (ndof, nstep + 1) or (ndof, ntimes).
    dofhist : dict
        Dictionary containing solution history for the degrees of freedom selected in 'dofs' with keys:
        
        - 'a' : ndarray
            Time history of a at the dofs specified in 'dofs',
            shape (ndof, nstep + 1).
        - 'da' : ndarray
            Time history of da at the dofs specified in 'dofs',
            shape (ndof, nstep + 1).
    """
    ndof, _ = K.shape
    dt, tottime, alpha = ip
    a1 = (1-alpha)*dt
    a2 = alpha*dt

    nstep = 1
    if np.array(f).any():
        _, ncf = f.shape
        if ncf>1:
            nstep = ncf-1

    if np.array(bc).any():
        _, ncb = bc.shape
        if ncb>2:
            nstep = ncb-2
        bound = 1
    if not np.array(bc).any():
        bound = 0

    ns = int(tottime/dt)
    if (ns < nstep or nstep==1):
        nstep=ns

    tf = np.zeros((ndof,nstep+1))
    if np.array(f).any():
        if ncf==1:
            tf = f[:,0].reshape(-1,1)@np.ones((1,nstep+1))
        if ncf>1:
            tf = np.copy(f)

    modelhist = {}
    sa=0
    if not np.array(times).any():
        ntimes=0
        sa=1
        modelhist['a'] = np.zeros((ndof,nstep+1))
        modelhist['da'] = np.zeros((ndof,nstep+1))
    else:
        ntimes = len(times)
        if ntimes:
            sa=2
            modelhist['a'] = np.zeros((ndof,ntimes))
            modelhist['da'] = np.zeros((ndof,ntimes))

    dofhist = {}
    if np.array(dofs).all():
        ndofs = len(dofs)
        if ndofs:
            dofhist['a'] = np.zeros((ndofs,nstep+1))
            dofhist['da'] = np.zeros((ndofs,nstep+1))
    else:
        ndofs=0

    itime = 0

    # Calculate initial second time derivative d2a0
    da0 = np.linalg.solve(C,tf[:,0].reshape(-1,1) - K@a0)
    # Save initial values
    if sa==1:
        modelhist['a'][:,0] = a0.ravel()
        modelhist['da'][:,0] = da0.ravel()
    elif sa==2:
        if times[itime]==0:
            modelhist['a'][:,itime] = a0.ravel()
            modelhist['da'][:,itime] = da0.ravel()
            itime += 1

    if ndofs:
        dofhist['a'][:,0] = a0[np.ix_(dofs-1)].ravel()
        dofhist['da'][:,0] = da0[np.ix_(dofs-1)].ravel()

    # Reduce matrices due to bcs
    tempa = np.zeros((ndof,1))
    tempda = np.zeros((ndof,1))
    fdof=np.arange(1,ndof+1).astype(int)
    if bound:
        nrb, ncb = bc.shape
        if ncb==2:
            pa = bc[:,1].reshape(-1,1)@np.ones((1,nstep+1))
            pda = np.zeros((nrb,nstep+1))
        elif ncb>2:
            pa = np.copy(bc[:,1:])
            pda1 = (pa[:,1]-pa[:,0])/dt
            pdarest = (pa[:,1:] - pa[:,0:-1])/dt
            pda = np.hstack((pda1.reshape(-1,1),pdarest))
        pdof = np.copy(bc[:,0]).astype(int)
        fdof = np.setdiff1d(fdof,pdof).astype(int) - 1
        pdof -= 1 #adjusting for indexing starting from 0
        Keff = C[np.ix_(fdof,fdof)] + a2*K[np.ix_(fdof,fdof)]
    else:
        fdof -= 1 #adjusting for indexing starting from 0
        Keff = C + a2*K

    L, U = lu(Keff,permute_l=True)
    anew = a0[np.ix_(fdof)]
    danew = da0[np.ix_(fdof)]

    # Iterate over time steps
    for j in range(1,nstep+1):
        time = dt*j
        aold = np.copy(anew)
        daold = np.copy(danew)
        apred = aold + a1*daold
        if not bound:
            reff = tf[:,j].reshape(-1,1) - K@apred
        else:
            pdeff = C[np.ix_(fdof,pdof)]@pda[:,j].reshape(-1,1) + K[np.ix_(fdof,pdof)]@pa[:,j].reshape(-1,1)
            reff = tf[np.ix_(fdof),j].reshape(-1,1) - K[np.ix_(fdof,fdof)]@apred - pdeff
        y = np.linalg.solve(L,reff)
        danew = np.linalg.solve(U,y)
        anew = apred + a2*danew
        # Save to modelhist and dofhist
        if bound:
            tempa[np.ix_(pdof)] = pa[:,j].reshape(-1,1)
            tempda[np.ix_(pdof)] = pda[:,j].reshape(-1,1)
        tempa[np.ix_(fdof)] = anew
        tempda[np.ix_(fdof)] = danew
        if sa==1:
            modelhist['a'][:,j] = tempa.ravel()
            modelhist['da'][:,j] = tempda.ravel()
        elif sa==2:
            if ntimes and itime < ntimes:
                if time >= times[itime]:
                    modelhist['a'][:,itime] = tempa.ravel()
                    modelhist['da'][:,itime] = tempda.ravel()
                    itime += 1
            if ndofs:
                dofhist['a'][:,j] = tempa[np.ix_(dofs-1)].ravel()
                dofhist['da'][:,j] = tempda[np.ix_(dofs-1)].ravel()

    return modelhist, dofhist


def step2(K,C,M,f,a0,da0,bc,ip,times,dofs):
    """
    Algorithm for dynamic solution of second-order FE equations considering boundary conditions.

    Parameters
    ----------
    K : array_like
        Global stiffness matrix, shape (ndof, ndof).
    C : array_like
        Global damping matrix, shape (ndof, ndof).
        If there is no damping in the system, simply set C=[].
    M : array_like
        Global mass matrix, shape (ndof, ndof).
    f : array_like
        Global load vector, shape (ndof, nstep + 1).
        If shape (ndof, 1), the values are kept constant during time integration.
    a0 : array_like
        Initial displacement vector a(0), shape (ndof, 1).
    da0 : array_like
        Initial velocity vector v(0), shape (ndof, 1).
    bc : array_like
        Boundary condition matrix, shape (nbc, nstep + 2).
        where nbc = number of prescribed degrees of freedom (either constant or time-dependent).
        The first column contains the numbers of the prescribed degrees of freedom
        and the subsequent columns contain the time history.
        If shape (nbc, 2), the values from the second column are kept constant
        during time integration.
    ip : array_like
        Array [dt, tottime, alpha, delta], where
        dt is the size of the time increment,
        tottime is the total time,
        alpha and delta are time integration constants for the Newmark family of methods.
        Frequently used values of alpha and delta are:
        alpha=1/4, delta=1/2: average acceleration (trapezoidal) rule,
        alpha=1/6, delta=1/2: linear acceleration,
        alpha=0, delta=1/2: central difference.
    times : array_like
        Array [t(i) ...] of times at which output should be written to a, da and d2a.
    dofs : array_like
        Array [dof(i) ...] of degree of freedom numbers for which history output
        should be written to ahist, dahist and d2ahist.

    Returns
    -------
    modelhist : dict
        Dictionary containing solution history for the whole model with keys:
        
        - 'a' : ndarray
            Displacement values at all timesteps, alternatively at times specified in 'times',
            shape (ndof, nstep + 1) or (ndof, ntimes).
        - 'da' : ndarray
            Velocity values at all timesteps, alternatively at times specified in 'times',
            shape (ndof, nstep + 1) or (ndof, ntimes).
        - 'd2a' : ndarray
            Acceleration values at all timesteps, alternatively at times specified in 'times',
            shape (ndof, nstep + 1) or (ndof, ntimes).
    dofhist : dict
        Dictionary containing solution history for the degrees of freedom selected in 'dofs' with keys:
        
        - 'a' : ndarray
            Displacement time history at the dofs specified in 'dofs',
            shape (ndof, nstep + 1).
        - 'da' : ndarray
            Velocity time history at the dofs specified in 'dofs',
            shape (ndof, nstep + 1).
        - 'd2a' : ndarray
            Acceleration time history at the dofs specified in 'dofs',
            shape (ndof, nstep + 1).
    """
    ndof, _ = K.shape
    if not np.array(C).any():
        C = np.zeros((ndof,ndof))
    dt, tottime, alpha, delta = ip
    b1 = dt*dt*0.5*(1-2*alpha)
    b2 = (1-delta)*dt
    b3 = delta*dt
    b4 = alpha*dt*dt

    nstep = 1
    if np.array(f).any():
        _, ncf = f.shape
        if ncf>1:
            nstep = ncf-1

    if np.array(bc).any():
        _, ncb = bc.shape
        if ncb>2:
            nstep = ncb-2
        bound = 1
    if not np.array(bc).any():
        bound = 0

    ns = int(tottime/dt)
    if (ns < nstep or nstep==1):
        nstep=ns

    tf = np.zeros((ndof,nstep+1))
    if np.array(f).any():
        if ncf==1:
            tf = f[:,0].reshape(-1,1)@np.ones((1,nstep+1))
        if ncf>1:
            tf = np.copy(f)

    modelhist = {}
    sa=0
    if not np.array(times).any():
        ntimes=0
        sa=1
        modelhist['a'] = np.zeros((ndof,nstep+1))
        modelhist['da'] = np.zeros((ndof,nstep+1))
        modelhist['d2a'] = np.zeros((ndof,nstep+1))
    else:
        ntimes = len(times)
        if ntimes:
            sa=2
            modelhist['a'] = np.zeros((ndof,ntimes))
            modelhist['da'] = np.zeros((ndof,ntimes))
            modelhist['d2a'] = np.zeros((ndof,ntimes))

    dofhist = {}
    if np.array(dofs).all():
        ndofs = len(dofs)
        if ndofs:
            dofhist['a'] = np.zeros((ndofs,nstep+1))
            dofhist['da'] = np.zeros((ndofs,nstep+1))
            dofhist['d2a'] = np.zeros((ndofs,nstep+1))
    else:
        ndofs=0

    itime = 0

    # Calculate initial second time derivative d2a0
    d2a0 = np.linalg.solve(M,tf[:,0].reshape(-1,1) - C@da0 - K@a0)
    # Save initial values
    if sa==1:
        modelhist['a'][:,0] = a0.ravel()
        modelhist['da'][:,0] = da0.ravel()
        modelhist['d2a'][:,0] = d2a0.ravel()
    elif sa==2:
        if times[itime]==0:
            modelhist['a'][:,itime] = a0.ravel()
            modelhist['da'][:,itime] = da0.ravel()
            modelhist['d2a'][:,itime] = d2a0.ravel()
            itime += 1

    if ndofs:
        dofhist['a'][:,0] = a0[np.ix_(dofs-1)].ravel()
        dofhist['da'][:,0] = da0[np.ix_(dofs-1)].ravel()
        dofhist['d2a'][:,0] = d2a0[np.ix_(dofs-1)].ravel()

    # Reduce matrices due to bcs
    tempa = np.zeros((ndof,1))
    tempda = np.zeros((ndof,1))
    tempd2a = np.zeros((ndof,1))
    fdof=np.arange(1,ndof+1).astype(int)
    if bound:
        nrb, ncb = bc.shape
        if ncb==2:
            pa = bc[:,1].reshape(-1,1)@np.ones((1,nstep+1))
            pda = np.zeros((nrb,nstep+1))
        elif ncb>2:
            pa = np.copy(bc[:,1:])
            pda1 = (pa[:,1]-pa[:,0])/dt
            pdarest = (pa[:,1:] - pa[:,0:-1])/dt
            pda = np.hstack((pda1.reshape(-1,1),pdarest))
        pdof = np.copy(bc[:,0]).astype(int)
        fdof = np.setdiff1d(fdof,pdof).astype(int) - 1
        pdof -= 1 #adjusting for indexing starting from 0
        Keff = M[np.ix_(fdof,fdof)] + b3*C[np.ix_(fdof,fdof)] +b4*K[np.ix_(fdof,fdof)]
    else:
        fdof -= 1 #adjusting for indexing starting from 0
        Keff = M + b3*C + b4*K

    L, U = lu(Keff,permute_l=True)
    anew = a0[np.ix_(fdof)]
    danew = da0[np.ix_(fdof)]
    d2anew = d2a0[np.ix_(fdof)]

    # Iterate over time steps
    for j in range(1,nstep+1):
        time = dt*j
        aold = np.copy(anew)
        daold = np.copy(danew)
        d2aold = np.copy(d2anew)
        apred = aold + dt*daold + b1*d2aold
        dapred = daold + b2*d2aold
        if not bound:
            reff = tf[:,j].reshape(-1,1) - C@dapred - K@apred
        else:
            pdeff = C[np.ix_(fdof,pdof)]@pda[:,j].reshape(-1,1) + K[np.ix_(fdof,pdof)]@pa[:,j].reshape(-1,1)
            reff = tf[np.ix_(fdof),j].reshape(-1,1) - C[np.ix_(fdof,fdof)]@dapred - K[np.ix_(fdof,fdof)]@apred - pdeff
        y = np.linalg.solve(L,reff)
        d2anew = np.linalg.solve(U,y)
        anew = apred + b4*d2anew
        danew = dapred + b3*d2anew
        # Save to modelhist and dofhist
        if bound:
            tempa[np.ix_(pdof)] = pa[:,j].reshape(-1,1)
            tempda[np.ix_(pdof)] = pda[:,j].reshape(-1,1)
        tempa[np.ix_(fdof)] = anew
        tempda[np.ix_(fdof)] = danew
        tempd2a[np.ix_(fdof)] = d2anew
        if sa==1:
            modelhist['a'][:,j] = tempa.ravel()
            modelhist['da'][:,j] = tempda.ravel()
            modelhist['d2a'][:,j] = tempd2a.ravel()
        elif sa==2:
            if ntimes and itime < ntimes:
                if time >= times[itime]:
                    modelhist['a'][:,itime] = tempa.ravel()
                    modelhist['da'][:,itime] = tempda.ravel()
                    modelhist['d2a'][:,itime] = tempd2a.ravel()
                    itime += 1
            if ndofs:
                dofhist['a'][:,j] = tempa[np.ix_(dofs-1)].ravel()
                dofhist['da'][:,j] = tempda[np.ix_(dofs-1)].ravel()
                dofhist['d2a'][:,j] = tempd2a[np.ix_(dofs-1)].ravel()

    return modelhist, dofhist


def extract_eldisp(edof, a):
    """
    Extract element displacements from the global displacement vector according to the topology matrix edof.
    
    Parameters
    ----------
    a : array_like
        The global displacement vector.
    edof : array_like
        DOF topology array.
    
    Returns
    -------
    ed : ndarray
        Element displacement array, with one row for each element. It has one dimension
        if edof is the dofs of one element.

    Raises
    ------
    ValueError
        If a dof in edof does not exist, or a does not have one value for each dof.

    Examples
    --------
    >>> import calfem.core as cfc
    >>> a = [[0], [0.1], [0.3]]
    >>> print(cfc.extract_ed([[1, 2], [2, 3]], a))
    [[0.  0.1]
     [0.1 0.3]]
    """

    edof = np.asarray(edof)
    a = np.asarray(a)

    if a.ndim == 0 or a.size != len(a):
        raise ValueError("a must be a column with one value for each dof, but has the shape %s"
                         % (a.shape,))
    if edof.dtype.kind not in "iu":
        raise ValueError("edof must have integers")
    if edof.size > 0 and edof.min() < 1:
        raise ValueError("edof has dof %d, but the first dof is 1" % edof.min())
    if edof.size > 0 and edof.max() > len(a):
        raise ValueError("edof has dof %d, but a has only %d values" % (edof.max(), len(a)))

    # Dof 1 is in row 0 of a
    ed = np.zeros(edof.shape)
    ed[:] = a.reshape(-1)[edof - 1]

    return ed


extractEldisp = extract_eldisp
extract_ed = extract_eldisp


def statcon(K, f, cd):
    """
    Condensation of static FE-equations according to the vector cd.

    Parameters
    ----------
    K : array_like
        Global stiffness matrix, shape (nd, nd).
    f : array_like
        Global load vector, shape (nd, 1).
    cd : array_like
        Vector containing dof's to be eliminated, shape (nc, 1), where nc is number of condensed dof's.

    Returns
    -------
    K1 : ndarray
        Condensed stiffness matrix, shape (nd-nc, nd-nc).
    f1 : ndarray
        Condensed load vector, shape (nd-nc, 1).

    Raises
    ------
    ValueError
        If the arrays do not fit together, or a dof in cd does not exist.
    """
    K = _square_matrix(K, "K")
    nd = len(K)
    
    # Dof 1 is in row 0
    cd = np.unique(_dof_list(cd, "cd", nd)) - 1

    # Create indices for free (a) and constrained (b) dofs
    aindx = np.setdiff1d(np.arange(nd), cd)
    bindx = cd

    # Extract submatrices
    Kaa = K[np.ix_(aindx, aindx)]
    Kab = K[np.ix_(aindx, bindx)]
    Kbb = K[np.ix_(bindx, bindx)]

    # Extract portions of force vector
    f = np.asarray(f)
    if f.ndim > 1 and f.shape[1] > 1:
        # Handle matrix-like f
        f = f.reshape(-1, 1)
    if f.shape not in [(nd, 1), (nd,)]:
        raise ValueError("f must be a column with %d rows, as K, but has the shape %s" % (nd, f.shape))
    
    fa = f[aindx]
    fb = f[bindx]

    # Calculate the condensed matrices
    Kbb_inv = np.linalg.inv(Kbb)
    K1 = Kaa - Kab @ Kbb_inv @ Kab.T
    f1 = fa - Kab @ Kbb_inv @ fb

    return K1, f1

def c_mul(a, b):
    """
    Multiply two integers with 32-bit overflow handling.

    Parameters
    ----------
    a : int
        First integer.
    b : int
        Second integer.

    Returns
    -------
    int
        Product of a and b with 32-bit overflow handling.
    """
    return eval(hex((int(a) * b) & 0xFFFFFFFF)[:-1])


def dof_hash(dof):
    """
    Compute a hash value for a degree of freedom array.

    Parameters
    ----------
    dof : array_like
        Degree of freedom array.

    Returns
    -------
    int
        Hash value for the DOF array.
    """
    if len(dof) == 1:
        return dof[0]
    value = 0x345678
    for item in dof:
        value = c_mul(1000003, value) ^ hash(item)
    value = value ^ len(dof)
    if value == -1:
        value = -2
    return value

dofHash = dof_hash

def create_dofs(nCoords: int, nDof: int) -> NDArray[np.integer]:
    """
    Create degree of freedom (DOF) array.

    Parameters
    ----------
    nCoords : int
        Number of coordinates (nodes).
    nDof : int
        Number of degrees of freedom per coordinate.

    Returns
    -------
    ndarray
        DOF array, shape (nCoords, nDof), with sequential DOF numbering starting from 1.
    """
    return np.arange(nCoords*nDof).reshape(nCoords, nDof)+1


createdofs = create_dofs


def coord_extract(edof, coords, dofs, nen=-1):
    """
    Create element coordinate matrices ex, ey, ez from edof coord and dofs matrices.

    Parameters
    ----------
    edof : array_like
        Element topology array, shape (nel, nen * nnd), where nel is number of elements,
        nen is number of element nodes, and nnd is number of node DOFs.
    coords : array_like
        Node coordinates array, shape (ncoords, ndims), where ncoords is number of coordinates
        and ndims is node dimensions.
    dofs : array_like
        DOF array, shape (ncoords, nnd), where nnd is number of node DOFs.
    nen : int, optional
        Number of element nodes. If -1, calculated from edof and dofs. It is needed if the
        elements only use some of the dofs in the nodes, such as bars in a model with beams.
        They must then use the first ones.

    Returns
    -------
    ex : ndarray
        Element x-coordinates, returned if ndims = 1.
    ex, ey : tuple of ndarray
        Element x and y coordinates, returned if ndims = 2.
    ex, ey, ez : tuple of ndarray
        Element x, y and z coordinates, returned if ndims = 3.

    Raises
    ------
    ValueError
        If the arrays do not fit together, or an element has a dof that is not in dofs.

    Examples
    --------
    >>> import calfem.core as cfc
    >>> coords = [[0, 0], [2, 0], [2, 1]]
    >>> dofs = [[1, 2], [3, 4], [5, 6]]
    >>> ex, ey = cfc.coordxtr([[1, 2, 5, 6]], coords, dofs)
    >>> print(ex, ey)
    [[0. 2.]] [[0. 1.]]
    """

    edof = np.atleast_2d(edof)
    coords = np.asarray(coords)
    dofs = np.asarray(dofs)

    if coords.ndim != 2 or coords.shape[1] > 3:
        raise ValueError("coords must have one row for each node, with 1-3 coordinates, but has the "
                         "shape %s" % (coords.shape,))
    if dofs.ndim != 2 or len(dofs) != len(coords):
        raise ValueError("dofs must have one row for each node, as coords, which has the shape %s. "
                         "dofs has the shape %s" % (coords.shape, dofs.shape))

    nElements, nElementDofs = edof.shape
    nDimensions = coords.shape[1]
    nDofs = dofs.shape[1]           # number of dofs in each node

    if nen == -1:
        if nElementDofs % nDofs != 0:
            raise ValueError("edof has %d dofs for each element, but dofs has %d dofs for each node. "
                             "Give the number of nodes with nen if the elements do not use all dofs"
                             % (nElementDofs, nDofs))
        nElementNodes = nElementDofs//nDofs
    else:
        nElementNodes = nen
        if nen < 1 or nElementDofs % nen != 0 or nElementDofs//nen > nDofs:
            raise ValueError("nen is %d, which does not agree with edof, with %d dofs for each element, "
                             "and dofs, with %d dofs for each node" % (nen, nElementDofs, nDofs))
        nDofs = nElementDofs//nen

    # The row in coords for the dofs of a node

    rows = {tuple(dof[0:nDofs]): row for row, dof in enumerate(dofs.tolist())}

    # Loop over edof and extract element coords

    ex = np.zeros((nElements, nElementNodes))
    ey = np.zeros((nElements, nElementNodes))
    ez = np.zeros((nElements, nElementNodes))

    for iel, etopo in enumerate(edof.tolist()):
        for i in range(nElementNodes):
            dof = tuple(etopo[i*nDofs:(i + 1)*nDofs])

            if dof not in rows:
                raise ValueError("Element %d in edof (row %d) has %s %s, which %s in dofs"
                                 % (iel + 1, iel, "dof" if nDofs == 1 else "the dofs",
                                    ", ".join(str(d) for d in dof),
                                    "is not" if nDofs == 1 else "are not a node"))

            nodeCoord = coords[rows[dof]]

            ex[iel, i] = nodeCoord[0]
            if nDimensions >= 2:
                ey[iel, i] = nodeCoord[1]
            if nDimensions >= 3:
                ez[iel, i] = nodeCoord[2]

    if nDimensions == 1:
        return ex

    if nDimensions == 2:
        return ex, ey

    if nDimensions == 3:
        return ex, ey, ez


coordxtr = coord_extract


def hooke(ptype, E, v):
    """
    Calculate the material matrix for a linear elastic and isotropic material.

    Parameters
    ----------
    ptype : int
        Analysis type:
        1 : plane stress
        2 : plane strain
        3 : axisymmetry
        4 : three dimensional
    E : float
        Young's modulus.
    v : float
        Poisson's ratio.

    Returns
    -------
    D : ndarray
        Material matrix.

    Raises
    ------
    ValueError
        If ptype is wrong, or Poisson's ratio is not possible.
    """

    if not -1 < v <= 0.5:
        raise ValueError("v must be larger than -1 and not larger than 0.5, but is %g" % v)
    if v == 0.5 and ptype != 1:
        raise ValueError("v must be smaller than 0.5, except in plane stress (ptype=1)")

    if ptype == 1:
        D = E*np.array(
            [[1, v, 0],
             [v, 1, 0],
             [0, 0, (1-v)/2]]
        )/(1-v**2)
    elif ptype == 2:
        D = E/(1+v)*np.array(
            [[1-v, v, v, 0],
             [v, 1-v, v, 0],
             [v, v, 1-v, 0],
             [0, 0, 0, (1-2*v)/2]]
        )/(1-2*v)
    elif ptype == 3:
        D = E/(1+v)*np.array(
            [[1-v, v, v, 0],
             [v, 1-v, v, 0],
             [v, v, 1-v, 0],
             [0, 0, 0, (1-2*v)/2]]
        )/(1-2*v)
    elif ptype == 4:
        D = E*np.array(
            [[1-v, v, v, 0, 0, 0],
             [v, 1-v, v, 0, 0, 0],
             [v, v, 1-v, 0, 0, 0],
             [0, 0, 0, (1-2*v)/2, 0, 0],
             [0, 0, 0, 0, (1-2*v)/2, 0],
             [0, 0, 0, 0, 0, (1-2*v)/2]]
        )/(1+v)/(1-2*v)
    else:
        raise ValueError("ptype must be 1, 2, 3 or 4, but is %s" % ptype)

    return D


def effmises(es, ptype):
    """
    Calculate effective von mises stresses.

    Parameters
    ----------
    es : array_like
        Element stress matrix, one row for each element:

        - ptype 1: [sigx, sigy, tauxy] or [sigx, sigy, sigz, tauxy]
        - ptype 2: [sigx, sigy, sigz, tauxy]
        - ptype 3: [sigr, sigz, sigtheta, taurz]
        - ptype 4: [sigx, sigy, sigz, tauxy, tauxz, tauyz]
    ptype : int
        Analysis type:
        1 : plane stress
        2 : plane strain
        3 : axisymmetry
        4 : three dimensional

    Returns
    -------
    eseff : ndarray
        Effective stress array [eseff_0, ..., eseff_nel-1].
    """

    es = np.asarray(es, dtype=float)
    if es.ndim == 1:
        es = es.reshape(1, -1)
    escomps = np.size(es, 1)

    if ptype == 1:
        if escomps == 3:
            sigxx, sigyy, sigxy = es[:, 0], es[:, 1], es[:, 2]
        elif escomps == 4:
            # sigz is zero in plane stress
            sigxx, sigyy, sigxy = es[:, 0], es[:, 1], es[:, 3]
        else:
            raise ValueError("effmises: es must have 3 or 4 columns for plane stress (ptype=1)")
        return np.sqrt(sigxx*sigxx+sigyy*sigyy-sigxx*sigyy+3*sigxy*sigxy)

    elif ptype == 2 or ptype == 3:
        if escomps != 4:
            raise ValueError("effmises: es must have 4 columns for plane strain and axisymmetry (ptype=2, 3)")
        s1, s2, s3, t12 = es[:, 0], es[:, 1], es[:, 2], es[:, 3]
        return np.sqrt(s1*s1+s2*s2+s3*s3-s1*s2-s2*s3-s3*s1+3*t12*t12)

    elif ptype == 4:
        if escomps != 6:
            raise ValueError("effmises: es must have 6 columns for three dimensional analysis (ptype=4)")
        sx, sy, sz = es[:, 0], es[:, 1], es[:, 2]
        txy, txz, tyz = es[:, 3], es[:, 4], es[:, 5]
        return np.sqrt(sx*sx+sy*sy+sz*sz-sx*sy-sy*sz-sz*sx+3*(txy*txy+txz*txz+tyz*tyz))

    else:
        raise ValueError(f"effmises: ptype must be 1, 2, 3 or 4, got {ptype}")


def stress2nodal(eseff, edof):
    """
    Convert element effective stresses to nodal effective
    stresses.
    
    Parameters:
        
        eseff  = [eseff_0 .. eseff_nel-1] 
        edof   = [dof topology array]
    
    Returns:
    
        ev:     element value array [[ev_0_0 ev_0_1 ev_0_nen-1 ]
                                      ..
                                      ev_nel-1_0 ev_nel-1_1 ev_nel-1_nen-1]
                      
    """

    values = np.zeros(edof.max())
    elnodes = int(np.size(edof, 1) / 2)

    for etopo, eleseff in zip(edof, eseff):
        values[etopo-1] = values[etopo-1] + eleseff / elnodes

    evtemp = extractEldisp(edof, values)
    ev = evtemp[:, range(0, elnodes*2, 2)]

    return ev


def beam2crd_old(ex, ey, ed, mag):
    """
    Calculate the element continuous displacements for multiple identical 2D Bernoulli beam elements.

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates.
    ey : array_like
        Element node y-coordinates.
    ed : array_like
        Element displacement matrix.
    mag : float
        Magnification factor.

    Returns
    -------
    excd : ndarray
        Continuous x-coordinates.
    eycd : ndarray
        Continuous y-coordinates.

    History
    -------
    LAST MODIFIED: P-E AUSTRELL 1993-10-15
                   J Lindemann 2021-12-30 (Python)
    """
    nie, ned = ed.shape

    excd = np.zeros([nie, 20])
    eycd = np.zeros([nie, 20])

    for i in range(nie):

        b = np.array([ex[i, 1]-ex[i, 0], ey[i, 1]-ey[i, 0]])
        L = np.sqrt(b@np.transpose(b)).item()
        n = b/L

        G = np.array([
            [n[0], n[1],  0,    0,    0,   0],
            [-n[1], n[0],  0,    0,    0,   0],
            [0,    0,     1,    0,    0,   0],
            [0,    0,     0,   n[0], n[1], 0],
            [0,    0,     0,  -n[1], n[0], 0],
            [0,    0,     0,    0,    0,   1]
        ])

        d = ed[i, :]
        dl = G @ d

        xl = np.linspace(0.0, L, 20)
        one = np.ones(xl.shape)

        Cis = np.array([
            [-1.0, 1.0],
            [L, 0.0]
        ]) / L

        ds = np.array([dl[0], dl[3]]).reshape(2, 1)

        xl_one = np.transpose(np.vstack((xl, one)))

        ul = np.transpose(xl_one@Cis@ds)  # [20x1][2]

        Cib = np.array([
            [12,      6*L,  -12,    6*L],
            [-6*L, -4*L**2,  6*L, -2*L**2],
            [0,      L**3,    0,     0],
            [L**3,      0,     0,     0]
        ])/L**3

        db = np.array([dl[1], dl[2], dl[4], dl[5]]).reshape(4, 1)
        vl = np.transpose(np.transpose(
            np.vstack((xl**3/6, xl**2/2, xl, one)))@Cib@db)

        cld = np.vstack((ul, vl))
        A = np.array([
            [n[0], -n[1]],
            [n[1], n[0]]
        ])
        cd = A@cld

        # [2,1] x [1,20] + [2 x 1] x [1 x 20]
        #    [2 x 20]    +      [2 x 20]

        AA = A[:, 0].reshape(2, 1)
        XL = xl.reshape(1, 20)
        xyc = AA@XL + np.array([[ex[i, 0]], [ey[i, 0]]])@one.reshape(1, 20)

        excd[i, :] = xyc[0, :]+mag*cd[0, :]
        eycd[i, :] = xyc[1, :]+mag*cd[1, :]

    return excd, eycd


def beam2crd(ex=None, ey=None, ed=None, mag=None):
    """
    Calculate the element continuous displacements for multiple identical 2D Bernoulli beam elements.

    Parameters
    ----------
    ex : array_like, optional
        Element node x-coordinates.
    ey : array_like, optional
        Element node y-coordinates.
    ed : array_like, optional
        Element displacement matrix.
    mag : float, optional
        Magnification factor.

    Returns
    -------
    excd : ndarray
        Continuous x-coordinates.
    eycd : ndarray
        Continuous y-coordinates.

    History
    -------
    LAST MODIFIED: P-E AUSTRELL 1993-10-15
    """

    nie, ned = ed.shape

    n_coords = 21

    excd = np.zeros([nie, n_coords])
    eycd = np.zeros([nie, n_coords])

    for i in range(nie):
        b = np.array([ex[i, 1] - ex[i, 0], ey[i, 1] - ey[i, 0]])
        L = np.sqrt(b @ np.transpose(b))
        n = b / L

        G = np.array([
            [n[0], n[1], 0, 0, 0, 0],
            [-n[1], n[0], 0, 0, 0, 0],
            [0, 0, 1, 0, 0, 0],
            [0, 0, 0, n[0], n[1], 0],
            [0, 0, 0, - n[1], n[0], 0],
            [0, 0, 0, 0, 0, 1]
        ])

        d = np.transpose(ed[i, :])
        dl = G @ d
        xl = np.transpose(np.linspace(0, L, n_coords))
        one = np.ones(xl.shape)

        Cis = np.array([
            [-1, 1],
            [L, 0]
        ]) / L

        ds = np.array([dl[0], dl[3]]).reshape(2, 1)
        xl_one = np.transpose(np.vstack((xl, one)))
        ul = np.transpose(xl_one@Cis@ds)  # [20x1][2]

        Cib = np.array([
            [12, 6 * L, - 12, 6 * L],
            [- 6 * L, - 4 * L ** 2, 6 * L, - 2 * L ** 2],
            [0, L ** 3, 0, 0],
            [L ** 3, 0, 0, 0]
        ]) / L ** 3

        db = np.array([dl[1], dl[2], dl[4], dl[5]]).reshape(4, 1)
        vl = np.transpose(np.transpose(
            np.vstack((xl**3/6, xl**2/2, xl, one)))@Cib@db)

        cld = np.vstack((ul, vl))
        A = np.array([
            [n[0], -n[1]],
            [n[1], n[0]]
        ])
        cd = A@cld

        # [2,1] x [1,20] + [2 x 1] x [1 x 20]
        #    [2 x 20]    +      [2 x 20]

        AA = A[:, 0].reshape(2, 1)
        XL = xl.reshape(1, n_coords)
        xyc = AA@XL + np.array([[ex[i, 0]], [ey[i, 0]]]
                               )@one.reshape(1, n_coords)

        excd[i, :] = xyc[0, :]+mag*cd[0, :]
        eycd[i, :] = xyc[1, :]+mag*cd[1, :]

    return excd, eycd
