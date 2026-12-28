# -*- coding: utf-8 -*-
"""
Calculations and checks that the visualisation modules have in common.
"""

from math import atan2

import numpy as np
from scipy.sparse import coo_matrix, issparse

_MARKER_COLORS = [
    "#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"
]

# More numbers can not be read, and Matplotlib needs several seconds to draw them
_MAX_NUMBERS = 2000


def _node_dofs(dofs, coords):
    """Check that dofs has one row for each node."""
    dofs = np.asarray(dofs)
    if dofs.ndim == 1:
        dofs = dofs.reshape(-1, 1)
    if len(dofs) != len(coords):
        raise ValueError("dofs must have one row for each node in coords, but has %d rows "
                         "for %d nodes" % (len(dofs), len(coords)))
    return dofs


def _chosen_numbers(numbers, count, name):
    """The numbers to draw, all from 1 to count if numbers is None."""
    if numbers is None:
        numbers = np.arange(1, count + 1)
    numbers = np.atleast_1d(np.asarray(numbers))
    if numbers.size == 0:
        return numbers.astype(int)
    if numbers.dtype.kind not in "iu" or numbers.min() < 1 or numbers.max() > count:
        raise ValueError("%s must be integers from 1 to %d" % (name, count))
    if len(numbers) > _MAX_NUMBERS:
        raise ValueError("%d numbers are too many to draw. Use %s to choose at most %d of them."
                         % (len(numbers), name, _MAX_NUMBERS))
    return numbers


def _chosen_markers(markers, bdofs):
    """The markers to draw, all except 0 if markers is None."""
    if markers is None:
        markers = [marker for marker in bdofs if marker != 0]
    elif isinstance(markers, str) or np.ndim(markers) == 0:
        markers = [markers]

    for marker in markers:
        if marker not in bdofs:
            raise ValueError("markers has %r, which is not in bdofs. It has %s"
                             % (marker, list(bdofs)))
    return markers


def _nodal_displacements(a, coords, dofs_per_node):
    """
    Nodal displacements as an N-by-ndim array, from either the global
    displacement vector (dofs_per_node values per node) or an N-by-ndim
    array.
    """
    a = np.asarray(a, dtype=float)
    n_nodes, ndim = coords.shape
    if a.size == n_nodes * dofs_per_node:
        return a.reshape(n_nodes, dofs_per_node)[:, :ndim]
    return a.reshape(n_nodes, ndim)

def _is_3d(coords):
    """True if the nodes have different z."""
    return coords.shape[1] == 3 and np.ptp(coords[:, 2]) > 0


def _plane_coords(coords, advice="Use calfem.vis_vedo or calfem.vis_plotly to draw in 3D."):
    """Coordinates [x, y] of the nodes. The nodes may have a z if it is the same for all."""
    coords = np.asarray(coords, dtype=float)
    if coords.ndim != 2 or coords.shape[1] not in (2, 3):
        raise ValueError("coords must have one row [x, y] for each node, but has the shape %s"
                         % (coords.shape,))
    if _is_3d(coords):
        raise ValueError("coords must have one row [x, y] for each node, but the nodes have "
                         "different z. " + advice)
    return coords[:, :2]


def _element_coords(ex, ey, ez=None):
    """Coordinates of the element nodes in one array, element x node x direction."""
    ex, ey = np.atleast_2d(np.asarray(ex, dtype=float)), np.atleast_2d(np.asarray(ey, dtype=float))
    if ex.shape != ey.shape:
        raise ValueError("ex and ey must have the same shape, but have %s and %s"
                         % (ex.shape, ey.shape))
    if ez is None:
        return np.stack((ex, ey), axis=2)

    ez = np.atleast_2d(np.asarray(ez, dtype=float))
    if ez.shape != ex.shape:
        raise ValueError("ez must have the same shape as ex, but they have %s and %s"
                         % (ez.shape, ex.shape))
    return np.stack((ex, ey, ez), axis=2)


def _element_middle(elements):
    """The place for the number of each element."""
    if elements.shape[1] == 2:
        # Closer to the first node, so that two crossing bars have their numbers apart
        return 0.6*elements[:, 0] + 0.4*elements[:, 1]
    return elements.mean(axis=1)


def _values_for(values, count, name, rows):
    """The values as a vector, with a check that there is one for each node or element."""
    values = np.asarray(values, dtype=float).ravel()
    if len(values) != count:
        raise ValueError("%s must have one value for each %s, but has %d values for %d %ss"
                         % (name, rows, len(values), count, rows))
    return values


# ------------------------------------------------------- nodes and faces of elements

# Number of corners for each element type in Gmsh. The corners come first
_CORNERS = {1: 2, 2: 3, 3: 4, 4: 4, 5: 8, 9: 3, 16: 4}

# Faces of 3D elements (Gmsh node order)
_HEX_FACES = np.array([[0, 3, 2, 1], [0, 1, 5, 4], [4, 5, 6, 7],
                       [2, 6, 5, 1], [2, 3, 7, 6], [0, 4, 7, 3]])
_TET_FACES = np.array([[0, 1, 2], [0, 3, 2], [1, 3, 2], [0, 3, 1]])


def _topology(edof, dofs_per_node, n_nodes):
    """All nodes of each element, starting with 0."""
    edof = np.atleast_2d(np.asarray(edof)).astype(int)
    nodes = (edof[:, 0::dofs_per_node] - 1)//dofs_per_node
    if nodes.size > 0 and (nodes.min() < 0 or nodes.max() >= n_nodes):
        raise ValueError("edof has dofs for node %d, but there are %d nodes in coords. "
                         "Check dofs_per_node, which is %d"
                         % (nodes.max() + 1 if nodes.max() >= n_nodes else nodes.min() + 1,
                            n_nodes, dofs_per_node))
    return nodes


def _element_type(n_nodes, is_3d):
    """The element type in Gmsh for a number of nodes in each element."""
    types = {4: 4, 8: 5} if is_3d else {2: 1, 3: 2, 4: 3, 6: 9, 8: 16}
    if n_nodes not in types:
        raise ValueError("edof has %d nodes for each element, which can not be drawn. "
                         "Check dofs_per_node" % n_nodes)
    return types[n_nodes]


def _corner_nodes(edof, dofs_per_node, el_type, n_nodes):
    """The corner nodes of each element, starting with 0."""
    if el_type not in _CORNERS:
        raise ValueError("el_type %s can not be drawn. Use one of %s"
                         % (el_type, sorted(_CORNERS)))
    nodes = _topology(edof, dofs_per_node, n_nodes)
    if nodes.shape[1] < _CORNERS[el_type]:
        raise ValueError("edof has %d nodes for each element, but el_type %d has %d corners. "
                         "Check dofs_per_node" % (nodes.shape[1], el_type, _CORNERS[el_type]))
    return nodes[:, :_CORNERS[el_type]]


def _element_faces(nodes, el_type):
    """Faces (rows of node indices) and the element of each face."""
    if el_type not in (4, 5):
        return nodes, np.arange(len(nodes))
    corners = _TET_FACES if el_type == 4 else _HEX_FACES
    faces = nodes[:, corners].reshape(-1, corners.shape[1])
    return faces, np.repeat(np.arange(len(nodes)), len(corners))


def _matrix_places(K):
    """The number of rows, and the row dof, column dof and value where K is not zero."""
    if not issparse(K):
        K = np.asarray(K)
    if K.ndim != 2 or K.shape[0] != K.shape[1] or K.shape[0] == 0:
        raise ValueError("K must be a square matrix, but has the shape %s" % (K.shape,))
    K = coo_matrix(K)
    K.sum_duplicates()
    used = K.data != 0
    return K.shape[0], K.row[used] + 1, K.col[used] + 1, K.data[used]


def _marked_places(mark, n, rows, columns):
    """True for the places in a matrix with n rows that have both row and column in mark."""
    mark = np.ravel([] if mark is None else mark)
    for dof in mark:
        if dof not in range(1, n + 1):
            raise ValueError("mark has dof %s, which is not in the matrix" % dof)
    return np.isin(rows, mark) & np.isin(columns, mark)


def _outer_faces(faces):
    """The rows in faces that belong to only one element, on the outside of a solid."""
    _, first, count = np.unique(np.sort(faces, axis=1), axis=0, return_index=True,
                                return_counts=True)
    return np.sort(first[count == 1])


def topo_to_tri(edof):
    """
    Divide elements into triangles.

    Parameters
    ----------
    edof : array_like
        The nodes of each element, with 3, 4, 6 or 8 nodes. In elements with nodes on the
        sides, the corners come first.

    Returns
    -------
    ndarray
        The three nodes of each triangle: 1 row for each element with 3 nodes, 2 rows for 4
        nodes, 4 rows for 6 nodes and 6 rows for 8 nodes.

    Raises
    ------
    ValueError
        If the elements have another number of nodes.
    """
    edof = np.asarray(edof)
    triangles = {
        3: [[0, 1, 2]],
        4: [[0, 1, 2], [2, 3, 0]],
        6: [[0, 3, 5], [3, 1, 4], [5, 4, 2], [3, 4, 5]],
        8: [[0, 4, 7], [4, 1, 5], [5, 2, 6], [6, 3, 7], [4, 6, 7], [4, 5, 6]],
    }
    if edof.ndim != 2 or edof.shape[1] not in triangles:
        raise ValueError("edof must have 3, 4, 6 or 8 nodes for each element, but has the "
                         "shape %s" % (edof.shape,))
    return edof[:, triangles[edof.shape[1]]].reshape(-1, 3)


# ------------------------------------------------------- boundaries and regions

def _boundary_points(bdofs, coords, dofs, markers):
    """
    The nodes on each boundary. Gives marker, color, coordinates of the nodes, the number of
    boundaries that remain to be drawn at each node, and the place for the label.
    """
    dofs = _node_dofs(dofs, coords)
    markers = _chosen_markers(markers, bdofs)

    # The nodes that have at least one dof on the boundary
    on_boundary = [np.isin(dofs, bdofs[marker]).any(axis=1) for marker in markers]

    # Number of boundaries that are not drawn yet at each node. The first one gets the
    # largest dot, so that all colors are seen
    remaining = np.sum(on_boundary, axis=0)

    boundaries = []
    for i, (marker, nodes) in enumerate(zip(markers, on_boundary)):
        if not nodes.any():
            continue

        # The label is between the nodes nearest the middle, two on a line and four on a surface
        points = coords[nodes]
        distance = np.linalg.norm(points - points.mean(axis=0), axis=1)
        middle = points[np.argmin(distance)]
        nearest = np.argsort(np.linalg.norm(points - middle, axis=1), kind="stable")
        nearest = nearest[:2*(coords.shape[1] - 1)]

        boundaries.append((marker, _MARKER_COLORS[i % len(_MARKER_COLORS)], points,
                           remaining[nodes], points[nearest].mean(axis=0)))
        remaining[nodes] -= 1
    return boundaries


def _element_regions(elements, element_markers):
    """
    The elements with each marker. Gives marker, color, True for the elements in the region,
    and the place for the label.
    """
    element_markers = np.asarray(element_markers)
    if element_markers.shape != (len(elements),):
        raise ValueError("element_markers must have one marker for each element, but has the "
                         "shape %s for %d elements" % (element_markers.shape, len(elements)))

    regions = []
    for i, marker in enumerate(np.unique(element_markers)):
        region = element_markers == marker
        # The label is at the element nearest the middle of the region
        middle = elements[region].mean(axis=1)
        distance = np.linalg.norm(middle - middle.mean(axis=0), axis=1)
        regions.append((marker, _MARKER_COLORS[i % len(_MARKER_COLORS)], region,
                        middle[np.argmin(distance)]))
    return regions


# ------------------------------------------------------- scale factors and curves

def _auto_magnfac(coords, u, magscale=0.1):
    """Magnification that makes the largest displacement magscale times the model size."""
    size = np.max(coords.max(axis=0) - coords.min(axis=0))
    largest = np.max(np.linalg.norm(u, axis=1))
    return magscale*size/largest if largest > 0 else 1.0


def _flux_scale_factor(ex, ey, flux, krel=0.8):
    """
    Automatic arrow scale factor: the mean arrow length becomes krel times
    the mean element size (diagonal of the element bounding box).
    """
    dx = np.max(ex, axis=1) - np.min(ex, axis=1)
    dy = np.max(ey, axis=1) - np.min(ey, axis=1)
    size = np.mean(np.sqrt(dx**2 + dy**2))
    q = np.mean(np.sqrt(flux[:, 0]**2 + flux[:, 1]**2))
    return 0.0 if q == 0 else krel*size/q


def _quad8_edges(x, y, n_points=7):
    """
    Points along the (curved) edges of 8-node elements, one row per
    element, from the element shape functions. n_points per edge should be
    odd, so that the midside nodes are included.
    """

    def shape(t, s):
        return np.array([
            -0.25 * (1 - t) * (1 - s) * (1 + t + s),
            -0.25 * (1 + t) * (1 - s) * (1 - t + s),
            -0.25 * (1 + t) * (1 + s) * (1 - t - s),
            -0.25 * (1 - t) * (1 + s) * (1 + t - s),
            0.5 * (1 - t * t) * (1 - s),
            0.5 * (1 + t) * (1 - s * s),
            0.5 * (1 - t * t) * (1 + s),
            0.5 * (1 - t) * (1 - s * s),
        ])

    g = np.linspace(-1, 1, n_points)
    path = (
        [(t, -1) for t in g[:-1]]
        + [(1, s) for s in g[:-1]]
        + [(t, 1) for t in g[::-1][:-1]]
        + [(-1, s) for s in g[::-1]]
    )
    N = np.array([shape(t, s) for t, s in path])
    return x @ N.T, y @ N.T


def _catmullspline(controlPoints, pointsOnEachSegment=10):
    """
    Returns points on a Catmull-Rom spline that interpolated the control points.
    Inital/end tangents are created by mirroring the second/second-to-last)
    control points in the first/last points.

    Params:
    controlPoints - Numpy array containing the control points of the spline.
                    Each row should contain the x,y,(z) values.
                    [[x1, y2],
                     [x2, y2],
                        ...
                     [xn, yn]]

    pointsOnEachSegment - The number of points on each segment of the curve.
                        If there are n control points and k samplesPerSegment,
                        then there will be (n+1)*k numeric points on the curve.
    """
    controlPoints = np.asarray(controlPoints)  # Convert to array if input is a list.
    if (controlPoints[0, :] == controlPoints[-1, :]).all():
        # If the curve is closed we extend each opposite endpoint to the other side
        CPs = np.vstack((controlPoints[-2, :], controlPoints, controlPoints[1, :]))
    else:  # Else make mirrored endpoints:
        CPs = np.vstack(
            (
                2 * controlPoints[0, :] - controlPoints[1, :],
                controlPoints,
                2 * controlPoints[-1, :] - controlPoints[-2, :],
            )
        )
    M = 0.5 * np.array([[0, 2, 0, 0], [-1, 0, 1, 0], [2, -5, 4, -1], [-1, 3, -3, 1]])
    t = np.linspace(0, 1, pointsOnEachSegment)
    T = np.array([[1, s, pow(s, 2), pow(s, 3)] for s in t])
    return np.asarray(
        np.vstack([T @ M @ CPs[j - 1 : j + 3, :] for j in range(1, len(CPs) - 2)])
    )


def _bspline(controlPoints, pointsOnCurve=20):
    """
    Uniform cubic B-spline.

    Params:
    controlPoints - Control points. Numpy array. One coordinate per row.
    pointsOnCurve - number of sub points per segment

    Mirrored start- and end-points are added if the curve is not closed.
    If the curve is closed some points are duplicated to make the closed
    spline continuous.
    (See http://www.cs.mtu.edu/~shene/COURSES/cs3621/NOTES/spline/B-spline/bspline-curve-closed.html)

    Based on descriptions on:
    http://www.siggraph.org/education/materials/HyperGraph/modeling/splines/b_spline.htm
    http://en.wikipedia.org/wiki/B-spline#Uniform_cubic_B-splines
    """
    controlPoints = np.asarray(controlPoints)  # Convert to array if input is a list.
    if (controlPoints[0, :] == controlPoints[-1, :]).all():
        # If the curve is closed we extend each opposite endpoint to the other side
        CPs = np.vstack((controlPoints[-2, :], controlPoints, controlPoints[1, :]))
    else:  # Else make mirrored endpoints:
        CPs = np.vstack(
            (
                2 * controlPoints[0, :] - controlPoints[1, :],
                controlPoints,
                2 * controlPoints[-1, :] - controlPoints[-2, :],
            )
        )
    M = (1.0 / 6) * np.array(
        [[-1, 3, -3, 1], [3, -6, 3, 0], [-3, 0, 3, 0], [1, 4, 1, 0]]
    )
    t = np.linspace(0, 1, pointsOnCurve)
    T = np.array([[pow(s, 3), pow(s, 2), s, 1] for s in t])

    return np.asarray(
        np.vstack([T @ M @ CPs[i - 1 : i + 3, :] for i in range(1, len(CPs) - 2)])
    )


def _circleArc(start, center, end, pointsOnCurve=20):
    return _ellipseArc(start, center, start, end, pointsOnCurve)


def _ellipseArc(start, center, majAxP, end, pointsOnCurve=20):
    """Input are 3D 1-by-3 numpy arrays or vectors"""
    # First part is to find a similarity transform in 3D that transform the ellipse to
    # the XY-plane with the center at the origin and the major axis of the ellipse along the X-axis.

    # convert to arrays in case inputs are lists:
    (
        start,
        center,
        majAxP,
        end,
    ) = (
        np.asarray(start),
        np.asarray(center),
        np.asarray(majAxP),
        np.asarray(end),
    )

    zPrim = np.cross(start - center, end - center)
    zPrim = zPrim / np.linalg.norm(zPrim)
    xPrim = (majAxP - center) / np.linalg.norm(majAxP - center)
    yPrim = np.cross(zPrim, xPrim)

    # Rotation matrix from ordinary coords to system where ellipse is in the XY-plane. (Actually hstack)
    R = np.vstack((xPrim, yPrim, zPrim)).T
    # Building Transformation matrix. -center is translation vector from ellipse center to origin.
    T = np.hstack((R, np.asarray(center).reshape(-1, 1)))
    # Transformation matrix for homogenous coordinates.
    T = np.vstack((T, [0, 0, 0, 1]))

    # Convert to arrays explicitly to avoid matrix issues
    startHC = np.vstack((np.asarray(start).reshape(-1, 1), [1]))
    # start and end points as column vectors in homogenous coordinates
    endHC = np.vstack((np.asarray(end).reshape(-1, 1), [1]))

    s = np.linalg.inv(T) @ startHC
    # start and end points in the new coordinate system
    e = np.linalg.inv(T) @ endHC

    xs, ys = s[0, 0], s[1, 0]
    # Just extract x & y from the new start and endpoints
    xe, ye = e[0, 0], e[1, 0]

    a = np.sqrt((pow(ye * xs, 2) - pow(xe * ys, 2)) / (pow(ye, 2) - pow(ys, 2)))
    b = np.sqrt(
        (pow(ye * xs, 2) - pow(xe * ys, 2))
        / (
            (pow(ye, 2) - pow(ys, 2))
            * ((pow(xe, 2) - pow(xs, 2)) / (pow(ys, 2) - pow(ye, 2)))
        )
    )

    # atan2 is a function that goes from -pi to pi. It gives the signed angle from the X-axis to point (y,x)
    ts = atan2(ys / b, xs / a)
    # We can't use the (transformed) start- and endpoints directly, but we divide x and y by the
    te = atan2(ye / b, xe / a)
    # ellipse minor&major axes to get the parameter t that corresponds to the point on the ellipse.
    # See ellipse formula: x = a * cos (t), y = b * sin (t).
    # So ts and te are the parameter values of the start- and endpoints (in the transformed coordinate system).

    if ts > te:
        # swap if the start point comes before the endpoint in the parametric parameter that goes around the ellipse.
        ts, te = te, ts
    if te - ts < np.pi:
        # parameter of ellipse curve. NOT angle to point on curve (like it could be for a circle).
        times = np.linspace(ts, te, pointsOnCurve)
    # the shortest parameter distance between start- and end-point stradles the discontinuity that jumps from pi to -pi.
    else:
        # number of points on the first length.
        ps1 = round(pointsOnCurve * (np.pi - te) / (2 * np.pi - te + ts))
        # number of points on the first length.
        ps2 = round(pointsOnCurve * (ts + np.pi) / (2 * np.pi - te + ts))
        times = np.concatenate((np.linspace(te, np.pi, ps1), np.linspace(-np.pi, ts, ps2)))

    ellArc = np.array(
        [[a * np.cos(t), b * np.sin(t)] for t in times]
    ).T  # points on arc (in 2D)
    # Make 3D homogenous coords by adding rows of 0s and 1s.
    zeros_row = np.zeros((1, ellArc.shape[1]))
    ones_row = np.ones((1, ellArc.shape[1]))
    ellArc = np.vstack((ellArc, zeros_row, ones_row))
    ellArc = T @ ellArc  # Transform back to the original coordinate system
    return np.asarray(ellArc.T[:, 0:3])  # return points as an N-by-3 array.


def _geometry_curve(name, points, n_points):
    """Points along a curve in a Geometry, or None if the type of curve is not known."""
    points = np.asarray(points, dtype=float)
    if name == "Spline":
        return _catmullspline(points, n_points)
    if name == "BSpline":
        return _bspline(points, n_points)
    if name == "Circle":
        return _circleArc(*points, pointsOnCurve=n_points)
    if name == "Ellipse":
        return _ellipseArc(*points, pointsOnCurve=n_points)
    return None
