# -*- coding: utf-8 -*-
"""
Meshes of rectangles and boxes, without Gmsh.

The functions return the same five variables as the mesh generator in calfem.mesh.
"""

import numpy as np
import calfem.core as cfc


def rect_mesh(x, y, el_type=3, dofs_per_node=1):
    """
    Create a mesh of a rectangle.

    The nodes are numbered from left to right, starting with the bottom row. The elements
    are numbered in the same way.

    Parameters
    ----------
    x : array_like
        Grid lines in the x-direction, from left to right. There is one element between
        two lines.
    y : array_like
        Grid lines in the y-direction, from bottom to top.
    el_type : int, optional
        2 for triangles with 3 nodes, 3 for quads with 4 nodes and 16 for quads with 8
        nodes, the same numbers as in Gmsh. Triangles are made by dividing each quad in
        two.
    dofs_per_node : int, optional
        Number of dofs in each node.

    Returns
    -------
    coords : ndarray
        Coordinates of the nodes, one row [x, y] for each node.
    edof : ndarray
        Dofs of the elements, one row for each element.
    dofs : ndarray
        Dofs of the nodes, one row for each node.
    bdofs : dict
        Dofs on the sides 'left', 'right', 'bottom' and 'top'.
    element_markers : ndarray
        Marker of each element, 0 for all elements. Change it to use different materials.

    Raises
    ------
    ValueError
        If x or y is not increasing, or el_type is not 2, 3 or 16.

    See Also
    --------
    box_mesh : Mesh of a box in 3D.

    Examples
    --------
    Two elements beside each other:

    >>> import calfem.structured as cfst
    >>> coords, edof, dofs, bdofs, element_markers = cfst.rect_mesh([0, 1, 2], [0, 1])
    >>> print(coords)
    [[0. 0.]
     [1. 0.]
     [2. 0.]
     [0. 1.]
     [1. 1.]
     [2. 1.]]
    >>> print(edof)
    [[1 2 5 4]
     [2 3 6 5]]
    >>> print(bdofs['left'], bdofs['right'])
    [1, 4] [3, 6]
    """
    x = _grid_lines(x, "x")
    y = _grid_lines(y, "y")

    if el_type not in (2, 3, 16):
        raise ValueError("el_type must be 2, 3 or 16, but is %s" % el_type)

    # Number of grid lines from one corner of an element to the next
    step = 1

    if el_type == 16:
        x = _add_middle(x)
        y = _add_middle(y)
        step = 2

    # Coordinates and numbers of the nodes. node[j, i] is the node in x[i], y[j]
    coords = []
    node = np.zeros((len(y), len(x)), dtype=int)

    for j in range(len(y)):
        for i in range(len(x)):
            if el_type == 16 and i % 2 == 1 and j % 2 == 1:
                continue    # no node in the middle of an 8 node element
            coords.append([x[i], y[j]])
            node[j, i] = len(coords)

    # The nodes of each element, counterclockwise
    elements = []

    for j in range(0, len(y) - 1, step):
        for i in range(0, len(x) - 1, step):
            n1 = node[j, i]
            n2 = node[j, i + step]
            n3 = node[j + step, i + step]
            n4 = node[j + step, i]

            if el_type == 2:
                elements.append([n1, n2, n3])
                elements.append([n1, n3, n4])
            elif el_type == 3:
                elements.append([n1, n2, n3, n4])
            else:
                # Nodes in the middle of the sides 1-2, 2-3, 3-4 and 4-1
                n5 = node[j, i + 1]
                n6 = node[j + 1, i + 2]
                n7 = node[j + 2, i + 1]
                n8 = node[j + 1, i]
                elements.append([n1, n2, n3, n4, n5, n6, n7, n8])

    sides = {
        "left": node[:, 0],
        "right": node[:, -1],
        "bottom": node[0, :],
        "top": node[-1, :]
    }

    return _mesh_arrays(coords, elements, sides, dofs_per_node)


def box_mesh(x, y, z, dofs_per_node=1):
    """
    Create a mesh of a box with 8 node solid elements.

    The nodes are numbered along x first, then y and then z. The elements are numbered in
    the same way.

    Parameters
    ----------
    x : array_like
        Grid lines in the x-direction, from left to right. There is one element between
        two lines.
    y : array_like
        Grid lines in the y-direction, from front to back.
    z : array_like
        Grid lines in the z-direction, from bottom to top.
    dofs_per_node : int, optional
        Number of dofs in each node.

    Returns
    -------
    coords : ndarray
        Coordinates of the nodes, one row [x, y, z] for each node.
    edof : ndarray
        Dofs of the elements, one row for each element.
    dofs : ndarray
        Dofs of the nodes, one row for each node.
    bdofs : dict
        Dofs on the sides 'left', 'right', 'front', 'back', 'bottom' and 'top'.
    element_markers : ndarray
        Marker of each element, 0 for all elements. Change it to use different materials.

    Raises
    ------
    ValueError
        If x, y or z is not increasing.

    See Also
    --------
    rect_mesh : Mesh of a rectangle.

    Examples
    --------
    Two elements on top of each other:

    >>> import calfem.structured as cfst
    >>> coords, edof, dofs, bdofs, element_markers = cfst.box_mesh([0, 1], [0, 1], [0, 1, 2])
    >>> print(edof)
    [[ 1  2  4  3  5  6  8  7]
     [ 5  6  8  7  9 10 12 11]]
    >>> print(bdofs['bottom'], bdofs['top'])
    [1, 2, 3, 4] [9, 10, 11, 12]
    """
    x = _grid_lines(x, "x")
    y = _grid_lines(y, "y")
    z = _grid_lines(z, "z")

    # Coordinates and numbers of the nodes. node[k, j, i] is the node in x[i], y[j], z[k]
    coords = []
    node = np.zeros((len(z), len(y), len(x)), dtype=int)

    for k in range(len(z)):
        for j in range(len(y)):
            for i in range(len(x)):
                coords.append([x[i], y[j], z[k]])
                node[k, j, i] = len(coords)

    # The nodes of each element, first the bottom face and then the top face
    elements = []

    for k in range(len(z) - 1):
        for j in range(len(y) - 1):
            for i in range(len(x) - 1):
                elements.append([
                    node[k, j, i], node[k, j, i+1], node[k, j+1, i+1], node[k, j+1, i],
                    node[k+1, j, i], node[k+1, j, i+1], node[k+1, j+1, i+1], node[k+1, j+1, i]
                ])

    sides = {
        "left": node[:, :, 0],
        "right": node[:, :, -1],
        "front": node[:, 0, :],
        "back": node[:, -1, :],
        "bottom": node[0, :, :],
        "top": node[-1, :, :]
    }

    return _mesh_arrays(coords, elements, sides, dofs_per_node)


def _mesh_arrays(coords, elements, sides, dofs_per_node):
    """Replace the node numbers in the elements and on the sides with dofs."""
    coords = np.array(coords)
    dofs = cfc.create_dofs(len(coords), dofs_per_node)

    # The dofs of node n are in row n-1
    edof = np.array([dofs[np.array(nodes) - 1].ravel() for nodes in elements], dtype=np.int64)
    bdofs = {name: dofs[nodes.ravel() - 1].ravel().tolist() for name, nodes in sides.items()}

    element_markers = np.zeros(len(edof), dtype=np.int64)

    return coords, edof, dofs, bdofs, element_markers


def _grid_lines(x, name):
    x = np.asarray(x, dtype=float)
    if x.ndim != 1 or len(x) < 2 or not (np.diff(x) > 0).all():
        raise ValueError("%s must contain two or more increasing coordinates, "
                         "for example np.linspace(0, 1, 11)" % name)
    return x


def _add_middle(x):
    """Add a grid line in the middle between the others."""
    new = np.zeros(2*len(x) - 1)
    new[0::2] = x
    new[1::2] = (x[:-1] + x[1:])/2
    return new
