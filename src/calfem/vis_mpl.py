# -*- coding: utf-8 -*-
"""
CALFEM Visualisation module (matplotlib)

Contains all the functions implementing visualisation routines.
"""

import os

from matplotlib.transforms import Transform
import numpy as np

import matplotlib.pyplot as plt
import matplotlib.collections
import matplotlib.path as mpp
import matplotlib.patches as patches
import matplotlib.patheffects as patheffects
import matplotlib as mpl
import matplotlib.tri as tri

from calfem.core import beam2crd
import calfem.core as cfc

from numpy import sin, cos, pi
from math import atan2

import logging as cflog


g_figures = []


def error(msg):
    """Log error message"""
    cflog.error(msg)


def info(msg):
    """Log information message"""
    cflog.info(msg)


def figure_class():
    """Not used with Matplotlib, returns None. See figure_widget."""
    return None


figureClass = figure_class

cfv_def_mappable = None

def set_mappable(mappable):
    global cfv_def_mappable
    cfv_def_mappable = mappable

cfv_block_at_show = True

def set_block_at_show(show_block):
    cfv_block_at_show = show_block

def ioff():
    plt.ioff()

def ion():
    plt.ion()


def colorbar(**kwargs):
    """Add a colorbar to current figure"""
    global cfv_def_mappable
    if cfv_def_mappable != None:
        cbar = plt.colorbar(mappable=cfv_def_mappable, ax=plt.gca(), **kwargs)
        cfv_def_mappable = None
        return cbar
    else:
        return plt.colorbar(**kwargs)


def axis(*args, **kwargs):
    """Define axis of figure (Matplotlib passthrough)"""
    plt.axis(*args, **kwargs)


def title(*args, **kwargs):
    """Define title of figure (Matplotlib passthrough)"""
    plt.title(*args, **kwargs)


def figure(figure=None, show=True, fig_size=(6, 5.33)):
    """Create a figure, or make an existing figure current."""
    f = None

    if figure == None:
        f = plt.figure(figsize=fig_size)
    else:
        try:
            f = plt.figure(figure.number)
        except AttributeError:
            f = plt.figure(figsize=fig_size)

    if f is not None:
        g_figures.append(f)

    return f


def figure_widget(fig, parent=None):
    """Return a Qt widget showing the figure (used by the geometry editor)."""
    # Imported here so that calfem.vis does not require Qt
    try:
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
        from matplotlib.backends.backend_qtagg import NavigationToolbar2QT as NavigationToolbar
    except ImportError as e:
        raise ImportError(
            "figure_widget requires a Qt binding. Install one with e.g. "
            "pip install calfem-python[pyside6]"
        ) from e

    widget = FigureCanvas(fig)
    #widget.axes = fig.add_subplot(111)
    if parent != None:
        widget.setParent(parent)
    toolbar = NavigationToolbar(widget, widget)
    return widget


def close_all():
    """Close all figures."""
    plt.close("all")


closeAll = close_all

def clf():
    """Clear the current figure"""
    plt.clf()

def close(fig=None):
    """Close a figure, default the current figure"""
    if fig == None:
        plt.close()
    else:
        plt.close(fig)


def gca():
    """Get current axes of the current figure."""
    return plt.gca()


def gcf():
    return plt.gcf()


def subplot(*args):
    """Create a subplot."""
    return plt.subplot(*args)


def camera3d():
    """Not used with Matplotlib."""
    return None


def show_and_wait():
    """Wait for plot to show"""
    global cfv_block_at_show

    if "CFV_NO_BLOCK" in os.environ:
        plt.show(block=False)
    else:
        plt.show(block=cfv_block_at_show)


showAndWait = show_and_wait


def show_and_wait_mpl():
    """Wait for plot to show"""
    plt.show()


def show():
    """Use in Qt applications"""
    plt.show()


showAndWaitMpl = show_and_wait_mpl


def set_figure_dpi(dpi):
    mpl.rcParams["figure.dpi"] = dpi


def text(text, pos, angle=0, **kwargs):
    return plt.text(pos[0], pos[1], text, **kwargs)


add_text = text
addText = text
label = text


def ce2vf(coords, edof, dofs_per_node, el_type):
    """
    Convert coordinates and element topology to vertices and faces for visualization.
    Extracts vertices, faces and vertices per face from input data for use in 
    visualization routines. Handles both 2D and 3D coordinate systems and various
    element types including triangular, quadrilateral, tetrahedral and hexahedral
    elements.

    Parameters
    ----------
    coords : ndarray
        Node coordinates array of shape (n_nodes, 2) for 2D or (n_nodes, 3) for 3D.
        Contains the spatial coordinates of all nodes in the mesh.
    edof : ndarray
        Element degrees of freedom array of shape (n_elements, dofs_per_element).
        Contains the connectivity information for each element.
    dofs_per_node : int
        Number of degrees of freedom per node. Used to extract node numbers
        from the edof array.
    el_type : int
        Element type identifier:
        - 2: Triangular elements
        - 3: Quadrilateral elements  
        - 4: Tetrahedral elements
        - 5: Hexahedral elements
        - 16: 8-node quadrilateral elements

    Returns
    -------
    verts : ndarray
        Vertex coordinates array of shape (n_nodes, 3). For 2D input, z-coordinates
        are padded with zeros.
    faces : ndarray
        Face connectivity array of shape (n_faces, vertices_per_face) containing
        node indices that define each face. For 3D elements, this decomposes
        volume elements into their constituent faces.
    vertices_per_face : int
        Number of vertices per face (3 for triangular faces, 4 for quadrilateral faces).
    is_3d : bool
        Flag indicating whether the problem is 3D (True) or 2D (False).

    Raises
    ------
    ValueError
        If coords array doesn't have 2 or 3 columns, or if el_type is not supported.

    Notes
    -----
    For 3D volume elements (tetrahedra and hexahedra), the function decomposes
    each element into its constituent faces using predefined connectivity matrices.
    The node ordering follows the Gmsh manual conventions.
    For 8-node quadrilateral elements (el_type=16), only the first 4 corner nodes
    are used to define the face.
    """

    if np.shape(coords)[1] == 2:
        is_3d = False
        # pad with zeros to make 3D
        verts = np.hstack((coords, np.zeros([np.shape(coords)[0], 1])))
    elif np.shape(coords)[1] == 3:
        is_3d = True
        verts = coords
    else:
        raise ValueError("coords must be N-by-2 or N-by-3 array")

    if el_type in [2, 4]:  # elements with triangular faces
        vertices_per_face = 3
    elif el_type in [3, 5, 16]:  # elements with rectangular faces
        vertices_per_face = 4
    else:  # [NOTE] This covers all element types available in CALFEM plus tetrahedrons. If more element types are added it is necessary to include them here and below.
        raise ValueError("element type not implemented")

    faces = (edof[:, 0::dofs_per_node] - 1) / dofs_per_node
    # 'faces' here are actually lists of nodes in elements, not in faces necessarily if the elements are in 3D. This case is handled below.

    if el_type in [4, 5]:  # if hexahedrons or tetrahedrons:
        if el_type == 5:
            G = np.array(
                [
                    [0, 3, 2, 1],
                    [0, 1, 5, 4],
                    [4, 5, 6, 7],
                    [2, 6, 5, 1],
                    [2, 3, 7, 6],
                    [0, 4, 7, 3],
                ]
            )  # G is an array that is used to decomposes hexahedrons into its component faces.
        # The numbers are from the node orders (see p94 in the Gmsh manual) and each row makes one face.
        elif el_type == 4:
            G = np.array(
                [[0, 1, 2], [0, 3, 2], [1, 3, 2], [0, 3, 1]]
            )  # This G decomposes tetrahedrons into faces
        faces = np.vstack([faces[i, G] for i in range(faces.shape[0])])
    elif el_type == 16:  # if 8-node-quads:
        # The first 4 nodes are the corners of the high order quad.
        faces = faces[:, 0:4]

    return verts, np.asarray(faces, dtype=int), vertices_per_face, is_3d


def draw_mesh(
    coords,
    edof,
    dofs_per_node,
    el_type,
    title=None,
    color=(0, 0, 0),
    face_color=(0.8, 0.8, 0.8),
    node_color=(0, 0, 0),
    filled=False,
    show_nodes=False,
):
    """
    Draw the lines of a mesh in the current axes. A mesh in 3D is drawn seen from above.

    Parameters
    ----------
    coords : ndarray
        Coordinates of the nodes, one row [x, y] or [x, y, z] for each node.
    edof : ndarray
        Dofs of the elements, one row for each element.
    dofs_per_node : int
        Number of dofs in each node.
    el_type : int
        Element type, the same numbers as in Gmsh. Usually 2 for triangles or 3 for quads.
    title : str, optional
        Title of the figure.
    color : tuple or str, optional
        Color of the lines.
    face_color : tuple or str, optional
        Color of the elements, if filled is True.
    node_color : tuple or str, optional
        Color of the nodes, if show_nodes is True.
    filled : bool, optional
        True to fill the elements with face_color.
    show_nodes : bool, optional
        True to draw a dot at each node.

    See Also
    --------
    draw_node_numbers : Draw the node numbers.
    draw_dof_numbers : Draw the dof numbers.
    draw_element_numbers : Draw the element numbers.
    draw_boundary_markers : Draw the marker of each boundary.
    draw_element_markers : Draw the marker of each region.
    """

    verts, faces, vertices_per_face, is_3d = ce2vf(coords, edof, dofs_per_node, el_type)

    y = verts[:, 0]
    z = verts[:, 1]

    values = np.zeros(faces.shape[0], float)

    def quatplot(y, z, quatrangles, values=[], ax=None, **kwargs):
        if not ax:
            ax = plt.gca()
        yz = np.c_[y, z]
        v = yz[quatrangles]
        if filled:
            pc = matplotlib.collections.PolyCollection(
                v, facecolor=face_color, **kwargs
            )
        else:
            pc = matplotlib.collections.PolyCollection(v, facecolor="none", **kwargs)

        ax.add_collection(pc)
        ax.autoscale()
        return pc

    ax = plt.gca()
    ax.set_aspect("equal")

    pc = quatplot(y, z, faces, values, ax=ax, edgecolor=color)

    if show_nodes:
        ax.plot(y, z, marker="o", ls="", color=node_color)

    if title != None:
        ax.set(title=title)


drawMesh = draw_mesh


def draw_elements(
    ex,
    ey,
    title="",
    color=(0, 0, 0),
    face_color=(0.8, 0.8, 0.8),
    node_color=(0, 0, 0),
    line_style="solid",
    filled=False,
    closed=True,
    show_nodes=False,
):
    """
    Draws wire mesh of model in 2D or 3D. Returns the Mesh object that represents
    the mesh.
    
    Parameters
    ----------
    ex : ndarray
        Element x-coordinates array.
    ey : ndarray
        Element y-coordinates array.
    title : str, optional
        Changes title of the figure. Default "".
    color : tuple or str, optional
        Color of the wire. Defaults to black (0,0,0). Can also be given as a character in 'rgbycmkw'.
    face_color : tuple or str, optional
        Color of the faces. Defaults to (0.8,0.8,0.8). Parameter filled must be True or faces will not be drawn at all.
    node_color : tuple or str, optional
        Color of the nodes. Defaults to black (0,0,0).
    line_style : str, optional
        Line style for drawing. Default "solid".
    filled : bool, optional
        Faces will be drawn if True. Otherwise only the wire is drawn. Default False.
    closed : bool, optional
        Whether elements should be drawn as closed polygons. Default True.
    show_nodes : bool, optional
        Whether to show nodes as markers. Default False.
    """

    if ex.ndim != 1:
        nnodes = ex.shape[1]
        nel = ex.shape[0]
    else:
        nnodes = ex.shape[0]
        nel = 1

    polys = []

    for elx, ely in zip(ex, ey):
        pg = np.zeros((nnodes, 2))
        pg[:, 0] = elx
        pg[:, 1] = ely

        polys.append(pg)

    ax = plt.gca()

    if filled:
        pc = matplotlib.collections.PolyCollection(
            polys,
            facecolor=face_color,
            edgecolor=color,
            linestyle=line_style,
            closed=closed,
        )
    else:
        pc = matplotlib.collections.PolyCollection(
            polys,
            facecolor="none",
            edgecolor=color,
            linestyle=line_style,
            closed=closed,
        )

    ax.add_collection(pc)
    ax.autoscale()

    ax.set_aspect("equal")

    if title != None:
        ax.set(title=title)


_MARKER_COLORS = [
    "#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"
]

# Matplotlib needs several seconds to draw this many numbers
_MAX_NUMBERS = 2000


def _plane_coords(coords):
    """Check that coords has one row [x, y] for each node."""
    coords = np.asarray(coords, dtype=float)
    if coords.ndim != 2 or coords.shape[1] != 2:
        raise ValueError(
            "coords must have one row [x, y] for each node, but has the shape %s. "
            "3D meshes can not be drawn with numbers." % (coords.shape,))
    return coords


def _plane_elements(ex, ey):
    """Check that ex and ey have the same shape, with one row for each element."""
    ex = np.atleast_2d(np.asarray(ex, dtype=float))
    ey = np.atleast_2d(np.asarray(ey, dtype=float))
    if ex.shape != ey.shape:
        raise ValueError("ex and ey must have the same shape, but have %s and %s"
                         % (ex.shape, ey.shape))
    return ex, ey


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


def _draw_text(string, x, y, offset=(0, 0), **kwargs):
    """Draw text at a distance in points from x, y. It is hidden if x, y is outside the axes."""
    plt.gca().annotate(string, (x, y), xytext=offset, textcoords="offset points",
                       annotation_clip=True, **kwargs)


def _draw_marker_label(marker, x, y, color, font_size, offset=(0, 0)):
    """Draw the marker in a box with a coloured frame."""
    _draw_text(str(marker), x, y, offset, ha="center", va="center", fontsize=font_size,
               zorder=8, bbox=dict(boxstyle="round,pad=0.25", facecolor="white",
                                   edgecolor=color, linewidth=1.5))


def _draw_node_texts(coords, nodes, texts, offset, align, dot_color, color, font_size):
    """Draw a dot and a text at each node."""
    ax = plt.gca()
    x, y = coords[nodes - 1].T
    ax.plot(x, y, "o", markersize=3, color=dot_color, zorder=5)
    # A white outline makes the text readable on top of the lines
    outline = [patheffects.withStroke(linewidth=2.5, foreground="white")]
    for xn, yn, string in zip(x, y, texts):
        _draw_text(string, xn, yn, offset, ha="left", va=align, color=color,
                   fontsize=font_size, zorder=7, path_effects=outline)
    ax.set_aspect("equal")


def draw_node_numbers(coords, nodes=None, color="black", font_size=9):
    """
    Draw a dot and the node number at each node.

    Draw the mesh first, with draw_mesh or eldraw2. Numbers outside the axes are not
    drawn, so zoom in to read the numbers in a large mesh.

    Parameters
    ----------
    coords : array_like
        Coordinates of the nodes, one row [x, y] for each node.
    nodes : array_like, optional
        The node numbers to draw, starting with 1. All nodes if not given.
    color : tuple or str, optional
        Color of the numbers and dots.
    font_size : float, optional
        Size of the numbers in points.

    Raises
    ------
    ValueError
        If the mesh is in 3D, a node does not exist or there are more than 2000 numbers.

    See Also
    --------
    draw_dof_numbers : Draw the dof numbers.
    draw_element_numbers : Draw the element numbers.

    Examples
    --------
    >>> import calfem.structured as cfst
    >>> import calfem.vis_mpl as cfv
    >>> coords, edof, dofs, bdofs, element_markers = cfst.rect_mesh([0, 1, 2], [0, 1])
    >>> cfv.draw_mesh(coords, edof, dofs_per_node=1, el_type=3)
    >>> cfv.draw_node_numbers(coords)
    """
    coords = _plane_coords(coords)
    nodes = _chosen_numbers(nodes, len(coords), "nodes")
    _draw_node_texts(coords, nodes, [str(n) for n in nodes], (4, 3), "bottom",
                     color, color, font_size)


def draw_dof_numbers(coords, dofs, nodes=None, color="#1757ac", font_size=8):
    """
    Draw the dof numbers of each node, below the node.

    Parameters
    ----------
    coords : array_like
        Coordinates of the nodes, one row [x, y] for each node.
    dofs : array_like
        Dofs of the nodes, one row for each node.
    nodes : array_like, optional
        The nodes to draw dof numbers for, starting with 1. All nodes if not given.
    color : tuple or str, optional
        Color of the numbers.
    font_size : float, optional
        Size of the numbers in points.

    Raises
    ------
    ValueError
        If the mesh is in 3D, dofs does not have one row for each node, a node does not
        exist or there are more than 2000 nodes.

    See Also
    --------
    draw_node_numbers : Draw the node numbers.

    Examples
    --------
    >>> import calfem.structured as cfst
    >>> import calfem.vis_mpl as cfv
    >>> coords, edof, dofs, bdofs, element_markers = cfst.rect_mesh(
    ...     [0, 1, 2], [0, 1], dofs_per_node=2)
    >>> cfv.draw_mesh(coords, edof, dofs_per_node=2, el_type=3)
    >>> cfv.draw_dof_numbers(coords, dofs)
    """
    coords = _plane_coords(coords)
    dofs = _node_dofs(dofs, coords)
    nodes = _chosen_numbers(nodes, len(coords), "nodes")
    texts = [", ".join(str(dof) for dof in dofs[n - 1]) for n in nodes]
    _draw_node_texts(coords, nodes, texts, (4, -3), "top", "black", color, font_size)


def draw_element_numbers(ex, ey, elements=None, color="black", font_size=9):
    """
    Draw the element number in a circle in the middle of each element.

    The number of a bar or beam is a little closer to the first node, so that the numbers
    of two crossing bars are not on top of each other.

    Parameters
    ----------
    ex, ey : array_like
        Coordinates of the element nodes, one row for each element.
    elements : array_like, optional
        The element numbers to draw, starting with 1. All elements if not given.
    color : tuple or str, optional
        Color of the numbers and circles.
    font_size : float, optional
        Size of the numbers in points.

    Raises
    ------
    ValueError
        If ex and ey have different shapes, an element does not exist or there are more
        than 2000 numbers.

    See Also
    --------
    draw_node_numbers : Draw the node numbers.
    draw_element_markers : Draw the marker of each region.

    Examples
    --------
    >>> import calfem.vis_mpl as cfv
    >>> ex = [[0, 0], [0, 4], [4, 4]]
    >>> ey = [[0, 3], [3, 3], [3, 0]]
    >>> cfv.eldraw2(ex, ey)
    >>> cfv.draw_element_numbers(ex, ey)
    """
    ex, ey = _plane_elements(ex, ey)
    elements = _chosen_numbers(elements, len(ex), "elements")

    if ex.shape[1] == 2:
        x = 0.6*ex[:, 0] + 0.4*ex[:, 1]
        y = 0.6*ey[:, 0] + 0.4*ey[:, 1]
    else:
        x = ex.mean(axis=1)
        y = ey.mean(axis=1)

    for n in elements:
        _draw_text(str(n), x[n - 1], y[n - 1], ha="center", va="center",
                   color=color, fontsize=font_size, zorder=6,
                   bbox=dict(boxstyle="circle,pad=0.2", facecolor="white",
                             edgecolor=color, linewidth=0.7))


def draw_boundary_markers(bdofs, coords, dofs, markers=None, font_size=10):
    """
    Draw the nodes on each boundary in one color, and a label with the marker.

    A corner that belongs to two boundaries gets a dot with two colors. There are eight
    colors, which are used again if there are more markers.

    Parameters
    ----------
    bdofs : dict
        Dofs on the boundary for each marker.
    coords : array_like
        Coordinates of the nodes, one row [x, y] for each node.
    dofs : array_like
        Dofs of the nodes, one row for each node.
    markers : list, optional
        The markers to draw. All markers if not given, except marker 0, which has the
        lines without a marker in a mesh from Gmsh.
    font_size : float, optional
        Size of the labels in points.

    Raises
    ------
    ValueError
        If the mesh is in 3D, dofs does not have one row for each node or a marker is not
        in bdofs.

    See Also
    --------
    draw_element_markers : Draw the marker of each region.

    Examples
    --------
    >>> import calfem.structured as cfst
    >>> import calfem.vis_mpl as cfv
    >>> coords, edof, dofs, bdofs, element_markers = cfst.rect_mesh([0, 1, 2], [0, 1])
    >>> cfv.draw_mesh(coords, edof, dofs_per_node=1, el_type=3)
    >>> cfv.draw_boundary_markers(bdofs, coords, dofs, markers=["left", "right"])
    """
    coords = _plane_coords(coords)
    dofs = _node_dofs(dofs, coords)

    if markers is None:
        markers = [marker for marker in bdofs if marker != 0]
    elif isinstance(markers, str) or np.ndim(markers) == 0:
        markers = [markers]

    for marker in markers:
        if marker not in bdofs:
            raise ValueError("markers has %r, which is not in bdofs. It has %s"
                             % (marker, list(bdofs)))

    # The nodes that have at least one dof on the boundary
    on_boundary = [np.isin(dofs, bdofs[marker]).any(axis=1) for marker in markers]

    # Number of boundaries that are not drawn yet at each node. The first one gets the
    # largest dot, so that all colors are seen
    remaining = np.sum(on_boundary, axis=0)

    ax = plt.gca()

    for i, (marker, nodes) in enumerate(zip(markers, on_boundary)):
        if not nodes.any():
            continue

        color = _MARKER_COLORS[i % len(_MARKER_COLORS)]
        points = coords[nodes]
        diameter = 7 + 5*(remaining[nodes] - 1)
        ax.scatter(points[:, 0], points[:, 1], s=diameter**2, color=color, linewidths=0,
                   zorder=4 + i/len(markers))
        remaining[nodes] -= 1

        # The label is between two nodes near the middle of the boundary
        distance = np.linalg.norm(points - points.mean(axis=0), axis=1)
        middle = points[np.argmin(distance)]
        nearest = np.argsort(np.linalg.norm(points - middle, axis=1))[:2]
        x, y = points[nearest].mean(axis=0)
        _draw_marker_label(marker, x, y, color, font_size)

    ax.set_aspect("equal")


def draw_element_markers(ex, ey, element_markers, font_size=10):
    """
    Draw the elements of each region in one color, and a label with the marker.

    There are eight colors, which are used again if there are more markers.

    Parameters
    ----------
    ex, ey : array_like
        Coordinates of the element nodes, one row for each element.
    element_markers : array_like
        Marker of each element.
    font_size : float, optional
        Size of the labels in points.

    Raises
    ------
    ValueError
        If ex and ey have different shapes or element_markers does not have one marker for
        each element.

    See Also
    --------
    draw_boundary_markers : Draw the marker of each boundary.
    draw_element_numbers : Draw the element numbers.

    Examples
    --------
    >>> import calfem.core as cfc
    >>> import calfem.structured as cfst
    >>> import calfem.vis_mpl as cfv
    >>> coords, edof, dofs, bdofs, element_markers = cfst.rect_mesh([0, 1, 2], [0, 1])
    >>> element_markers[1] = 5
    >>> ex, ey = cfc.coordxtr(edof, coords, dofs)
    >>> cfv.draw_element_markers(ex, ey, element_markers)
    """
    ex, ey = _plane_elements(ex, ey)
    element_markers = np.asarray(element_markers)

    if element_markers.shape != (len(ex),):
        raise ValueError("element_markers must have one marker for each element, but has the "
                         "shape %s for %d elements" % (element_markers.shape, len(ex)))

    # The corners come first in elements with nodes on the sides
    corners = {6: 3, 8: 4, 9: 4}.get(ex.shape[1], ex.shape[1])
    line_width = 6 if corners == 2 else 0

    ax = plt.gca()

    for i, marker in enumerate(np.unique(element_markers)):
        color = _MARKER_COLORS[i % len(_MARKER_COLORS)]
        x = ex[element_markers == marker, :corners]
        y = ey[element_markers == marker, :corners]
        ax.add_collection(matplotlib.collections.PolyCollection(
            np.dstack((x, y)), facecolor=color, edgecolor=color, linewidth=line_width,
            alpha=0.25, zorder=0))

        # The label is below the middle of an element, where the element number is
        middle = np.column_stack((x.mean(axis=1), y.mean(axis=1)))
        distance = np.linalg.norm(middle - middle.mean(axis=0), axis=1)
        x, y = middle[np.argmin(distance)]
        _draw_marker_label(marker, x, y, color, font_size, offset=(0, -17))

    ax.autoscale_view()
    ax.set_aspect("equal")


def draw_node_circles(
    ex,
    ey,
    title="",
    color=(0, 0, 0),
    face_color=(0.8, 0.8, 0.8),
    filled=False,
    marker_type="o",
):
    """
    Draw a marker at each element node in the current axes.

    Parameters
    ----------
    ex : ndarray
        Element x-coordinates, one row for each element.
    ey : ndarray
        Element y-coordinates, one row for each element.
    title : str, optional
        Title of the figure.
    color : tuple or str, optional
        Color of the markers.
    face_color : tuple or str, optional
        Not used.
    filled : bool, optional
        True for filled markers, otherwise only the outline is drawn.
    marker_type : str, optional
        Matplotlib marker, for example "o" or "x".

    See Also
    --------
    draw_node_numbers : Draw a dot and the node number at each node.
    """

    nel = ex.shape[0]
    nnodes = ex.shape[1]

    nodes = []

    x = []
    y = []

    for elx, ely in zip(ex, ey):
        for xx, yy in zip(elx, ely):
            x.append(xx)
            y.append(yy)

    ax = plt.gca()

    if filled:
        ax.scatter(x, y, color=color, marker=marker_type)
    else:
        ax.scatter(x, y, edgecolor=color, color="none", marker=marker_type)

    ax.autoscale()

    ax.set_aspect("equal")

    if title != None:
        ax.set(title=title)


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


def draw_element_values(
    values,
    coords,
    edof,
    dofs_per_node,
    el_type,
    displacements=None,
    draw_elements=True,
    draw_undisplaced_mesh=False,
    magnfac=1.0,
    title=None,
    color=(0, 0, 0),
    node_color=(0, 0, 0),
):
    """
    Draws scalar element values in 2D or 3D.

    Parameters
    ----------
    values : array_like
        An N-by-1 array or a list of scalars. The Scalar values of the elements. ev[i] should be the value of element i.
    coords : array_like
        An N-by-2 or N-by-3 array. Row i contains the x,y,z coordinates of node i.
    edof : array_like
        An E-by-L array. Element topology. (E is the number of elements and L is the number of dofs per element)
    dofs_per_node : int
        Dofs per node.
    el_type : int
        Element Type. See Gmsh manual for details. Usually 2 for triangles or 3 for quadrangles.
    displacements : array_like, optional
        An N-by-2 or N-by-3 array. Row i contains the x,y,z displacements of node i.
    draw_elements : bool, optional
        True if mesh wire should be drawn. Default True.
    draw_undisplaced_mesh : bool, optional
        True if the wire of the undisplaced mesh should be drawn on top of the displaced mesh. Default False. Use only if displacements != None.
    magnfac : float, optional
        Magnification factor. Displacements are multiplied by this value. Use this to make small displacements more visible.
    title : str, optional
        Changes title of the figure. Default "Element Values".
    color : tuple or str, optional
        Color of the wire.
    node_color : tuple or str, optional
        Color of the nodes.
    """

    if draw_undisplaced_mesh:
        draw_mesh(coords, edof, dofs_per_node, el_type, color=(0.5, 0.5, 0.5))

    coords = np.asarray(coords, dtype=float)

    if displacements is not None:
        u = _nodal_displacements(displacements, coords, dofs_per_node)
        coords = coords + magnfac * u

    verts, faces, vertices_per_face, is_3d = ce2vf(coords, edof, dofs_per_node, el_type)

    y = verts[:, 0]
    z = verts[:, 1]

    def quatplot(y, z, quatrangles, values=[], ax=None, **kwargs):
        if not ax:
            ax = plt.gca()
        yz = np.c_[y, z]
        v = yz[quatrangles]
        pc = matplotlib.collections.PolyCollection(v, **kwargs)

        pc.set_array(np.asarray(values))
        ax.add_collection(pc)
        ax.autoscale()
        return pc

    fig = plt.gcf()
    ax = plt.gca()
    ax.set_aspect("equal")

    if draw_elements:
        pc = quatplot(y, z, faces, values, ax=ax, edgecolor=color)
    else:
        pc = quatplot(y, z, faces, values, ax=ax, edgecolor=None)

    set_mappable(pc)

    if title != None:
        ax.set(title=title)


def _flux_scale_factor(ex, ey, flux, krel=0.8):
    """
    Automatic arrow scale factor: the mean arrow length becomes krel times
    the mean element size (diagonal of the element bounding box).
    """
    nel = ex.shape[0]
    dx = np.max(ex, axis=1) - np.min(ex, axis=1)
    dy = np.max(ey, axis=1) - np.min(ey, axis=1)
    lm = np.sum(np.sqrt(dx**2 + dy**2)) / nel
    qm = np.sum(np.sqrt(flux[:, 0]**2 + flux[:, 1]**2)) / nel

    if qm == 0:
        return 0.0
    return lm * krel / qm


def draw_element_flux(
    flux,
    coords,
    edof,
    dofs_per_node,
    el_type,
    scale=None,
    color=(0, 0, 0),
    color_by_magnitude=False,
    cmap=None,
    draw_elements=False,
    element_color=(0.6, 0.6, 0.6),
    arrow_width=0.003,
    title=None,
    ax=None,
):
    """
    Draws element flux (flow) vectors as arrows at the element centroids
    of a 2D mesh. Modern equivalent of elflux2.

    Parameters
    ----------
    flux : array_like
        An E-by-2 array. Row i contains the flux vector [qx, qy] of
        element i, e.g. from flw2qs, flw2ts or flw2i4s.
    coords : array_like
        An N-by-2 array. Row i contains the x,y coordinates of node i.
    edof : array_like
        An E-by-L array. Element topology. (E is the number of elements
        and L is the number of dofs per element)
    dofs_per_node : int
        Dofs per node.
    el_type : int
        Element Type. See Gmsh manual for details. 2 for triangles,
        3 for quadrangles or 16 for 8-node quadrangles.
    scale : float, optional
        Scale factor = arrow length / flux magnitude. If omitted, an
        automatic scale factor is calculated so that the mean arrow length
        is 0.8 times the mean element size.
    color : tuple or str, optional
        Color of the arrows. Default black. Ignored if color_by_magnitude
        is True.
    color_by_magnitude : bool, optional
        Color the arrows by the flux magnitude. The arrows are then set as
        the current mappable, so colorbar() can be used. Default False.
    cmap : str or matplotlib.colors.Colormap, optional
        Colormap used when color_by_magnitude is True.
    draw_elements : bool, optional
        Draw the element mesh under the arrows. Default False.
    element_color : tuple or str, optional
        Color of the element mesh, if draw_elements is True.
    arrow_width : float, optional
        Arrow shaft width as a fraction of the plot width. Default 0.003.
    title : str, optional
        Changes title of the figure.
    ax : matplotlib.axes.Axes, optional
        Axes to plot on. If omitted, the current axes are used.

    Returns
    -------
    scale : float
        Scale factor used for the arrows. Pass it to subsequent calls to
        draw several flux fields with the same scale.
    """

    flux = np.asarray(flux, dtype=float)
    coords = np.asarray(coords, dtype=float)
    edof = np.asarray(edof)

    if coords.shape[1] != 2:
        raise ValueError("draw_element_flux only supports 2D meshes.")
    if flux.ndim != 2 or flux.shape[1] < 2:
        raise ValueError("flux must be an E-by-2 array of [qx, qy].")
    if flux.shape[0] != edof.shape[0]:
        raise ValueError(
            "Check size of flux! There must be one row for each element."
        )

    verts, faces, vertices_per_face, is_3d = ce2vf(coords, edof, dofs_per_node, el_type)

    ex = verts[faces, 0]
    ey = verts[faces, 1]

    if scale is None:
        scale = _flux_scale_factor(ex, ey, flux)

    if ax is None:
        ax = plt.gca()
    ax.set_aspect("equal")

    if draw_elements:
        polys = np.stack((ex, ey), axis=2)
        pc = matplotlib.collections.PolyCollection(
            polys, facecolor="none", edgecolor=element_color
        )
        ax.add_collection(pc)
        ax.autoscale()

    x0 = np.mean(ex, axis=1)
    y0 = np.mean(ey, axis=1)
    u = scale * flux[:, 0]
    v = scale * flux[:, 1]

    quiver_args = dict(
        angles="xy",
        scale_units="xy",
        scale=1,
        pivot="mid",
        width=arrow_width,
    )

    if color_by_magnitude:
        magnitude = np.sqrt(flux[:, 0]**2 + flux[:, 1]**2)
        q = ax.quiver(x0, y0, u, v, magnitude, cmap=cmap, **quiver_args)
        set_mappable(q)
    else:
        q = ax.quiver(x0, y0, u, v, color=color, **quiver_args)

    # quiver does not update the data limits, include the arrow tips
    ax.update_datalim(np.column_stack((
        np.concatenate((x0 - u/2, x0 + u/2)),
        np.concatenate((y0 - v/2, y0 + v/2)),
    )))
    ax.autoscale_view()

    if title != None:
        ax.set(title=title)

    return scale


def draw_displacements(
    a,
    coords,
    edof,
    dofs_per_node,
    el_type,
    draw_undisplaced_mesh=False,
    magnfac=-1.0,
    magscale=0.1,
    title=None,
    color=(0, 0, 0),
    node_color=(0, 0, 0),
):
    """
    Draws the displaced mesh in 2D.

    Parameters
    ----------
    a : array_like
        Global displacement vector, or an N-by-2 array where row i contains
        the x,y displacements of node i.
    coords : array_like
        An N-by-2 array. Row i contains the x,y coordinates of node i.
    edof : array_like
        An E-by-L array. Element topology. (E is the number of elements and L is the number of dofs per element)
    dofs_per_node : int
        Dofs per node.
    el_type : int
        Element Type. See Gmsh manual for details. Usually 2 for triangles or 3 for quadrangles.
    draw_undisplaced_mesh : bool
        True if the undisplaced mesh should also be drawn (in light gray). Default False.
    magnfac : float
        Magnification factor. Displacements are multiplied by this value. Use this to make small displacements more visible.
        If negative (default), it is chosen so that the largest displacement is magscale times the model size.
    magscale : float
        Largest displacement relative to the model size when magnfac is automatic. Default 0.1.
    title : str
        Changes title of the figure.
    """

    if draw_undisplaced_mesh:
        draw_mesh(coords, edof, dofs_per_node, el_type, color=(0.8, 0.8, 0.8))

    coords = np.asarray(coords, dtype=float)

    if a is not None:
        u = _nodal_displacements(a, coords, dofs_per_node)

        if magnfac is None or magnfac < 0:
            max_size = np.max(np.max(coords, axis=0) - np.min(coords, axis=0))
            max_disp = np.max(np.linalg.norm(u, axis=1))
            magnfac = magscale * max_size / max_disp if max_disp > 0 else 1.0

        coords = coords + magnfac * u

    verts, faces, vertices_per_face, is_3d = ce2vf(coords, edof, dofs_per_node, el_type)

    y = verts[:, 0]
    z = verts[:, 1]

    values = []

    def quatplot(y, z, quatrangles, values=[], ax=None, **kwargs):
        if not ax:
            ax = plt.gca()
        yz = np.c_[y, z]
        v = yz[quatrangles]
        pc = matplotlib.collections.PolyCollection(v, **kwargs)

        ax.add_collection(pc)
        ax.autoscale()
        return pc

    ax = plt.gca()
    ax.set_aspect("equal")

    pc = quatplot(
        y, z, faces, values, ax=ax, edgecolor=(0.3, 0.3, 0.3), facecolor="none"
    )

    if title != None:
        ax.set(title=title)


def create_ordered_polys(geom, N=10):
    """
    Creates ordered polygons from the geometry definition.
    This function processes geometry surfaces by converting their constituent curves
    into ordered polygon representations. Each curve is discretized into N points
    based on its type (Spline, BSpline, Circle, or Ellipse), and the resulting
    polygons are ordered such that consecutive curves share endpoints.

    Parameters
    ----------
    geom : object
        Geometry object containing surfaces and curves definitions. Must have
        'surfaces' and 'curves' attributes, and a 'get_point_coords' method.
    N : int, optional
        Number of points to use for curve discretization (default is 10).
        Note: This parameter is overridden to 10 within the function.
    
    Returns
    -------
    list of numpy.ndarray
        List of ordered polygons, where each polygon is a numpy array of shape
        (n_points, 3) representing the coordinates of points forming the polygon
        boundary. Each polygon corresponds to a surface in the geometry.
    
    Notes
    -----
    - The function assumes curves can be connected end-to-end to form closed polygons
    - Curves are automatically flipped if needed to maintain proper ordering
    - Only processes the outer boundary of surfaces (holes are ignored)
    - Supported curve types: Spline, BSpline, Circle, Ellipse
    """

    N = 10

    o_polys = []

    for id, (surf_name, curve_ids, holes, _, _, _) in geom.surfaces.items():
        polygon = np.empty((0, 3), float)

        polys = []

        for curve_id in curve_ids:
            curve_name, curve_points, _, _, _, _ = geom.curves[curve_id]
            points = geom.get_point_coords(curve_points)

            if curve_name == "Spline":
                P = _catmullspline(points, N)
            if curve_name == "BSpline":
                P = _bspline(points, N)
            if curve_name == "Circle":
                P = _circleArc(*points, pointsOnCurve=N)
            if curve_name == "Ellipse":
                P = _ellipseArc(*points, pointsOnCurve=N)

            polys.append(P)

        ordered_polys = []

        ordered_polys.append(polys.pop())

        while len(polys) != 0:
            p0 = ordered_polys[-1]
            for p in polys:
                if np.allclose(p0[-1], p[0]):
                    ordered_polys.append(polys.pop())
                    break
                elif np.allclose(p0[-1], p[-1]):
                    ordered_polys.append(np.flipud(polys.pop()))
                    break

        for p in ordered_polys:
            polygon = np.concatenate((polygon, p))

        o_polys.append(polygon)

    return o_polys


def draw_ordered_polys(o_polys):
    """
    Draw ordered polygons on the current matplotlib axes.

    This function takes a collection of ordered polygons and renders them as patches
    on the current matplotlib axes. Each polygon is drawn with an orange face color
    and a line width of 1.

    Parameters
    ----------
    o_polys : array-like
        A collection of polygons where each polygon is represented as a numpy array
        with shape (n_vertices, 2) or (n_vertices, 3+). Only the first two columns
        (x, y coordinates) are used for drawing.

    Notes
    -----
    - The function uses the current matplotlib axes (plt.gca())
    - All polygons are drawn with orange face color and line width of 1
    - Only the first two columns of each polygon array are used for coordinates
    - The function requires matplotlib.pyplot, matplotlib.path, and matplotlib.patches
      to be imported as plt, mpp, and patches respectively

    Examples
    --------
    >>> import numpy as np
    >>> import matplotlib.pyplot as plt
    >>> # Create a simple triangle
    >>> triangle = np.array([[0, 0], [1, 0], [0.5, 1], [0, 0]])
    >>> draw_ordered_polys([triangle])
    >>> plt.show()
    """
    for poly in o_polys:
        ax = plt.gca()
        path = mpp.Path(poly[:, 0:2])
        patch = patches.PathPatch(path, facecolor="orange", lw=1)
        ax.add_patch(patch)


def point_in_geometry(o_polys, point):
    """
    Check if a point is inside any of the given polygons.

    Parameters
    ----------
    o_polys : list
        List of polygon arrays, where each polygon is represented as a numpy array
        with coordinates in the first two columns (x, y coordinates).
    point : array-like
        A point represented as [x, y] coordinates to test for containment.

    Returns
    -------
    bool
        True if the point is inside any of the polygons, False otherwise.

    Notes
    -----
    This function uses matplotlib's Path.contains_points() method to perform
    the point-in-polygon test. The function returns True as soon as the point
    is found to be inside any polygon (short-circuit evaluation).
    """
    for poly in o_polys:
        path = mpp.Path(poly[:, 0:2])
        inside = path.contains_points([point])

        if inside:
            return True

    return False


def topo_to_tri(edof):
    """
    Convert element topology to triangular elements for visualization.
    This function converts different element topologies (triangular, quadrilateral, 
    and 8-node elements) into triangular elements suitable for mesh visualization 
    and plotting.

    Parameters
    ----------
    edof : numpy.ndarray
        Element topology array where each row represents an element and columns 
        represent the node indices. Supported shapes:
        - (n, 3): Triangular elements (returned as-is)
        - (n, 4): Quadrilateral elements (split into 2 triangles each)
        - (n, 8): 8-node elements (split into 6 triangles each)

    Returns
    -------
    numpy.ndarray
        Triangular element topology array with shape (m, 3) where m depends 
        on the input topology:
        - Triangular input: m = n (no change)
        - Quadrilateral input: m = 2*n
        - 8-node input: m = 6*n

    Raises
    ------
    Error
        If the element topology is not supported (i.e., edof.shape[1] is not 3, 4, or 8).

    Notes
    -----
    - For quadrilateral elements, the splitting pattern creates two triangles 
      using nodes [0,1,2] and [2,3,0]
    - For 8-node elements, the splitting creates 6 triangles to represent 
      the element faces for 3D visualization
    """

    if edof.shape[1] == 3:
        return edof
    elif edof.shape[1] == 4:
        new_edof = np.zeros((edof.shape[0] * 2, 3), int)
        new_edof[0::2, 0] = edof[:, 0]
        new_edof[0::2, 1] = edof[:, 1]
        new_edof[0::2, 2] = edof[:, 2]
        new_edof[1::2, 0] = edof[:, 2]
        new_edof[1::2, 1] = edof[:, 3]
        new_edof[1::2, 2] = edof[:, 0]
        return new_edof
    elif edof.shape[1] == 8:
        new_edof = np.zeros((edof.shape[0] * 6, 3), int)
        new_edof[0::6, 0] = edof[:, 0]
        new_edof[0::6, 1] = edof[:, 4]
        new_edof[0::6, 2] = edof[:, 7]
        new_edof[1::6, 0] = edof[:, 4]
        new_edof[1::6, 1] = edof[:, 1]
        new_edof[1::6, 2] = edof[:, 5]
        new_edof[2::6, 0] = edof[:, 5]
        new_edof[2::6, 1] = edof[:, 2]
        new_edof[2::6, 2] = edof[:, 6]
        new_edof[3::6, 0] = edof[:, 6]
        new_edof[3::6, 1] = edof[:, 3]
        new_edof[3::6, 2] = edof[:, 7]
        new_edof[4::6, 0] = edof[:, 4]
        new_edof[4::6, 1] = edof[:, 6]
        new_edof[4::6, 2] = edof[:, 7]
        new_edof[5::6, 0] = edof[:, 4]
        new_edof[5::6, 1] = edof[:, 5]
        new_edof[5::6, 2] = edof[:, 6]
        return new_edof
    else:
        error("Element topology not supported.")


def draw_nodal_values_contourf(
    values,
    coords,
    edof,
    levels=12,
    title=None,
    dofs_per_node=None,
    el_type=None,
    draw_elements=False,
):
    """
    Draw filled contour plot of nodal values on a finite element mesh.
    This function creates a filled contour plot (tricontourf) to visualize scalar values
    at the nodes of a finite element mesh. The contours are interpolated over triangular
    elements derived from the mesh topology.
    Parameters
    ----------
    values : array_like
        Nodal values to be plotted as contours. Should have one value per node.
    coords : array_like
        Node coordinates array with shape (n_nodes, 2) where each row contains
        [x, y] coordinates of a node.
    edof : array_like
        Element topology array defining the connectivity between elements and
        degrees of freedom/nodes.
    levels : int, optional
        Number of contour levels to draw. Default is 12.
    title : str, optional
        Title for the plot. If None, no title is set. Default is None.
    dofs_per_node : int, optional
        Number of degrees of freedom per node. Required if draw_elements is True.
        Default is None.
    el_type : str, optional
        Element type identifier. Required if draw_elements is True. Default is None.
    draw_elements : bool, optional
        Whether to overlay the mesh elements on the contour plot. If True,
        dofs_per_node and el_type must be specified. Default is False.
    Notes
    -----
    - The function uses matplotlib's tricontourf for creating filled contours
    - Element topology is converted to triangular connectivity using topo_to_tri
    - The plot aspect ratio is set to 'equal' for proper geometric representation
    - If draw_elements is True but required parameters are missing, an info message is displayed
    Examples
    --------
    >>> coords = np.array([[0, 0], [1, 0], [0.5, 1]])
    >>> edof = np.array([[1, 2, 3]])
    >>> values = np.array([1.0, 2.0, 1.5])
    >>> draw_nodal_values_contourf(values, coords, edof, levels=10, title="Temperature")
    """

    edof_tri = topo_to_tri(edof)

    ax = plt.gca()
    ax.set_aspect("equal")

    x, y = coords.T
    v = np.asarray(values)
    plt.tricontourf(x, y, edof_tri - 1, v.ravel(), levels)

    if draw_elements:
        if dofs_per_node != None and el_type != None:
            draw_mesh(coords, edof, dofs_per_node, el_type, color=(0.2, 0.2, 0.2))
        else:
            info("dofs_per_node and el_type must be specified to draw the mesh.")

    if title != None:
        ax.set(title=title)


def draw_nodal_values_contour(
    values,
    coords,
    edof,
    levels=12,
    title=None,
    dofs_per_node=None,
    el_type=None,
    draw_elements=False,
):      
    """
    Draw contour plot of nodal values on a triangulated mesh.

    Parameters
    ----------
    values : array_like
        Nodal values to be plotted as contours.
    coords : array_like
        Coordinates of nodes in the mesh, shape (n_nodes, 2).
    edof : array_like
        Element degrees of freedom connectivity matrix.
    levels : int, optional
        Number of contour levels to draw, default is 12.
    title : str, optional
        Title for the plot, default is None.
    dofs_per_node : int, optional
        Number of degrees of freedom per node, required if draw_elements is True.
    el_type : str, optional
        Element type, required if draw_elements is True.
    draw_elements : bool, optional
        Whether to draw the mesh elements on top of contours, default is False.

    Notes
    -----
    The function creates a triangulated contour plot using matplotlib's tricontour.
    If draw_elements is True, both dofs_per_node and el_type must be specified
    to draw the mesh overlay.

    The plot uses equal aspect ratio and displays contours of the provided
    nodal values interpolated over the triangulated mesh.
    """
    edof_tri = topo_to_tri(edof)

    ax = plt.gca()
    ax.set_aspect("equal")

    x, y = coords.T
    v = np.asarray(values)
    plt.tricontour(x, y, edof_tri - 1, v.ravel(), levels)

    if draw_elements:
        if dofs_per_node != None and el_type != None:
            draw_mesh(coords, edof, dofs_per_node, el_type, color=(0.2, 0.2, 0.2))
        else:
            info("dofs_per_node and el_type must be specified to draw the mesh.")

    if title != None:
        ax.set(title=title)


def draw_nodal_values_shaded(
    values,
    coords,
    edof,
    title=None,
    dofs_per_node=None,
    el_type=None,
    draw_elements=False,
):        
    """
    Draw shaded contour plot of nodal values using triangular interpolation.
    This function creates a shaded contour plot where nodal values are interpolated
    across triangular elements using Gouraud shading. The visualization shows smooth
    color gradients representing the variation of values across the mesh.
    Parameters
    ----------
    values : array-like
        Nodal values to be plotted. Should have one value per node.
    coords : array-like
        Node coordinates as a 2D array with shape (n_nodes, 2) where each row
        contains [x, y] coordinates.
    edof : array-like
        Element degrees of freedom connectivity matrix. Each row defines the
        nodes that belong to an element.
    title : str, optional
        Title for the plot. If None, no title is displayed.
    dofs_per_node : int, optional
        Number of degrees of freedom per node. Required if draw_elements is True.
    el_type : str, optional
        Element type identifier. Required if draw_elements is True.
    draw_elements : bool, default False
        If True, overlays the mesh elements on the contour plot. Requires
        dofs_per_node and el_type to be specified.
    Notes
    -----
    - The function uses matplotlib's tripcolor with Gouraud shading for smooth
      interpolation between nodal values
    - Element topology is converted to triangular format using topo_to_tri()
    - If draw_elements is True but dofs_per_node or el_type are not provided,
      an informational message is displayed and the mesh is not drawn
    - The plot aspect ratio is automatically set to equal for proper visualization
    Examples
    --------
    >>> coords = np.array([[0, 0], [1, 0], [1, 1], [0, 1]])
    >>> edof = np.array([[1, 2, 3], [1, 3, 4]])
    >>> values = np.array([0.0, 1.0, 1.5, 0.5])
    >>> draw_nodal_values_shaded(values, coords, edof, title="Temperature Distribution")
    """

    edof_tri = topo_to_tri(edof)

    ax = plt.gca()
    ax.set_aspect("equal")

    x, y = coords.T
    v = np.asarray(values)
    plt.tripcolor(x, y, edof_tri - 1, v.ravel(), shading="gouraud")

    if draw_elements:
        if dofs_per_node != None and el_type != None:
            draw_mesh(coords, edof, dofs_per_node, el_type, color=(0.2, 0.2, 0.2))
        else:
            info("dofs_per_node and el_type must be specified to draw the mesh.")

    if title != None:
        ax.set(title=title)


draw_nodal_values = draw_nodal_values_contourf


def draw_geometry(
    geometry,
    draw_points=True,
    label_points=True,
    label_curves=True,
    title=None,
    font_size=11,
    N=20,
    rel_margin=0.05,
    draw_axis=False,
    axes=None,
):
    """
    Draws the geometry (points and curves) in geoData.

    Parameters
    ----------
    geometry : object
        GeoData object. Geodata contains geometric information of the model.
    draw_points : bool, optional
        If True points will be drawn. Default True.
    label_points : bool, optional
        If True Points will be labeled. The format is: ID[marker]. If a point has marker==0 only the ID is written. Default True.
    label_curves : bool, optional
        If True Curves will be labeled. The format is: ID(elementsOnCurve)[marker]. Default True.
    title : str, optional
        Title for the plot. Default None.
    font_size : int, optional
        Size of the text in the text labels. Default 11.
    N : int, optional
        The number of discrete points per curve segment. Default 20. Increase for smoother curves. Decrease for better performance.
    rel_margin : float, optional
        Extra spacing between geometry and axis. Default 0.05.
    draw_axis : bool, optional
        Whether to draw the axis frame. Default False.
    axes : matplotlib.axes.Axes, optional
        Matplotlib Axes. The Axes where the model will be drawn. If unspecified the current Axes will be used, or a new Axes will be created if none exist. Default None.
    """

    if axes is None:
        ax = plt.gca()
    else:
        ax = axes

    ax.set_aspect("equal")
    ax.set_frame_on(draw_axis)

    if draw_points:
        P = np.array(geometry.getPointCoords())  # M-by-3 list of M points.
        # plotArgs = {'mc':'r', 'mw':5, 'lw':0, 'ms':'o', 'axesAdjust':False, 'axes':axes}
        plotArgs = {"marker": "o", "ls": ""}
        if geometry.is3D:
            plt.plot(P[:, 0], P[:, 1], P[:, 2], **plotArgs)
        else:
            plt.plot(P[:, 0], P[:, 1], **plotArgs)

        if label_points:  # Write text label at the points:
            # [[x, y, z], elSize, marker]
            for ID, (xyz, el_size, marker) in geometry.points.items():
                text = "  " + str(ID) + ("[%s]" % marker if marker != 0 else "")
                plt.text(xyz[0], xyz[1], text, fontsize=font_size, color=(0.5, 0, 0.5))

    for ID, (
        curveName,
        pointIDs,
        marker,
        elementsOnCurve,
        _,
        _,
    ) in geometry.curves.items():
        points = geometry.getPointCoords(pointIDs)
        if curveName == "Spline":
            P = _catmullspline(points, N)
        if curveName == "BSpline":
            P = _bspline(points, N)
        if curveName == "Circle":
            P = _circleArc(*points, pointsOnCurve=N)
        if curveName == "Ellipse":
            P = _ellipseArc(*points, pointsOnCurve=N)
        # plotArgs = {'lc':'k', 'ms':None, 'axesAdjust':False, 'axes':axes} #Args for plot style. Black lines with no symbols at points.

        # Args for plot style. Black lines with no symbols at points.
        plotArgs = {"color": "black"}

        if geometry.is3D:
            plt.plot(P[:, 0], P[:, 1], P[:, 2], **plotArgs)
        else:
            plt.plot(P[:, 0], P[:, 1], **plotArgs)

        if label_curves:
            # Sort of midpoint along the curve. Where the text goes.
            midP = P[int(P.shape[0] * 7.0 / 12), :].tolist()
            # Create the text for the curve. Includes ID, elementsOnCurve, and marker:
            text = " " + str(ID)
            text += "(%s)" % (elementsOnCurve) if elementsOnCurve is not None else ""
            # Something like "4(5)[8]"
            text += "[%s]" % (marker) if marker != 0 else ""
            plt.text(midP[0], midP[1], text, fontsize=font_size)

    if title != None:
        plt.title(title)

    min_x, max_x, min_y, max_y = geometry.bounding_box_2d()

    g_width = max_x - min_x
    g_height = max_y - min_y

    if g_width > g_height:
        margin = rel_margin * g_width
    else:
        margin = rel_margin * g_height

    bottom, top = ax.get_ylim()
    left, right = ax.get_xlim()
    ax.set_ylim(bottom - margin, top + margin)
    ax.set_xlim(left - margin, right + margin)

    # if axesAdjust:
    #    _adjustaxes(axes, geoData.is3D)
    # axes.daspectAuto = False
    # axes.daspect = (1,1,1)


# drawGeometry = draw_geometry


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


# Update function causing the error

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
        ps1 = round(pointsOnCurve * (pi - te) / (2 * pi - te + ts))
        # number of points on the first length.
        ps2 = round(pointsOnCurve * (ts + pi) / (2 * pi - te + ts))
        times = np.concatenate((np.linspace(te, pi, ps1), np.linspace(-pi, ts, ps2)))

    ellArc = np.array(
        [[a * cos(t), b * sin(t)] for t in times]
    ).T  # points on arc (in 2D)
    # Make 3D homogenous coords by adding rows of 0s and 1s.
    zeros_row = np.zeros((1, ellArc.shape[1]))
    ones_row = np.ones((1, ellArc.shape[1]))
    ellArc = np.vstack((ellArc, zeros_row, ones_row))
    ellArc = T @ ellArc  # Transform back to the original coordinate system
    return np.asarray(ellArc.T[:, 0:3])  # return points as an N-by-3 array.

def eldraw2(ex, ey, plotpar=[1, 2, 1], elnum=None):
    """
    Draw the undeformed 2D mesh for a number of elements of the same type.

    Supported elements are:
    1) -> bar element              2) -> beam el.
    3) -> triangular 3 node el.    4) -> quadrilateral 4 node el.
    5) -> 8-node isopar. element

    Parameters
    ----------
    ex, ey : array_like
        Element node coordinates arrays where nen is number of element nodes
        and nel is number of elements.
    plotpar : list, optional
        Plot parameters [linetype, linecolor, nodemark]. Default [1, 2, 1].
        
        - linetype: 1=solid, 2=dashed, 3=dotted
        - linecolor: 1=black, 2=blue, 3=magenta, 4=red  
        - nodemark: 0=no mark, 1=circle, 2=star
    elnum : array_like, optional
        Element numbers, drawn at the element centers.

    Notes
    -----
    Default is solid blue lines with circles at nodes.
    """

    ex = np.asarray(ex, dtype=float)
    ey = np.asarray(ey, dtype=float)

    if ex.shape == ey.shape:
        if ex.ndim != 1:
            nen = ex.shape[1]
        else:
            nen = ex.shape[0]

            ex = ex.reshape(1, nen)
            ey = ey.reshape(1, nen)
    else:
        raise ValueError("Check size of ex, ey dimensions.")

    line_type = plotpar[0]
    line_color = plotpar[1]
    node_mark = plotpar[2]

    # Translate CALFEM plotpar to visvis

    if line_type == 1:
        mpl_line_style = "solid"
    elif line_type == 2:
        mpl_line_style = (0, (5, 5))
    elif line_type == 3:
        mpl_line_style = "dotted"

    if line_color == 1:
        mpl_line_color = (0, 0, 0)  # 'k'
    elif line_color == 2:
        mpl_line_color = (0, 0, 1)  # 'b'
    elif line_color == 3:
        mpl_line_color = (1, 0, 1)  # 'm'
    elif line_color == 4:
        mpl_line_color = (1, 0, 0)  # 'r'

    if node_mark == 1:
        mpl_node_mark = "o"
    elif node_mark == 2:
        mpl_node_mark = "x"
    elif node_mark == 0:
        mpl_node_mark = ""

    plt.axis("equal")

    elnum = [] if elnum is None else list(elnum)
    if len(elnum) > 0 and len(elnum) != ex.shape[0]:
        raise ValueError("elnum must contain one number per element.")

    # 8-node elements: corner and midside nodes in order along the boundary
    order = [0, 4, 1, 5, 2, 6, 3, 7] if nen == 8 else list(range(nen))

    draw_elements(
        ex[:, order], ey[:, order], color=mpl_line_color,
        line_style=mpl_line_style, filled=False, closed=nen > 2,
    )
    if mpl_node_mark != "":
        draw_node_circles(
            ex, ey, color=mpl_line_color, filled=False, marker_type=mpl_node_mark
        )

    if len(elnum) > 0:
        ax = plt.gca()
        for n, xc, yc in zip(elnum, ex.mean(axis=1), ey.mean(axis=1)):
            ax.text(xc, yc, str(int(n)), color=mpl_line_color,
                    ha="center", va="center")

    return None


def scalfact2(ex, ey, ed, rat=0.2):
    """
    Determine scale factor for drawing computational results, such as
    displacements, section forces or flux.

    Parameters
    ----------
    ex : array_like
        Element node x-coordinates.
    ey : array_like
        Element node y-coordinates.
    ed : array_like
        Element displacement matrix or section force matrix.
    rat : float, optional
        Relation between illustrated quantity and element size.
        If not specified, 0.2 is used.

    Returns
    -------
    float
        Scale factor for drawing.

    Notes
    -----
    LAST MODIFIED: O Dahlblom  2004-09-15
                   J Lindemann 2021-12-29 (Python)

    Copyright (c)  Division of Structural Mechanics and
                   Division of Solid Mechanics.
                   Lund University
    """

    if ex.shape == ey.shape:
        if ex.ndim != 1:
            nen = ex.shape[1]
        else:
            nen = ex.shape[0]
    else:
        raise ValueError("Check size of ex, ey dimensions.")

    dx_max = float(np.max(ex)) - float(np.min(ex))
    dy_max = float(np.max(ey)) - float(np.min(ey))
    dl_max = max(dx_max, dy_max)
    ed_max = float(np.max(np.max(np.abs(ed))))

    # dxmax=max(max(ex')-min(ex')); dymax=max(max(ey')-min(ey'));
    # dlmax=max(dxmax,dymax);
    # edmax=max(max(abs(ed)));

    k = rat

    return k * dl_max / ed_max


def eliso2(ex, ey, ed, isov=10, plotpar=None):
    """
    Draw isolines from element nodal values for 2D triangular,
    quadrilateral or 8-node elements.

    Parameters
    ----------
    ex, ey : array_like
        Element node coordinates, one row per element.
    ed : array_like
        Element nodal values, one row per element, e.g. element
        temperatures from extract_eldisp.
    isov : int or array_like, optional
        Number of isolines or the isoline values. Default 10.
    plotpar : list, optional
        [linetype, linecolor] for single colored isolines, see pltstyle2.
        Default isolines colored by value.

    Returns
    -------
    matplotlib.tri.TriContourSet
        The isolines, e.g. for colorbar() or clabel().
    """
    ex = np.atleast_2d(np.asarray(ex, dtype=float))
    ey = np.atleast_2d(np.asarray(ey, dtype=float))
    ed = np.asarray(ed, dtype=float).reshape(ex.shape)

    # Merge the element nodes into a node based mesh
    points = np.column_stack((ex.ravel(), ey.ravel()))
    tol = 1e-9 * max(np.ptp(points[:, 0]), np.ptp(points[:, 1]))
    keys = np.round(points / tol).astype(np.int64)
    _, first, inverse = np.unique(
        keys, axis=0, return_index=True, return_inverse=True
    )
    coords = points[first]
    values = ed.ravel()[first]
    triangles = topo_to_tri(inverse.reshape(ex.shape) + 1) - 1

    kwargs = {}
    if plotpar is not None:
        line_color, line_style, _, _ = pltstyle2(list(plotpar[:2]) + [0])
        kwargs = dict(colors=[line_color], linestyles=[line_style])

    ax = plt.gca()
    ax.set_aspect("equal")
    cs = ax.tricontour(coords[:, 0], coords[:, 1], triangles, values, isov,
                       **kwargs)
    set_mappable(cs)
    return cs


eliso2_mpl = eliso2


def pltstyle(plotpar):
    """
    Define linetype, linecolor and markertype character codes.

    Parameters
    ----------
    plotpar : list
        Plot parameters [linetype, linecolor, nodemark]
        
        - linetype : int
            1 -> solid, 2 -> dashed, 3 -> dotted
        - linecolor : int  
            1 -> black, 2 -> blue, 3 -> magenta, 4 -> red
        - nodemark : int
            1 -> circle, 2 -> star, 0 -> no mark

    Returns
    -------
    s1 : str
        Linetype and color for mesh lines
    s2 : str
        Type and color for node markers

    Notes
    -----
    LAST MODIFIED: Ola Dahlblom 2004-09-15
    Copyright (c)  Division of Structural Mechanics and
                   Division of Solid Mechanics.
                   Lund University
    """
    if type(plotpar) != list:
        raise TypeError("plotpar should be a list.")
    if len(plotpar) != 3:
        raise ValueError("plotpar needs to be a list of 3 values.")

    p1, p2, p3 = plotpar

    s1 = ""
    s2 = ""

    if p1 == 1:
        s1 += "-"
    elif p1 == 2:
        s1 += "--"
    elif p1 == 3:
        s1 += ":"
    else:
        raise ValueError("Invalid value for plotpar[0].")

    if p2 == 1:
        s1 += "k"
    elif p2 == 2:
        s1 += "b"
    elif p2 == 3:
        s1 += "m"
    elif p2 == 4:
        s1 += "r"
    else:
        raise ValueError("Invalid value for plotpar[1].")

    if p3 == 1:
        s2 = "ko"
    elif p3 == 2:
        s2 = "k*"
    elif p3 == 3:
        s2 = "k."
    else:
        raise ValueError("Invalid value for plotpar[2].")

    return s1, s2


def pltstyle2(plotpar):
    """
    Define linetype, linecolor and markertype character codes.

    Parameters
    ----------
    plotpar : list
        Plot parameters [linetype, linecolor, nodemark]
        
        - linetype : int
            1 -> solid, 2 -> dashed, 3 -> dotted
        - linecolor : int  
            1 -> black, 2 -> blue, 3 -> magenta, 4 -> red
        - nodemark : int
            1 -> circle, 2 -> star, 0 -> no mark

    Returns
    -------
    line_color : tuple
        RGB color tuple for mesh lines
    line_style : str or tuple
        Line style for mesh lines
    node_color : tuple
        RGB color tuple for node markers
    node_type : str
        Marker type for nodes

    Notes
    -----
    LAST MODIFIED: Ola Dahlblom 2004-09-15
    Copyright (c)  Division of Structural Mechanics and
                   Division of Solid Mechanics.
                   Lund University
    """

    cfc.check_list_array(plotpar, "plotpar needs to be a list or an array of 3 values.")
    cfc.check_length(plotpar, 3, "plotpar needs to contain 3 values.")

    p1, p2, p3 = plotpar

    s1 = ""
    s2 = ""

    line_style = ""
    line_color = ""
    node_color = ""
    node_type = ""

    if p1 == 1:
        line_style = "solid"
    elif p1 == 2:
        line_style = (0, (5, 5))
    elif p1 == 3:
        line_style = "dotted"
    else:
        raise ValueError("Invalid value for plotpar[0].")

    if p2 == 1:
        line_color = (0, 0, 0)
    elif p2 == 2:
        line_color = (0, 0, 1)
    elif p2 == 3:
        line_color = (1, 0, 1)
    elif p2 == 4:
        line_color = (1, 0, 0)
    else:
        raise ValueError("Invalid value for plotpar[1].")


    if p3 == 0:
        node_color = ""
        node_type = ""
    elif p3 == 1:
        node_color = (0, 0, 0)
        node_type = "o"
    elif p3 == 2:
        node_color = (0, 0, 0)
        node_type = "*"
    elif p3 == 3:
        node_color = (0, 0, 0)
        node_type = "."
    else:
        raise ValueError("Invalid value for plotpar[2].")

    return line_color, line_style, node_color, node_type


def eldisp2(ex, ey, ed, plotpar=[2, 1, 1], sfac=None):
    """
    Draw the deformed 2D mesh for a number of elements of the same type.

    Supported elements are:
    - bar elements (2 nodes, 4 dofs)
    - beam elements (2 nodes, 6 dofs), drawn with the deflected shape
    - triangular 3 node elements
    - quadrilateral 4 node elements
    - 8-node isoparametric elements, drawn with curved edges

    Parameters
    ----------
    ex : array_like
        Element x-coordinates array where nen is number of element nodes
        and nel is number of elements.
    ey : array_like
        Element y-coordinates array where nen is number of element nodes
        and nel is number of elements.
    ed : array_like
        Element displacement matrix.
    plotpar : list, optional
        Plot parameters [linetype, linecolor, nodemark]. Default [2, 1, 1].
        
        - linetype: 1=solid, 2=dashed, 3=dotted
        - linecolor: 1=black, 2=blue, 3=magenta, 4=red
        - nodemark: 1=circle, 2=star, 0=no mark
    sfac : float, optional
        Scale factor for displacements. If None, auto magnification is used.

    Returns
    -------
    float
        Scale factor used for the displacements.

    Notes
    -----
    Default if sfac and plotpar is left out is auto magnification
    and dashed black lines with circles at nodes -> plotpar=[2 1 1]

    LAST MODIFIED: O Dahlblom 2004-10-01
                   J Lindemann 2021-12-30 (Python)

    Copyright (c)  Division of Structural Mechanics and
                   Division of Solid Mechanics.
                   Lund University
    """

    ex = np.asarray(ex, dtype=float)
    ey = np.asarray(ey, dtype=float)
    ed = np.asarray(ed, dtype=float)

    if ex.shape == ey.shape:
        if ex.ndim != 1:
            nen = ex.shape[1]

            if ed.shape[0] != ex.shape[0]:
                raise ValueError("Check size of ed/ex dimensions.")

            ned = ed.shape[1]
        else:
            nen = ex.shape[0]
            ned = ed.shape[0]

            ex = ex.reshape(1, nen)
            ey = ey.reshape(1, nen)
            ed = ed.reshape(1, ned)
    else:
        raise ValueError("Check size of ex, ey dimensions.")

    dx_max = float(np.max(ex)) - float(np.min(ex))
    dy_max = float(np.max(ey)) - float(np.min(ey))
    dl_max = max(dx_max, dy_max)
    ed_max = float(np.max(np.max(np.abs(ed))))
    krel = 0.1

    if sfac is None:
        sfac = krel * dl_max / ed_max if ed_max > 0 else 1.0

    k = sfac

    plt.axis("equal")

    line_color, line_style, node_color, node_style = pltstyle2(plotpar)

    closed = False

    if nen == 2 and ned == 4:  # Bar elements
        x = ex + k * ed[:, [0, 2]]
        y = ey + k * ed[:, [1, 3]]
        xc = x
        yc = y
    elif nen == 2 and ned == 6:  # Beam elements
        x = ex + k * ed[:, [0, 3]]
        y = ey + k * ed[:, [1, 4]]
        xc, yc = beam2crd(ex, ey, ed, k)
        xc = np.atleast_2d(xc)
        yc = np.atleast_2d(yc)
    elif nen in (3, 4) and ned == 2 * nen:  # Triangles and quadrilaterals
        x = ex + k * ed[:, 0::2]
        y = ey + k * ed[:, 1::2]
        xc = x
        yc = y
        closed = True
    elif nen == 8 and ned == 16:  # 8-node isoparametric elements
        x = ex + k * ed[:, 0::2]
        y = ey + k * ed[:, 1::2]
        xc, yc = _quad8_edges(x, y)
    else:
        raise ValueError("Element type is not supported.")

    draw_elements(
        xc, yc, color=line_color, line_style=line_style, filled=False, closed=closed
    )

    if node_style != "":
        draw_node_circles(x, y, color=node_color, filled=False, marker_type=node_style)

    return sfac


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


# % ********** Bar or Beam elements *************
#     if nen==2
#        if ned==4  % -----------  Bar elements -------------
#           x=(ex+k*ed(:,[1 3]))';
#           y=(ey+k*ed(:,[2 4]))';
#           xc=x;
#           yc=y;
#        elseif ned==6  % -------- Beam elements ------------
#           x=(ex+k*ed(:,[1 4]))';
#           y=(ey+k*ed(:,[2 5]))';
#           [exc,eyc]=beam2crd(ex,ey,ed,k);
#           xc=exc';
#           yc=eyc';
#        end
# % ********* 2D triangular elements ************
#     elseif nen==3
#        x=(ex+k*ed(:,[1 3 5]))';
#        y=(ey+k*ed(:,[2 4 6]))';
#        xc=[x; x(1,:)];
#        yc=[y; y(1,:)];

# % ********* 2D quadrilateral elements *********
#     elseif nen==4
#        x=(ex+k*ed(:,[1 3 5 7]))';
#        y=(ey+k*ed(:,[2 4 6 8]))';
#        xc=[x; x(1,:)];
#        yc=[y; y(1,:)];
#  % ********* 2D 8-node quadratic elements *********
#     elseif nen==8
#        x=(ex+k*ed(:,[1 3 5 7 9 11 13 15]));
#        y=(ey+k*ed(:,[2 4 6 8 10 12 14 16]));
# %       xc=[x(1); x(5); x(2); x(6); x(3); x(7); x(4); x(8);x(1)];
# %       yc=[y(1); y(5); y(2); y(6); y(3); y(7); y(4); y(8);y(1)];
# %
# % isoparametric elements
# %
#     t=-1;
#     n=0;
#     for s=-1:0.4:1
#       n=n+1;
#       N1=-1/4*(1-t)*(1-s)*(1+t+s);
#       N2=-1/4*(1+t)*(1-s)*(1-t+s);
#       N3=-1/4*(1+t)*(1+s)*(1-t-s);
#       N4=-1/4*(1-t)*(1+s)*(1+t-s);
#       N5=1/2*(1-t*t)*(1-s);
#       N6=1/2*(1+t)*(1-s*s);
#       N7=1/2*(1-t*t)*(1+s);
#       N8=1/2*(1-t)*(1-s*s);
#       N=[ N1, N2, N3 ,N4, N5, N6, N7, N8 ];

#       x1(n,:)=N*x';
#       y1(n,:)=N*y';
#     end;
#     xc=[xc x1];
#     yc=[yc y1];
#     clear x1
#     clear y1
# %
#     s=1;
#     n=0;
#     for t=-1:0.4:1
#       n=n+1;
#       N1=-1/4*(1-t)*(1-s)*(1+t+s);
#       N2=-1/4*(1+t)*(1-s)*(1-t+s);
#       N3=-1/4*(1+t)*(1+s)*(1-t-s);
#       N4=-1/4*(1-t)*(1+s)*(1+t-s);
#       N5=1/2*(1-t*t)*(1-s);
#       N6=1/2*(1+t)*(1-s*s);
#       N7=1/2*(1-t*t)*(1+s);
#       N8=1/2*(1-t)*(1-s*s);
#       N=[ N1, N2, N3 ,N4, N5, N6, N7, N8 ];

#       x1(n,:)=N*x';
#       y1(n,:)=N*y';
#     end;
#     xc=[xc x1];
#     yc=[yc y1];
#     clear x1
#     clear y1
# %
#     t=1;
#     n=0;
#     for s=1:-0.4:-1
#       n=n+1;
#       N1=-1/4*(1-t)*(1-s)*(1+t+s);
#       N2=-1/4*(1+t)*(1-s)*(1-t+s);
#       N3=-1/4*(1+t)*(1+s)*(1-t-s);
#       N4=-1/4*(1-t)*(1+s)*(1+t-s);
#       N5=1/2*(1-t*t)*(1-s);
#       N6=1/2*(1+t)*(1-s*s);
#       N7=1/2*(1-t*t)*(1+s);
#       N8=1/2*(1-t)*(1-s*s);
#       N=[ N1, N2, N3 ,N4, N5, N6, N7, N8 ];

#       x1(n,:)=N*x';
#       y1(n,:)=N*y';
#     end;
#     xc=[xc x1];
#     yc=[yc y1];
#     clear x1
#     clear y1
# %
#     s=-1;
#     n=0;
#     for t=1:-0.4:-1
#       n=n+1;
#       N1=-1/4*(1-t)*(1-s)*(1+t+s);
#       N2=-1/4*(1+t)*(1-s)*(1-t+s);
#       N3=-1/4*(1+t)*(1+s)*(1-t-s);
#       N4=-1/4*(1-t)*(1+s)*(1+t-s);
#       N5=1/2*(1-t*t)*(1-s);
#       N6=1/2*(1+t)*(1-s*s);
#       N7=1/2*(1-t*t)*(1+s);
#       N8=1/2*(1-t)*(1-s*s);
#       N=[ N1, N2, N3 ,N4, N5, N6, N7, N8 ];

#       x1(n,:)=N*x';
#       y1(n,:)=N*y';
#     end;
#     xc=[xc x1];
#     yc=[yc y1];
#     clear x1
#     clear y1
# %
# %**********************************************************
#     else
#        disp('Sorry, this element is currently not supported!')
#        return
#     end
# % ************* plot commands *******************
#     hold on
#     axis equal
#     plot(xc,yc,s1)
#     plot(x,y,s2)
#     hold off
# %--------------------------end--------------------------------


def dispbeam2(ex, ey, edi, plotpar=[2, 1, 1], sfac=None):
    """
    Draw the displacement diagram for a two dimensional beam element.

    Parameters
    ----------
    ex : array_like
        Element node coordinates [x1, x2].
    ey : array_like
        Element node coordinates [y1, y2].
    edi : array_like
        Matrix containing the displacements in Nbr evaluation points along the beam.
        Shape: [[u1, v1], [u2, v2], ...].
    plotpar : list, optional
        Plot parameters [linetype, linecolour, nodemark]. Default [2, 1, 1].
        
        - linetype: 1=solid, 2=dashed, 3=dotted
        - linecolour: 1=black, 2=blue, 3=magenta, 4=red
        - nodemark: 0=no mark, 1=circle, 2=star, 3=point
    sfac : float, optional
        Scale factor for displacements. If None, auto magnification is used.

    Returns
    -------
    float
        Scale factor used for the displacements.

    Notes
    -----
    Default if sfac and plotpar is left out is auto magnification
    and dashed black lines with circles at nodes -> plotpar=[2 1 1]

    LAST MODIFIED: O Dahlblom  2015-11-18
                   O Dahlblom  2023-01-31 (Python)

    Copyright (c)  Division of Structural Mechanics and
                   Division of Solid Mechanics.
                   Lund University
    """
    ex = np.asarray(ex, dtype=float)
    ey = np.asarray(ey, dtype=float)
    edi = np.asarray(edi, dtype=float)

    if ex.shape != ey.shape:
        raise ValueError("Check size of ex, ey dimensions.")

    rows, cols = edi.shape
    if cols != 2:
        raise ValueError("Check size of edi dimension.")
    Nbr = rows

    x1, x2 = ex
    y1, y2 = ey
    dx = x2 - x1
    dy = y2 - y1
    L = np.sqrt(dx * dx + dy * dy)
    nxX = dx / L
    nyX = dy / L
    n = np.array([nxX, nyX])

    line_color, line_style, node_color, node_style = pltstyle2(plotpar)

    if sfac is None:
        sfac = (0.1 * L) / (np.max(abs(edi)))

    eci = np.linspace(0.0, L, Nbr)

    edi1 = edi * sfac
    # From local x-coordinates to global coordinates of the beam element.
    A = np.zeros(2 * Nbr).reshape(Nbr, 2)
    A[0, 0] = ex[0]
    A[0, 1] = ey[0]
    for i in range(1, Nbr):
        A[i, 0] = A[0, 0] + eci[i] * n[0]
        A[i, 1] = A[0, 1] + eci[i] * n[1]

    for i in range(0, Nbr):
        A[i, 0] = A[i, 0] + edi1[i, 0] * n[0] - edi1[i, 1] * n[1]
        A[i, 1] = A[i, 1] + edi1[i, 0] * n[1] + edi1[i, 1] * n[0]
    xc = np.array(A[:, 0])
    yc = np.array(A[:, 1])

    plt.axis("equal")
    plt.plot(xc, yc, color=line_color, linewidth=1)

    A1 = np.array([A[0, 0], A[Nbr - 1, 0]]).reshape(1, 2)
    A2 = np.array([A[0, 1], A[Nbr - 1, 1]]).reshape(1, 2)
    if node_style != "":
        draw_node_circles(A1, A2, color=node_color, filled=False, marker_type=node_style)

    return sfac


def secforce2(ex, ey, es, plotpar=[2, 1], sfac=None, eci=None):
    """
    Draw section force diagram for a two dimensional bar or beam element.

    Parameters
    ----------
    ex : array_like
        Element node coordinates [x1, x2].
    ey : array_like
        Element node coordinates [y1, y2].
    es : array_like
        Vector containing the section force in Nbr evaluation points along the element.
        Shape: [S1, S2, ...].
    plotpar : list, optional
        Plot parameters [linecolour, elementcolour]. Default [2, 1].
        
        - linecolour: 1=black, 2=blue, 3=magenta, 4=red
        - elementcolour: 1=black, 2=blue, 3=magenta, 4=red
    sfac : float, optional
        Scale factor for section force diagrams. If None, auto scaling is used.
    eci : array_like, optional
        Local x-coordinates of the evaluation points (Nbr). If not given, 
        the evaluation points are assumed to be uniformly distributed.

    Returns
    -------
    float
        Scale factor used for the section forces.

    Notes
    -----
    LAST MODIFIED: O Dahlblom  2019-12-16
                   O Dahlblom  2023-01-31 (Python)

    Copyright (c)  Division of Structural Mechanics and
                   Division of Solid Mechanics.
                   Lund University
    """
    ex = np.asarray(ex, dtype=float)
    ey = np.asarray(ey, dtype=float)
    es = np.asarray(es, dtype=float).ravel()

    if ex.shape != ey.shape:
        raise ValueError("Check size of ex, ey dimensions.")

    c = len(es)
    Nbr = c

    x1, x2 = ex
    y1, y2 = ey
    dx = x2 - x1
    dy = y2 - y1
    L = np.sqrt(dx * dx + dy * dy)
    nxX = dx / L
    nyX = dy / L
    n = np.array([nxX, nyX])

    if sfac is None:
        sfac = (0.2 * L) / max(abs(es))

    if eci is None:
        eci = np.linspace(0.0, L, Nbr)

    p1 = plotpar[0]
    if p1 == 1:
        line_color = (0, 0, 0)
    elif p1 == 2:
        line_color = (0, 0, 1)
    elif p1 == 3:
        line_color = (1, 0, 1)
    elif p1 == 4:
        line_color = (1, 0, 0)
    else:
        raise ValueError("Invalid value for plotpar[1].")
    line_style = "solid"

    p2 = plotpar[1]
    if p2 == 1:
        line_color1 = (0, 0, 0)
    elif p2 == 2:
        line_color1 = (0, 0, 1)
    elif p2 == 3:
        line_color1 = (1, 0, 1)
    elif p2 == 4:
        line_color1 = (1, 0, 0)
    else:
        raise ValueError("Invalid value for plotpar[1].")

    a = len(eci)
    if a != c:
        raise ValueError("Check size of eci dimension.")

    es = es * sfac

    # From local x-coordinates to global coordinates of the element
    A = np.zeros(2 * Nbr).reshape(Nbr, 2)
    A[0, 0] = ex[0]
    A[0, 1] = ey[0]
    for i in range(Nbr):
        A[i, 0] = A[0, 0] + eci[i] * n[0]
        A[i, 1] = A[0, 1] + eci[i] * n[1]

    B = np.array(A)

    # Plot diagram
    for i in range(0, Nbr):
        A[i, 0] = A[i, 0] + es[i] * n[1]
        A[i, 1] = A[i, 1] - es[i] * n[0]

    xc = np.array(A[:, 0])
    yc = np.array(A[:, 1])

    plt.axis("equal")
    plt.plot(xc, yc, color=line_color, linewidth=1)

    # Plot stripes in diagram
    xs = np.zeros(2)
    ys = np.zeros(2)
    for i in range(Nbr):
        xs[0] = B[i, 0]
        xs[1] = A[i, 0]
        ys[0] = B[i, 1]
        ys[1] = A[i, 1]
        plt.plot(xs, ys, color=line_color, linewidth=1)

    # Plot element
    plt.plot(ex, ey, color=line_color1, linewidth=2)

    return sfac


def scalgraph2(sfac, magnitude, plotpar=2):
    """
    Draw a graphic scale.

    Parameters
    ----------
    sfac : float
        Scale factor.
    magnitude : array_like
        The graphic scale has a length equivalent to Ref and starts at 
        coordinates (x,y). Can be:
        - [Ref] : scale reference, starts at (0, -0.5)
        - [Ref, x, y] : scale reference with starting coordinates
    plotpar : int, optional
        Line color. Default is 2.
        - 1 : black
        - 2 : blue  
        - 3 : magenta
        - 4 : red

    Notes
    -----
    LAST MODIFIED: O Dahlblom  2015-12-02
                   O Dahlblom  2023-01-23 (Python)

    Copyright (c)  Division of Structural Mechanics and
                   Division of Solid Mechanics.
                   Lund University
    """
    cols = len(magnitude)
    if cols != 1 and cols != 3:
        raise ValueError("Check size of magnitude input argument.")
    if cols == 1:
        N = magnitude
        x = 0
        y = -0.5
    if cols == 3:
        N, x, y = magnitude

    L = N * sfac

    if plotpar == 1:
        line_color = (0, 0, 0)
    elif plotpar == 2:
        line_color = (0, 0, 1)
    elif plotpar == 3:
        line_color = (1, 0, 1)
    elif plotpar == 4:
        line_color = (1, 0, 0)
    else:
        raise ValueError("Invalid value for plotpar[1].")

    plt.plot([x, (x + L)], [y, y], color=line_color, linewidth=1)
    plt.plot([x, x], [(y - L / 20), (y + L / 20)], color=line_color, linewidth=1)
    plt.plot(
        [(x + L), (x + L)], [(y - L / 20), (y + L / 20)], color=line_color, linewidth=1
    )
    plt.text(x + L * 1.1, (y - L / 20), str(N))

def elflux2(ex, ey, es, plotcolor=None, sfac=None, ax=None):
    """
    Display element flow arrows for 2D triangular or quadrilateral elements.

    Parameters
    ----------
    ex, ey : array_like, shape (nel, nen)
        Element nodal x- and y-coordinates.
        nen must be 3 or 4.

    es : array_like, shape (nel, 2)
        Element flow vectors [qx, qy].

    plotcolor : array_like, optional
        [arrowcolor]

        arrowcolor:
            1 -> black
            2 -> blue
            3 -> magenta
            4 -> red

    sfac : float, optional
        Scale factor = arrow length / element flow magnitude.
        If omitted, an automatic scale factor is calculated.

    ax : matplotlib.axes.Axes, optional
        Axes to plot on. If omitted, the current axes are used.

    Returns
    -------
    sfac : float
        Scale factor used for the arrows.

    See Also
    --------
    draw_element_flux : Equivalent function using coords/edof input.
    """

    ex = np.asarray(ex, dtype=float)
    ey = np.asarray(ey, dtype=float)
    es = np.asarray(es, dtype=float)

    if ex.shape != ey.shape:
        raise ValueError("Check size of coordinate input arguments!")
    if es.shape[0] != ex.shape[0]:
        raise ValueError(
            "Check size of flow input argument! "
            "There must be one row for each element."
        )

    nen = ex.shape[1]
    if nen not in (3, 4):
        raise ValueError(
            "Sorry, this element is currently not supported! "
            "Only 3- and 4-node elements are supported."
        )

    if es.shape[1] < 2:
        raise ValueError(
            "es must contain the x- and y-components of the flow."
        )

    if ax is None:
        ax = plt.gca()
    # ---------------------------------------------------------
    # Calculate automatic scale factor
    # ---------------------------------------------------------

    if sfac is None:
        sfac = _flux_scale_factor(ex, ey, es)

    # ---------------------------------------------------------
    # Plot color
    # ---------------------------------------------------------

    if plotcolor is None:
        plotcolor = [1]

    arrowcolor = int(plotcolor[0])

    colors = {
        1: "black",
        2: "blue",
        3: "magenta",
        4: "red",
    }

    color = colors.get(arrowcolor, "black")

    # ---------------------------------------------------------
    # Element centroids
    # ---------------------------------------------------------

    x0 = np.mean(ex, axis=1)
    y0 = np.mean(ey, axis=1)

    # ---------------------------------------------------------
    # Scale flow vectors
    # ---------------------------------------------------------

    u = sfac * es[:, 0]
    v = sfac * es[:, 1]

    # ---------------------------------------------------------
    # Draw arrows
    # ---------------------------------------------------------

    ax.quiver(
        x0,
        y0,
        u,
        v,
        angles="xy",
        scale_units="xy",
        scale=1,
        color=color,
        pivot="mid",
        width=0.003,
    )

    return sfac


# -------------------------------------------------------------------------
# Compatibility with the former visvis based calfem.vis module. calfem.vis
# is now an alias for this module, these functions and names keep scripts
# written for it working.
# -------------------------------------------------------------------------


def draw_nodal_values(
    node_vals,
    coords,
    edof,
    dofs_per_node,
    el_type,
    clim=None,
    axes=None,
    axes_adjust=True,
    draw_elements=True,
    title=None,
):
    """
    Draws scalar nodal values on a 2D mesh with smooth shading, as in the
    former visvis based calfem.vis.

    Parameters
    ----------
    node_vals : array_like
        One value per node.
    coords : array_like
        An N-by-2 array of node coordinates.
    edof : array_like
        An E-by-L array. Element topology (dofs).
    dofs_per_node : int
        Dofs per node.
    el_type : int
        Element type, see draw_mesh.
    clim : tuple, optional
        Value range (min, max) of the colormap.
    axes : matplotlib.axes.Axes, optional
        Axes to draw in. Default the current axes.
    axes_adjust : bool, optional
        Not used, kept for compatibility.
    draw_elements : bool, optional
        Draw the mesh on top of the values. Default True.
    title : str, optional
        Title of the figure.

    Returns
    -------
    matplotlib.collections.TriMesh
        The shaded mesh, e.g. for colorbar().

    See Also
    --------
    draw_nodal_values_shaded, draw_nodal_values_contourf
    """
    coords = np.asarray(coords, dtype=float)
    edof = np.asarray(edof, dtype=int)
    if coords.shape[1] != 2:
        raise ValueError("draw_nodal_values only supports 2D meshes.")

    topo = (edof[:, 0::dofs_per_node] - 1) // dofs_per_node
    triangles = topo_to_tri(topo + 1) - 1

    ax = plt.gca() if axes is None else axes
    ax.set_aspect("equal")

    tpc = ax.tripcolor(coords[:, 0], coords[:, 1], triangles,
                       np.asarray(node_vals, dtype=float).ravel(),
                       shading="gouraud")
    if clim is not None:
        tpc.set_clim(*clim)
    set_mappable(tpc)

    if draw_elements:
        draw_mesh(coords, edof, dofs_per_node, el_type, color=(0.2, 0.2, 0.2))

    if title is not None:
        ax.set(title=title)

    return tpc


def elval2(ex, ey, ev, showMesh=False):
    """
    Draw element values in 2D from element coordinate arrays.

    Parameters
    ----------
    ex, ey : array_like
        Element node coordinates, one row per element.
    ev : array_like
        One value per element.
    showMesh : bool, optional
        Draw the element edges. Default False.

    Returns
    -------
    matplotlib.collections.PolyCollection
        The elements, e.g. for colorbar().
    """
    ex = np.atleast_2d(np.asarray(ex, dtype=float))
    ey = np.atleast_2d(np.asarray(ey, dtype=float))
    polys = np.stack((ex, ey), axis=2)

    pc = matplotlib.collections.PolyCollection(
        polys, edgecolor="black" if showMesh else "face", linewidth=0.5
    )
    pc.set_array(np.asarray(ev, dtype=float).ravel())

    ax = plt.gca()
    ax.add_collection(pc)
    ax.autoscale()
    ax.set_aspect("equal")
    set_mappable(pc)
    return pc


def show_grid(flag=True):
    """Show or hide the grid of the current axes."""
    plt.gca().grid(flag)


def get_color_bar(axes=None):
    """Add a colorbar for the most recent drawing, see colorbar()."""
    return colorbar()


drawNodalValues = draw_nodal_values
drawElementValues = draw_element_values
drawDisplacements = draw_displacements
drawGeometry = draw_geometry
add_label = addLabel = text
showGrid = show_grid
getColorbar = color_bar = colorBar = get_color_bar
eldraw2_mpl = eldraw2