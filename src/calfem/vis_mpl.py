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
from calfem._vis_common import (_CORNERS, _auto_magnfac, _boundary_points, _chosen_numbers,
                                _corner_nodes, _element_coords, _element_faces,
                                _element_middle, _element_regions, _element_type,
                                _flux_scale_factor, _geometry_curve, _is_3d, _marked_places,
                                _matrix_places, _nodal_displacements, _node_dofs, _plane_coords,
                                _quad8_edges, _topology, _values_for, topo_to_tri)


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
_colorbar_title = None

def set_mappable(mappable, colorbar_title=None):
    """Choose what the next colorbar() is for, and its title."""
    global cfv_def_mappable, _colorbar_title
    cfv_def_mappable = mappable
    _colorbar_title = colorbar_title

cfv_block_at_show = True

def set_block_at_show(show_block):
    cfv_block_at_show = show_block

def ioff():
    plt.ioff()

def ion():
    plt.ion()


def colorbar(title=None, orientation=None, **kwargs):
    """
    Add a colorbar for the values that were drawn last.

    Parameters
    ----------
    title : str, optional
        Title of the colorbar. Default the colorbar_title that was given to the function
        that drew the values.
    orientation : str, optional
        "vertical" (default) or "horizontal".
    **kwargs
        Other arguments for matplotlib.pyplot.colorbar.

    Returns
    -------
    matplotlib.colorbar.Colorbar
    """
    global cfv_def_mappable, _colorbar_title

    if orientation is not None:
        kwargs["orientation"] = orientation
    if cfv_def_mappable is not None:
        kwargs.update(mappable=cfv_def_mappable, ax=plt.gca())
        title = _colorbar_title if title is None else title
    if title is not None:
        kwargs["label"] = title

    cfv_def_mappable = None
    _colorbar_title = None
    return plt.colorbar(**kwargs)


def axis(*args, **kwargs):
    """
    Define axis of figure (Matplotlib passthrough)

    With limits, axis([xmin, xmax, ymin, ymax]), the figure shows exactly
    these limits. The scale is still equal in both directions if it was before.
    """
    limits = args and not isinstance(args[0], (str, bool, type(None)))
    if limits or {"xmin", "xmax", "ymin", "ymax"} & set(kwargs):
        # plt.axis("equal"), used by eldraw2 and others, makes Matplotlib
        # change the limits to fit the figure. Change the size of the axes
        # instead.
        plt.gca().set_adjustable("box")
    plt.axis(*args, **kwargs)


def title(*args, **kwargs):
    """Define title of figure (Matplotlib passthrough)"""
    plt.title(*args, **kwargs)


def figure(figure=None, show=True, fig_size=(6, 5.33)):
    """
    Create a figure, or make an existing figure current.

    Parameters
    ----------
    figure : int or matplotlib.figure.Figure, optional
        Number of the figure, or a figure. An existing figure is made current.
    show : bool, optional
        Not used.
    fig_size : tuple, optional
        Width and height of a new figure in inches.

    Returns
    -------
    matplotlib.figure.Figure
    """
    number = getattr(figure, "number", figure)

    if number is not None and plt.fignum_exists(number):
        f = plt.figure(number)
    else:
        f = plt.figure(number, figsize=fig_size)

    if f not in g_figures:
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


def text(text, pos, angle=0, color="black", font_size=None, **kwargs):
    """
    Write a text in the current figure, with its lower left corner at pos.

    Parameters
    ----------
    text : str
        The text.
    pos : array_like
        Position [x, y].
    angle : float, optional
        Rotation in degrees, counterclockwise.
    color : tuple or str, optional
        Color of the text.
    font_size : float, optional
        Size of the text in points. Default 10.
    **kwargs
        Other arguments for matplotlib.pyplot.text.

    Returns
    -------
    matplotlib.text.Text
    """
    kwargs.setdefault("rotation", angle)
    if font_size is not None:
        kwargs["fontsize"] = font_size
    return plt.text(pos[0], pos[1], text, color=color, **kwargs)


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
    coords = np.asarray(coords, dtype=float)
    if coords.ndim != 2 or coords.shape[1] not in (2, 3):
        raise ValueError("coords must be N-by-2 or N-by-3 array")

    is_3d = coords.shape[1] == 3
    # Pad with zeros to make 3D
    verts = coords if is_3d else np.column_stack((coords, np.zeros(len(coords))))

    nodes = _corner_nodes(edof, dofs_per_node, el_type, len(coords))
    faces, _ = _element_faces(nodes, el_type)
    return verts, faces, faces.shape[1], is_3d


def _plane_polygons(coords, edof, dofs_per_node, el_type):
    """Coordinates of the corners in each element, element x corner x direction."""
    coords = _plane_coords(coords)
    return coords[_corner_nodes(edof, dofs_per_node, el_type, len(coords))]


def _add_polygons(polygons, **kwargs):
    """Draw polygons in the current axes."""
    ax = plt.gca()
    pc = matplotlib.collections.PolyCollection(polygons, **kwargs)
    ax.add_collection(pc)
    ax.autoscale()
    ax.set_aspect("equal")
    return pc


def _set_title(title):
    """Set the title of the current axes, if there is one."""
    if title:
        plt.gca().set(title=title)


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
    Draw the lines of a mesh in 2D in the current axes.

    Parameters
    ----------
    coords : array_like
        Coordinates of the nodes, one row [x, y] for each node. [x, y, z] can be used if z is
        the same for all nodes.
    edof : array_like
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

    Raises
    ------
    ValueError
        If the mesh is in 3D. Use calfem.vis_vedo or calfem.vis_plotly.

    See Also
    --------
    draw_node_numbers : Draw the node numbers.
    draw_dof_numbers : Draw the dof numbers.
    draw_element_numbers : Draw the element numbers.
    draw_boundary_markers : Draw the marker of each boundary.
    draw_element_markers : Draw the marker of each region.
    """
    polygons = _plane_polygons(coords, edof, dofs_per_node, el_type)
    _add_polygons(polygons, facecolor=face_color if filled else "none", edgecolor=color)

    if show_nodes:
        x, y = _plane_coords(coords).T
        plt.gca().plot(x, y, marker="o", ls="", color=node_color)

    _set_title(title)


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
    Draw elements in 2D from the coordinates of their nodes.

    Parameters
    ----------
    ex : array_like
        Element x-coordinates array.
    ey : array_like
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
    polygons = _element_coords(ex, ey)
    _add_polygons(polygons, facecolor=face_color if filled else "none", edgecolor=color,
                  linestyle=line_style, closed=closed)

    if show_nodes:
        x, y = polygons.reshape(-1, 2).T
        plt.gca().plot(x, y, marker="o", ls="", color=node_color)

    _set_title(title)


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
    middle = _element_middle(_element_coords(ex, ey))
    elements = _chosen_numbers(elements, len(middle), "elements")

    for n in elements:
        x, y = middle[n - 1]
        _draw_text(str(n), x, y, ha="center", va="center",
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
    boundaries = _boundary_points(bdofs, _plane_coords(coords), dofs, markers)
    ax = plt.gca()

    for i, (marker, color, points, remaining, (x, y)) in enumerate(boundaries):
        diameter = 7 + 5*(remaining - 1)
        ax.scatter(points[:, 0], points[:, 1], s=diameter**2, color=color, linewidths=0,
                   zorder=4 + i/len(boundaries))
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
    polygons = _element_coords(ex, ey)
    n_nodes = polygons.shape[1]
    corners = _CORNERS[_element_type(n_nodes, False)]
    polygons = polygons[:, :corners]
    line_width = 6 if corners == 2 else 0

    ax = plt.gca()

    for marker, color, region, (x, y) in _element_regions(polygons, element_markers):
        ax.add_collection(matplotlib.collections.PolyCollection(
            polygons[region], facecolor=color, edgecolor=color, linewidth=line_width,
            alpha=0.25, zorder=0))

        # The label is below the middle of an element, where the element number is
        _draw_marker_label(marker, x, y, color, font_size, offset=(0, -17))

    ax.autoscale_view()
    ax.set_aspect("equal")


def draw_matrix(K, mark=None):
    """
    Draw where a matrix has values that are not zero.

    The dof numbers are on the axes. For a stiffness matrix the figure shows which dofs
    belong to the same element, and how much of the matrix is zero. Use
    calfem.utils.disp_matrix to see the numbers in a small matrix.

    Parameters
    ----------
    K : array_like or sparse matrix
        Square matrix.
    mark : array_like, optional
        Dofs to mark. The values that have both their row and their column in mark are blue,
        and the others are gray. Use the row in edof for an element, to see where it is added.

    Raises
    ------
    ValueError
        If K is not square, or mark has a dof that is not in K.

    Examples
    --------
    >>> import numpy as np
    >>> import calfem.core as cfc
    >>> import calfem.vis_mpl as cfv
    >>> K = np.zeros((4, 4))
    >>> for eldof in [[1, 2], [2, 3], [3, 4]]:
    ...     K = cfc.assem(np.array(eldof), K, cfc.spring1e(10.0))
    >>> cfv.draw_matrix(K)
    """
    n, rows, columns, _ = _matrix_places(K)
    marked = _marked_places(mark, n, rows, columns)
    colors = "#257de0" if mark is None else np.where(marked, "#257de0", "#b9c4d1")
    ax = plt.gca()

    # A square is a little smaller than the distance between two dofs
    box = ax.get_window_extent()
    size = 0.9*min(box.width, box.height)*72/ax.figure.dpi/n
    # Squares of about one pixel disappear if they are moved to whole pixels (snap)
    ax.scatter(columns, rows, s=max(size, 1)**2, marker="s", color=colors, linewidths=0,
               snap=False)

    ax.set_xlim(0.5, n + 0.5)
    ax.set_ylim(n + 0.5, 0.5)
    ax.set_aspect("equal")
    for axis in (ax.xaxis, ax.yaxis):
        if n <= 20:
            axis.set_ticks(range(1, n + 1))
        else:
            axis.set_major_locator(mpl.ticker.MaxNLocator(integer=True))
    ax.set_xlabel("dof")
    ax.set_ylabel("dof")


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
    ex : array_like
        Element x-coordinates, one row for each element.
    ey : array_like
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
    x, y = _element_coords(ex, ey).reshape(-1, 2).T
    ax = plt.gca()

    if filled:
        ax.scatter(x, y, color=color, marker=marker_type)
    else:
        ax.scatter(x, y, edgecolor=color, color="none", marker=marker_type)

    ax.autoscale()
    ax.set_aspect("equal")
    _set_title(title)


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
    cmap=None,
    clim=None,
    colorbar_title=None,
):
    """
    Draw one value for each element of a mesh in 2D, as the color of the element.

    Parameters
    ----------
    values : array_like
        One value for each element.
    coords : array_like
        Coordinates of the nodes, one row [x, y] for each node.
    edof : array_like
        An E-by-L array. Element topology. (E is the number of elements and L is the number of dofs per element)
    dofs_per_node : int
        Dofs per node.
    el_type : int
        Element Type. See Gmsh manual for details. Usually 2 for triangles or 3 for quadrangles.
    displacements : array_like, optional
        The displacement vector, or an array with one row [ux, uy] for each node.
    draw_elements : bool, optional
        True if mesh wire should be drawn. Default True.
    draw_undisplaced_mesh : bool, optional
        True if the wire of the undisplaced mesh should be drawn on top of the displaced mesh. Default False. Use only if displacements != None.
    magnfac : float, optional
        Magnification factor. Displacements are multiplied by this value. Use this to make small displacements more visible.
    title : str, optional
        Title of the figure.
    color : tuple or str, optional
        Color of the wire.
    node_color : tuple or str, optional
        Not used.
    cmap : str or matplotlib.colors.Colormap, optional
        Colors for the values. Default "viridis".
    clim : tuple, optional
        The values [min, max] for the first and last color. Give the same values to compare
        two figures. Default the smallest and largest value.
    colorbar_title : str, optional
        Title of the colorbar, which colorbar() draws.

    Raises
    ------
    ValueError
        If the mesh is in 3D, or values does not have one value for each element.
    """
    if draw_undisplaced_mesh:
        draw_mesh(coords, edof, dofs_per_node, el_type, color=(0.5, 0.5, 0.5))

    coords = np.asarray(coords, dtype=float)

    if displacements is not None:
        coords = coords + magnfac*_nodal_displacements(displacements, coords, dofs_per_node)

    polygons = _plane_polygons(coords, edof, dofs_per_node, el_type)
    values = _values_for(values, len(polygons), "values", "element")

    pc = _add_polygons(polygons, array=values, cmap=cmap,
                       edgecolor=color if draw_elements else None)
    if clim is not None:
        pc.set_clim(*clim)
    set_mappable(pc, colorbar_title)
    _set_title(title)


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
    clim=None,
    colorbar_title=None,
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
    clim : tuple, optional
        The flux magnitudes [min, max] for the first and last color.
    colorbar_title : str, optional
        Title of the colorbar, which colorbar() draws.

    Returns
    -------
    scale : float
        Scale factor used for the arrows. Pass it to subsequent calls to
        draw several flux fields with the same scale.
    """

    flux = np.asarray(flux, dtype=float)
    polys = _plane_polygons(coords, edof, dofs_per_node, el_type)

    if flux.ndim != 2 or flux.shape[1] < 2:
        raise ValueError("flux must be an E-by-2 array of [qx, qy].")
    if flux.shape[0] != len(polys):
        raise ValueError(
            "Check size of flux! There must be one row for each element."
        )

    ex = polys[:, :, 0]
    ey = polys[:, :, 1]

    if scale is None:
        scale = _flux_scale_factor(ex, ey, flux)

    if ax is None:
        ax = plt.gca()
    ax.set_aspect("equal")

    if draw_elements:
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
        if clim is not None:
            q.set_clim(*clim)
        set_mappable(q, colorbar_title)
    else:
        q = ax.quiver(x0, y0, u, v, color=color, **quiver_args)

    # quiver does not update the data limits, include the arrow tips
    ax.update_datalim(np.column_stack((
        np.concatenate((x0 - u/2, x0 + u/2)),
        np.concatenate((y0 - v/2, y0 + v/2)),
    )))
    ax.autoscale_view()

    if title:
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
    color=(0.3, 0.3, 0.3),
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
    color : tuple or str, optional
        Color of the displaced mesh.
    node_color : tuple or str, optional
        Not used.
    """
    if draw_undisplaced_mesh:
        draw_mesh(coords, edof, dofs_per_node, el_type, color=(0.8, 0.8, 0.8))

    coords = np.asarray(coords, dtype=float)

    if a is not None:
        u = _nodal_displacements(a, coords, dofs_per_node)
        if magnfac is None or magnfac < 0:
            magnfac = _auto_magnfac(coords, u, magscale)
        coords = coords + magnfac*u

    draw_mesh(coords, edof, dofs_per_node, el_type, color=color, title=title)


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

            P = _geometry_curve(curve_name, points, N)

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


def _nodal_triangles(values, coords, edof, dofs_per_node):
    """x, y, triangles and values for the functions in Matplotlib."""
    coords = _plane_coords(coords)
    triangles = topo_to_tri(_topology(edof, dofs_per_node or 1, len(coords)))
    return coords[:, 0], coords[:, 1], triangles, _values_for(values, len(coords), "values",
                                                              "node")


def _contour_levels(levels, clim):
    """The levels, evenly spaced between the limits if both are given."""
    if clim is not None and np.ndim(levels) == 0:
        return np.linspace(clim[0], clim[1], levels + 1)
    return levels


def _limits(clim):
    """Arguments in Matplotlib for the limits of the colors."""
    return {} if clim is None else dict(vmin=clim[0], vmax=clim[1])


def _draw_mesh_on_values(coords, edof, dofs_per_node, el_type):
    """Draw the mesh. The element type is found from the number of nodes if it is not given."""
    dofs_per_node = dofs_per_node or 1
    if el_type is None:
        el_type = _element_type(np.shape(edof)[1]//dofs_per_node, False)
    draw_mesh(coords, edof, dofs_per_node, el_type, color=(0.2, 0.2, 0.2))


def draw_nodal_values_contourf(
    values,
    coords,
    edof,
    levels=12,
    title=None,
    dofs_per_node=None,
    el_type=None,
    draw_elements=False,
    cmap=None,
    clim=None,
    colorbar_title=None,
):
    """
    Draw values in the nodes of a mesh in 2D as filled contours.

    Parameters
    ----------
    values : array_like
        One value for each node.
    coords : array_like
        Coordinates of the nodes, one row [x, y] for each node.
    edof : array_like
        Dofs of the elements, one row for each element.
    levels : int or array_like, optional
        Number of levels, or the values of the levels. Default 12.
    title : str, optional
        Title of the figure.
    dofs_per_node : int, optional
        Number of dofs in each node. Default 1.
    el_type : int, optional
        Element type, see draw_mesh. Default from the number of nodes in edof.
    draw_elements : bool, optional
        True to draw the mesh on top of the values.
    cmap : str or matplotlib.colors.Colormap, optional
        Colors for the values. Default "viridis".
    clim : tuple, optional
        The values [min, max] for the first and last color. Give the same values to compare
        two figures. Default the smallest and largest value.
    colorbar_title : str, optional
        Title of the colorbar, which colorbar() draws.

    Raises
    ------
    ValueError
        If the mesh is in 3D, or values does not have one value for each node.

    See Also
    --------
    draw_nodal_values_contour, draw_nodal_values_shaded

    Examples
    --------
    >>> import calfem.vis_mpl as cfv
    >>> coords = [[0, 0], [1, 0], [1, 1], [0, 1]]
    >>> edof = [[1, 2, 3], [1, 3, 4]]
    >>> cfv.draw_nodal_values_contourf([0.0, 1.0, 1.5, 0.5], coords, edof, title="Temperature")
    >>> bar = cfv.colorbar()
    """
    x, y, triangles, v = _nodal_triangles(values, coords, edof, dofs_per_node)

    # Values outside the limits get the first or last color
    extend = "neither"
    if clim is not None:
        below, above = v.min() < clim[0], v.max() > clim[1]
        extend = "both" if below and above else "min" if below else "max" if above else extend

    plt.gca().set_aspect("equal")
    contours = plt.tricontourf(x, y, triangles, v, _contour_levels(levels, clim), cmap=cmap,
                               extend=extend, **_limits(clim))
    set_mappable(contours, colorbar_title)
    if draw_elements:
        _draw_mesh_on_values(coords, edof, dofs_per_node, el_type)
    _set_title(title)


def draw_nodal_values_contour(
    values,
    coords,
    edof,
    levels=12,
    title=None,
    dofs_per_node=None,
    el_type=None,
    draw_elements=False,
    cmap=None,
    clim=None,
    colorbar_title=None,
):
    """
    Draw values in the nodes of a mesh in 2D as contour lines.

    Parameters
    ----------
    values : array_like
        One value for each node.
    coords : array_like
        Coordinates of the nodes, one row [x, y] for each node.
    edof : array_like
        Dofs of the elements, one row for each element.
    levels : int or array_like, optional
        Number of levels, or the values of the levels. Default 12.
    title : str, optional
        Title of the figure.
    dofs_per_node : int, optional
        Number of dofs in each node. Default 1.
    el_type : int, optional
        Element type, see draw_mesh. Default from the number of nodes in edof.
    draw_elements : bool, optional
        True to draw the mesh on top of the values.
    cmap : str or matplotlib.colors.Colormap, optional
        Colors for the values. Default "viridis".
    clim : tuple, optional
        The values [min, max] for the first and last color. Give the same values to compare
        two figures. Default the smallest and largest value.
    colorbar_title : str, optional
        Title of the colorbar, which colorbar() draws.

    Raises
    ------
    ValueError
        If the mesh is in 3D, or values does not have one value for each node.

    See Also
    --------
    draw_nodal_values_contourf, draw_nodal_values_shaded

    Examples
    --------
    >>> import calfem.vis_mpl as cfv
    >>> coords = [[0, 0], [1, 0], [1, 1], [0, 1]]
    >>> edof = [[1, 2, 3], [1, 3, 4]]
    >>> cfv.draw_nodal_values_contour([0.0, 1.0, 1.5, 0.5], coords, edof, title="Temperature")
    >>> bar = cfv.colorbar()
    """
    x, y, triangles, v = _nodal_triangles(values, coords, edof, dofs_per_node)
    plt.gca().set_aspect("equal")
    contours = plt.tricontour(x, y, triangles, v, _contour_levels(levels, clim), cmap=cmap,
                              **_limits(clim))
    set_mappable(contours, colorbar_title)
    if draw_elements:
        _draw_mesh_on_values(coords, edof, dofs_per_node, el_type)
    _set_title(title)


def draw_nodal_values_shaded(
    values,
    coords,
    edof,
    title=None,
    dofs_per_node=None,
    el_type=None,
    draw_elements=False,
    cmap=None,
    clim=None,
    colorbar_title=None,
):
    """
    Draw values in the nodes of a mesh in 2D with smooth colors.

    Parameters
    ----------
    values : array_like
        One value for each node.
    coords : array_like
        Coordinates of the nodes, one row [x, y] for each node.
    edof : array_like
        Dofs of the elements, one row for each element.
    title : str, optional
        Title of the figure.
    dofs_per_node : int, optional
        Number of dofs in each node. Default 1.
    el_type : int, optional
        Element type, see draw_mesh. Default from the number of nodes in edof.
    draw_elements : bool, optional
        True to draw the mesh on top of the values.
    cmap : str or matplotlib.colors.Colormap, optional
        Colors for the values. Default "viridis".
    clim : tuple, optional
        The values [min, max] for the first and last color. Give the same values to compare
        two figures. Default the smallest and largest value.
    colorbar_title : str, optional
        Title of the colorbar, which colorbar() draws.

    Raises
    ------
    ValueError
        If the mesh is in 3D, or values does not have one value for each node.

    See Also
    --------
    draw_nodal_values_contourf, draw_nodal_values_contour

    Examples
    --------
    >>> import calfem.vis_mpl as cfv
    >>> coords = [[0, 0], [1, 0], [1, 1], [0, 1]]
    >>> edof = [[1, 2, 3], [1, 3, 4]]
    >>> cfv.draw_nodal_values_shaded([0.0, 1.0, 1.5, 0.5], coords, edof, title="Temperature")
    >>> bar = cfv.colorbar()
    """
    x, y, triangles, v = _nodal_triangles(values, coords, edof, dofs_per_node)
    plt.gca().set_aspect("equal")
    shaded = plt.tripcolor(x, y, triangles, v, shading="gouraud", cmap=cmap, **_limits(clim))
    set_mappable(shaded, colorbar_title)
    if draw_elements:
        _draw_mesh_on_values(coords, edof, dofs_per_node, el_type)
    _set_title(title)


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

    points = np.array(geometry.getPointCoords(), dtype=float)
    if geometry.is3D and _is_3d(points):
        raise ValueError("geometry must be in 2D, but the points have different z. "
                         "Use calfem.vis_plotly to draw in 3D.")

    if draw_points:
        ax.plot(points[:, 0], points[:, 1], marker="o", ls="")

        if label_points:
            # The text is ID[marker], for example 4[8]
            for ID, (xyz, el_size, marker) in geometry.points.items():
                text = "  " + str(ID) + ("[%s]" % marker if marker != 0 else "")
                ax.text(xyz[0], xyz[1], text, fontsize=font_size, color=(0.5, 0, 0.5))

    for ID, (name, point_ids, marker, el_on_curve, _, _) in geometry.curves.items():
        P = _geometry_curve(name, geometry.getPointCoords(point_ids), N)
        if P is None:
            continue
        ax.plot(P[:, 0], P[:, 1], color="black")

        if label_curves:
            # The text is ID(elements on curve)[marker], for example 4(5)[8]. It is near the
            # middle of the curve
            x, y = P[int(len(P)*7.0/12), :2]
            text = " " + str(ID)
            text += "(%s)" % el_on_curve if el_on_curve is not None else ""
            text += "[%s]" % marker if marker != 0 else ""
            ax.text(x, y, text, fontsize=font_size)

    if title:
        ax.set_title(title)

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
    dofs_per_node=1,
    el_type=None,
    clim=None,
    axes=None,
    axes_adjust=True,
    draw_elements=True,
    title=None,
    cmap=None,
    colorbar_title=None,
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
    dofs_per_node : int, optional
        Dofs per node. Default 1.
    el_type : int, optional
        Element type, see draw_mesh. Default from the number of nodes in edof.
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
    cmap : str or matplotlib.colors.Colormap, optional
        Colors for the values. Default "viridis".
    colorbar_title : str, optional
        Title of the colorbar, which colorbar() draws.

    Returns
    -------
    matplotlib.collections.TriMesh
        The shaded mesh, e.g. for colorbar().

    See Also
    --------
    draw_nodal_values_shaded, draw_nodal_values_contourf
    """
    x, y, triangles, v = _nodal_triangles(node_vals, coords, edof, dofs_per_node)

    if axes is not None:
        plt.sca(axes)
    ax = plt.gca()
    ax.set_aspect("equal")

    tpc = ax.tripcolor(x, y, triangles, v, shading="gouraud", cmap=cmap, **_limits(clim))
    set_mappable(tpc, colorbar_title)

    if draw_elements:
        _draw_mesh_on_values(coords, edof, dofs_per_node, el_type)
    _set_title(title)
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