# -*- coding: utf-8 -*-
"""
Calculations and checks that the visualisation modules have in common.
"""

import numpy as np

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
