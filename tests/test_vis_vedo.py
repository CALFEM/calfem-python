# -*- coding: utf-8 -*-
"""Test of the nodal values in calfem.vis_vedo. No window is opened."""

import sys
from pathlib import Path

import numpy as np
import pytest

vedo = pytest.importorskip("vedo")
if not hasattr(vedo, "UnstructuredGrid"):
    pytest.skip("needs vedo 2023.5 or later", allow_module_level=True)

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

import calfem.vis_vedo as cfv


@pytest.mark.parametrize("element_type, dofs_per_node", [(3, 1), (4, 3)])
def test_nodal_values_are_drawn_at_their_nodes(element_type, dofs_per_node):
    # Two elements side by side. The first element does not have the first nodes
    coord = np.array([[x, y, z] for z in (0, 1) for y in (0, 1) for x in (2, 1, 0)], dtype=float)
    dof = np.arange(1, 12*dofs_per_node + 1).reshape(12, dofs_per_node)
    nodes = np.array([[2, 1, 4, 5, 8, 7, 10, 11], [1, 0, 3, 4, 7, 6, 9, 10]])
    edof = dof[nodes].reshape(2, -1)

    def field(points):
        return points[:, 0] + 10*points[:, 1] + 100*points[:, 2]

    values = field(coord).reshape(-1, 1)
    mesh = cfv.draw_displaced_mesh(edof, coord, dof, element_type, scalars=values,
                                   scalar_title="T")
    np.testing.assert_allclose(mesh.pointdata["T"], field(np.asarray(mesh.vertices)), rtol=1e-5)
