# -*- coding: utf-8 -*-
"""
Heat conduction in a solid with tetrahedra from Gmsh

The bracket has the temperature 100 at the top and 20 at the right end. The other sides are
insulated. The temperatures inside the solid are shown with a section and with surfaces where
the temperature is the same.

CALFEM has no element function for tetrahedra, so the script defines its own.
"""

import numpy as np
from scipy.sparse import lil_matrix

import calfem.core as cfc
import calfem.geometry as cfg
import calfem.mesh as cfm
import calfem.utils as cfu
import calfem.vis_vedo as cfv


def flw3t4e(ex, ey, ez, D):
    """Element stiffness matrix for heat conduction in a tetrahedron with 4 nodes."""
    # T = N a, where N = [1, x, y, z] C^-1
    C = np.column_stack((np.ones(4), ex, ey, ez))
    B = np.linalg.inv(C)[1:]
    V = np.linalg.det(C)/6
    return B.T @ D @ B*V


# ---- Geometry ----

TOP = 10
END = 20

corners = [[0, 0], [3, 0], [3, 1], [1, 1], [1, 3], [0, 3]]
n = len(corners)

g = cfg.Geometry()

for y in (0, 1):
    for x, z in corners:
        g.point([x, y, z])

for i in range(n):
    g.line([i, (i + 1) % n])                    # Lines 0-5, at y = 0
for i in range(n):
    g.line([n + i, n + (i + 1) % n])            # Lines 6-11, at y = 1
for i in range(n):
    g.line([i, n + i])                          # Lines 12-17, between them

g.surface([0, 1, 2, 3, 4, 5])
g.surface([6, 7, 8, 9, 10, 11])
for i in range(n):
    marker = {1: END, 4: TOP}.get(i, 0)
    g.surface([i, 2*n + (i + 1) % n, n + i, 2*n + i], marker=marker)

g.volume(range(n + 2))

# ---- Mesh ----

el_type = 4             # Tetrahedra with 4 nodes
dofs_per_node = 1

mesh = cfm.GmshMesh(g, el_type, el_size_factor=0.25, dofs_per_node=dofs_per_node)
coords, edof, dofs, bdofs, element_markers = mesh.create()

ex, ey, ez = cfc.coordxtr(edof, coords, dofs)

# ---- Assemble and solve ----

D = 50*np.eye(3)

n_dofs = dofs.size
K = lil_matrix((n_dofs, n_dofs))
f = np.zeros((n_dofs, 1))

for eltopo, elx, ely, elz in zip(edof, ex, ey, ez):
    Ke = flw3t4e(elx, ely, elz, D)
    cfc.assem(eltopo, K, Ke)

bc = np.array([], int)
bc_val = np.array([], float)
bc, bc_val = cfu.apply_bc(bdofs, bc, bc_val, TOP, 100.0)
bc, bc_val = cfu.apply_bc(bdofs, bc, bc_val, END, 20.0)

T, r = cfc.spsolveq(K, f, bc, bc_val)

print("Heat flow in at the top:   %.0f" % r[np.array(bdofs[TOP]) - 1].sum())
print("Heat flow out at the end:  %.0f" % -r[np.array(bdofs[END]) - 1].sum())

# ---- Draw ----

cfv.figure(1)
cfv.draw_mesh(coords, edof, dofs_per_node, el_type, title="Mesh and boundary markers")
cfv.draw_boundary_markers(bdofs, coords, dofs)

cfv.figure(2)
cfv.draw_nodal_values(T, coords, edof, dofs_per_node, el_type, title="Temperature",
                      colorbar_title="T")

cfv.figure(3)
cfv.draw_section(T, coords, edof, dofs_per_node, el_type, point=[0, 0.5, 0],
                 normal=[0, -1, 0], title="Section", colorbar_title="T")

cfv.figure(4)
cfv.draw_isosurfaces(T, coords, edof, dofs_per_node, el_type, levels=[30, 40, 50, 60, 70, 80, 90],
                     title="Surfaces with the same temperature", colorbar_title="T")

cfv.show_and_wait()
