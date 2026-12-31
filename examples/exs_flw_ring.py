# -*- coding: utf-8 -*-
#
# example exs_flw_ring
# ----------------------------------------------------------------
# PURPOSE
#     Heat flow through a pipe. A quarter of the pipe is made from
#     a rectangular mesh by moving the nodes. The result is compared
#     with the exact solution for finer and finer meshes.
# ----------------------------------------------------------------

# ----- Import necessary modules ---------------------------------

import numpy as np
import calfem.core as cfc
import calfem.structured as cfst
import calfem.utils as cfu
import calfem.vis_mpl as cfv

# ----- Problem --------------------------------------------------

r_inner = 1.0
r_outer = 2.0
T_inner = 100.0
T_outer = 0.0

ep = [1.0, 2]               # thickness and Gauss points
D = 1.0*np.eye(2)           # conductivity

print("elements along r   largest error")

for n in [5, 10, 20]:

    # ----- Mesh with the radius along x and the angle along y ---

    coords, edof, dofs, bdofs, element_markers = cfst.rect_mesh(
        np.linspace(r_inner, r_outer, n + 1),
        np.linspace(0, np.pi/2, 2*n + 1)
    )

    # ----- Move the nodes ---------------------------------------

    r = coords[:, 0]
    angle = coords[:, 1]
    coords = np.column_stack((r*np.cos(angle), r*np.sin(angle)))

    # ----- Assemble ---------------------------------------------

    K = np.zeros((dofs.size, dofs.size))
    f = np.zeros((dofs.size, 1))
    ex, ey = cfc.coordxtr(edof, coords, dofs)

    for eltopo, elx, ely in zip(edof, ex, ey):
        Ke = cfc.flw2i4e(elx, ely, ep, D)
        K = cfc.assem(eltopo, K, Ke)

    # ----- Boundary conditions and solution ---------------------

    bc = np.array([], int)
    bc_val = np.array([])
    bc, bc_val = cfu.apply_bc(bdofs, bc, bc_val, "left", T_inner)
    bc, bc_val = cfu.apply_bc(bdofs, bc, bc_val, "right", T_outer)

    a, reactions = cfc.solveq(K, f, bc, bc_val)

    # ----- Compare with the exact solution ----------------------

    T_exact = T_inner*np.log(r_outer/r)/np.log(r_outer/r_inner)
    error = np.abs(a[:, 0] - T_exact).max()

    print("%16d   %13.5f" % (n, error))

# ----- Draw the finest mesh with the names of the sides ---------

# The names are from the rectangle. After the nodes have been moved,
# left is the inside and right is the outside of the pipe

cfv.figure(fig_size=(6, 6))
cfv.draw_mesh(coords, edof, dofs_per_node=1, el_type=3, color="gray", title="Boundaries")
cfv.draw_boundary_markers(bdofs, coords, dofs)

# ----- Draw the temperature in the finest mesh ------------------

cfv.figure(fig_size=(7, 6))
cfv.draw_nodal_values_shaded(a, coords, edof, title="Temperature")
cfv.draw_mesh(coords, edof, dofs_per_node=1, el_type=3)
cfv.colorbar()
cfv.show_and_wait()
