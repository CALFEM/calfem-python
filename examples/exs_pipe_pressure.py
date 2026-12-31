# -*- coding: utf-8 -*-
#
# example exs_pipe_pressure
# ----------------------------------------------------------------
# PURPOSE
#     Pipe with inner pressure in plane stress. The pressure is
#     perpendicular to the inside, so each element side has its own
#     load. A quarter of the pipe is made from a rectangular mesh by
#     moving the nodes. The displacement is compared with the exact
#     solution for finer and finer meshes.
# ----------------------------------------------------------------

# ----- Import necessary modules ---------------------------------

import numpy as np
import matplotlib.pyplot as plt
import calfem.core as cfc
import calfem.structured as cfst
import calfem.utils as cfu
import calfem.vis_mpl as cfv

# ----- Problem --------------------------------------------------

r_inner = 1.0               # m
r_outer = 2.0               # m
t = 0.1                     # m
E = 210e9                   # Pa
v = 0.3
p = 50e6                    # Pa

ptype = 1                   # plane stress
ep = [ptype, t, 2]
D = cfc.hooke(ptype, E, v)

# Exact displacement of the inside

u_exact = p*r_inner/E*((r_outer**2 + r_inner**2)/(r_outer**2 - r_inner**2) + v)

print("Exact displacement of the inside: %.5f mm" % (u_exact*1000))
print("elements along r   displacement [mm]")

for n in [3, 6, 12]:

    # ----- Mesh with the radius along x and the angle along y ---

    coords, edof, dofs, bdofs, element_markers = cfst.rect_mesh(
        np.linspace(r_inner, r_outer, n + 1),
        np.linspace(0, np.pi/2, 2*n + 1),
        dofs_per_node=2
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
        Ke = cfc.plani4e(elx, ely, ep, D)
        K = cfc.assem(eltopo, K, Ke)

    # ----- Pressure on the inside, left in the rectangle --------

    edges = cfu.boundary_edof(edof, coords, dofs, bdofs, "left")
    ex_edge, ey_edge = cfc.coordxtr(edges, coords, dofs)

    for eltopo, elx, ely in zip(edges, ex_edge, ey_edge):

        # Unit vector out of the element. It is perpendicular to the
        # side, and the sides are counterclockwise

        dx = elx[1] - elx[0]
        dy = ely[1] - ely[0]
        normal = np.array([dy, -dx])/np.sqrt(dx**2 + dy**2)

        # The pressure acts against the element. Force per length

        q = -p*t*normal
        fe = cfc.edge2f(elx, ely, q)
        f[eltopo - 1] += fe

    # ----- Symmetry: no displacement across the two cuts --------

    bc = np.array([], int)
    bc_val = np.array([])
    bc, bc_val = cfu.apply_bc(bdofs, bc, bc_val, "bottom", 0.0, 2)
    bc, bc_val = cfu.apply_bc(bdofs, bc, bc_val, "top", 0.0, 1)

    a, reactions = cfc.solveq(K, f, bc, bc_val)

    # ----- The first node is on the inside, on the x-axis -------

    print("%16d   %17.5f" % (n, a[0, 0]*1000))

# ----- Draw the displaced mesh and the load in the nodes --------

cfv.figure(fig_size=(7, 6))
cfv.draw_displacements(a, coords, edof, dofs_per_node=2, el_type=3,
                       draw_undisplaced_mesh=True, title="Displacements and pressure")

nodes = f.reshape(-1, 2).any(axis=1)
force = f.reshape(-1, 2)[nodes]
plt.quiver(coords[nodes, 0], coords[nodes, 1], force[:, 0], force[:, 1],
           color="red", pivot="tip", width=0.004)
cfv.show_and_wait()
