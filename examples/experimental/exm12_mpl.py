# -*- coding: utf-8 -*-

'''Example 10

The use case from the user manual. 
The example does not contain anything that is not covered in the previous examples.
'''

import calfem.core as cfc
import calfem.vis_mpl as cfv
import calfem.utils as cfu
import calfem.shapes as cfs

import numpy as np
from scipy.sparse import lil_matrix

import matplotlib.pyplot as plt

cfu.enableLogging()
  
# ---- General parameters ---------------------------------------------------

# Define marker constants instead of using numbers in the code

cfu.info("Creating rectangle")

rect = cfs.Rectangle(5.0, 1.0, element_type=2, dofs_per_node=1, max_area=0.08)

rect.t = 1
rect.ep = [rect.t]

rect.D = np.diag([1.7, 1.7])

cfu.info("Creating mesh...")

mesh = cfs.ShapeMesh(rect)    

# ---- Assemble and solve ---------------------------------------------------

n_dofs = np.size(mesh.dofs)
K = lil_matrix((n_dofs, n_dofs))
f = np.zeros((n_dofs, 1))

for eltopo, elx, ely in zip(mesh.edof, mesh.ex, mesh.ey):
    Ke = cfc.flw2te(elx, ely, rect.ep, rect.D)
    cfc.assem(eltopo, K, Ke)

bc = np.array([], 'i')
bc_val = np.array([], 'f')

bc, bc_val = cfu.apply_bc(mesh.bdofs, bc, bc_val, rect.left_id, 0.0)
bc, bc_val = cfu.apply_bc(mesh.bdofs, bc, bc_val, rect.right_id, 120.0)

a, r = cfc.spsolveq(K, f, bc, bc_val)

# ---- Visualise results ----------------------------------------------------

cfu.info("Drawing results...")

cfv.figure() 
cfv.draw_geometry(rect.geometry(), title="Geometry")

cfv.figure() 
cfv.draw_mesh(mesh.coords, mesh.edof, rect.dofs_per_node, rect.element_type, 
             filled=True, title="Mesh") #Draws the mesh.

cfv.figure() 
cfv.draw_nodal_values_shaded(a, mesh.coords, mesh.edof)
cfv.colorbar()

cfv.figure() 
cfv.draw_nodal_values_contourf(a, mesh.coords, mesh.edof)
cfv.colorbar()

cfv.showAndWait()