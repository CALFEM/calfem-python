# -*- coding: utf-8 -*-

'''Example 10

The use case from the user manual. 
The example does not contain anything that is not covered in the previous examples.
'''

import calfem.core as cfc
import calfem.vis as cfv
import calfem.utils as cfu
import calfem.shapes as cfs

import numpy as np
from scipy.sparse import lil_matrix

cfu.enableLogging()
  
# ---- General parameters ---------------------------------------------------

# Define marker constants instead of using numbers in the code

cfu.info("Creating rectangle")

rect = cfs.Rectangle(5.0, 1.0, element_type=3, dofs_per_node=1, max_area=0.08)

rect.t = 1
rect.ep = [rect.t, 1]

rect.D = np.diag([1.7, 1.7])

cfu.info("Creating mesh...")

mesh = cfs.ShapeMesh(rect)    

# ---- Assemble and solve ---------------------------------------------------

n_dofs = np.size(mesh.dofs)
K = lil_matrix((n_dofs, n_dofs))
f = np.zeros((n_dofs, 1))

for eltopo, elx, ely in zip(mesh.edof, mesh.ex, mesh.ey):
    Ke = cfc.flw2i4e(elx, ely, rect.ep, rect.D)
    cfc.assem(eltopo, K, Ke)

bc = np.array([], 'i')
bc_val = np.array([], 'f')

bc, bc_val = cfu.apply_bc(mesh.bdofs, bc, bc_val, rect.left_id, 0.0)
bc, bc_val = cfu.apply_bc(mesh.bdofs, bc, bc_val, rect.right_id, 120.0)

a, r = cfc.spsolveq(K, f, bc, bc_val)

# ---- Visualise results ----------------------------------------------------

cfu.info("Drawing results...")

cfv.figure() 
cfv.drawGeometry(rect.geometry(), title="Geometry")

cfv.figure() 
cfv.drawMesh(mesh.coords, mesh.edof, rect.dofs_per_node, rect.element_type, 
             filled=True, title="Mesh") #Draws the mesh.

cfv.figure() 
cfv.drawNodalValues(a, mesh.coords, mesh.edof, rect.dofs_per_node, rect.element_type)

cfv.showAndWait()