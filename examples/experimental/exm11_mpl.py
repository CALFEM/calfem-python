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

cfu.enableLogging()
  
# ---- General parameters ---------------------------------------------------

# Define marker constants instead of using numbers in the code

cfu.info("Creating rectangle")

rect = cfs.Rectangle(5.0, 1.0, element_type=3, dofs_per_node=2, max_area=0.08)
rect.t = 0.2
rect.v = 0.35
rect.E = 2e9
rect.ptype = 1
rect.ep = [rect.ptype, rect.t]
rect.D = cfc.hooke(rect.ptype, rect.E, rect.v)

cfu.info("Creating mesh...")

mesh = cfs.ShapeMesh(rect)    

# ---- Assemble and solve ---------------------------------------------------

n_dofs = np.size(mesh.dofs)
K = lil_matrix((n_dofs, n_dofs))
f = np.zeros((n_dofs, 1))

for eltopo, elx, ely in zip(mesh.edof, mesh.ex, mesh.ey):
    Ke = cfc.planqe(elx, ely, rect.ep, rect.D)
    cfc.assem(eltopo, K, Ke)

bc = np.array([], 'i')
bc_val = np.array([], 'f')

bc, bc_val = cfu.apply_bc(mesh.bdofs, bc, bc_val, rect.left_id, 0.0)
cfu.apply_force_total(mesh.bdofs, f, rect.top_id, -10e5, dimension=2)

a, r = cfc.spsolveq(K, f, bc, bc_val)

# ---- Element stresses -----------------------------------------------------

ed = cfc.extract_eldisp(mesh.edof, a)
von_mises = []

for elx, ely, eld in zip(mesh.ex, mesh.ey, ed):
    es, et = cfc.planqs(elx, ely, rect.ep, rect.D, eld)
    von_mises.append(cfc.effmises(es.reshape(1, -1), rect.ptype).item())

# ---- Visualise results ----------------------------------------------------

cfu.info("Drawing results...")

cfv.figure() 
cfv.draw_geometry(rect.geometry(), title="Geometry")

cfv.figure() 
cfv.draw_mesh(mesh.coords, mesh.edof, rect.dofs_per_node, rect.element_type, 
             filled=True, title="Mesh") #Draws the mesh.

cfv.figure()
cfv.draw_displacements(a, mesh.coords, mesh.edof, rect.dofs_per_node, rect.element_type, 
                      draw_undisplaced_mesh=False, title="Displacements", 
                      magnfac=1)

cfv.figure()
cfv.draw_element_values(von_mises, mesh.coords, mesh.edof, rect.dofs_per_node, rect.element_type, a, 
                      draw_elements=True, draw_undisplaced_mesh=False, 
                      title="Effective Stress", magnfac=1)
                      
#cfv.colorBar().SetLabel("Effective stress")

cfu.info("Done drawing...")

cfv.show_and_wait()