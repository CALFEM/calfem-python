# -*- coding: utf-8 -*-

'''Example 11

Simple example illustrating how to integrate calfem for Python in 
a complex Qt user interface.
'''

import sys
from pathlib import Path

import numpy as np
from scipy.sparse import lil_matrix

from qtpy.QtCore import Slot
from qtpy.QtWidgets import QApplication, QMainWindow
from qtpy.uic import loadUi

import calfem.core as cfc
import calfem.vis as cfv
import calfem.utils as cfu
import calfem.shapes as cfs

class PlaneStress2DProblem(object):
    def __init__(self, width=5.0, height=1.0, t=1.0, v=0.2, E=2e9, maxArea=0.08):
        """Init model parameters"""
        self.w = width
        self.h = height
        self.t = t
        self.v = v
        self.E = E
        self.maxArea = maxArea
        
    def update_geometry(self):
        """Update geometry from set parameters"""        
        rect = cfs.Rectangle(self.w, self.h, element_type=3, dofs_per_node=2, max_area=self.maxArea)
        rect.t = self.t
        rect.v = self.v
        rect.E = self.E

        rect.ptype = 1
        rect.ep = [rect.ptype, rect.t]
        rect.D = cfc.hooke(rect.ptype, rect.E, rect.v)
        
        self.rect = rect
        
    def update_mesh(self):
        """Generate mesh"""
        self.update_geometry()
        self.mesh = cfs.ShapeMesh(self.rect)    
        
    def solve(self):
        """Solve problem"""
        
        rect = self.rect
        mesh = self.mesh

        # Assemble the global stiffness matrix

        n_dofs = np.size(mesh.dofs)
        K = lil_matrix((n_dofs, n_dofs))
        f = np.zeros((n_dofs, 1))

        for eltopo, elx, ely in zip(mesh.edof, mesh.ex, mesh.ey):
            Ke = cfc.planqe(elx, ely, rect.ep, rect.D)
            cfc.assem(eltopo, K, Ke)

        # Boundary conditions and loads

        bc = np.array([], 'i')
        bc_val = np.array([], 'f')

        bc, bc_val = cfu.apply_bc(mesh.bdofs, bc, bc_val, rect.left_id, 0.0)
        cfu.apply_force_total(mesh.bdofs, f, rect.top_id, -10e5, dimension=2)

        # Solve the equation system

        self.a, self.r = cfc.spsolveq(K, f, bc, bc_val)

        # Effective stress in each element

        ed = cfc.extract_eldisp(mesh.edof, self.a)
        self.von_mises = []

        for elx, ely, eld in zip(mesh.ex, mesh.ey, ed):
            es, et = cfc.planqs(elx, ely, rect.ep, rect.D, eld)
            self.von_mises.append(cfc.effmises(es.reshape(1, -1), rect.ptype).item())

        
    def draw_geometry(self, figGeometry):
        """Draw geometry in provided figure"""
        cfv.figure(figGeometry)
        cfv.clf()
        cfv.draw_geometry(self.rect.geometry(), title="Geometry")
        figGeometry.canvas.draw()
        
    def draw_mesh(self, figMesh):
        """Draw mesh in provided figure"""
        cfv.figure(figMesh)
        cfv.clf()
        cfv.draw_mesh(self.mesh.coords, self.mesh.edof, self.rect.dofs_per_node, self.rect.element_type, 
                     filled=True, title="Mesh") #Draws the mesh.
        figMesh.canvas.draw()
        
    def draw_displacements(self, figDisplacements):
        """Draw displacements in provided figure"""
        cfv.figure(figDisplacements)
        cfv.clf()
        cfv.draw_displacements(self.a, self.mesh.coords, self.mesh.edof, self.rect.dofs_per_node, self.rect.element_type, draw_undisplaced_mesh=False, title="Displacements", magnfac=1)
        figDisplacements.canvas.draw()
        
    def draw_elementValues(self, figElementValues):
        """Draw element values in provided figure"""
        cfv.figure(figElementValues)
        cfv.clf()
        cfv.draw_element_values(self.von_mises, self.mesh.coords, self.mesh.edof, self.rect.dofs_per_node, self.rect.element_type, self.a, draw_elements=True, draw_undisplaced_mesh=False, title="Effective Stress", magnfac=1)
        figElementValues.canvas.draw()
                      

class MainWindow(QMainWindow):
    """Main window class of our UI"""
    def __init__(self):
        """Constructor"""
        super(MainWindow, self).__init__()

        # Load user interface from UI-file

        loadUi(str(Path(__file__).with_name('exm_qt_app.ui')), self)

        # Create figures to insert in UI

        self.fig_geometry = cfv.figure()
        self.fig_mesh = cfv.figure()
        self.fig_element_values = cfv.figure()
        self.fig_displacements = cfv.figure()

        # Insert widgets in gridLayout

        self.middleLayout.addWidget(cfv.figure_widget(self.fig_geometry, self), 20)
        self.middleLayout.addWidget(cfv.figure_widget(self.fig_mesh, self), 20)
        self.resultLayout.addWidget(cfv.figure_widget(self.fig_element_values, self), 20)
        self.resultLayout.addWidget(cfv.figure_widget(self.fig_displacements, self), 20)

        # Create our problem instance

        self.problem = PlaneStress2DProblem()
        self.update_view()
        
    def update_view(self):
        """Update controls with values from problem"""
        self.lengthEdit.setText(str(self.problem.w))
        self.heightEdit.setText(str(self.problem.h))
        self.thicknessEdit.setText(str(self.problem.t))
        self.elasticModulusEdit.setText(str(self.problem.E))
        self.youngEdit.setText(str(self.problem.v))
        self.maxAreaEdit.setText(str(self.problem.maxArea))
        
    def update_problem(self):
        """Update problem with values from controls"""
        self.problem.w = float(self.lengthEdit.text())
        self.problem.h = float(self.heightEdit.text())
        self.problem.t = float(self.thicknessEdit.text())
        self.problem.E = float(self.elasticModulusEdit.text())
        self.problem.v = float(self.youngEdit.text())
        self.problem.maxArea = float(self.maxAreaEdit.text())
        
    @Slot()
    def on_updateButton_clicked(self):
        """Update geometry"""

        self.update_problem()        
        self.problem.update_mesh()

        # Draw geometry

        self.problem.draw_geometry(self.fig_geometry)
        
        # Draw mesh
        
        self.problem.draw_mesh(self.fig_mesh)
        
    @Slot(int)
    def on_tabWidget_currentChanged(self, tabIndex):
        """Handle tab change"""

        if tabIndex == 1:        
            
            # Only calculate when on tab 1 (results)
       
            self.update_problem()        
            self.problem.update_mesh()
            self.problem.solve()
            
            # Draw geometry
    
            self.problem.draw_geometry(self.fig_geometry)
            
            # Draw mesh
            
            self.problem.draw_mesh(self.fig_mesh)
            
            # Draw results
            
            self.problem.draw_elementValues(self.fig_element_values)
            self.problem.draw_displacements(self.fig_displacements)

if __name__ == "__main__":

    app = QApplication(sys.argv)
    widget = MainWindow()
    widget.show()
    sys.exit(app.exec())
