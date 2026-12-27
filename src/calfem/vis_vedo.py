# -*- coding: utf-8 -*-

"""
CALFEM Vedo

Module for 3D visualization in CALFEM using Vedo (https://vedo.embl.es/)

@author: Andreas Åmand
"""

import os

import numpy as np
import vedo as v
import vtk
import time
from scipy.io import loadmat
import calfem.core as cfc
import calfem.vis_vedo_utils as vdu
from calfem._vis_common import (_MARKER_COLORS, _chosen_markers, _chosen_numbers,
                                _nodal_displacements, _node_dofs)

# The functions for solids, with the same arguments as in vis_mpl, are at the end of the
# module: draw_mesh, draw_displacements, draw_element_values, draw_nodal_values,
# draw_section, draw_isosurfaces and the functions for numbers and markers.

# Examples using this module:
    # exv1: Spring
    # exv2: 3D Truss (beams & bars)
    # exv3: 3D Flow
    # exv4: 3D Solid
    # exv5: 2D Plate
    # exv6: Solid with tetrahedra from Gmsh

### ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ ###
# Initialization


def init_app():
    """
    Routine for calling the VedoPlotWindow class via show_and_wait.
    """
    global vedo_app
    vedo_app = VedoPlotWindow.instance()
    if vedo_app is None: vedo_app = VedoMainWindow()
    return vedo_app

class VedoPlotWindow:
    """
    Class for handling the VedoMainWindow class and making sure there is only one instance of it.
    """
    __instance = None
    @staticmethod
    def instance():
        """ Static access method. """
        if VedoPlotWindow.__instance == None: VedoPlotWindow()
        return VedoPlotWindow.__instance

    def __init__(self):
        """ Virtually private constructor. """
        if VedoPlotWindow.__instance is None:
            VedoPlotWindow.__instance = self
            self.plot_window = VedoMainWindow()

### ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ ###
# Main window


class VedoMainWindow():
    """
    Class for handling the rendering and interaction of figures.
    """
    
    def __init__(self):
        # Variables to keep track of plotters
        self.fig = 0
        self.bg = []
        self.mode_2D = []
        self.mode_hover = []
        self.mode_anim = []
        self.rendered = 0
        self.plt = {}

        # Variables for handeling main objects to render
        self.geometries = []
        self.meshes = []
        self.nodes = []

        # Variables for handeling optional objects to render
        self.msg = []
        self.proj = []
        self.rulers = []
        self.vectors = []
        self.dia_lines = []
        self.dia_points = []
        self.dia_axes = []

        # The mesh with the color bar in each figure, from the functions for solids
        self.color_bars = []
        self.solids = []

        # Variables for handeling animations
        self.keyframes = []
        self.keyframe_dict = []
        self.loop = None
        self.dt = 500 #milliseconds

        # Mouse click callback
        self.silcont = [None]
        self.click_msg = v.Text2D("", pos="bottom-center", bg='auto', alpha=0.1, font='Calco',c='black')

        # Global settings
        v.settings.immediate_rendering = False
        v.settings.use_fxaa = True

        # Fonts that could be interesting to use
        #v.settings.default_font = 'Normografo'
        #v.settings.default_font = 'LogoType'
        #v.settings.default_font = 'Courier'
        #v.settings.default_font = 'Comae'
        #v.settings.default_font = 'Calco'

        self.select_figure(0)

    def select_figure(self, fig):
        """
        Routine for choosing the figure to add objects to. The first figure has index 0.
        NOTE: not to be run by a user
        """
        self.fig = fig

        while len(self.meshes) <= fig:
            for objects in (self.geometries, self.meshes, self.nodes, self.msg, self.proj,
                            self.rulers, self.vectors, self.dia_lines, self.dia_points,
                            self.dia_axes, self.keyframes, self.keyframe_dict):
                objects.append([])

            self.color_bars.append(None)
            self.solids.append(False)
            self.bg.append('white')
            self.mode_2D.append(False)
            self.mode_hover.append(False)
            self.mode_anim.append(False)

    def click(self,evt):
        """
        Routine for handling mouse clicks and highlighting elements/nodes in draw_mesh.
        NOTE: not to be run by a user
        """
        if evt.actor:
            # Silouette
            sil = evt.actor.silhouette().linewidth(5).c('red5')
            self.plt[evt.title].remove(self.silcont.pop()).add(sil)
            self.silcont.append(sil)
            self.click_msg.text(evt.actor.name)
            
        else:
            self.click_msg.text('')
            if self.silcont != [None]:
                sil = None
                self.plt[evt.title].remove(self.silcont.pop()).add(sil)
                self.silcont.append(sil)
            return

    def render(self):
        """
        Routine for adding rendering objects in a figure.
        NOTE: not to be run by a user
        """

        # Draw without a window, for tests. The small axes in the corner need a window
        no_window = "CFV_NO_BLOCK" in os.environ
        window_opts = dict(axes=0 if no_window else 4, offscreen=no_window)

        for plot in range(self.rendered, len(self.meshes)):
            if self.mode_2D[plot] is True:
                pp = True
                mode = 5
            else:
                pp = False
                mode = 0
            
            if self.mode_anim[plot] == True:
                v.settings.immediate_rendering = True
                opts = dict(**window_opts, interactive=0, title=f'Figure {plot+1} - CALFEM vedo visualization tool')
                keyframes = self.keyframes[plot]
                keyframe_dict = self.keyframe_dict[plot]
                nmesh = len(keyframes)
                plt = v.Plotter(**opts)

                # vedo no longer has Plotter.escaped, track the Escape key ourselves
                escaped = []
                def on_key(evt):
                    if evt.keypress == 'Escape':
                        escaped.append(True)
                plt.add_callback('key press', on_key)

                plt += v.Text2D('Press ESC to exit', pos='bottom-middle')


                for j in range(len(self.msg[plot])):
                    if self.bg[plot] == 'black':
                        self.msg[plot][j].c('w')
                    plt.add(self.msg[plot][j])

                for j in range(len(self.proj[plot])):
                    if self.bg[plot] == 'black':
                        self.proj[plot][j].c('w')
                    plt.add(self.proj[plot][j])

                for j in range(len(self.rulers[plot])):
                    if self.bg[plot] == 'black':
                        self.rulers[plot][j].c('w')
                    plt.add(self.rulers[plot][j])

                for j in range(len(self.vectors[plot])):
                    plt.add(self.vectors[plot][j])

                for j in range(len(self.dia_lines[plot])):
                    plt.add(self.dia_lines[plot][j])

                for j in range(len(self.dia_points[plot])):
                    if self.bg[plot] == 'black':
                        self.dia_points[plot][j].c('w')
                    plt.add(self.dia_points[plot][j])

                for j in range(len(self.dia_axes[plot])):
                    if self.bg[plot] == 'black':
                        lst = self.dia_axes[plot][j].unpack()
                        for k in lst:
                            k.c('w')
                    plt.add(self.dia_axes[plot][j])


                plt += v.Text2D('Press ESC to exit', pos='bottom-middle')
                plt += keyframes[0][keyframe_dict[0][1]]
                plt.show(resetcam=True)
                
                while True:
                    
                    for key, val in keyframe_dict[0].items():

                        if not no_window:
                            time.sleep(self.dt/1000)
                        for i in range(nmesh):
                            plt.pop()
                        

                        for i in range(nmesh):
                            plt += keyframes[i][val]
                        plt.show(resetcam=False)
                        plt.process_events()

                        if escaped: break

                    if escaped or no_window: break  # if ESC is hit during the loop

                plt.close()
                v.settings.immediate_rendering = False

            
            else:
                if self.bg[plot] != 'white':
                    opts = dict(bg=self.bg[plot], mode=mode, **window_opts, interactive=False, new=True, title=f'Figure {plot+1} - CALFEM vedo visualization tool')
                    if self.bg[plot] == 'black':
                        self.click_msg.c('w')
                        for j in range(len(self.geometries[plot])):
                            for k in range(len(self.geometries[plot][j])):
                                self.geometries[plot][j][k].c('w')
                else:
                    opts = dict(mode=mode, **window_opts, interactive=False, new=True, title=f'Figure {plot+1} - CALFEM vedo visualization tool')
                plt = v.show(self.geometries[plot], self.meshes[plot], self.nodes[plot], self.click_msg, **opts)
                plt.parallel_projection(value=pp)

                # Look at solids from the front, the right and above
                if self.solids[plot] and not self.mode_2D[plot]:
                    x, y, z = plt.camera.GetFocalPoint()
                    plt.camera.SetPosition(x + 1, y - 1.5, z + 0.8)
                    plt.camera.SetViewUp(0, 0, 1)
                    plt.reset_camera()
                    if self.color_bars[plot] is not None:
                        plt.camera.Zoom(0.85)
                    plt.render()

            if self.mode_hover[plot] == True or self.mode_2D[plot] == True:
                plt.add_callback('MouseMove', self.click)
            else:
                plt.add_callback('mouse click', self.click)
            
            self.plt[f'Figure {plot+1} - CALFEM vedo visualization tool'] = plt

            for j in range(len(self.msg[plot])):
                if self.bg[plot] == 'black':
                    self.msg[plot][j].c('w')
                plt.add(self.msg[plot][j])

            for j in range(len(self.proj[plot])):
                if self.bg[plot] == 'black':
                    self.proj[plot][j].c('w')
                plt.add(self.proj[plot][j])

            for j in range(len(self.rulers[plot])):
                if self.bg[plot] == 'black':
                    self.rulers[plot][j].c('w')
                plt.add(self.rulers[plot][j])

            for j in range(len(self.vectors[plot])):
                plt.add(self.vectors[plot][j])

            for j in range(len(self.dia_lines[plot])):
                plt.add(self.dia_lines[plot][j])

            for j in range(len(self.dia_points[plot])):
                if self.bg[plot] == 'black':
                    self.dia_points[plot][j].c('w')
                plt.add(self.dia_points[plot][j])

            for j in range(len(self.dia_axes[plot])):
                if self.bg[plot] == 'black':
                    lst = self.dia_axes[plot][j].unpack()
                    for k in lst:
                        k.c('w')
                plt.add(self.dia_axes[plot][j])

            self.rendered += 1

        if v.plotter_instance is not None:
            v.plotter_instance.interactive()





### ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ ###
# Main functions for plotting geometries, meshes, animations & results from CALFEM calculations


def draw_geometry(points=None,lines=None,surfaces=None,scale=0.05,points_alpha=1,lines_alpha=1,surfaces_alpha=1):
    """
    Routine for geometry of spring, bar, flow, solid, beam or plate elements.

    :param dict points: Points from CALFEM goemetry module
    :param dict lines: Lines from CALFEM goemetry module
    :param dict surfaces: Surfaces from CALFEM goemetry module
    :param float scale: Text scale
    :param float points_alpha: Transparency for points
    :param float lines_alpha: Transparency for lines
    :param float surfaces_alpha: Transparency for surfaces
    """
    app = init_app()
    plot_window = VedoPlotWindow.instance().plot_window

    if surfaces == None and lines == None and points == None:
        raise ValueError("draw_geometry: Please input either (points), (points, lines) or (points, lines, surfaces) from geometry module")
    else:
        if surfaces is not None:

            pts = []
            p_text = []
            for key,val in points.items():
                pts.append(v.Point(pos=val[0], r=12, c='black', alpha=points_alpha))
                p_text.append(v.Text3D(key, pos=val[0], s=scale, font='Normografo', hspacing=1.15, vspacing=2.15, depth=0, italic=False, justify='bottom-left', c='black', alpha=points_alpha, literal=False))

            plot_window.geometries[plot_window.fig].append(pts)
            plot_window.geometries[plot_window.fig].append(p_text)

            l = []
            l_text = []
            for key,val in lines.items():
                p1 = points[val[1][0]][0]
                p2 = points[val[1][1]][0]
                l.append(v.Lines([p1], [p2], c='k4', alpha=lines_alpha, lw=1, res=2))
                l_text.append(v.Text3D(key, pos=[(p1[0]+0.5*(p2[0]-p1[0])), (p1[1]+0.5*(p2[1]-p1[1])), (p1[2]+0.5*(p2[2]-p1[2]))], s=scale, font='Normografo', hspacing=1.15, vspacing=2.15, depth=0, italic=False, justify='bottom-left', c='black', alpha=lines_alpha, literal=False))

            plot_window.geometries[plot_window.fig].append(l)
            plot_window.geometries[plot_window.fig].append(l_text)

            npts = len(val[1])

            

            surf = []
            for key,val in surfaces.items():
                surface_lines = val[1]
                

                point_key_dict = {}
                npts = len(val[1])
                indx = 0
                for line in surface_lines:
                    point_key_dict[indx] = lines[line][1]
                    indx += 1

                point_list = []
                for i in range(npts):
                    l0 = point_key_dict[i]
                    if i == npts - 1:
                        l1 = point_key_dict[0]
                    else:
                        l1 = point_key_dict[i+1]

                    if l0[1] == l1[0] or l0[1] == l1[1]:
                        point_list.append(l0[0])
                    elif l0[0] == l1[0] or l0[0] == l1[1]:
                        point_list.append(l0[1])
                    else:
                        raise ValueError('Error when rendering surface geometry')

                coords = []
                for i in point_list:
                    coords.append(points[i][0])

                pln = v.Mesh([coords, [[0,1,2,3]]], alpha=surfaces_alpha, c='grey6')
                
                surf.append(pln)
                pln.name = f"Surface {key}"

            plot_window.geometries[plot_window.fig].append(surf)
            
        elif lines is not None and points is not None:
            pts = []
            p_text = []
            for key,val in points.items():
                pts.append(v.Point(pos=val[0], r=12, c='black', alpha=points_alpha))
                p_text.append(v.Text3D(key, pos=val[0], s=scale, font='Normografo', hspacing=1.15, vspacing=2.15, depth=0, italic=False, justify='bottom-left', c='black', alpha=points_alpha, literal=False))

            plot_window.geometries[plot_window.fig].append(pts)
            plot_window.geometries[plot_window.fig].append(p_text)

            l = []
            l_text = []
            for key,val in lines.items():
                p1 = points[val[1][0]][0]
                p2 = points[val[1][1]][0]
                l.append(v.Lines([p1], [p2], c='k4', alpha=lines_alpha, lw=1, res=2))
                l_text.append(v.Text3D(key, pos=[(p1[0]+0.5*(p2[0]-p1[0])), (p1[1]+0.5*(p2[1]-p1[1])), (p1[2]+0.5*(p2[2]-p1[2]))], s=scale, font='Normografo', hspacing=1.15, vspacing=2.15, depth=0, italic=False, justify='bottom-left', c='black', alpha=lines_alpha, literal=False))

            plot_window.geometries[plot_window.fig].append(l)
            plot_window.geometries[plot_window.fig].append(l_text)
        elif points is not None:
            pts = []
            text = []

            for key,val in points.items():
                pts.append(v.Point(pos=val[0], r=12, c='black', alpha=points_alpha))
                text.append(v.Text3D(key, pos=val[0], s=scale, font='Normografo', hspacing=1.15, vspacing=2.15, depth=0, italic=False, justify='bottom-left', c='black', alpha=points_alpha, literal=False))

            plot_window.geometries[plot_window.fig].append(pts)
            plot_window.geometries[plot_window.fig].append(text)
        elif lines is not None:
            raise ValueError("draw_geometry: Please provide point coordinates along with lines")

    
'''
Element types:
    1: Spring
    2: Bar
    3: Flow
    4: Solid
    5: Beam
    6: Plate

Required input for draw_mesh(), draw_displaced_mesh() & animation()
'''


def _draw_mesh_dof(
    # Main input
    edof,
    coord,
    dof,
    element_type,

    # Other parameters
    scale = 0.02,
    alpha = 1,
    render_nodes = True,
    color = 'yellow',
    offset = [0, 0, 0],

    # BC- & F-marking
    bcPrescr = None,
    bc = None,
    bc_color = 'red',
    fPrescr = None,
    f = None,
    f_color = 'blue6',
    eq_els = None,
    eq = None,

    # Element-specific input
    spring = True,
    nseg = 2
    ):
    """
    Routine for undisplaced mesh for spring, bar, flow, solid, beam or plate elements.

    :param array edof: Element topology by degrees of freedom [nel x (n_dofs_per_node)|(n_dofs_per_node+1)*n_nodes ]
    :param array coord: Nodal coordinates [number of nodes x 3]
    :param array dof: Global degrees of freedom [number of nodes x degrees of freedom per node]
    :param int element_type: Element type [1-6]
    :param float scale: Element scale, nodes are scaled 50% larger than this value
    :param float alpha: Element and node transparency [0-1]
    :param bool render_nodes: If True, nodes are rendered
    :param str color: Element color
    :param list offset: Offset actors in 3D space [x, y, z]
    :param array bcPrescr: Degrees of freedom with boundary conditions [number of degrees of freedom with BCs x 1]
    :param array bc: Boundary conditions [number of degrees of freedom with BCs x 1]
    :param str bc_color: Color for nodes with boundary conditions applied
    :param array fPrescr: Degrees of freedom with forces [number of degrees of freedom with forces x 1]
    :param array f: Forces at degrees of freedom [number of degrees of freedom with forces x 1]
    :param str f_color: Color for nodes/elements with forces applied
    :param array eq_els: Element numbers where forces are applied [number of elements with forces x 1]
    :param array eq: Element force vector [number of elements with forces x 1 | number of elements with forces x 3]
    :param bool spring: If True, renders spring elements as coil springs
    :param int nseg: Number of points along beam elements for segmenting [number of segments + 1]

    :return array mesh: List of mesh actors
    """

    app = init_app()
    plot_window = VedoPlotWindow.instance().plot_window

    edof = np.asarray(edof)
    dof = np.asarray(dof)
    coord = vdu.coordinates_3d(coord) + np.asarray(offset)

    if 1 <= element_type <= 6:
        nel, ndof_per_el, nnode, ndim, ndof, ndof_per_n = vdu.check_input(edof,coord,dof,element_type,nseg=nseg)
    else:
        raise ValueError("draw_mesh: Invalid element type, please declare 'element_type'. The element types are:\n    1 - Spring\n    2 - Bar\n    3 - Flow\n    4 - Solid\n    5 - Beam\n    6 - Plate")

    # OUTPUT FROM check_input
    # Number of elements:                       nel
    # Number of degrees of freedom per element: ndof_per_el
    # Number of nodes:                          nnode
    # Number of dimensions:                     ndim
    # Number of degrees of freedom:             ndof
    # Number of degrees of freedom per node:    ndof_per_n
    # Number of displacements:                  ndisp
    # Element/nodal values:                     val

    # Elements w/ a length (spring, bar & beam)
    if element_type == 1 or element_type == 2 or element_type == 5:           

        ncoord = np.size(coord, axis = 0)
        nel = np.size(edof, axis = 0)
        elements = []

        if element_type == 5:
            for i in range(nel):
                eq_dict = {}
                indx = 0
                if isinstance(eq_els, np.ndarray):
                    for j in eq_els:
                        eq_dict[j[0]] = eq[indx][0]
                        indx += 1

        for i in range(nel):
            coord1,coord2 = vdu.get_coord_from_edof(edof[i,:],dof,element_type)
            if element_type == 1 and spring == True:
                element = v.Spring([coord[coord1,0],coord[coord1,1],coord[coord1,2]],[coord[coord2,0],coord[coord2,1],coord[coord2,2]],r1=1.5*scale,c=color).alpha(alpha)
                element.name = f"Spring element {i+1}"
                elements.append(element)
            elif element_type == 1 and spring == False:
                element = v.Cylinder([[coord[coord1,0],coord[coord1,1],coord[coord1,2]],[coord[coord2,0],coord[coord2,1],coord[coord2,2]]],r=scale,res=4,c=color).alpha(alpha)
                element.name = f"Spring element {i+1}"
                elements.append(element)
            elif element_type == 2:
                bar = v.Cylinder([[coord[coord1,0],coord[coord1,1],coord[coord1,2]],[coord[coord2,0],coord[coord2,1],coord[coord2,2]]],r=scale,res=4,c=color).alpha(alpha)
                bar.name = f"Bar element {i+1}"
                elements.append(bar)
            # Segmented beam
            elif element_type == 5 and nseg > 2:
                steps = np.float32(1/(nseg-1))

                dx = (coord[coord2,0]-coord[coord1,0])*steps
                dy = (coord[coord2,1]-coord[coord1,1])*steps
                dz = (coord[coord2,2]-coord[coord1,2])*steps

                for j in range(nseg-1):
                    x1 = coord[coord1,0]+dx*j
                    y1 = coord[coord1,1]+dy*j
                    z1 = coord[coord1,2]+dz*j

                    x2 = coord[coord1,0]+dx*(j+1)
                    y2 = coord[coord1,1]+dy*(j+1)
                    z2 = coord[coord1,2]+dz*(j+1)

                    if np.any(np.isin(eq_els, i, assume_unique=True)) == True:
                        beam = v.Cylinder([[x1,y1,z1],[x2,y2,z2]],r=scale,res=4,c=f_color).alpha(alpha)
                    else:
                        beam = v.Cylinder([[x1,y1,z1],[x2,y2,z2]],r=scale,res=4,c=color).alpha(alpha)

                    if i in eq_dict:
                        beam.name = f"Beam element {i+1}, seg. {j+1}, Forces: [{eq_dict[i][0]}, {eq_dict[i][1]}, {eq_dict[i][2]}, {eq_dict[i][3]}]"
                    else:
                        beam.name = f"Beam element {i+1}, seg. {j+1}"
                    elements.append(beam)
            elif element_type == 5:
                if np.any(np.isin(eq_els, i, assume_unique=True)) == True:
                    beam = v.Cylinder([[coord[coord1,0],coord[coord1,1],coord[coord1,2]],[coord[coord2,0],coord[coord2,1],coord[coord2,2]]],r=scale,res=4,c=f_color).alpha(alpha)
                else:
                    beam = v.Cylinder([[coord[coord1,0],coord[coord1,1],coord[coord1,2]],[coord[coord2,0],coord[coord2,1],coord[coord2,2]]],r=scale,res=4,c=color).alpha(alpha)
                
                if i in eq_dict:
                    beam.name = f"Beam element {i+1}, Forces: [{eq_dict[i][0]}, {eq_dict[i][1]}, {eq_dict[i][2]}, {eq_dict[i][3]}]"
                else:
                    beam.name = f"Beam element {i+1}"

                elements.append(beam)

        if render_nodes == True:
            if element_type == 1 and spring == False:
                nodes = vdu.get_node_elements(coord,scale,alpha,dof,bcPrescr,bc,bc_color,fPrescr,f,f_color,dofs_per_node=1)
            elif element_type == 1:
                nodes = vdu.get_node_elements(coord,scale*0.5,alpha,dof,bcPrescr,bc,bc_color,fPrescr,f,f_color,dofs_per_node=1)
            elif element_type == 2:
                nodes = vdu.get_node_elements(coord,scale,alpha,dof,bcPrescr,bc,bc_color,fPrescr,f,f_color,dofs_per_node=3)
            elif element_type == 5:
                nodes = vdu.get_node_elements(coord,scale,alpha,dof,bcPrescr,bc,bc_color,fPrescr,f,f_color,dofs_per_node=6)
            plot_window.meshes[plot_window.fig].extend(elements)
            plot_window.nodes[plot_window.fig].extend(nodes)
        else:
            plot_window.meshes[plot_window.fig].extend(elements)

        return elements


    # Elements w/ a volume/surface (flow, solid & plate)
    elif element_type == 3 or element_type == 4 or element_type == 6:

        meshes = []
        nel = np.size(edof, axis = 0)

        for i in range(nel):
            eq_dict = {}
            indx = 0
            if isinstance(eq_els, np.ndarray):
                for j in eq_els:
                    eq_dict[j[0]] = eq[indx][0]
                    indx += 1

            if element_type == 3:
                coords = vdu.get_coord_from_edof(edof[i,:],dof,3)
            elif element_type == 4:
                coords = vdu.get_coord_from_edof(edof[i,:],dof,4)
            elif element_type == 6:
                coords = vdu.get_coord_from_edof(edof[i,:],dof,6)
                new_coord = np.zeros([8,3])

                new_coord[0,0] = coord[coords[0],0]
                new_coord[1,0] = coord[coords[1],0]
                new_coord[2,0] = coord[coords[2],0]
                new_coord[3,0] = coord[coords[3],0]
                new_coord[4,0] = coord[coords[0],0]
                new_coord[5,0] = coord[coords[1],0]
                new_coord[6,0] = coord[coords[2],0]
                new_coord[7,0] = coord[coords[3],0]

                new_coord[0,1] = coord[coords[0],1]
                new_coord[1,1] = coord[coords[1],1]
                new_coord[2,1] = coord[coords[2],1]
                new_coord[3,1] = coord[coords[3],1]
                new_coord[4,1] = coord[coords[0],1]
                new_coord[5,1] = coord[coords[1],1]
                new_coord[6,1] = coord[coords[2],1]
                new_coord[7,1] = coord[coords[3],1]

            if element_type == 3 or element_type == 4:
                if np.any(np.isin(eq_els, i, assume_unique=True)) == True:
                    mesh = v.Mesh([coord[coords,:],[[0,1,2,3],[4,5,6,7],[0,3,7,4],[1,2,6,5],[0,1,5,4],[2,3,7,6]]],alpha=alpha,c=f_color).lw(1)
                else:
                    mesh = v.Mesh([coord[coords,:],[[0,1,2,3],[4,5,6,7],[0,3,7,4],[1,2,6,5],[0,1,5,4],[2,3,7,6]]],alpha=alpha).lw(1)
            elif element_type == 6:
                if np.any(np.isin(eq_els, i, assume_unique=True)) == True:
                    mesh = v.Mesh([new_coord,[[0,1,2,3]]],alpha=alpha,c=f_color).lw(1)
                else:
                    mesh = v.Mesh([new_coord,[[0,1,2,3]]],alpha=alpha).lw(1)

            if element_type == 3:
                if i in eq_dict:
                    mesh.name = f"Flow element {i+1}, Force: {eq_dict[i][0]}"
                else:
                    mesh.name = f"Flow element {i+1}"
            elif element_type == 4:
                if i in eq_dict:
                    mesh.name = f"Solid element {i+1}, Force: {eq_dict[i][0]}"
                else:
                    mesh.name = f"Solid element {i+1}"
            elif element_type == 6:
                if i in eq_dict:
                    mesh.name = f"Plate element {i+1}, Force: {eq_dict[i][0]}"
                else:
                    mesh.name = f"Plate element {i+1}"
                
            meshes.append(mesh)

        if render_nodes == True:
            if element_type == 3:
                nodes = vdu.get_node_elements(coord,scale,alpha,dof,bcPrescr,bc,bc_color,fPrescr,f,f_color,dofs_per_node=1)
            elif element_type == 4 or element_type == 6:
                nodes = vdu.get_node_elements(coord,scale,alpha,dof,bcPrescr,bc,bc_color,fPrescr,f,f_color,dofs_per_node=3)

            plot_window.meshes[plot_window.fig].extend(meshes)
            plot_window.nodes[plot_window.fig].extend(nodes)
            #print("Adding mesh to figure ",plot_window.fig+1)
        else:
            plot_window.meshes[plot_window.fig].extend(meshes)
            #print("Adding mesh to figure ",plot_window.fig+1)
        return meshes



def draw_displaced_mesh(
    # Main input
    edof,
    coord,
    dof,
    element_type,
    a = None,
    scalars = None,
    
    # Other parameters
    scale = 0.02,
    alpha = 1,
    def_scale = 1,
    render_nodes = False,
    color = 'white',
    offset = [0, 0, 0],
    only_ret = False,
    lines = False,
    wireframe = False,

    # Input for colormapping
    colormap = 'jet',
    colors = 256,
    vmax = None,
    vmin = None,
    scalar_title = 'scalar',

    # Element-specific input
    spring = True,
    nseg = 2
    ):
    """
    Routine for displaced mesh for spring, bar, flow, solid, beam or plate elements.

    :param array edof: Element topology by degrees of freedom [nel x (n_dofs_per_node)|(n_dofs_per_node+1)*n_nodes ]
    :param array coord: Nodal coordinates [number of nodes x 3]
    :param array dof: Global degrees of freedom [number of nodes x degrees of freedom per node]
    :param int element_type: Element type [1-6]
    :param array a: Global displacement vector [degrees of freedom x 1]
    :param array scalars: Scalars for colormapping [number of elements x 1 | global number of nodes x 1 | global number of elements x number of nodes per element]
    :param float scale: Element scale, nodes are scaled 50% larger than this value
    :param float alpha: Element and node transparency [0-1]
    :param float def_scale: Deformation scalefactor
    :param bool render_nodes: If True, nodes are rendered
    :param str color: Element color
    :param list offset: Offset actors in 3D space [x, y, z]
    :param bool only_ret: Only return mesh, doesn't add it to a figure
    :param bool lines: Render lines at element borders
    :param bool wireframe: Only render lines at element borders
    :param str colormap: Name of colormap
    :param int colors: Number of colors in colormap [1-256]
    :param float vmax: Manually set colormap maximum
    :param float vmin: Manually set colormap minimum
    :param str scalar_title: Set scalar title (only for use when exporting)
    :param bool spring: If True, renders spring elements as coil springs
    :param int nseg: Number of points along beam elements for segmenting [number of segments + 1]

    :return array mesh: List of mesh actors (el. type 1/2/5) OR single mesh actor (el. type 3/4/6)
    """
    app = init_app()
    plot_window = VedoPlotWindow.instance().plot_window

    # One row for each element or node, except for elements with a length
    values = scalars
    if values is not None:
        values = np.asarray(values, dtype=float)
        if element_type in (1, 2, 5):
            values = values.ravel()
        elif values.ndim == 1:
            values = values.reshape(-1, 1)

    edof = np.asarray(edof)
    dof = np.asarray(dof)
    coord = vdu.coordinates_3d(coord) + np.asarray(offset)

    if 1 <= element_type <= 6:
        if a is None and values is None:
            nel, ndof_per_el, nnode, ndim, ndof, ndof_per_n = vdu.check_input(edof,coord,dof,element_type,nseg=nseg)
            val = None
        elif a is None:
            nel, ndof_per_el, nnode, ndim, ndof, ndof_per_n, val = vdu.check_input(edof,coord,dof,element_type,values=values,nseg=nseg)
        elif values is None:
            nel, ndof_per_el, nnode, ndim, ndof, ndof_per_n, ndisp = vdu.check_input(edof,coord,dof,element_type,a,nseg=nseg)
            val = None
        else:
            nel, ndof_per_el, nnode, ndim, ndof, ndof_per_n, ndisp, val = vdu.check_input(edof,coord,dof,element_type,a,values,nseg=nseg)
    else:
        raise ValueError("draw_displaced_mesh: Invalid element type, please declare 'element_type'. The element types are:\n    1 - Spring\n    2 - Bar\n    3 - Flow\n    4 - Solid\n    5 - Beam\n    6 - Plate")

    # OUTPUT FROM check_input
    # Number of elements:                       nel
    # Number of degrees of freedom per element: ndof_per_el
    # Number of nodes:                          nnode
    # Number of dimensions:                     ndim
    # Number of degrees of freedom:             ndof
    # Number of degrees of freedom per node:    ndof_per_n
    # Number of displacements:                  ndisp
    # Element/nodal values:                     val

    if a is None:
        a = np.zeros((nnode*ndof_per_n,1))
    elif element_type == 3:
        print('draw_displaced_mesh: Element type is flow, but deformation matrix given. Deformation was set to 0 for all DOFs')
        a = np.zeros((nnode*ndof_per_n,1))

    # Elements w/ a length (spring, bar & beam)
    if element_type == 1 or element_type == 2 or element_type == 5:
        ndof = np.size(dof, axis = 0)*np.size(dof, axis = 1)
        ncoord = np.size(coord, axis = 0)
        def_coord = np.zeros([ncoord,3])

        if vmin == None and vmax == None:
            vmin, vmax = np.min(values), np.max(values)
        elif vmin == None:
            vmin = np.min(values)
        elif vmax == None:
            vmax = np.max(values)

        for i in range(0, ncoord):
            if element_type == 1:
                a_dx = np.ravel(a)[i]*def_scale

                x = coord[i,0]+a_dx
                y = coord[i,1]
                z = coord[i,2]

                def_coord[i] = [x,y,z]
            elif element_type == 2 or element_type == 5:
                a_dx, a_dy, a_dz = vdu.get_a_from_coord(i,np.size(dof,1),a,def_scale)

                x = coord[i,0]+a_dx
                y = coord[i,1]+a_dy
                z = coord[i,2]+a_dz

                def_coord[i] = [x,y,z]

        nel = np.size(edof, axis = 0)
        elements = []
        res = 4

        el_values_array = np.zeros((1,4*4))[0,:]

        for i in range(nel):
            coord1,coord2 = vdu.get_coord_from_edof(edof[i,:],dof,element_type)

            if element_type == 1 and spring == True:
                element = v.Spring([def_coord[coord1,0],def_coord[coord1,1],def_coord[coord1,2]],[def_coord[coord2,0],def_coord[coord2,1],def_coord[coord2,2]],r1=scale*1.5,c=color).alpha(alpha)
                element.name = f"Spring element {i+1}"
                elements.append(element)

                if values is not None:
                    el_values_array = []
                    for j in range(14):
                        el_values_array.append(values[i])
                    element.celldata[scalar_title] = el_values_array
                    element.cmap(colormap, scalar_title, on="cells", vmin=vmin, vmax=vmax)
                
            elif element_type == 2 or element_type == 1 and spring == False:
                element = v.Cylinder([[def_coord[coord1,0],def_coord[coord1,1],def_coord[coord1,2]],[def_coord[coord2,0],def_coord[coord2,1],def_coord[coord2,2]]],r=scale,res=4,c=color).alpha(alpha)
                if element_type == 2:
                    element.name = f"Bar element {i+1}"
                elif element_type == 1 and spring == False:
                    element.name = f"Spring element {i+1}"

                elements.append(element)

                if values is not None:
                    el_values_array = []
                    for j in range(6):
                        el_values_array.append(values[i])
                    element.celldata[scalar_title] = el_values_array
                    element.cmap(colormap, scalar_title, on="cells", n_colors=colors, vmin=vmin, vmax=vmax)

            elif element_type == 5:
                if nseg > 2:
                    steps = np.float32(1/(nseg-1))

                    dx = (def_coord[coord2,0]-def_coord[coord1,0])*steps
                    dy = (def_coord[coord2,1]-def_coord[coord1,1])*steps
                    dz = (def_coord[coord2,2]-def_coord[coord1,2])*steps

                    for j in range(nseg-1):

                        x1 = def_coord[coord1,0]+dx*j
                        y1 = def_coord[coord1,1]+dy*j
                        z1 = def_coord[coord1,2]+dz*j

                        x2 = def_coord[coord1,0]+dx*(j+1)
                        y2 = def_coord[coord1,1]+dy*(j+1)
                        z2 = def_coord[coord1,2]+dz*(j+1)

                        element = v.Cylinder([[x1,y1,z1],[x2,y2,z2]],r=scale,res=res,c=color).alpha(alpha)
                        element.name = f"Beam element {i+1}, seg. {j+1}"
                        elements.append(element)

                        if values is not None:
                            el_value1 = values[nseg*i+j]
                            el_value2 = values[nseg*i+j+1]

                            el_values_array[1] = el_value1
                            el_values_array[3] = el_value1
                            el_values_array[5] = el_value1
                            el_values_array[7] = el_value1
                            el_values_array[12] = el_value1
                            el_values_array[13] = el_value1
                            el_values_array[14] = el_value1
                            el_values_array[15] = el_value1

                            el_values_array[0] = el_value2
                            el_values_array[2] = el_value2
                            el_values_array[4] = el_value2
                            el_values_array[6] = el_value2
                            el_values_array[8] = el_value2
                            el_values_array[9] = el_value2
                            el_values_array[10] = el_value2
                            el_values_array[11] = el_value2

                            element.pointdata[scalar_title] = el_values_array
                            
                            element.cmap(colormap, scalar_title, on="points", n_colors=colors, vmin=vmin, vmax=vmax)

                else:
                    element = v.Cylinder([[def_coord[coord1,0],def_coord[coord1,1],def_coord[coord1,2]],[def_coord[coord2,0],def_coord[coord2,1],def_coord[coord2,2]]],r=scale,res=res,c=color).alpha(alpha)
                    element.name = f"Beam element {i+1}"
                    elements.append(element)

                    if values is not None:
                        el_value1 = values[2*i]
                        el_value2 = values[2*i+1]

                        el_values_array[1] = el_value1
                        el_values_array[3] = el_value1
                        el_values_array[5] = el_value1
                        el_values_array[7] = el_value1
                        el_values_array[12] = el_value1
                        el_values_array[13] = el_value1
                        el_values_array[14] = el_value1
                        el_values_array[15] = el_value1

                        el_values_array[0] = el_value2
                        el_values_array[2] = el_value2
                        el_values_array[4] = el_value2
                        el_values_array[6] = el_value2
                        el_values_array[8] = el_value2
                        el_values_array[9] = el_value2
                        el_values_array[10] = el_value2
                        el_values_array[11] = el_value2

                        element.pointdata[scalar_title] = el_values_array

                        element.cmap(colormap, scalar_title, on="points", n_colors=colors, vmin=vmin, vmax=vmax)        

        if only_ret == False:

            if render_nodes == True:
                if element_type == 1 and spring == False:
                    nodes = vdu.get_node_elements(def_coord,scale,alpha,dof,dofs_per_node=1)
                elif element_type == 1:
                    nodes = vdu.get_node_elements(def_coord,scale*0.5,alpha,dof,dofs_per_node=1)
                elif element_type == 2:
                    nodes = vdu.get_node_elements(def_coord,scale,alpha,dof,dofs_per_node=3)
                elif element_type == 5:
                    nodes = vdu.get_node_elements(def_coord,scale,alpha,dof,dofs_per_node=6)
                plot_window.meshes[plot_window.fig].extend(elements)
                plot_window.nodes[plot_window.fig].extend(nodes)
            else:
                plot_window.meshes[plot_window.fig].extend(elements)

        return elements



    # Elements w/ a volume/surface (flow, solid & plate)
    elif element_type == 3 or element_type == 4 or element_type == 6:
        ex,ey,ez = cfc.coordxtr(edof,coord,dof)
        ed = cfc.extract_eldisp(edof,a)
        if element_type == 3:
            if val != 'nodal_values_by_el':
                coord2, topo, node_dofs, a_node, node_scalars = vdu.convert_to_node_topo(edof,ex,ey,ez,ed,ignore_first=False,dofs_per_node=1)
            else:
                coord2, topo, node_dofs, a_node, node_scalars = vdu.convert_to_node_topo(edof,ex,ey,ez,ed,values,ignore_first=False,dofs_per_node=1)
            def_coord = coord2 + a_node*def_scale
        elif element_type == 4:
            if val != 'nodal_values_by_el':
                coord2, topo, node_dofs, a_node, node_scalars = vdu.convert_to_node_topo(edof,ex,ey,ez,ed,ignore_first=False)
            else:
                coord2, topo, node_dofs, a_node, node_scalars = vdu.convert_to_node_topo(edof,ex,ey,ez,ed,values,ignore_first=False)
            def_coord = coord2 + a_node*def_scale
        elif element_type == 6:
            coord2, topo, node_dofs, a_node, test = vdu.convert_to_node_topo(edof,ex,ey,ez,ed,ignore_first=False)
            def_coord = coord2
            def_coord[:,2] = a_node[:,0]*def_scale + offset[2]

        if element_type == 3 or element_type == 4:
            ct = vtk.VTK_HEXAHEDRON
            celltypes = [ct] * nel

            ug=v.UnstructuredGrid([def_coord, topo, celltypes])
            ug.vertices = def_coord

            # Attach the values to the grid, tomesh() then maps them onto the faces/points of the mesh
            if val and val == 'el_values':
                ug.celldata[scalar_title] = np.ravel(values)
            elif val and val == 'nodal_values_by_el':
                ug.pointdata[scalar_title] = np.ravel(vdu.convert_nodal_values(edof,topo,dof,values))
            elif val and val == 'nodal_values':
                # The nodes of the grid are not in the same order as in coord
                ug.pointdata[scalar_title] = np.ravel(values)[vdu.node_rows(node_dofs, dof)]

            mesh = ug.tomesh(fill=True).alpha(alpha)

        elif element_type == 6:
            mesh = v.Mesh([def_coord, topo]).alpha(alpha)

        if lines == True:
            mesh.lw(1)

        if wireframe == True:
            mesh.wireframe()

        if vmin == None and vmax == None:
            vmin, vmax = np.min(values), np.max(values)
        elif vmin == None:
            vmin = np.min(values)
        elif vmax == None:
            vmax = np.max(values)


        if element_type == 3 or element_type == 4:
            # The values were attached to the grid before creating the mesh
            if val and val == 'el_values':
                mesh.cmap(colormap, scalar_title, on="cells", n_colors=colors, vmax=vmax, vmin=vmin)

            elif val and val in ('nodal_values_by_el', 'nodal_values'):
                mesh.cmap(colormap, scalar_title, on="points", n_colors=colors, vmax=vmax, vmin=vmin)

        elif element_type == 6:
            if val and val == 'el_values':
                mesh.celldata[scalar_title] = values
                mesh.cmap(colormap, scalar_title, on="cells", n_colors=colors, vmax=vmax, vmin=vmin)
        
        if only_ret == False:

            if render_nodes == True:
                # The nodes in the same order as in coord
                node_coord = coord.copy()
                node_coord[vdu.node_rows(node_dofs, dof)] = def_coord
                if element_type == 3:
                    nodes = vdu.get_node_elements(node_coord,scale,alpha,dof,dofs_per_node=1)
                elif element_type == 4 or element_type == 6:
                    nodes = vdu.get_node_elements(node_coord,scale,alpha,dof,dofs_per_node=3)
                plot_window.nodes[plot_window.fig].extend(nodes)
            plot_window.meshes[plot_window.fig].append(mesh)

        return mesh



def animation(
    # Main input
    edof,
    coord,
    dof,
    element_type,
    a=None,
    scalars=None,

    # Animation parameters
    steps=10,
    loop=False,
    negative=False,
    dt=50,
    animate_colormap=True,

    # Other parameters
    scale=0.02,
    alpha=1,
    def_scale=1,
    only_export = False,

    # Export
    export=False,
    file='anim/CALFEM_anim',

    # Input for colormapping
    colormap='jet',
    colors = 256,
    vmax=None,
    vmin=None,
    scalar_title = 'scalar',

    # Element-specific input
    spring = True,
    nseg=2
    ):
    """
    Routine for animating spring, bar, flow, solid, beam or plate elements.

    :param array edof: Element topology by degrees of freedom [nel x (n_dofs_per_node)|(n_dofs_per_node+1)*n_nodes ]
    :param array coord: Nodal coordinates [number of nodes x 3]
    :param array dof: Global degrees of freedom [number of nodes x degrees of freedom per node]
    :param int element_type: Element type [1-6]
    :param array a: Global displacement vector [degrees of freedom x 1]
    :param array scalars: Scalars for colormapping [number of elements x 1 | global number of nodes x 1 | global number of elements x number of nodes per element]
    :param int steps: Number of steps between undeformed & deformed states - 1
    :param bool loop: If True, runs a loop of animation (see documentation)
    :param bool negative: If True, runs a loop of animation & includes negative deformation (see documentation)
    :param int dt: Time difference between steps (milliseconds)
    :param bool animate_colormap: If True, animates the colormap on actors (NOTE: only supported for el. types 3/4/6)
    :param float scale: Element scale, nodes are scaled 50% larger than this value
    :param float alpha: Element and node transparency [0-1]
    :param float def_scale: Deformation scalefactor
    :param bool only_export: Only export mesh, doesn't add it to a figure
    :param str colormap: Name of colormap
    :param int colors: Number of colors in colormap [1-256]
    :param float vmax: Manually set colormap maximum
    :param float vmin: Manually set colormap minimum
    :param str scalar_title: Set scalar title (only for use when exporting)
    :param bool spring: If True, renders spring elements as coil springs
    :param int nseg: Number of points along beam elements for segmenting [number of segments + 1]
    """
    app = init_app()
    plot_window = VedoPlotWindow.instance().plot_window

    plot_window.loop = loop
    plot_window.dt = dt

    keyframe_dict = {}

    keyframes = {}

    plot_window.mode_anim[plot_window.fig] = True

    nnode = np.size(coord,0)

    values = None if scalars is None else np.asarray(scalars, dtype=float)
    if a is not None:
        a = np.asarray(a, dtype=float)

    if element_type == 1 or element_type == 3:
        ndof_per_n = 1
    elif element_type == 2 or element_type == 4 or element_type == 6:
        ndof_per_n = 3
    elif element_type == 5:
        ndof_per_n = 6

    if a is None:
        a = np.zeros((nnode*ndof_per_n,1))
    elif element_type == 3:
        print('animation: NOTE Element type is flow, but deformation matrix given. Deformation was set to 0 for all DOFs')
        a = np.zeros((nnode*ndof_per_n,1))

    if negative == True:
        timesteps = np.arange(0, 1+1/(steps), 1/(steps))
        unique_timesteps = timesteps
        timesteps = np.append(timesteps, np.flip(np.arange(0, 1, 1/(steps))))
        timesteps = np.append(timesteps, np.flip(np.arange(-1, 0, 1/(steps))))
        unique_timesteps = np.append(unique_timesteps, np.flip(np.arange(-1, 0, 1/(steps))))
        timesteps = np.append(timesteps, np.arange(-1+1/(steps), 0, 1/(steps)))
    elif loop == True:
        timesteps = np.arange(0, 1+1/(steps), 1/(steps))
        unique_timesteps = timesteps
        timesteps = np.append(timesteps, np.flip(np.arange(0+1/(steps), 1, 1/(steps))))
    else:
        timesteps = np.arange(0, 1+1/(steps), 1/(steps))
        unique_timesteps = timesteps

    indx = 1
    for t in timesteps:
        keyframe_dict[indx] = np.round(t,3)
        indx += 1

    if values is not None:
        if vmax is None and vmin is None:
            vmin, vmax = np.min(values), np.max(values)
        elif vmax is None:
            vmax = np.max(values)
        elif vmin is None:
            vmin = np.min(values)

    it = 0
    for t in unique_timesteps:
        #print('Creating keyframe', it+1)
        mesh = None
        
        if values is not None and animate_colormap == True:
            
            if t >= 0:
                mesh = draw_displaced_mesh(edof,coord,dof,element_type,a*t,values*t,scale=scale,alpha=alpha,def_scale=def_scale,colormap=colormap,colors=colors,vmax=vmax,vmin=vmin,scalar_title=scalar_title,nseg=nseg,spring=spring,only_ret=True)
            
            else:
                mesh = draw_displaced_mesh(edof,coord,dof,element_type,a*t,-values*t,scale=scale,alpha=alpha,def_scale=def_scale,colormap=colormap,colors=colors,vmax=vmax,vmin=vmin,scalar_title=scalar_title,nseg=nseg,spring=spring,only_ret=True)
        
        elif values is not None and animate_colormap == False:
            mesh = draw_displaced_mesh(edof,coord,dof,element_type,a*t,values,scale=scale,alpha=alpha,def_scale=def_scale,colormap=colormap,colors=colors,vmax=vmax,vmin=vmin,scalar_title=scalar_title,nseg=nseg,spring=spring,only_ret=True)
        
        else:
            mesh = draw_displaced_mesh(edof,coord,dof,element_type,a*t,scale=scale,alpha=alpha,def_scale=def_scale,nseg=nseg,spring=spring,only_ret=True)
        
        if element_type == 1 or element_type == 2 or element_type == 5:
            
            mesh = v.merge(mesh)

        keyframes[np.round(t,3)] = mesh
        
        it += 1
    if only_export == False:
        plot_window.keyframes[plot_window.fig].append(keyframes)
        plot_window.keyframe_dict[plot_window.fig].append(keyframe_dict)

    if export == True:
        for key, val in keyframe_dict.items():
            mesh = keyframes[val]
            output = file+f'_{int(key)}'
            export_vtk(output,mesh)





### ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ ###
# Plotting functions, for adding usefull things to a rendering window


def add_scalar_bar(
    label,
    pos=[0.8,0.05],
    text_pos="bottom-right",
    font_size=24,
    color='black',
    on = 'mesh'
    ):
    """
    Routine for adding a scalar bar for a colormapped displaced mesh (requires draw_displaced_mesh to be run first).

    :param string label: Labeling of scalar bar (put scalar name and unit here)
    :param list pos: Positioning of sclarbar in the rendering window
    :param string text_pos: Positioning of label in the rendering window
    :param int font_size: Font size of the label
    :param string color: text color of label
    :param string on: scalarbar for mesh or vectors ['mesh'/'vectors']
    """
    app = init_app()
    plot_window = VedoPlotWindow.instance().plot_window

    fig = plot_window.fig

    # vedo expects the bottom-left and top-right corners of the scalar bar
    if len(pos) == 2 and np.isscalar(pos[0]):
        pos = ((pos[0], pos[1]), (min(pos[0] + 0.1, 1.0), min(pos[1] + 0.45, 1.0)))

    if plot_window.mode_anim[fig] == True:

        for key in plot_window.keyframes[fig][0].keys():
            plot_window.keyframes[fig][0][key].add_scalarbar(pos=pos, font_size=font_size)

    else:

        if on == 'mesh':
            plot_window.meshes[fig][0].add_scalarbar(pos=pos, font_size=font_size)
        elif on == 'vectors':
            plot_window.vectors[fig][0].add_scalarbar(pos=pos, font_size=font_size)

    msg = v.Text2D(label, pos=text_pos, alpha=1, c=color)
    plot_window.msg[plot_window.fig] += [msg]



def add_text(
    text,
    color='black',
    pos='top-middle',
    size=1
    ):
    """
    Routine for adding 2D text to the render window.

    :param string text: Text string
    :param string pos: Positioning of text in the rendering window
    :param int size: Font size
    :param string color: text color
    """
    app = init_app()
    plot_window = VedoPlotWindow.instance().plot_window

    msg = v.Text2D(text, pos=pos, alpha=1, c=color)
    plot_window.msg[plot_window.fig] += [msg]



def add_text_3D(text,pos=(0,0,0),color='black',size=1,alpha=1):
    """
    Routine for adding text in 3D space.

    :param string text: Text string
    :param list pos: Positioning of text in 3D space
    :param int size: Font size
    :param string color: text color
    :param float alpha: transparency
    """
    app = init_app()
    plot_window = VedoPlotWindow.instance().plot_window

    msg = v.Text3D(text, pos=pos, s=size, font='', hspacing=1.15, vspacing=2.15, depth=0, italic=False, justify='bottom-left', c=color, alpha=alpha, literal=False)
    plot_window.msg[plot_window.fig] += [msg]



def add_mesh_axes(mesh):
    """
    Routine for automatically adding axes for a mesh to a figure.

    :param list mesh: mesh for adding axes
    """
    app = init_app()
    plot_window = VedoPlotWindow.instance().plot_window

    axes = v.Axes(mesh)
    plot_window.dia_axes[plot_window.fig].append(axes)



def add_axes(
    # Ranges
    xrange=[0,1],
    yrange=[0,1],
    zrange=[0,1],

    # Titles
    xtitle = 'x',
    ytitle = 'y',
    ztitle = 'z',
    htitle = '',

    # Grids
    xyGrid=True, yzGrid=True, zxGrid=True, xyGrid2=False, yzGrid2=False, zxGrid2=False,

    xyGridTransparent=True, yzGridTransparent=True, zxGridTransparent=True, xyGrid2Transparent=True, yzGrid2Transparent=True, zxGrid2Transparent=True,

    # Other
    numberOfDivisions=10
    ):
    """
    Routine for adding custom x-, y- & z-axes to a figure.

    :param list xrange: Range of x-axis [min,max]
    :param list yrange: Range of y-axis [min,max]
    :param list zrange: Range of z-axis [min,max]
    :param string xtitle: Label of x-axis
    :param string ytitle: Label of y-axis
    :param string ztitle: Label of z-axis
    :param boolean xyGrid: Add primary grid on xy-plane
    :param boolean yzGrid: Add primary grid on yz-plane
    :param boolean zxGrid: Add primary grid on xz-plane
    :param boolean xyGrid2: Add secondary grid on xy-plane
    :param boolean yzGrid2: Add secondary grid on yz-plane
    :param boolean zxGrid2: Add secondary grid on xz-plane
    :param boolean xyGridTransparent: Transparency for xyGrid
    :param boolean yzGridTransparent: Transparency for yzGrid
    :param boolean xzGridTransparent: Transparency for zxGrid
    :param boolean xyGrid2Transparent: Transparency for xyGrid2
    :param boolean yzGrid2Transparent: Transparency for yzGrid2
    :param boolean zxGrid2Transparent: Transparency for zxGrid2
    :param int numberOfDivisions: Number of divisions for all axes
    """
    app = init_app()
    plot_window = VedoPlotWindow.instance().plot_window

    axes = v.Axes(
        number_of_divisions=numberOfDivisions,
        xtitle=xtitle,
        ytitle=ytitle,
        ztitle=ztitle,
        htitle=htitle,
        xygrid=xyGrid,
        yzgrid=yzGrid,
        zxgrid=zxGrid,
        xygrid2=xyGrid2,
        yzgrid2=yzGrid2,
        zxgrid2=zxGrid2,
        xygrid_transparent=xyGridTransparent, yzgrid_transparent=yzGridTransparent, zxgrid_transparent=zxGridTransparent, xygrid2_transparent=xyGrid2Transparent, yzgrid2_transparent=yzGrid2Transparent, zxgrid2_transparent=zxGrid2Transparent,
        xrange=xrange,
        yrange=yrange,
        zrange=zrange
    )

    plot_window.dia_axes[plot_window.fig].append(axes)



def add_projection(color='black',plane='xy',offset=-1,rulers=False):
    """
    Routine for adding a 2D projection of a model on a plane.

    :param string color: projection color
    :param string plane: which plane to project to
    :param float offset: offset projection from mesh (normal direction of plane)
    :param boolean rulers: add rulers to projection
    """
    app = init_app()
    plot_window = VedoPlotWindow.instance().plot_window

    if plane == 'xy':
        assem = plot_window.meshes[plot_window.fig]
        plot_window.meshes[plot_window.fig]
        proj = assem.project_on_plane('z').z(offset).silhouette('2d').c(color)
        plot_window.proj[plot_window.fig] += [proj]
        if rulers == True:
            ruler = v.addons.RulerAxes(proj, xtitle='', ytitle='', ztitle='', xlabel='', ylabel='', zlabel='', xpadding=1, ypadding=1, zpadding=1, font='Normografo', s=None, italic=0, units='m', c=color, alpha=1, lw=1, precision=3, label_rotation=0, xycross=True)
            plot_window.rulers[plot_window.fig] += [ruler]
    elif plane == 'xz':
        meshes = []
        for i in range(len(plot_window.meshes[plot_window.fig])):
            meshes.append(plot_window.meshes[plot_window.fig][i].clone())
        assem = v.merge(meshes)
        proj = assem.project_on_plane('y').y(offset).silhouette('2d').c(color)
        plot_window.proj[plot_window.fig] += [proj]
        if rulers == True:
            ruler = v.addons.RulerAxes(proj, xtitle='', ytitle='', ztitle='', xlabel='', ylabel='', zlabel='', xpadding=1, ypadding=1, zpadding=1, font='Normografo', s=None, italic=0, units='m', c=color, alpha=1, lw=1, precision=3, label_rotation=0, xycross=True)
            plot_window.rulers[plot_window.fig] += [ruler]
    elif plane == 'yz':
        assem = v.Assembly(plot_window.meshes[plot_window.fig])
        proj = assem.project_on_plane('x').x(offset).silhouette('2d').c(color)
        plot_window.proj[plot_window.fig] += [proj]
        if rulers == True:
            ruler = v.addons.RulerAxes(proj, xtitle='', ytitle='', ztitle='', xlabel='', ylabel='', zlabel='', xpadding=0, ypadding=0.1, zpadding=0.1, font='Normografo', s=None, italic=0, units='m', c=color, alpha=1, lw=1, precision=3, label_rotation=0, xycross=True)
            plot_window.rulers[plot_window.fig] += [ruler]
    else:
        raise ValueError("Please choose a plane to project to. Set plane to 'xy', 'xz' or 'yz'")



def add_rulers(xtitle='', ytitle='', ztitle='', xlabel='', ylabel='', zlabel='', alpha=1):
    """
    Routine for automatically adding rulers (measurments) for a model.

    :param string xtitle: title for ruler along x-axis
    :param string ytitle: title for ruler along y-axis
    :param string ztitle: title for ruler along z-axis
    :param string xlabel: label for ruler along x-axis
    :param string ylabel: label for ruler along y-axis
    :param string zlabel: label for ruler along z-axis
    :param float alpha: transparency of rulers
    """
    app = init_app()
    plot_window = VedoPlotWindow.instance().plot_window

    assem = v.merge(plot_window.meshes[plot_window.fig])

    ruler = v.addons.RulerAxes(assem, xtitle=xtitle, ytitle=ytitle, ztitle=ztitle, xlabel=xlabel, ylabel=ylabel, zlabel=zlabel, xpadding=0.1, ypadding=0.1, zpadding=0.1, font='Normografo', s=None, italic=0, units='m', c=(0,0,0), alpha=alpha, lw=1, precision=3, label_rotation=0, xycross=False)

    plot_window.rulers[plot_window.fig] += [ruler]



def eldia(ex,ey,ez,es,eci,dir='y',scale=1,thickness=5,alpha=1,label='y',invert=True):
    """
    Routine for beam section force diagrams.

    :param array ex: node x-coordinates
    :param array ey: node y-coordinates
    :param array ez: node z-coordinates
    :param array es: section force
    :param array eci: points along beam
    :param string dir: direction of y-axis for plot ['x'/'y'/'z']
    :param float scale: Scale y-axis of plot
    :param int thickness: Thickness of plot line (point diameter is x1.5)
    :param float alpha: transparency
    :param string label: label of plot y-axis
    :param boolean invert: invert y-axis of plot
    """
    app = init_app()
    plot_window = VedoPlotWindow.instance().plot_window

    nel = np.size(ex,0)
    nseg = np.size(eci,1)
    upd_scale = scale*(1/np.max(np.absolute(es)))

    for i in range(nel):
        x = np.linspace(ex[i,0], ex[i,1], nseg)
        if dir=='x':
            if invert == True:
                x = x - es[i]*upd_scale
            else:
                x = x + es[i]*upd_scale
        y = np.linspace(ey[i,0], ey[i,1], nseg)
        if dir=='y':
            if invert == True:
                y = y - es[i]*upd_scale
            else:
                y = y + es[i]*upd_scale
        z = np.linspace(ez[i,0], ez[i,1], nseg)
        if dir=='z':
            if invert == True:
                z = z - es[i]*upd_scale
            else:
                z = z + es[i]*upd_scale

        pts = []
        pts.append(v.Point(pos=[ex[i,0],ey[i,0],ez[i,0]], r=thickness*1.5, c='black', alpha=alpha))
        
        for j in range(nseg):
            pts.append(v.Point(pos=[x[j],y[j],z[j]], r=thickness*1.5, c='black', alpha=alpha))
        pts.append(v.Point(pos=[ex[i,1],ey[i,1],ez[i,1]], r=thickness*1.5, c='black', alpha=alpha))
        
        lines = []
        for j in range(len(pts)-1):
            lines.append(v.Lines(pts[j].vertices, pts[j+1].vertices, c='k4', alpha=alpha, res=2).lw(0.5*thickness))

        plot_window.dia_lines[plot_window.fig].append(lines)

        graph = v.merge(pts)
        for j in range(len(pts)):
            plot_window.dia_points[plot_window.fig].append(pts[j])
        
        if invert == True:
            ticks = -np.linspace(np.max(es[i])*upd_scale, np.min(es[i])*upd_scale, 10)
        else:
            ticks = np.linspace(np.min(es[i])*upd_scale, np.max(es[i])*upd_scale, 10)
        
        labels = np.round(np.linspace(np.min(es[i]), np.max(es[i]), 10),3)

        if dir=='x':
            if invert == True:
                axes = v.Axes(graph, x_inverted=True, c='black', xtitle_offset=[(ticks[1]-ticks[0]),0,0], xtitle=label, xtitle_rotation=270, xrange=[-np.min(es[i])*upd_scale+(ticks[1]-ticks[0]), -np.max(es[i])*upd_scale-(ticks[1]-ticks[0])], x_values_and_labels=[(ticks[0], labels[0]), (ticks[1], labels[1]), (ticks[2], labels[2]), (ticks[3], labels[3]), (ticks[4], labels[4]), (ticks[5], labels[5]), (ticks[6], labels[6]), (ticks[7], labels[7]), (ticks[8], labels[8]), (ticks[9], labels[9])])
            else:
                axes = v.Axes(graph, c='black', xtitle_offset=[(ticks[1]-ticks[0]),0,0], xtitle=label, xtitle_rotation=270, xrange=[np.min(es[i])*upd_scale, np.max(es[i])*upd_scale+(ticks[1]-ticks[0])], x_values_and_labels=[(ticks[0], labels[0]), (ticks[1], labels[1]), (ticks[2], labels[2]), (ticks[3], labels[3]), (ticks[4], labels[4]), (ticks[5], labels[5]), (ticks[6], labels[6]), (ticks[7], labels[7]), (ticks[8], labels[8]), (ticks[9], labels[9])])
        elif dir=='y':
            if invert == True:
                axes = v.Axes(graph, y_inverted=True, c='black', ytitle_offset=[0,(ticks[1]-ticks[0]),0], ytitle=label, ytitle_rotation=270, yrange=[-np.max(es[i])*upd_scale-(ticks[1]-ticks[0]), -np.min(es[i])*upd_scale+(ticks[1]-ticks[0])], y_values_and_labels=[(ticks[0], labels[0]), (ticks[1], labels[1]), (ticks[2], labels[2]), (ticks[3], labels[3]), (ticks[4], labels[4]), (ticks[5], labels[5]), (ticks[6], labels[6]), (ticks[7], labels[7]), (ticks[8], labels[8]), (ticks[9], labels[9])])
            else:
                axes = v.Axes(graph, c='black', ytitle_offset=[0,(ticks[1]-ticks[0]),0], ytitle=label, ytitle_rotation=270, yrange=[np.min(es[i])*upd_scale, np.max(es[i])*upd_scale+(ticks[1]-ticks[0])], y_values_and_labels=[(ticks[0], labels[0]), (ticks[1], labels[1]), (ticks[2], labels[2]), (ticks[3], labels[3]), (ticks[4], labels[4]), (ticks[5], labels[5]), (ticks[6], labels[6]), (ticks[7], labels[7]), (ticks[8], labels[8]), (ticks[9], labels[9])])
        elif dir=='z':
            if invert == True:
                axes = v.Axes(graph, z_inverted=True, c='black', ztitle_offset=[0,0,(ticks[1]-ticks[0])], ztitle=label, ztitle_rotation=270, zrange=[-np.min(es[i])*upd_scale+(ticks[1]-ticks[0]), -np.max(es[i])*upd_scale-(ticks[1]-ticks[0])], z_values_and_labels=[(ticks[0], labels[0]), (ticks[1], labels[1]), (ticks[2], labels[2]), (ticks[3], labels[3]), (ticks[4], labels[4]), (ticks[5], labels[5]), (ticks[6], labels[6]), (ticks[7], labels[7]), (ticks[8], labels[8]), (ticks[9], labels[9])])
            else:
                axes = v.Axes(graph, c='black', ztitle_offset=[0,0,(ticks[1]-ticks[0])], ztitle=label, ztitle_rotation=270, zrange=[np.min(es[i])*upd_scale, np.max(es[i])*upd_scale+(ticks[1]-ticks[0])], z_values_and_labels=[(ticks[0], labels[0]), (ticks[1], labels[1]), (ticks[2], labels[2]), (ticks[3], labels[3]), (ticks[4], labels[4]), (ticks[5], labels[5]), (ticks[6], labels[6]), (ticks[7], labels[7]), (ticks[8], labels[8]), (ticks[9], labels[9])])

        plot_window.dia_axes[plot_window.fig].append(axes)



def elprinc(ex,ey,ez,val,vec,ed=None,scale=.1, colormap = 'jet', unit='Pa'):
    """
    Routine for principal stresses.

    :param array ex: node x-coordinates
    :param array ey: node y-coordinates
    :param array ez: node z-coordinates
    :param array val: eigenvalues
    :param array vec: eigenvectors
    :param array ed: element displacements
    :param float scale: vector scale
    :param string colormap: Colormap for vector scalar
    :param string unit: vector unit
    """
    app = init_app()
    plot_window = VedoPlotWindow.instance().plot_window

    nel = np.size(ex,0)
    n = int((np.size(val,0)*np.size(val,1))/np.size(ex,0))

    upd_scale = scale/np.max(np.abs(val))

    if ed is None:
        ed = np.zeros((nel,3))

    pts = []
    points = []
    vectors = []
    text = []
    vmin = np.min(val)
    vmax = np.max(val)
    values = []
    for i in range(nel):
        x = np.average(ex[i])+ed[i,0]
        y = np.average(ey[i])+ed[i,1]
        z = np.average(ez[i])+ed[i,2]
        for j in range(n):
            points.append([x,y,z])
            text.append(f'Principal stress {j+1} at El. {i+1}: {np.round(val[i,j],3)} {unit}')
            values.append([val[i,j],val[i,j],val[i,j],val[i,j],val[i,j],val[i,j]])
            vector = vec[i, :, j]*val[i,j]*upd_scale
            vectors.append(vector)

    plot = vdu.vectors(points, vectors, c='k', alpha=1, shaftWidth=0.05, text=text, vmax=vmax, vmin=vmin, cmap=colormap, values=values)

    plot_window.vectors[plot_window.fig].extend(plot)



def elflux(ex,ey,ez,vec,ed=None,scale=.1, colormap = 'jet', unit='W/m^2'):
    """
    Routine for flux (or other) vectors.

    :param array ex: node x-coordinates
    :param array ey: node y-coordinates
    :param array ez: node z-coordinates
    :param array vec: vectors
    :param array ed: element displacements
    :param float scale: vector scale
    :param string colormap: Colormap for vector scalar
    :param string unit: vector unit
    """
    app = init_app()
    plot_window = VedoPlotWindow.instance().plot_window

    nel = np.size(ex,0)
    lengths = np.linalg.norm(vec, axis=1)
    upd_scale = scale/np.max(lengths)

    if ed is None:
        ed = np.zeros((nel,3))

    points = []
    vectors = []
    text = []
    vmin = np.min(lengths)
    vmax = np.max(lengths)
    values = []
    for i in range(nel):
        flux_tot = lengths[i]
        points.append([np.average(ex[i])+ed[i,0], np.average(ey[i])+ed[i,1], np.average(ez[i])+ed[i,2]])
        text.append(f'Flux at El. {i+1}: {np.round(flux_tot,3)} {unit}')
        values.append([flux_tot,flux_tot,flux_tot,flux_tot,flux_tot,flux_tot])
        vectors.append(vec[i]*upd_scale)

    plot = vdu.vectors(points, vectors, c='k', alpha=1, shaftWidth=0.05, text=text, vmax=vmax, vmin=vmin, cmap=colormap, values=values)

    plot_window.vectors[plot_window.fig].extend(plot)





### ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ ###
# Functions for importing/exporting


def import_mat(file,list=None):
    """
    Routine for importing from MATLAB.

    :param str file: File name for import (with or without .mat-file type)
    :param list list: List of variables to import, and the order of them

    :yield x: matlab variables
    """
    data = {} # dict to be returned by loadmat
    loadmat(file, data, variable_names=list)

    if list == None: # remove unnecessary entries
        keys = ['__header__', '__version__', '__globals__']
        for key in keys:
            data.pop(key)
        return data # returns the data, random ordering
    else: # supplying a 'list' is recommended
        ret = dict.fromkeys(list,None) # returns the data, ordering by user
        for key,val in ret.items():
            x = data[key] 
            if key == 'edof' or key == 'Edof' or key == 'EDOF':
                x = np.delete(x,0,1) # auto convert Edof from Matlab to Python
            yield x # returns the data one-by-one, ordering by user



def export_vtk(file, meshes):
    """
    Routine for exporting to VTK (ParaView). The folder is created if it does not exist.

    :param str file: File name for export (without .vtk-file type)
    :param list meshes: List of mesh actors or single mesh actor
    """
    if isinstance(meshes, list):
        mesh = v.merge(meshes)
    else:
        mesh = meshes
    
    folder = os.path.dirname(file)
    if folder:
        os.makedirs(folder, exist_ok=True)

    v.write(mesh, file+".vtk")





### ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ ###
# Functions for handling rendering


def figure(fig=None,bg='white',flat=False,hover=False):
    """
    Routine for choosing what figure to add objects to, and creating necessary lists etc.

    :param int fig: Figure number. A new figure if not given
    :param str bg: Background color of figure. If set to 'black', some objects in figure will automatically be white
    :param bool flat: 2D mode
    :param bool hover: Hover mode (highlights actors and outputs node/element info by hovering instead of clicking)
    """
    app = init_app()
    plot_window = VedoPlotWindow.instance().plot_window

    if fig is None:
        # The first figure exists from the start, and is used if it is empty
        used = any(plot_window.meshes + plot_window.geometries + plot_window.keyframes)
        fig = len(plot_window.meshes) + 1 if used or plot_window.fig > 0 else 1

    if fig < 1:
        raise ValueError("figure: Please give a positive integer (> 0)")
    else:
        plot_window.select_figure(fig - 1)

    plot_window.bg[fig-1] = bg

    if flat == True:
        plot_window.mode_2D[fig-1] = True

    if hover == True:
        plot_window.mode_hover[fig-1] = True



def show_and_wait():
    """
    Routine for starting visualization & showing figure(s).
    """
    app = init_app()
    plot_window = VedoPlotWindow.instance().plot_window
    plot_window.render()




### ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ ###
# Functions for solids, with the same names and arguments as in calfem.vis_mpl

# Number of nodes and VTK cell type for each element type. The numbers are the same as in Gmsh
_SOLIDS = {4: (4, vtk.VTK_TETRA), 5: (8, vtk.VTK_HEXAHEDRON)}


def _solid_grid(coords, edof, dofs_per_node, el_type):
    """The elements of a solid as one vedo object, with the nodes in the same order as in coords."""
    if el_type not in _SOLIDS:
        raise ValueError(
            "el_type must be 4 (4 node tetrahedra) or 5 (8 node hexahedra), but is %s. "
            "Use calfem.vis_mpl or calfem.vis_plotly for elements in 2D." % (el_type,))
    n_nodes, cell_type = _SOLIDS[el_type]

    coords = np.asarray(coords, dtype=float)
    if coords.ndim != 2 or coords.shape[1] != 3:
        raise ValueError("coords must have one row [x, y, z] for each node, but has the shape %s"
                         % (coords.shape,))

    edof = np.atleast_2d(np.asarray(edof, dtype=int))
    if edof.shape[1] != n_nodes*dofs_per_node:
        raise ValueError("edof must have %d columns for el_type %d with %d dofs in each node, "
                         "but has %d" % (n_nodes*dofs_per_node, el_type, dofs_per_node,
                                         edof.shape[1]))

    # The nodes of each element, starting with 0
    nodes = (edof[:, ::dofs_per_node] - 1)//dofs_per_node
    if nodes.min() < 0 or nodes.max() >= len(coords):
        raise ValueError("edof has dofs from %d to %d, but the %d nodes in coords have dofs from "
                         "1 to %d" % (edof.min(), edof.max(), len(coords),
                                      len(coords)*dofs_per_node))

    return v.UnstructuredGrid([coords, nodes, np.full(len(nodes), cell_type)])


def _add_to_figure(*objects):
    """Add objects to the current figure. A click does not select them."""
    window = VedoPlotWindow.instance().plot_window
    window.solids[window.fig] = True
    for obj in objects:
        obj.SetPickable(False) if isinstance(obj, vtk.vtkProp) else obj.pickable(False)
        window.meshes[window.fig].append(obj)


def _add_title(title):
    window = VedoPlotWindow.instance().plot_window
    if title is not None:
        window.msg[window.fig].append(v.Text2D(title, pos="top-middle", c="black"))


def _color_by_values(mesh, on, values, clim, cmap, colorbar_title):
    """Color a mesh with the data "values", and move the color bar of the figure to it."""
    vmin, vmax = (np.min(values), np.max(values)) if clim is None else clim
    mesh.cmap(cmap, "values", on=on, vmin=vmin, vmax=vmax)

    # Little shading, so that the colors are the same as in the color bar
    mesh.lighting(ambient=0.8, diffuse=0.2, specular=0)

    window = VedoPlotWindow.instance().plot_window
    if window.color_bars[window.fig] is not None:
        window.color_bars[window.fig].scalarbar = None
    mesh.add_scalarbar(title=colorbar_title or "")
    window.color_bars[window.fig] = mesh


def _labels(points, texts, color, font_size, background):
    """Texts that always face the viewer and are not hidden by the solid."""
    strings = vtk.vtkStringArray()
    strings.SetName("labels")
    for text in texts:
        strings.InsertNextValue(str(text))

    data = v.Points(points).dataset
    data.GetPointData().AddArray(strings)

    mapper = vtk.vtkLabeledDataMapper()
    mapper.SetInputData(data)
    mapper.SetLabelModeToLabelFieldData()
    mapper.SetFieldDataName("labels")

    prop = mapper.GetLabelTextProperty()
    prop.SetColor(v.get_color(color))
    prop.SetBackgroundColor(v.get_color(background))
    prop.SetBackgroundOpacity(1.0)
    prop.SetFontSize(round(1.5*font_size))      # Pixels
    prop.ItalicOff()
    prop.ShadowOff()
    prop.SetJustificationToCentered()
    prop.SetVerticalJustificationToCentered()

    actor = vtk.vtkActor2D()
    actor.SetMapper(mapper)
    return actor


def _outline(mesh):
    """The edges of a solid, where the direction of the surface changes by more than 30 degrees."""
    return mesh.boundaries(feature_angle=30).c("grey").linewidth(1)


def _surface(grid, vtk_filter=None):
    """The outside of a solid, or the surface of the result from a VTK filter."""
    data = grid.dataset
    if vtk_filter is not None:
        vtk_filter.SetInputData(data)
        vtk_filter.Update()
        data = vtk_filter.GetOutput()

    surface = vtk.vtkDataSetSurfaceFilter()
    surface.SetInputData(data)
    surface.Update()
    return v.Mesh(surface.GetOutput())


def _values_vector(values, count, name, rows):
    values = np.asarray(values, dtype=float).ravel()
    if len(values) != count:
        raise ValueError("%s must have one value for each %s, but has %d values for %d %ss"
                         % (name, rows, len(values), count, rows))
    return values


def draw_mesh(
    coords=None,
    edof=None,
    dofs_per_node=None,
    el_type=None,
    title=None,
    color=None,
    face_color=(0.8, 0.8, 0.8),
    node_color=(0, 0, 0),
    filled=True,
    show_nodes=False,
    **kwargs
):
    """
    Draw the outside of a mesh of solid elements.

    The function can also be called as in CALFEM 3.6, with `draw_mesh(edof, coord, dof,
    element_type, ...)`, to draw springs, bars, beams, plates and 8 node solids. The element
    types are then 1 spring, 2 bar, 3 flow, 4 solid, 5 beam and 6 plate, each element can be
    selected with the mouse, and there are these arguments: scale, alpha, render_nodes, color,
    offset, bcPrescr, bc, bc_color, fPrescr, f, f_color, eq_els, eq, spring and nseg.

    Parameters
    ----------
    coords : array_like
        Coordinates of the nodes, one row [x, y, z] for each node.
    edof : array_like
        Dofs of the elements, one row for each element.
    dofs_per_node : int
        Number of dofs in each node.
    el_type : int
        Element type, the same numbers as in Gmsh: 4 for tetrahedra with 4 nodes, or 5 for
        hexahedra with 8 nodes.
    title : str, optional
        Title of the figure.
    color : tuple or str, optional
        Color of the lines. Black if not given.
    face_color : tuple or str, optional
        Color of the elements, if filled is True.
    node_color : tuple or str, optional
        Color of the nodes, if show_nodes is True.
    filled : bool, optional
        False to only draw the lines on the outside, so that the other side is seen.
    show_nodes : bool, optional
        True to draw a dot at each node.

    Returns
    -------
    vedo.Mesh
        The outside of the mesh, e.g. for export_vtk. A list with one object for each element
        for a call as in CALFEM 3.6.

    Raises
    ------
    ValueError
        If el_type is not 4 or 5, or edof does not agree with coords and el_type.

    See Also
    --------
    draw_section : Draw the inside of a solid.
    draw_boundary_markers : Draw the marker of each boundary.
    draw_element_markers : Draw the marker of each region.

    Examples
    --------
    >>> import calfem.structured as cfst
    >>> import calfem.vis_vedo as cfv
    >>> coords, edof, dofs, bdofs, element_markers = cfst.box_mesh([0, 1, 2], [0, 1], [0, 1])
    >>> mesh = cfv.draw_mesh(coords, edof, dofs_per_node=1, el_type=5)
    >>> mesh.ncells
    10
    """
    # The third argument is the array dof in CALFEM 3.6
    if np.ndim(dofs_per_node) > 0 or "dof" in kwargs:
        names = [n for n in ("edof", "coord", "dof", "element_type") if n not in kwargs]
        given = [x for x in (coords, edof, dofs_per_node, el_type) if x is not None]
        if len(names) != len(given):
            raise TypeError("draw_mesh needs edof, coord, dof and element_type, or "
                            "coords, edof, dofs_per_node and el_type")
        kwargs.update(zip(names, given))
        if title is not None:
            kwargs["scale"] = title         # The fifth argument in CALFEM 3.6
        if color is not None:
            kwargs["color"] = color
        return _draw_mesh_dof(**kwargs)

    if kwargs:
        raise TypeError("draw_mesh has no argument %s" % ", ".join(sorted(kwargs)))
    if coords is None or edof is None or dofs_per_node is None or el_type is None:
        raise TypeError("draw_mesh needs coords, edof, dofs_per_node and el_type")

    mesh = _surface(_solid_grid(coords, edof, dofs_per_node, el_type))
    color = (0, 0, 0) if color is None else color
    if filled:
        mesh.c(face_color).linewidth(1).linecolor(color)
        mesh.lighting(ambient=0.5, diffuse=0.5, specular=0)
    else:
        mesh.c(color).wireframe().lighting("off")
    _add_to_figure(mesh)

    if show_nodes:
        _add_to_figure(v.Points(np.asarray(coords, dtype=float), r=6, c=node_color))

    _add_title(title)
    return mesh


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
    color=(0, 0, 0),
    face_color=(0.8, 0.8, 0.8),
):
    """
    Draw the displaced mesh of a solid.

    Parameters
    ----------
    a : array_like
        Global displacement vector, or one row with the x, y, z displacements for each node.
    coords, edof, dofs_per_node, el_type
        The mesh, see draw_mesh.
    draw_undisplaced_mesh : bool, optional
        True to also draw the edges of the solid before the displacements.
    magnfac : float, optional
        The displacements are multiplied by this value. If negative, which is the default, the
        largest displacement is drawn as magscale times the size of the model.
    magscale : float, optional
        Largest displacement in the figure relative to the size of the model.
    title : str, optional
        Title of the figure.
    color, face_color : tuple or str, optional
        Color of the lines and the elements.

    Returns
    -------
    vedo.Mesh
        The outside of the displaced mesh.

    See Also
    --------
    draw_element_values : Can draw values on the displaced mesh.
    draw_nodal_values : Can draw values on the displaced mesh.

    Examples
    --------
    >>> import numpy as np
    >>> import calfem.structured as cfst
    >>> import calfem.vis_vedo as cfv
    >>> coords, edof, dofs, bdofs, element_markers = cfst.box_mesh([0, 1], [0, 1], [0, 1],
    ...                                                            dofs_per_node=3)
    >>> a = np.zeros(24)
    >>> a[2::3] = 0.5*coords[:, 0]
    >>> mesh = cfv.draw_displacements(a, coords, edof, 3, 5, magnfac=1)
    >>> print(mesh.vertices[:, 2].max())
    1.5
    """
    grid = _solid_grid(coords, edof, dofs_per_node, el_type)
    coords = np.asarray(coords, dtype=float)
    u = _nodal_displacements(a, coords, dofs_per_node)

    if magnfac is None or magnfac < 0:
        max_size = np.max(np.ptp(coords, axis=0))
        max_disp = np.max(np.linalg.norm(u, axis=1))
        magnfac = magscale*max_size/max_disp if max_disp > 0 else 1.0

    if draw_undisplaced_mesh:
        _add_to_figure(_outline(_surface(grid)))

    return draw_mesh(coords + magnfac*u, edof, dofs_per_node, el_type, title=title, color=color,
                     face_color=face_color)


def _draw_values(on, values, coords, edof, dofs_per_node, el_type, displacements, draw_elements,
                 draw_undisplaced_mesh, magnfac, title, color, clim, cmap, colorbar_title):
    """The outside of a solid with colors, for element values and nodal values."""
    grid = _solid_grid(coords, edof, dofs_per_node, el_type)

    if draw_undisplaced_mesh:
        _add_to_figure(_outline(_surface(grid)))
    if displacements is not None:
        coords = np.asarray(coords, dtype=float)
        u = _nodal_displacements(displacements, coords, dofs_per_node)
        grid = _solid_grid(coords + magnfac*u, edof, dofs_per_node, el_type)

    data = grid.celldata if on == "cells" else grid.pointdata
    data["values"] = values

    mesh = _surface(grid)
    _color_by_values(mesh, on, values, clim, cmap, colorbar_title)
    if draw_elements:
        mesh.linewidth(1).linecolor(color)

    _add_to_figure(mesh)
    _add_title(title)
    return mesh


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
    clim=None,
    cmap="viridis",
    colorbar_title=None,
):
    """
    Draw one value for each element on the outside of a solid.

    Parameters
    ----------
    values : array_like
        One value for each element.
    coords, edof, dofs_per_node, el_type
        The mesh, see draw_mesh.
    displacements : array_like, optional
        Global displacement vector, or one row with the x, y, z displacements for each node, to
        draw the values on the displaced mesh.
    draw_elements : bool, optional
        False to not draw the lines between the elements.
    draw_undisplaced_mesh : bool, optional
        True to also draw the edges of the solid before the displacements.
    magnfac : float, optional
        The displacements are multiplied by this value.
    title : str, optional
        Title of the figure.
    color : tuple or str, optional
        Color of the lines.
    clim : tuple, optional
        The values (min, max) for the first and last color. The smallest and largest value if
        not given.
    cmap : str, optional
        Name of the color map.
    colorbar_title : str, optional
        Title of the color bar. A figure has one color bar, for the values drawn last.

    Returns
    -------
    vedo.Mesh
        The outside of the mesh.

    Raises
    ------
    ValueError
        If there is not one value for each element, or the mesh is wrong, see draw_mesh.

    See Also
    --------
    draw_nodal_values : Draw one value for each node.
    draw_section : Draw the inside of a solid.

    Examples
    --------
    >>> import calfem.structured as cfst
    >>> import calfem.vis_vedo as cfv
    >>> coords, edof, dofs, bdofs, element_markers = cfst.box_mesh([0, 1, 2], [0, 1], [0, 1])
    >>> mesh = cfv.draw_element_values([10, 20], coords, edof, 1, 5, colorbar_title="Stress")
    """
    values = _values_vector(values, len(np.atleast_2d(edof)), "values", "element")
    return _draw_values("cells", values, coords, edof, dofs_per_node, el_type, displacements,
                        draw_elements, draw_undisplaced_mesh, magnfac, title, color, clim, cmap,
                        colorbar_title)


def draw_nodal_values(
    node_vals,
    coords,
    edof,
    dofs_per_node,
    el_type,
    clim=None,
    draw_elements=True,
    title=None,
    displacements=None,
    draw_undisplaced_mesh=False,
    magnfac=1.0,
    color=(0, 0, 0),
    cmap="viridis",
    colorbar_title=None,
):
    """
    Draw one value for each node on the outside of a solid, with smooth colors.

    Parameters
    ----------
    node_vals : array_like
        One value for each node.
    coords, edof, dofs_per_node, el_type
        The mesh, see draw_mesh.
    clim, draw_elements, title, displacements, draw_undisplaced_mesh, magnfac, color, cmap, \
colorbar_title
        See draw_element_values.

    Returns
    -------
    vedo.Mesh
        The outside of the mesh.

    Raises
    ------
    ValueError
        If there is not one value for each node, or the mesh is wrong, see draw_mesh.

    See Also
    --------
    draw_element_values : Draw one value for each element.
    draw_section : Draw the inside of a solid.
    draw_isosurfaces : Draw the surfaces where the value is the same.

    Examples
    --------
    >>> import calfem.structured as cfst
    >>> import calfem.vis_vedo as cfv
    >>> coords, edof, dofs, bdofs, element_markers = cfst.box_mesh([0, 1, 2], [0, 1], [0, 1])
    >>> mesh = cfv.draw_nodal_values(coords[:, 0], coords, edof, 1, 5, colorbar_title="x")
    """
    values = _values_vector(node_vals, len(coords), "node_vals", "node")
    return _draw_values("points", values, coords, edof, dofs_per_node, el_type, displacements,
                        draw_elements, draw_undisplaced_mesh, magnfac, title, color, clim, cmap,
                        colorbar_title)


def draw_section(
    values,
    coords,
    edof,
    dofs_per_node,
    el_type,
    point,
    normal,
    clim=None,
    draw_outline=True,
    title=None,
    cmap="viridis",
    colorbar_title=None,
):
    """
    Cut a solid with a plane and draw the values in the section.

    The part of the solid on the side that the normal points to is removed. The values are
    also drawn on the outside of the part that is left.

    Parameters
    ----------
    values : array_like
        One value for each node, or one for each element. They are used as values for the nodes
        if there are as many nodes as elements.
    coords, edof, dofs_per_node, el_type
        The mesh, see draw_mesh.
    point : array_like
        A point [x, y, z] in the plane.
    normal : array_like
        Direction [x, y, z] perpendicular to the plane, with any length.
    clim : tuple, optional
        The values (min, max) for the first and last color. If not given, the smallest and
        largest value in the whole solid, so that sections can be compared.
    draw_outline : bool, optional
        False to not draw the edges of the whole solid.
    title : str, optional
        Title of the figure.
    cmap : str, optional
        Name of the color map.
    colorbar_title : str, optional
        Title of the color bar. A figure has one color bar, for the values drawn last.

    Returns
    -------
    vedo.Mesh
        The section and the outside of the part that is left.

    Raises
    ------
    ValueError
        If the plane does not cut the solid, the normal is zero, the number of values is wrong,
        or the mesh is wrong, see draw_mesh.

    See Also
    --------
    draw_isosurfaces : Draw the surfaces where the value is the same.

    Examples
    --------
    >>> import calfem.structured as cfst
    >>> import calfem.vis_vedo as cfv
    >>> coords, edof, dofs, bdofs, element_markers = cfst.box_mesh([0, 1, 2], [0, 1], [0, 1])
    >>> section = cfv.draw_section(coords[:, 0], coords, edof, 1, 5, point=[0.5, 0, 0],
    ...                            normal=[1, 0, 0])
    >>> print(section.vertices[:, 0].max())
    0.5
    """
    grid = _solid_grid(coords, edof, dofs_per_node, el_type)
    coords = np.asarray(coords, dtype=float)

    values = np.asarray(values, dtype=float).ravel()
    n_elements = len(np.atleast_2d(edof))
    if len(values) == len(coords):
        on = "points"
        grid.pointdata["values"] = values
    elif len(values) == n_elements:
        on = "cells"
        grid.celldata["values"] = values
    else:
        raise ValueError("values must have one value for each node or element, but has %d values "
                         "for %d nodes and %d elements" % (len(values), len(coords), n_elements))

    point = np.asarray(point, dtype=float)
    normal = np.asarray(normal, dtype=float)
    if point.shape != (3,) or normal.shape != (3,):
        raise ValueError("point and normal must be [x, y, z]")
    if not normal.any():
        raise ValueError("normal must not be zero")

    distance = (coords - point) @ normal
    if distance.min() >= 0 or distance.max() <= 0:
        raise ValueError("The plane through point %s with normal %s does not cut the solid"
                         % (point.tolist(), normal.tolist()))

    plane = vtk.vtkPlane()
    plane.SetOrigin(*point)
    plane.SetNormal(*normal)
    clip = vtk.vtkClipDataSet()
    clip.SetClipFunction(plane)
    clip.InsideOutOn()              # Keep the side that the normal points away from
    section = _surface(grid, clip)

    _color_by_values(section, on, values, clim, cmap, colorbar_title)
    _add_to_figure(section)
    if draw_outline:
        _add_to_figure(_outline(_surface(grid)))
    _add_title(title)
    return section


def draw_isosurfaces(
    values,
    coords,
    edof,
    dofs_per_node,
    el_type,
    levels=5,
    clim=None,
    draw_outline=True,
    title=None,
    cmap="viridis",
    colorbar_title=None,
):
    """
    Draw the surfaces inside a solid where the value is the same.

    Parameters
    ----------
    values : array_like
        One value for each node.
    coords, edof, dofs_per_node, el_type
        The mesh, see draw_mesh.
    levels : int or array_like, optional
        The values to draw surfaces for, or the number of surfaces, with equal steps between
        the smallest and largest value.
    clim, draw_outline, title, cmap, colorbar_title
        See draw_section.

    Returns
    -------
    vedo.Mesh
        The surfaces.

    Raises
    ------
    ValueError
        If no level is between the smallest and largest value, there is not one value for each
        node, or the mesh is wrong, see draw_mesh.

    See Also
    --------
    draw_section : Cut a solid with a plane.

    Examples
    --------
    >>> import calfem.structured as cfst
    >>> import calfem.vis_vedo as cfv
    >>> coords, edof, dofs, bdofs, element_markers = cfst.box_mesh([0, 1, 2], [0, 1], [0, 1])
    >>> surfaces = cfv.draw_isosurfaces(coords[:, 0], coords, edof, 1, 5, levels=[0.5, 1.5])
    """
    grid = _solid_grid(coords, edof, dofs_per_node, el_type)
    values = _values_vector(values, len(coords), "values", "node")
    grid.pointdata["values"] = values

    if np.ndim(levels) == 0:
        if levels < 1 or levels != int(levels):
            raise ValueError("levels must be a list of values, or a positive number of surfaces")
        levels = np.linspace(values.min(), values.max(), int(levels) + 2)[1:-1]
    levels = np.asarray(levels, dtype=float).ravel()

    if not np.any((levels > values.min()) & (levels < values.max())):
        raise ValueError("No level is between the smallest value %g and the largest value %g"
                         % (values.min(), values.max()))

    contour = vtk.vtkContourFilter()
    grid.dataset.GetPointData().SetActiveScalars("values")
    for i, level in enumerate(levels):
        contour.SetValue(i, level)
    surfaces = _surface(grid, contour)

    _color_by_values(surfaces, "points", values, clim, cmap, colorbar_title)
    _add_to_figure(surfaces)
    if draw_outline:
        _add_to_figure(_outline(_surface(grid)))
    _add_title(title)
    return surfaces


def draw_node_numbers(coords, nodes=None, color="black", font_size=9):
    """
    Draw the node number at each node of a solid.

    The numbers are also seen through the solid. Use nodes to choose some of them.

    Parameters
    ----------
    coords : array_like
        Coordinates of the nodes, one row [x, y, z] for each node.
    nodes : array_like, optional
        The node numbers to draw, starting with 1. All nodes if not given.
    color : tuple or str, optional
        Color of the numbers.
    font_size : float, optional
        Size of the numbers in points.

    Raises
    ------
    ValueError
        If a node does not exist or there are more than 2000 numbers.

    See Also
    --------
    draw_element_numbers : Draw the element numbers.

    Examples
    --------
    >>> import calfem.structured as cfst
    >>> import calfem.vis_vedo as cfv
    >>> coords, edof, dofs, bdofs, element_markers = cfst.box_mesh([0, 1, 2], [0, 1], [0, 1])
    >>> mesh = cfv.draw_mesh(coords, edof, dofs_per_node=1, el_type=5)
    >>> cfv.draw_node_numbers(coords)
    """
    coords = vdu.coordinates_3d(coords)
    nodes = _chosen_numbers(nodes, len(coords), "nodes")
    if len(nodes) > 0:
        _add_to_figure(_labels(coords[nodes - 1], nodes, color, font_size, "white"))


def _solid_elements(ex, ey, ez):
    """Check that ex, ey and ez are for tetrahedra or hexahedra. Returns (nel, nodes, 3)."""
    ex, ey, ez = [np.atleast_2d(np.asarray(e, dtype=float)) for e in (ex, ey, ez)]
    if not ex.shape == ey.shape == ez.shape:
        raise ValueError("ex, ey and ez must have the same shape, but have %s, %s and %s"
                         % (ex.shape, ey.shape, ez.shape))
    if ex.shape[1] not in (4, 8):
        raise ValueError("ex, ey and ez must have 4 columns for tetrahedra or 8 for hexahedra, "
                         "but have %d" % ex.shape[1])
    return np.stack((ex, ey, ez), axis=2)


def draw_element_numbers(ex, ey, ez, elements=None, color="black", font_size=9):
    """
    Draw the element number in the middle of each solid element.

    The numbers are also seen through the solid. Use elements to choose some of them.

    Parameters
    ----------
    ex, ey, ez : array_like
        Coordinates of the element nodes, one row for each element.
    elements : array_like, optional
        The element numbers to draw, starting with 1. All elements if not given.
    color : tuple or str, optional
        Color of the numbers.
    font_size : float, optional
        Size of the numbers in points.

    Raises
    ------
    ValueError
        If ex, ey and ez are not for solid elements, an element does not exist or there are
        more than 2000 numbers.

    See Also
    --------
    draw_node_numbers : Draw the node numbers.
    draw_element_markers : Draw the marker of each region.

    Examples
    --------
    >>> import calfem.core as cfc
    >>> import calfem.structured as cfst
    >>> import calfem.vis_vedo as cfv
    >>> coords, edof, dofs, bdofs, element_markers = cfst.box_mesh([0, 1, 2], [0, 1], [0, 1])
    >>> ex, ey, ez = cfc.coordxtr(edof, coords, dofs)
    >>> mesh = cfv.draw_mesh(coords, edof, dofs_per_node=1, el_type=5)
    >>> cfv.draw_element_numbers(ex, ey, ez)
    """
    middle = _solid_elements(ex, ey, ez).mean(axis=1)
    elements = _chosen_numbers(elements, len(middle), "elements")
    if len(elements) > 0:
        _add_to_figure(_labels(middle[elements - 1], elements, color, font_size, "white"))


def draw_boundary_markers(bdofs, coords, dofs, markers=None, font_size=10):
    """
    Draw the nodes on each boundary of a solid in one color, and a label with the marker.

    A node that belongs to several boundaries gets a dot with several colors. There are eight
    colors, which are used again if there are more markers. The labels are also seen through
    the solid, but not the dots.

    Parameters
    ----------
    bdofs : dict
        Dofs on the boundary for each marker.
    coords : array_like
        Coordinates of the nodes, one row [x, y, z] for each node.
    dofs : array_like
        Dofs of the nodes, one row for each node.
    markers : list, optional
        The markers to draw. All markers if not given, except marker 0, which has the
        surfaces without a marker in a mesh from Gmsh.
    font_size : float, optional
        Size of the labels in points.

    Raises
    ------
    ValueError
        If dofs does not have one row for each node or a marker is not in bdofs.

    See Also
    --------
    draw_element_markers : Draw the marker of each region.

    Examples
    --------
    >>> import calfem.structured as cfst
    >>> import calfem.vis_vedo as cfv
    >>> coords, edof, dofs, bdofs, element_markers = cfst.box_mesh([0, 1, 2], [0, 1], [0, 1])
    >>> mesh = cfv.draw_mesh(coords, edof, dofs_per_node=1, el_type=5)
    >>> cfv.draw_boundary_markers(bdofs, coords, dofs, markers=["left", "right"])
    """
    coords = vdu.coordinates_3d(coords)
    dofs = _node_dofs(dofs, coords)
    markers = _chosen_markers(markers, bdofs)

    # The nodes that have at least one dof on the boundary
    on_boundary = [np.isin(dofs, bdofs[marker]).any(axis=1) for marker in markers]

    # Number of boundaries that are not drawn yet at each node. The first one gets the
    # largest dot, so that all colors are seen
    remaining = np.sum(on_boundary, axis=0)

    for i, (marker, nodes) in enumerate(zip(markers, on_boundary)):
        if not nodes.any():
            continue

        color = _MARKER_COLORS[i % len(_MARKER_COLORS)]
        for count in np.unique(remaining[nodes]):
            points = v.Points(coords[nodes & (remaining == count)], r=9 + 6*(int(count) - 1),
                              c=color)
            # Draw the small dots in front of the large ones, and all in front of the mesh
            points.mapper.SetResolveCoincidentTopologyToPolygonOffset()
            points.mapper.SetRelativeCoincidentTopologyPointOffsetParameter(-200*(i + 1))
            _add_to_figure(points)
        remaining[nodes] -= 1

        # The label is between four nodes near the middle of the boundary
        points = coords[nodes]
        distance = np.linalg.norm(points - points.mean(axis=0), axis=1)
        middle = points[np.argmin(distance)]
        nearest = np.argsort(np.linalg.norm(points - middle, axis=1), kind="stable")[:4]
        _add_to_figure(_labels(points[nearest].mean(axis=0, keepdims=True), [marker], "white",
                               font_size, color))


def draw_element_markers(ex, ey, ez, element_markers, font_size=10, alpha=1):
    """
    Draw the elements of each region of a solid in one color, and a label with the marker.

    The elements are filled, so draw_mesh is not needed in the same figure. There are eight
    colors, which are used again if there are more markers.

    Parameters
    ----------
    ex, ey, ez : array_like
        Coordinates of the element nodes, one row for each element.
    element_markers : array_like
        Marker of each element.
    font_size : float, optional
        Size of the labels in points.
    alpha : float, optional
        1 for solid colors. A smaller value shows regions inside the solid.

    Raises
    ------
    ValueError
        If ex, ey and ez are not for solid elements, or element_markers does not have one
        marker for each element.

    See Also
    --------
    draw_boundary_markers : Draw the marker of each boundary.
    draw_element_numbers : Draw the element numbers.

    Examples
    --------
    >>> import calfem.core as cfc
    >>> import calfem.structured as cfst
    >>> import calfem.vis_vedo as cfv
    >>> coords, edof, dofs, bdofs, element_markers = cfst.box_mesh([0, 1, 2], [0, 1], [0, 1])
    >>> element_markers[1] = 5
    >>> ex, ey, ez = cfc.coordxtr(edof, coords, dofs)
    >>> cfv.draw_element_markers(ex, ey, ez, element_markers)
    """
    elements = _solid_elements(ex, ey, ez)
    element_markers = np.asarray(element_markers)
    nel, n_nodes, _ = elements.shape

    if element_markers.shape != (nel,):
        raise ValueError("element_markers must have one marker for each element, but has the "
                         "shape %s for %d elements" % (element_markers.shape, nel))

    # Give the nodes numbers again, so that elements side by side have the same nodes
    coords, nodes = np.unique(elements.reshape(-1, 3), axis=0, return_inverse=True)
    edof = nodes.reshape(nel, n_nodes) + 1
    el_type = 4 if n_nodes == 4 else 5

    for i, marker in enumerate(np.unique(element_markers)):
        color = _MARKER_COLORS[i % len(_MARKER_COLORS)]
        region = element_markers == marker
        mesh = _surface(_solid_grid(coords, edof[region], 1, el_type))
        mesh.lighting(ambient=0.5, diffuse=0.5, specular=0)
        _add_to_figure(mesh.c(color).alpha(alpha).linewidth(1).linecolor("black"))

        # The label is at the element nearest the middle of the region
        middle = elements[region].mean(axis=1)
        distance = np.linalg.norm(middle - middle.mean(axis=0), axis=1)
        _add_to_figure(_labels(middle[[np.argmin(distance)]], [marker], "white", font_size, color))
