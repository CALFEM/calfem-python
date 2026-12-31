# -*- coding: iso-8859-15 -*-
"""
CALFEM Geometry module

Contains functions and classes for describing geometry.
"""

from re import S
import struct
import numpy as np


class Geometry:
    """
    Instances of GeoData can hold geometric data and be passed to 
    GmshMesher in pycalfem_Mesh to mesh the geometry.
    """

    def __init__(self):
        self.points = {}  # dict of [[x, y, z], elSize, marker]
        # dict of [curvTypestring, [p1, p2, ... pn], marker, elementsOnCurve, distributionString, distributionVal]
        self.curves = {}
        # dict of [SurfaceTypeString, [c1, c2 ... cn], [[c1, c2 ... cm], ... [c1, ... ck]], ID, marker, is_structured]. c means curve-ID.
        self.surfaces = {}
        # dict of [[s1, s2 ..], [[s1,s2...],[s1,s2..],..], ID, marker, is_structured]
        self.volumes = {}
        # This is automatically set to True if a 3D point is added.
        self.is3D = False
        self._pointIDspecified = False
        self._nextPointID = 0
        self._curveIDspecified = False
        self._nextcurveID = 0
        self._surfaceIDspecified = False
        self._nextsurfaceID = 0
        self._volumeIDspecified = False
        self._nextvolumeID = 0

    def __repr__(self):
        """For example: Geometry with 4 points, 4 curves and 1 surface"""
        parts = ["%d %s%s" % (len(items), name, "" if len(items) == 1 else "s")
                 for name, items in [("point", self.points), ("curve", self.curves),
                                     ("surface", self.surfaces), ("volume", self.volumes)]
                 if items]
        if not parts:
            return "Geometry without points"
        if len(parts) == 1:
            return "Geometry with " + parts[0]
        return "Geometry with " + ", ".join(parts[:-1]) + " and " + parts[-1]

    def removePoint(self, ID):
        '''Removes the point with this ID'''
        self.points.pop(ID)

    def removeCurve(self, ID):
        '''Removes the curve with this ID'''
        self.curves.pop(ID)

    def removeSurface(self, ID):
        '''Removes the surface with this ID'''
        self.surfaces.pop(ID)

    def removeVolume(self, ID):
        '''Removes the volume with this ID'''
        self.volumes.pop(ID)

    def getPointCoords(self, IDs=None):
        '''
        Returns an N-by-3 list of point coordinates if the parameter is
        a list of IDs. If the parameter is just a single integer then 
        a single coordinate (simple 3-element list) is returned.
        If the parameter is undefined (or None) all point coords will be returned
        '''
        if IDs == None:
            return [p[0] for p in self.points.values()]
        try:
            pointCoords = [self.points[pID][0] for pID in IDs]
        except TypeError:  # IDs was not iterable. Probably just a single ID.
            pointCoords = self.points[IDs][0]
        return pointCoords

    def pointsOnCurves(self, IDs):
        '''
        Returns a list of all geometric points (not nodes) on the curves
        specified in IDs. IDs may be an integer or a list of integers.
        '''
        return self._subentitiesOnEntities(IDs, self.curves, 1)

    def stuffOnSurfaces(self, IDs):
        '''
        Returns lists of all geometric points and curves on the surfaces
        specified in IDs. IDs may be an integer or a list of integers
        '''
        curveSet = self._subentitiesOnEntities(
            IDs, self.surfaces, 1)  # Curves on the outer edges
        curveSet.update(self._subentityHolesOnEntities(
            IDs, self.surfaces, 2))  # Curves on the holes
        # Points on the curves of these surfaces.
        pointList = self.pointsOnCurves(curveSet)
        return pointList, list(curveSet)

    def stuffOnVolumes(self, IDs):
        '''
        Returns lists of all geometric points, curves, and surfaces on the volumes
        specified in IDs. IDs may be an integer or a list of integers
        '''
        surfaceSet = self._subentitiesOnEntities(IDs, self.surfaces, 0)
        surfaceSet.update(self._subentitiesOnEntities(IDs, self.surfaces, 1))
        pointList, curveList = self.stuffOnSurfaces(surfaceSet)
        return pointList, curveList, list(surfaceSet)

    def _subentitiesOnEntities(self, IDs, entityDict, index):
        '''
        Duplicate code. Gets the IDs of the subentities that
        make up an entity, i.e. the points that define a curve or
        the curves that define a surface. Note that only the outer
        subentities of surfaces and volumes can be extracted with
        this function. For holes use _subentityHolesOnEntities().
        '''
        theSet = set()
        try:
            for ID in IDs:
                theSet.update(entityDict[ID][index])
        except TypeError:  # IDs is not iterable, so it is probably a single ID
            theSet.update(entityDict[IDs][index])
        return theSet

    def _subentityHolesOnEntities(self, IDs, entityDict, index):
        '''Duplicate code. Does the same thing as _subentitiesOnEntities(), but for holes'''
        theSet = set()
        try:
            for ID in IDs:
                for hole in entityDict[ID][index]:
                    theSet.update(hole)
        except TypeError:  # IDs is not iterable, so it is probably a single ID
            for hole in entityDict[IDs][index]:
                theSet.update(hole)
        return theSet

    def add_points(self, points, markers=None, ids=None, elSizes=None):
        """
        Adds several points.

        Parameters
        ----------
        points : array_like
            One row [x, y] or [x, y, z] for each point.
        markers : list, optional
            Marker of each point. Default 0.
        ids : list, optional
            ID of each point. If left unspecified the points are numbered
            in the same way as in point().
        elSizes : list, optional
            Size of the elements at each point. Default 1.

        Raises
        ------
        ValueError
            If a row does not have 2 or 3 coordinates, or if markers, ids or
            elSizes does not have one value for each point.

        Examples
        --------
        >>> import calfem.geometry as cfg
        >>> g = cfg.Geometry()
        >>> g.add_points([[0, 0], [2, 0], [0, 1]])
        >>> g.splines([[0, 1], [1, 2], [2, 0]])
        >>> g.surface([0, 1, 2])
        """
        rows = [np.asarray(row).tolist() for row in points]

        for row in rows:
            if not isinstance(row, list) or len(row) not in (2, 3):
                raise ValueError("points must have rows with [x, y] or [x, y, z], but one row is %s" % row)

        for name, values in [("markers", markers), ("ids", ids), ("elSizes", elSizes)]:
            if values is not None and len(values) != len(rows):
                raise ValueError("%s has %d values, but there are %d points" % (name, len(values), len(rows)))

        for i, row in enumerate(rows):
            self.point(row,
                       ID=None if ids is None else ids[i],
                       marker=0 if markers is None else markers[i],
                       el_size=1 if elSizes is None else elSizes[i])

    def point(self, coord, ID=None, marker=0, el_size=1):
        """
        Adds a point.

        Parameters
        ----------
        coord : list
            [x, y] or [x, y, z]. List, not array.
        ID : int, optional
            Positive integer ID of this point. If left unspecified the
            point will be assigned the smallest unused point-ID.
            It is recommended to specify all point-IDs or none.
        marker : int, optional
            Marker applied to this point. Default 0.
            It is not a good idea to apply non-zero markers to points
            that are control points on B-splines or center points on 
            circles/ellipses, since this can lead to "loose" nodes
            that are not part of any elements.
        el_size : float, optional
            The size of elements at this point. Default 1. Use to make
            a mesh denser or sparser here. Only affects unstructured
            meshes.
        """
        if len(coord) == 3:  # A 3D point is inserted.
            self.is3D = True
        else:  # The point is in 2D (we assume)
            # Pad with a 0. (we store points as 3D points for consistency's sake)
            coord = coord+[0]

        if ID == None:  # ID is not specified. Get an ID for this point:
            ID = self._getNewPointID()
        else:
            self._pointIDspecified = True

        self.points[ID] = [coord, el_size, marker]

    def bounding_box_2d(self):
        """Calculate bounding box geometry"""

        min_x = 1e300
        max_x = -1e300
        min_y = 1e300
        max_y = -1e300

        for point_id in self.points.keys():
            p = self.points[point_id]
            if p[0][0] > max_x:
                max_x = p[0][0]
            if p[0][0] < min_x:
                min_x = p[0][0]
            if p[0][1] > max_y:
                max_y = p[0][1]
            if p[0][1] < min_y:
                min_y = p[0][1]

        return min_x, max_x, min_y, max_y

    def splines(self, points):
        """
        Adds several straight lines.

        Parameters
        ----------
        points : array_like
            One row [p1, p2] or [p1, p2, marker] for each line, where p1 and p2
            are the IDs of its points. Use spline() for a curve with more points.

        Raises
        ------
        ValueError
            If a row does not have 2 or 3 values.

        Examples
        --------
        >>> import calfem.geometry as cfg
        >>> g = cfg.Geometry()
        >>> g.add_points([[0, 0], [2, 0], [0, 1]])
        >>> g.splines([[0, 1, 10], [1, 2], [2, 0]])
        >>> g.curves[0]
        ['Spline', [0, 1], 10, None, None, None]
        """
        rows = [row.tolist() if isinstance(row, np.ndarray) else row for row in points]

        for row in rows:
            if not isinstance(row, (list, tuple)) or len(row) not in (2, 3):
                raise ValueError("points must have rows with [p1, p2] or [p1, p2, marker], but one row is %s"
                                 % (row,))

        for row in rows:
            self.spline(list(row[:2]), marker=row[2] if len(row) == 3 else 0)

    def spline(self, points, ID=None, marker=0, el_on_curve=None, el_distrib_type=None, el_distrib_val=None):
        """
        Adds a Spline curve

        Parameters
        ----------
        points : list
            List of indices of control points that make a Spline
            [p1, p2, ... , pn]
        ID : int, optional
            Positive integer ID of this curve. If left unspecified the
            curve will be assigned the smallest unused curve-ID.
            It is recommended to specify all curve-IDs or none.
        marker : int, optional
            Marker applied to this curve. Default 0.
        el_on_curve : int, optional
            Elements on curve. 
            The number of element edges that will be distributed
            along this curve. Only works for structured meshes.
        el_distrib_type : str, optional
            Either "bump" or "progression". 
            Determines how the density of elements vary along the curve
            for structured meshes. Only works for structured meshes.
            el_on_curve and el_distrib_val must be be defined if this param
            is used.
        el_distrib_val : float, optional
            Determines how severe the element distribution is.
            Only works for structured meshes. el_on_curve and 
            el_distrib_type must be be defined if this param is used.

            bump:
            Smaller value means elements are bunched up at the edges
            of the curve, larger means bunched in the middle.

            progression:
            The edge of each element along this curve (from starting
            point to end) will be larger than the preceding one by 
            this factor.
            el_distrib_val = 2 meaning for example that each line element 
            in the series will be twice as long as the preceding one.
            el_distrib_val < 1 makes each element smaller than the 
            preceeding one.
        """
        self._addCurve("Spline", points, ID, marker, el_on_curve,
                       el_distrib_type, el_distrib_val)

    def bspline(self, points, ID=None, marker=0, el_on_curve=None,  el_distrib_type=None, el_distrib_val=None):
        """
        Adds a B-Spline curve

        Parameters
        ----------
        points : list
            List of indices of control points that make a B-spline
            [p1, p2, ... , pn]
        ID : int, optional
            Positive integer ID of this curve. If left unspecified the
            curve will be assigned the smallest unused curve-ID.
            It is recommended to specify all curve-IDs or none.
        marker : int, optional
            Marker applied to this curve. Default 0.
        el_on_curve : int, optional
            Elements on curve. 
            The number of element edges that will be distributed
            along this curve. Only works for structured meshes.
        el_distrib_type : str, optional
            Either "bump" or "progression". 
            Determines how the density of elements vary along the curve
            for structured meshes. Only works for structured meshes.
            el_on_curve and el_distrib_val must be be defined if this param
            is used.
        el_distrib_val : float, optional
            Determines how severe the element distribution is.
            Only works for structured meshes. el_on_curve and 
            el_distrib_type must be be defined if this param is used.

            bump:
            Smaller value means elements are bunched up at the edges
            of the curve, larger means bunched in the middle.

            progression:
            The edge of each element along this curve (from starting
            point to end) will be larger than the preceding one by 
            this factor.
            el_distrib_val = 2 meaning for example that each line element 
            in the series will be twice as long as the preceding one.
            el_distrib_val < 1 makes each element smaller than the 
            preceeding one.
        """
        self._addCurve("BSpline", points, ID, marker,
                       el_on_curve, el_distrib_type, el_distrib_val)

    def circle(self, points, ID=None, marker=0, el_on_curve=None, el_distrib_type=None, el_distrib_val=None):
        """
        Adds a Circle arc curve.

        Parameters
        ----------
        points : list
            List of 3 indices of point that make a circle arc smaller
            than Pi.
            [startpoint, centerpoint, endpoint]
        ID : int, optional
            Positive integer ID of this curve. If left unspecified the
            curve will be assigned the smallest unused curve-ID.
            It is recommended to specify all curve-IDs or none.
        marker : int, optional
            Marker applied to this curve. Default 0.
        el_on_curve : int, optional
            Elements on curve.
            The number of element edges that will be distributed
            along this curve. Only works for structured meshes.
        el_distrib_type : str, optional
            Either "bump" or "progression". 
            Determines how the density of elements vary along the curve
            for structured meshes. Only works for structured meshes.
            el_on_curve and el_distrib_val must be be defined if this param
            is used.
        el_distrib_val : float, optional
            Determines how severe the element distribution is.
            Only works for structured meshes. el_on_curve and 
            el_distrib_type must be be defined if this param is used.

            bump:
            Smaller value means elements are bunched up at the edges
            of the curve, larger means bunched in the middle.

            progression:
            The edge of each element along this curve (from starting
            point to end) will be larger than the preceding one by 
            this factor.
            el_distrib_val = 2 meaning for example that each line element 
            in the series will be twice as long as the preceding one.
            el_distrib_val < 1 makes each element smaller than the 
            preceeding one.
        """
        if len(points) != 3:
            raise IndexError(
                "Circle: points must be a list of 3 positive integers denoting point indices")
        self._addCurve("Circle", points, ID, marker, el_on_curve,
                       el_distrib_type, el_distrib_val)

    def ellipse(self, points, ID=None, marker=0, el_on_curve=None, el_distrib_type=None, el_distrib_val=None):
        """
        Adds a Ellipse arc curve.

        Parameters
        ----------
        points : list
            List of 4 indices of point that make a ellipse arc smaller
            than Pi.
            [startpoint, centerpoint, mAxisPoint, endpoint]
            Startpoint is the starting point of the arc.
            Centerpoint is the point at the center of the ellipse.
            MAxisPoint is any point on the major axis of the ellipse.
            Endpoint is the end point of the arc.
        ID : int, optional
            Positive integer ID of this curve. If left unspecified the
            curve will be assigned the smallest unused curve-ID.
            It is recommended to specify all curve-IDs or none.
        marker : int, optional
            Marker applied to this curve. Default 0.
        el_on_curve : int, optional
            Elements on curve. 
            The number of element edges that will be distributed
            along this curve. Only works for structured meshes.
        el_distrib_type : str, optional
            Either "bump" or "progression". 
            Determines how the density of elements vary along the curve
            for structured meshes. Only works for structured meshes.
            el_on_curve and el_distrib_val must be be defined if this param
            is used.
        el_distrib_val : float, optional
            Determines how severe the element distribution is.
            Only works for structured meshes. el_on_curve and 
            el_distrib_type must be be defined if this param is used.

            bump:
            Smaller value means elements are bunched up at the edges
            of the curve, larger means bunched in the middle.

            progression:
            The edge of each element along this curve (from starting
            point to end) will be larger than the preceding one by 
            this factor.
            el_distrib_val = 2 meaning for example that each line element 
            in the series will be twice as long as the preceding one.
            el_distrib_val < 1 makes each element smaller than the 
            preceeding one.
        """
        if len(points) != 4:
            raise IndexError(
                "Ellipse: points must be a list of 4 positive integers denoting point indices")
        self._addCurve("Ellipse", points, ID, marker,
                       el_on_curve, el_distrib_type, el_distrib_val)

    def _addCurve(self, name, points, ID, marker, el_on_curve, el_distrib_type, el_distrib_val):
        '''Duplicate code goes here!'''
        if ID == None:
            ID = self._getNewCurveID()
        else:
            self._curveIDspecified = True

        if el_distrib_type != None:
            # transform into lowercase except the first letter upper case.
            el_distrib_type = el_distrib_type.lower().title()
            if el_distrib_type not in ["Bump", "Progression"]:
                raise ValueError(
                    "el_distrib_type must be a string, either \"bump\" or \"progression\". Curve with ID=%i was incorrect." % ID)
            if el_distrib_val == None:
                raise ValueError(
                    "If el_distrib_type is defined then el_distrib_val must be given a (float) value")

        self.curves[ID] = [name, points, marker,
                           el_on_curve, el_distrib_type, el_distrib_val]

    def surface(self, outer_loop, holes=[], ID=None, marker=0):
        """
        Adds a plane surface (flat).

        Parameters
        ----------
        outer_loop : list
            List of curve IDs that make up the outer boundary of
            the surface. The curves must lie in the same plane.
        holes : list, optional
            List of lists of curve IDs that make up the inner
            boundaries of the surface. The curves must lie in the
            same plane. Default [].
        ID : int, optional
            Positive integer ID of this surface. If left unspecified
            the surface will be assigned the smallest unused surface-ID.
            It is recommended to specify all surface-IDs or none.
        marker : int, optional
            Marker applied to this surface. Default 0.
        """
        # TODO: Possibly check if outer_loop is an actual loop and if the holes are correct.
        self._addSurf("Plane Surface", outer_loop, holes,
                      ID, marker, is_structured=False)

    def ruled_surface(self, outer_loop, ID=None, marker=0):
        """
        Adds a Ruled Surface (bent surface).

        Parameters
        ----------
        outer_loop : list
            List of 3 or 4 curve IDs that make up the boundary of
            the surface.
        ID : int, optional
            Positive integer ID of this surface. If left unspecified
            the surface will be assigned the smallest unused surface-ID.
            It is recommended to specify all surface-IDs or none.
        marker : int, optional
            Marker applied to this surface. Default 0.
        """
        if len(outer_loop) not in [3, 4]:
            raise IndexError(
                "Ruled Surface: outer_loop must be a list of 3 or 4 positive integers denoting curve indices")
        self._addSurf("Surface", outer_loop, [],
                      ID, marker, is_structured=False)

    def struct_surface(self, outer_loop, ID=None, marker=0):
        """
        Adds a Structured Surface.

        Parameters
        ----------
        outer_loop : list
            List of 4 curve IDs that make up the boundary of
            the surface. The curves must be structured, i.e. their
            parameter 'elOnCurv' must be defined.
        ID : int, optional
            Positive integer ID of this surface. If left unspecified
            the surface will be assigned the smallest unused surface-ID.
            It is recommended to specify all surface-IDs or none.
        marker : int, optional
            Marker applied to this surface. Default 0.
        """
        self._checkIfProperStructuredQuadBoundary(outer_loop, ID)
        self._addSurf("Surface", outer_loop, [],
                      ID, marker, is_structured=True)

    def _addSurf(self, name, outer_loop, holes, ID, marker, is_structured):
        '''For duplicate code'''
        # TODO: check if the curves in outer_loop actually exist. Maybe print a warning.
        if ID == None:
            ID = self._getNewSurfaceID()
        else:
            self._surfaceIDspecified = True

        # Catch the easy mistake of making holes a list of ints rather than a list of lists of ints.
        for hole in holes:
            try:
                [h for h in hole]
            except TypeError:
                raise TypeError(
                    "Hole " + str(hole) + " is not iterable. Parameter holes must be a list of lists of integers")

        self.surfaces[ID] = [name, outer_loop,
                             holes, ID, marker, is_structured]

    def volume(self, outer_surfaces, holes=[], ID=None, marker=0):
        """
        Adds a Volume

        Parameters
        ----------
        outer_surfaces : list
            List of surface IDs that make up the outer boundary of
            the volume.
        holes : list, optional
            List of lists of surface IDs that make up the inner
            boundaries of the volume. Default [].
        ID : int, optional
            Positive integer ID of this volume. If left unspecified
            the volume will be assigned the smallest unused volume-ID.
            It is recommended to specify all volume-IDs or none.
        marker : int, optional
            Marker applied to this volume. Default 0.
        """
        self._addVolume(outer_surfaces, holes, ID, marker, is_structured=False)

    def struct_volume(self, outer_surfaces, ID=None, marker=0):
        """
        Adds a Structured Volume

        Parameters
        ----------
        outer_surfaces : list
            List of surface IDs that make up the outer boundary of
            the volume. The surfaces must be Structured Surfaces.
        ID : int, optional
            Positive integer ID of this volume. If left unspecified
            the volume will be assigned the smallest unused volume-ID.
            It is recommended to specify all volume-IDs or none.
        marker : int, optional
            Marker applied to this volume. Default 0.
        """
        # TODO: Check input. (see if surfaces are structured)
        self._addVolume(outer_surfaces, [], ID, marker, is_structured=True)

    def _addVolume(self,  outer_surfaces, holes, ID, marker, is_structured):
        '''Duplicate code'''
        # TODO: Check input (outer_surfaces and holes[i] must be closed surfaces)
        if ID == None:
            ID = self._getNewVolumeID()
        else:
            self._volumeIDspecified = True
        self.volumes[ID] = [outer_surfaces, holes, ID, marker, is_structured]

    def to_script(self, name="g"):
        """
        Write the geometry as Python code, with one line for each point, curve, surface and volume.

        Running the code gives the same geometry. It can be used to see how a geometry from the
        geometry editor is written, and to continue with it in a script.

        Parameters
        ----------
        name : str, optional
            Name of the geometry in the code.

        Returns
        -------
        str
            The code. It needs "import calfem.geometry as cfg".

        Examples
        --------
        >>> import calfem.geometry as cfg
        >>> g = cfg.Geometry()
        >>> for point in [[0, 0], [2, 0], [0, 1]]:
        ...     g.point(point)
        >>> for line in [[0, 1], [1, 2], [2, 0]]:
        ...     g.line(line)
        >>> g.surface([0, 1, 2], marker=5)
        >>> print(g.to_script())
        g = cfg.Geometry()
        <BLANKLINE>
        g.point([0, 0])
        g.point([2, 0])
        g.point([0, 1])
        <BLANKLINE>
        g.line([0, 1])
        g.line([1, 2])
        g.line([2, 0])
        <BLANKLINE>
        g.surface([0, 1, 2], marker=5)
        <BLANKLINE>
        """
        def plain(value):
            # Lists and numbers instead of NumPy types
            if isinstance(value, (list, tuple)):
                return [plain(v) for v in value]
            return value.tolist() if hasattr(value, "tolist") else value

        def call(items, ID, method, *args, **options):
            # The IDs are only written if they are not 0, 1, 2, ...
            if list(items) != list(range(len(items))):
                options["ID"] = ID
            code = [repr(plain(arg)) for arg in args]
            code += ["%s=%r" % (key, plain(value)) for key, value in options.items() if value is not None]
            return "%s.%s(%s)" % (name, method, ", ".join(code))

        points = []
        for ID, (coord, el_size, marker) in self.points.items():
            points.append(call(self.points, ID, "point", coord if self.is3D else coord[:2],
                               marker=marker or None, el_size=el_size if el_size != 1 else None))

        curves = []
        for ID, (curve, ids, marker, el_on_curve, distrib_type, distrib_val) in self.curves.items():
            method = "line" if curve == "Spline" and len(ids) == 2 else curve.lower()
            curves.append(call(self.curves, ID, method, ids, marker=marker or None, el_on_curve=el_on_curve,
                               el_distrib_type=distrib_type, el_distrib_val=distrib_val))

        surfaces = []
        for ID, (surface, ids, holes, _, marker, is_structured) in self.surfaces.items():
            method = "struct_surface" if is_structured else "surface" if surface == "Plane Surface" else "ruled_surface"
            surfaces.append(call(self.surfaces, ID, method, ids, holes=holes or None, marker=marker or None))

        volumes = []
        for ID, (ids, holes, _, marker, is_structured) in self.volumes.items():
            method = "struct_volume" if is_structured else "volume"
            volumes.append(call(self.volumes, ID, method, ids, holes=holes or None, marker=marker or None))

        parts = [["%s = cfg.Geometry()" % name], points, curves, surfaces, volumes]
        return "\n\n".join("\n".join(lines) for lines in parts if lines) + "\n"

    def pointMarker(self, ID, marker):
        self.setPointMarker(ID, marker)

    def setPointMarker(self, ID, marker):
        '''Sets the marker of the point with the ID'''
        self.points[ID][2] = marker

    def curveMarker(self, ID, marker):
        self.setCurveMarker(ID, marker)

    def setCurveMarker(self, ID, marker):
        '''Sets the marker of the curve with the ID'''
        self.curves[ID][2] = marker

    def surfaceMarker(self, ID, marker):
        self.setSurfaceMarker(ID, marker)

    def setSurfaceMarker(self, ID, marker):
        '''Sets the marker of the surface with the ID'''
        self.surfaces[ID][4] = marker

    def setVolumeMarker(self, ID, marker):
        '''Sets the marker of the volume with the ID'''
        self.volumes[ID][3] = marker

    def _checkIfProperStructuredQuadBoundary(self, outer_loop, ID):
        '''Checks if the four edges of a quad-shaped superelement exist and
        are correct, i.e el_on_curve of opposite curves are equal.'''
        if len(outer_loop) != 4:
            raise IndexError(
                "Structured Surface: outer_loop must be a list of 4 positive integers denoting curve indices")

        try:
            c0 = self.curves[outer_loop[0]]
            c1 = self.curves[outer_loop[1]]
            c2 = self.curves[outer_loop[2]]
            c3 = self.curves[outer_loop[3]]
        except KeyError:
            raise KeyError(
                "Structured Surface: Attempted construction of StructuredSurface with ID=%s from a curve that does not exist" % ID)

        if None in [c0, c1, c2, c3]:
            raise Exception(
                "Attempted to create structured surface from non-structured boundary curves.")

        # Check if the number of elements on opposite curves match.
        if(c0[-3] != c2[-3] or c1[-3] != c3[-3]):
            raise Exception("Structured Surface: The outer_loop of StructuredSurface %i is not properly " +
                            "constructed. The reason could be that the number of elements (elOnCurv) on " +
                            "opposite pairs of curves are different")

    def _getNewPointID(self):
        if not self._pointIDspecified:
            self._nextPointID += 1
            return self._nextPointID - 1
        else:
            return self._smallestFreeKey(self.points)

    def _getNewCurveID(self):
        if not self._curveIDspecified:
            self._nextcurveID += 1
            return self._nextcurveID - 1
        else:
            return self._smallestFreeKey(self.curves)

    def _getNewSurfaceID(self):
        if not self._surfaceIDspecified:
            self._nextsurfaceID += 1
            return self._nextsurfaceID - 1
        else:
            return self._smallestFreeKey(self.surfaces)

    def _getNewVolumeID(self):
        if not self._volumeIDspecified:
            self._nextvolumeID += 1
            return self._nextvolumeID - 1
        else:
            return self._smallestFreeKey(self.volumes)

    def _smallestFreeKey(self, dictionary):
        '''Finds the smallest unused key in the dict.'''
        sortedkeys = sorted(dictionary)
        for i in range(len(dictionary)):
            if sortedkeys[i] != i:
                return i
        return len(dictionary)

    addPoints = add_points
    addPoint = point
    addSpline = spline
    line = spline
    addBSpline = bspline
    addCircle = circle
    addEllipse = ellipse
    addSurface = surface
    addRuledSurface = ruled_surface
    ruledSurface = ruled_surface
    ruled_surf = ruled_surface
    structuredSurface = struct_surface
    structured_surface = struct_surface
    addStructuredSurface = struct_surface
    addVolume = volume
    addStructuredVolume = struct_volume
    structuredVolume = struct_volume
    structured_volume = struct_volume
    get_point_coords = getPointCoords
    curve_marker = curveMarker
    line_marker = curveMarker


def geometry():
    return Geometry()
