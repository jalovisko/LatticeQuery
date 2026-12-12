import os
import tempfile

import cadquery as cq
from cadquery.occ_impl.assembly import toCAF

from typing import List, Union, Tuple
from importlib import reload
from types import SimpleNamespace

from OCP.XCAFPrs import XCAFPrs_AISObject
from OCP.BRep import BRep_Builder
from OCP.RWStl import RWStl
from OCP.TopoDS import TopoDS_Shape, TopoDS_Face
from OCP.AIS import AIS_ColoredShape
from OCP.Quantity import \
    Quantity_TOC_RGB as TOC_RGB, Quantity_Color
    
from PyQt5.QtGui import QColor

def is_mesh(obj) -> bool:
    """True for triangle meshes such as lq.implicit.Mesh.

    Duck-typed: warp is an optional dependency, and lq modules are re-imported
    on every render, which would break isinstance checks.
    """
    return not isinstance(obj, type) and \
        all(hasattr(obj, a) for a in ('vertices', 'faces', 'write_stl'))

def mesh_to_shape(mesh) -> cq.Shape:
    """Wrap a triangle mesh in a face that has a triangulation but no surface."""

    if len(mesh.faces) == 0:
        raise ValueError('Cannot display an empty mesh')

    # Going through a temporary STL is much faster than filling the
    # triangulation node by node from Python.
    fd, fname = tempfile.mkstemp(suffix='.stl')
    os.close(fd)
    try:
        mesh.write_stl(fname)
        triangulation = RWStl.ReadFile_s(fname)
    finally:
        os.remove(fname)

    if triangulation is None:
        raise ValueError('Could not convert the mesh for display')

    face = TopoDS_Face()
    BRep_Builder().MakeFace(face, triangulation)

    return cq.Shape.cast(face)

def find_cq_objects(results : dict):

    return {k:SimpleNamespace(shape=v,options={}) for k,v in results.items() if isinstance(v,cq.Workplane) or is_mesh(v)}

def to_compound(obj : Union[cq.Workplane, List[cq.Workplane], cq.Shape, List[cq.Shape]]):

    vals = []

    if is_mesh(obj):
        vals.append(mesh_to_shape(obj))
    elif isinstance(obj,list) and any(is_mesh(o) for o in obj):
        vals.extend(to_compound(o) for o in obj)
    elif isinstance(obj,cq.Workplane):
        vals.extend(obj.vals())
    elif isinstance(obj,cq.Shape):
        vals.append(obj)
    elif isinstance(obj,list) and isinstance(obj[0],cq.Workplane):
        for o in obj: vals.extend(o.vals())
    elif isinstance(obj,list) and isinstance(obj[0],cq.Shape):
        vals.extend(obj)
    elif isinstance(obj, TopoDS_Shape):
        vals.append(cq.Shape.cast(obj))        
    elif isinstance(obj,list) and isinstance(obj[0],TopoDS_Shape):
        vals.extend(cq.Shape.cast(o) for o in obj)
    else:
        raise ValueError(f'Invalid type {type(obj)}')

    return cq.Compound.makeCompound(vals)

def to_workplane(obj : cq.Shape):

    rv = cq.Workplane('XY')
    rv.objects = [obj,]

    return rv

def make_AIS(obj : Union[cq.Workplane, List[cq.Workplane], cq.Shape, List[cq.Shape], cq.Assembly],
             options={}):

    if isinstance(obj, cq.Assembly):
        ais = XCAFPrs_AISObject(toCAF(obj)[0])
        shape = None#cq.Shape(ais.Shape())
    else:
        shape = to_compound(obj)
        ais = AIS_ColoredShape(shape.wrapped)
    
    if 'alpha' in options:
        ais.SetTransparency(options['alpha'])
    if 'color' in options:
        ais.SetColor(to_occ_color(options['color']))
    if 'rgba' in options:
        r,g,b,a = options['rgba']
        ais.SetColor(to_occ_color((r,g,b)))
        ais.SetTransparency(a)

    return ais,shape

def export(obj : Union[cq.Workplane, List[cq.Workplane]], type : str,
           file, precision=1e-1):

    objs = obj if isinstance(obj,list) else [obj]

    if any(is_mesh(o) for o in objs):
        if type != 'stl':
            raise ValueError(f'Meshes can only be exported to STL, not {type.upper()}')
        if len(objs) == 1:
            objs[0].write_stl(file)
            return

    comp = to_compound(obj)

    if type == 'stl':
        comp.exportStl(file, tolerance=precision)
    elif type == 'step':
        comp.exportStep(file)
    elif type == 'brep':
        comp.exportBrep(file)

def to_occ_color(color) -> Quantity_Color:
    
    if not isinstance(color, QColor):
        if isinstance(color, tuple):
            if isinstance(color[0], int):
                color = QColor(*color)
            elif isinstance(color[0], float):
                color = QColor.fromRgbF(*color)
            else:
                raise ValueError('Unknown color format')
        else:
            color = QColor(color)

    return Quantity_Color(color.redF(),
                          color.greenF(),
                          color.blueF(),
                          TOC_RGB)

def get_occ_color(ais : AIS_ColoredShape) -> QColor:
    
    color = Quantity_Color()
    ais.Color(color)
    
    return QColor.fromRgbF(color.Red(), color.Green(), color.Blue())

def reload_cq():

    # NB: order of reloads is important
    reload(cq.occ_impl.geom)
    reload(cq.occ_impl.shapes)
    reload(cq.occ_impl.importers)
    reload(cq.occ_impl.solver)
    reload(cq.occ_impl.assembly)
    reload(cq.selectors)
    reload(cq.occ_impl.exporters.svg)
    reload(cq.cq)
    reload(cq.occ_impl.exporters.dxf)
    reload(cq.occ_impl.exporters.amf)
    reload(cq.occ_impl.exporters.json)
    reload(cq.occ_impl.exporters)
    reload(cq.assembly)
    reload(cq)
    
    
def is_obj_empty(obj : Union[cq.Workplane,cq.Shape]) -> bool:
    
    rv = False
    
    if isinstance(obj, cq.Workplane):
        rv = True if isinstance(obj.val(), cq.Vector) else False
        
    return rv
