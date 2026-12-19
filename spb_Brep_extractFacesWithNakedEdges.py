#! python 2
from __future__ import absolute_import, division, print_function, unicode_literals

"""
"""

"""
180701: Created, starting with extractFacesWithBadAreaCompute.
190513: Import-related update.
191015: Changed option names and related function call.
191101: Import-related update.
191213: Refactored and added more options.
200701: Import-related update.
210221: Corrected printed output.
210402: Bug fix.
210523: Renamed an option.
261218: Renamed an option. Refactored.
"""

import Rhino
import Rhino.DocObjects as rd
import Rhino.Geometry as rg
import Rhino.Input as ri
#import rhinoscript.utility
import scriptcontext as sc

from System import Guid
from System.Collections.Generic import List

import xBrepObject


class Opts:
    
    keys = []
    values = {}
    names = {}
    riOpts = {}
    riAddOpts = {}
    stickyKeys = {}


    def addOptionToggle(key, names, riOpts):
        return lambda getObj: ri.Custom.GetBaseClass.AddOptionToggle(
            getObj, englishName=names[key], toggleValue=riOpts[key])


    key = 'bJoinOutput'; keys.append(key)
    values[key] = True
    names[key] = 'JoinOutput'
    riOpts[key] = ri.Custom.OptionToggle(values[key], 'No', 'Yes')
    riAddOpts[key] = addOptionToggle(key, names, riOpts)
    stickyKeys[key] = '{}({})'.format(key, __file__)

    key = 'bRetainAttr'; keys.append(key)
    values[key] = True
    names[key] = 'RetainAttributes'
    riOpts[key] = ri.Custom.OptionToggle(values[key], 'No', 'Yes')
    riAddOpts[key] = addOptionToggle(key, names, riOpts)
    stickyKeys[key] = '{}({})'.format(key, __file__)

    key = 'bEcho'; keys.append(key)
    values[key] = True
    names[key] = key[1:]
    riOpts[key] = ri.Custom.OptionToggle(values[key], 'No', 'Yes')
    riAddOpts[key] = addOptionToggle(key, names, riOpts)
    stickyKeys[key] = '{}({})'.format(key, __file__)

    key = 'bDebug'; keys.append(key)
    values[key] = False
    names[key] = key[1:]
    riOpts[key] = ri.Custom.OptionToggle(values[key], 'No', 'Yes')
    riAddOpts[key] = addOptionToggle(key, names, riOpts)
    stickyKeys[key] = '{}({})'.format(key, __file__)

    # Load sticky.
    for key in stickyKeys:
        if stickyKeys[key] in sc.sticky:
            if key in riOpts:
                riOpts[key].CurrentValue = values[key] = sc.sticky[stickyKeys[key]]
            else:
                values[key] = sc.sticky[stickyKeys[key]]


    @classmethod
    def setValues(cls):
        for key in cls.keys:
            if key in cls.riOpts:
                cls.values[key] = cls.riOpts[key].CurrentValue


    @classmethod
    def saveSticky(cls):
        for key in cls.stickyKeys:
            if key in cls.riOpts:
                sc.sticky[cls.stickyKeys[key]] = cls.riOpts[key].CurrentValue
            else:
                sc.sticky[cls.stickyKeys[key]] = cls.values[key]


class ExtractSettings(object):

    def __init__(
        self,
        bJoinOutput=True,
        bRetainAttr=True,
        bEcho=True,
        bDebug=False,
    ):
        self.bJoinOutput = bJoinOutput
        self.bRetainAttr = bRetainAttr
        self.bEcho = bEcho
        self.bDebug = bDebug


def getInput():
    """
    Get breps with optional input.
    """
    
    go = ri.Custom.GetObject()

    go.SetCommandPrompt("Select breps")

    go.GeometryFilter = rd.ObjectType.Brep
    
    go.EnableClearObjectsOnEntry(False)
    go.AlreadySelectedObjectSelect = True
    go.DeselectAllBeforePostSelect = False
    go.SubObjectSelect = False
    
    while True:
        Opts.riAddOpts['bJoinOutput'](go)
        Opts.riAddOpts['bRetainAttr'](go)
        if not Opts.values['bDebug']:
            Opts.riAddOpts['bEcho'](go)
        Opts.riAddOpts['bDebug'](go)
        
        res = go.GetMultiple(minimumNumber=1, maximumNumber=0)
        
        if res == ri.GetResult.Cancel:
            go.Dispose()
            return
        elif res == ri.GetResult.Object:
            objrefs = go.Objects()
            go.Dispose()
            return [objrefs] + [Opts.values[key] for key in Opts.keys]
        elif res == ri.GetResult.Option:
            Opts.setValues()
            Opts.saveSticky()
            go.ClearCommandOptions()
        else:
            go.Dispose()
            return
        
        go.EnablePreSelect(False, ignoreUnacceptablePreselectedObjects=True)


def findFacesWithNakedEdges(rgBrep, bDebug=False):
    """
    """
    
    idxFs_WithNaked = []
    
    for rgFace in rgBrep.Faces:
        for idxEdge in rgFace.AdjacentEdges():
            if rgBrep.Edges[idxEdge].Valence == rg.EdgeAdjacency.Naked:
                idxFs_WithNaked.append(rgFace.FaceIndex)
                break
    
    return idxFs_WithNaked


def _markInvalidBrep(rgBrep, gBrep, bEcho=True):
    bbox = rgBrep.GetBoundingBox(True)
    if not bbox.IsValid:
        if bEcho:
            print("Invalid brep {} could not be boxed and is skipped.".format(
                gBrep))
        return

    rgBrep_Box = bbox.ToBrep()
    if rgBrep_Box is None:
        # Degenerate (e.g., flat planar) box; mark its center instead.
        sc.doc.Objects.AddTextDot(rg.TextDot("Invalid brep", bbox.Center))
        if bEcho:
            print("Invalid brep {} is dotted and skipped.".format(gBrep))
        return

    try:
        if sc.doc.Objects.AddBrep(rgBrep_Box) != Guid.Empty:
            if bEcho:
                print("Invalid brep {} is boxed and skipped.".format(gBrep))
        else:
            if bEcho:
                print("Invalid brep {} could not be boxed and is skipped.".format(
                    gBrep))
    finally:
        rgBrep_Box.Dispose()


def processBrepObjects(rhBreps, **kwargs):
    """
    """

    def getOpt(key): return kwargs[key] if key in kwargs else Opts.values[key]

    bJoinOutput = getOpt('bJoinOutput')
    bRetainAttr = getOpt('bRetainAttr')
    bEcho = getOpt('bEcho')
    bDebug = getOpt('bDebug')

    if bDebug: bEcho = True

    gBreps1_All = [] # Accumulation of test positive, extracted single-face breps.
    nFaces_WithNakedEdges_All = 0
    
    for iB, rhBrep0 in enumerate(rhBreps):
        if sc.escape_test(False):
            print("Interrupted by user after {} of {} breps.".format(
                iB, len(rhBreps)))
            break

        if isinstance(rhBrep0, rd.ObjRef):
            rdB_In = rhBrep0.Object()
            gB_In = rdB_In.Id
        elif isinstance(rhBrep0, Guid):
            gB_In = rhBrep0
            rdB_In = sc.doc.Objects.FindId(gB_In)
            if rdB_In is None:
                if bEcho: print("BrepObject not found for {}.".format(gB_In))
                continue
        elif isinstance(rhBrep0, rd.BrepObject):
            rdB_In = rhBrep0
            gB_In = rdB_In.Id
        else:
            raise ValueError(
                "{} in rhBreps.  Needs to be BrepObject, etc.".format(
                    rhBrep0.GetType().Name))

        Rhino.RhinoApp.SetCommandPrompt(
                "Analyzing brep {} of {} ...".format(iB+1, len(rhBreps)))
        
        rgB_In = rdB_In.BrepGeometry

        if rgB_In is None: continue

        if not rgB_In.IsValid:
            _markInvalidBrep(rgB_In, gB_In, bEcho)
            continue

        nFaces_B0 = rgB_In.Faces.Count
        
        idx_rgFaces_WithNakedEdges = findFacesWithNakedEdges(
                rgB_In, bDebug)
        
        nFaces_WithNakedEdges = len(idx_rgFaces_WithNakedEdges)
        if nFaces_WithNakedEdges == 0:
            continue
        
        nFaces_WithNakedEdges_All += nFaces_WithNakedEdges
        
        # Extract faces.
        
        if nFaces_B0 == 1: # Monoface brep
            gBreps1_All.append(gB_In) # To be selected later.
            continue
        
        # Brep is a polyface.
        rc = xBrepObject.extractFaces(
                rhBrep0,
                idx_rgFaces_WithNakedEdges,
                bAddOnlyMonofaces=not bJoinOutput,
                bRetainLayer=bRetainAttr,
                bRetainColor=bRetainAttr,
                bEcho=False,
                bDebug=bDebug)
        if rc is None: continue

        gBreps1_All.extend(rc[0])
        
        # End of idBreps0 loop.

    return gBreps1_All, nFaces_WithNakedEdges_All


def main():

    rv = getInput()

    if rv is None:
        sc.doc.Views.Redraw()
        return

    try:
        sc.doc.Objects.UnselectAll()

        (
            objrefs_Breps,
            bJoinOutput,
            bRetainAttr,
            bEcho,
            bDebug,
            ) = rv

        if bDebug: bEcho = True

        gBreps1_All, nFaces_WithNakedEdges_All = processBrepObjects(
            objrefs_Breps,
            bJoinOutput=bJoinOutput,
            bRetainAttr=bRetainAttr,
            bEcho=bEcho,
            bDebug=bDebug)

        if nFaces_WithNakedEdges_All == 0:
            if bEcho: print("No faces with naked edges found.")
            return

        if bEcho:
            print("{} face{} found with naked edges.".format(
                nFaces_WithNakedEdges_All,
                "" if nFaces_WithNakedEdges_All == 1 else "s"))

        nSel = sc.doc.Objects.Select(List[Guid](gBreps1_All))
        if nSel == 0:
            if bEcho: print("Error none of the faces are selected!")
            return

        if bEcho:
            iCt_Mono = 0
            iCt_Poly = 0

            for g in gBreps1_All:
                rdB = sc.doc.Objects.FindId(g)
                if rdB is None or (rdB.IsSelected(False) == 0):
                    continue
                iCt_Fs = rdB.Geometry.Faces.Count
                if iCt_Fs == 1:
                    iCt_Mono += 1
                elif iCt_Fs > 1:
                    iCt_Poly += 1
                else:
                    raise ValueError("What went wrong?")

            print("{} monoface brep{} and {} polyface brep{} are selected.".format(
                iCt_Mono,
                "" if iCt_Mono == 1 else "s",
                iCt_Poly,
                "" if iCt_Poly == 1 else "s"))

    finally:
        sc.doc.Views.Redraw()


if __name__ == '__main__': main()