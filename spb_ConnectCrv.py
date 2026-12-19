"""
This script is an alternative to _Connect.

Unlike _Connect,
1. It never converts curves to another type, e.g., from NURBS to lines or arcs.
2. It can solve more NURBS-to-NURBS connects.
3. If the intersection does not exist, the curves are still extended to their closest points.

Send any questions, comments, or script development service needs to
@spb on the McNeel Forums, https://discourse.mcneel.com/
"""

#! python 2  Must be on a line number less than 32.
from __future__ import absolute_import, division, print_function, unicode_literals

"""
250106-07: Created.
250112-13: Added routine to support curves that already overlap. Refactored.
250114: Added routine to lengthen each curve when length to PlaneSurface fails for both curves.
250324: Bug fix.
261026: Bug fixes.
261027: Main routine improvements to achieve _Connect results when those are optimal.

TODO:
    Add coincident tolerance, e.g., max((0.1*sc.ModelDistanceTolerance, 1e-4))

Typically, do not use
Curve Extend(CurveEnd side, CurveExtensionStyle style, Point3d endPoint)
because it creates a NurbsCurve extension to a Polycurve for non-NurbsCurve input.
This is probably what the _ToPoint option of _Extend uses.
"""

import Rhino
import Rhino.Geometry as rg
import Rhino.Input as ri
import rhinoscriptsyntax as rs
import scriptcontext as sc

from System import Guid


class Opts():

    keys = []
    values = {}
    names = {}
    riOpts = {}
    listValues = {}
    stickyKeys = {}


    key = 'bReplace'; keys.append(key)
    values[key] = True
    names[key] = 'DocAction'
    riOpts[key] = ri.Custom.OptionToggle(values[key], 'Add', 'Replace')
    stickyKeys[key] = '{}({})'.format(key, __file__)

    key = 'bEcho'; keys.append(key)
    values[key] = True
    riOpts[key] = ri.Custom.OptionToggle(values[key], 'No', 'Yes')
    stickyKeys[key] = '{}({})'.format(key, __file__)
    
    key = 'bDebug'; keys.append(key)
    values[key] = False
    riOpts[key] = ri.Custom.OptionToggle(values[key], 'No', 'Yes')
    stickyKeys[key] = '{}({})'.format(key, __file__)


    for key in keys:
        if key not in names:
            names[key] = key[1:]


    # Load sticky.
    for key in stickyKeys:
        if stickyKeys[key] in sc.sticky:
            if key in riOpts:
                riOpts[key].CurrentValue = values[key] = sc.sticky[stickyKeys[key]]
            else:
                values[key] = sc.sticky[stickyKeys[key]]


    @classmethod
    def addOption(cls, go, key):

        idxOpt = None

        if key in cls.riOpts:
            if key[0] == 'b':
                idxOpt = go.AddOptionToggle(
                        cls.names[key], cls.riOpts[key])[0]
            elif key[0] == 'f':
                idxOpt = go.AddOptionDouble(
                    cls.names[key], cls.riOpts[key])[0]
            elif key[0] == 'i':
                idxOpt = go.AddOptionInteger(
                    englishName=cls.names[key], intValue=cls.riOpts[key])[0]
        else:
            idxOpt = go.AddOptionList(
                englishOptionName=cls.names[key],
                listValues=cls.listValues[key],
                listCurrentIndex=cls.values[key])

        return idxOpt


    @classmethod
    def setValue(cls, key, idxList=None):

        if key in cls.riOpts:
            cls.values[key] = cls.riOpts[key].CurrentValue
        elif key in cls.listValues:
            cls.values[key] = idxList
        else:
            return
        sc.sticky[cls.stickyKeys[key]] = cls.values[key]


def getInput():
    """
    Get curves with optional input.
    """

    go = ri.Custom.GetObject()

    go.SetCommandPrompt("Select 2 curves near their ends")

    go.GeometryFilter = Rhino.DocObjects.ObjectType.Curve
    go.GeometryAttributeFilter = ri.Custom.GeometryAttributeFilter.WireCurve

    go.OneByOnePostSelect = True
    go.DisablePreSelect()

    idxs_Opt = {}
    def addOption(key): idxs_Opt[key] = Opts.addOption(go, key)

    while True:
        go.ClearCommandOptions()

        idxs_Opt.clear()

        addOption('bReplace')
        addOption('bEcho')
        addOption('bDebug')


        res = go.GetMultiple(minimumNumber=2, maximumNumber=2)

        if res == ri.GetResult.Object:
            objrefs = go.Objects()
            go.Dispose()
            return objrefs

        if res == ri.GetResult.Option:
            for key in idxs_Opt:
                if go.Option().Index == idxs_Opt[key]:
                    Opts.setValue(key, go.Option().CurrentListOptionIndex)
                    break
            continue

        # Safely catch Cancel, Nothing, or missed clicks without crashing
        go.Dispose()
        return


def _formatDistance(fDistance, iPrecision=6):
    if fDistance is None:
        return "(No deviation provided)"

    if fDistance < 10**-iPrecision:
        return "{:.{}e}".format(fDistance, 0)

    if fDistance < 0.1:
        return "{:.{}g}".format(fDistance, iPrecision)

    return "{:.{}g}".format(fDistance, iPrecision)


def _pt_atWorkingEnd(rgCrv, curveEnd):
    if curveEnd == rg.CurveEnd.Start:
        return rgCrv.PointAtStart
    if curveEnd == rg.CurveEnd.End:
        return rgCrv.PointAtEnd
    raise Exception("Wrong argument(s) passed to _pt_atWorkingEnd?")


def _distanceBetweenEnds(rgCrvs, curveEnds):
    ptA = _pt_atWorkingEnd(rgCrvs[0], curveEnds[0])
    ptB = _pt_atWorkingEnd(rgCrvs[1], curveEnds[1])
    return ptA.DistanceTo(ptB)


def processCurves(rgCrvs_In, curveEnds, pick_pts=None, tolerance=-1.0, bDebug=False):
    if tolerance < 0.0:
        tolerance = 0.1 * sc.doc.ModelAbsoluteTolerance

    fDistBetwnEnds = _distanceBetweenEnds(rgCrvs_In, curveEnds)
    if fDistBetwnEnds <= tolerance: 
        return [None, None], "Distance between ends is already 0."

    sLog = ""

    # 1. Use full curves (WIP halves hide valid intersections and scramble parameters)
    rgCs_PostExtend = [rgCrvs_In[0].Duplicate(), rgCrvs_In[1].Duplicate()]
    
    # 2. Extend them upfront by 1.5x the gap. 
    # This guarantees the "intended" intersection physically forms BEFORE we check.
    upfront_ext = fDistBetwnEnds * 1.5
    for i in 0, 1:
        ext_crv = rgCs_PostExtend[i].Extend(side=curveEnds[i], length=upfront_ext, style=rg.CurveExtensionStyle.Smooth)
        if ext_crv:
            rgCs_PostExtend[i].Dispose()
            rgCs_PostExtend[i] = ext_crv
            
    intersection_event = None
    closest_pts = [None, None]
    
    # 3. Check for intersections on these fully extended curves
    intersections = rg.Intersect.Intersection.CurveCurve(rgCs_PostExtend[0], rgCs_PostExtend[1], tolerance, 0.0)
    
    if intersections and intersections.Count > 0:
        # ARC-LENGTH SCORING: Find the minimum sum of arc lengths from the pick points
        min_score = float('inf')
        for event in intersections:
            score = 0.0
            for i in 0, 1:
                pt_pick = pick_pts[i] if (pick_pts and pick_pts[i]) else rgCrvs_In[i].PointAt(rgCrvs_In[i].Domain.Mid)
                bSucc, t_pick = rgCs_PostExtend[i].ClosestPoint(pt_pick)

                # Check if the event is an overlap (colinear/concentric)
                if event.IsOverlap:
                    t_int = event.OverlapA.Mid if i == 0 else event.OverlapB.Mid
                else:
                    t_int = event.ParameterA if i == 0 else event.ParameterB

                if bSucc:
                    interval = rg.Interval(t_pick, t_int)
                    interval.MakeIncreasing()
                    score += rgCs_PostExtend[i].GetLength(interval)
                else:
                    score += float('inf')
                    
            if score < min_score:
                min_score = score
                intersection_event = event
                
    else:
        # 4. If they STILL don't intersect, fall back to the patience loop for 3D closest points
        prev_closest_dist = float('inf')
        patience_limit = 12
        patience = 0
        step_length = fDistBetwnEnds * 0.5
        
        for iteration in range(40):
            intersections = rg.Intersect.Intersection.CurveCurve(rgCs_PostExtend[0], rgCs_PostExtend[1], tolerance, 0.0)
            if intersections and intersections.Count > 0:
                intersection_event = intersections[0] 
                break
                
            bSuccess, ptA, ptB = rgCs_PostExtend[0].ClosestPoints(rgCs_PostExtend[1])
            if not bSuccess: return None, "Closest points failed."
            
            current_closest_dist = ptA.DistanceTo(ptB)
            if current_closest_dist < prev_closest_dist:
                closest_pts = [ptA, ptB]
                prev_closest_dist = current_closest_dist
                patience = 0
            else:
                patience += 1
                if patience > patience_limit: break
                
            for i in 0, 1:
                ext_crv = rgCs_PostExtend[i].Extend(side=curveEnds[i], length=step_length, style=rg.CurveExtensionStyle.Smooth)
                if ext_crv:
                    rgCs_PostExtend[i].Dispose()
                    rgCs_PostExtend[i] = ext_crv

    # -------------------------------------------------------------
    # Final Parameter Extraction & Split Selection
    # -------------------------------------------------------------
    target_pts = [None, None]
    
    if intersection_event:
        if intersection_event.IsOverlap:
            target_pts[0] = rgCs_PostExtend[0].PointAt(intersection_event.OverlapA.Mid)
            target_pts[1] = rgCs_PostExtend[1].PointAt(intersection_event.OverlapB.Mid)
        else:
            target_pts[0] = intersection_event.PointA
            target_pts[1] = intersection_event.PointB
    else:
        target_pts[0] = closest_pts[0]
        target_pts[1] = closest_pts[1]

    for _ in rgCs_PostExtend: _.Dispose()

    rgCs_Out = [None, None]
    ext_len_used = upfront_ext + (fDistBetwnEnds * 20.0) # Massive overkill extension to ensure Split works

    for i in 0, 1:
        if target_pts[i] is None: continue
            
        pt_pick = pick_pts[i] if (pick_pts and pick_pts[i]) else rgCrvs_In[i].PointAt(rgCrvs_In[i].Domain.Mid)
        
        bSucc, t_orig = rgCrvs_In[i].ClosestPoint(target_pts[i])
        is_on_orig = bSucc and rgCrvs_In[i].PointAt(t_orig).DistanceTo(target_pts[i]) <= tolerance
        
        working_crv = rgCrvs_In[i].Duplicate() if is_on_orig else (rgCrvs_In[i].Extend(curveEnds[i], ext_len_used, rg.CurveExtensionStyle.Smooth) or rgCrvs_In[i].Duplicate())
        bSucc, t_split = working_crv.ClosestPoint(target_pts[i])
        
        if bSucc:
            pieces = working_crv.Split(t_split)
            if pieces and len(pieces) > 0:
                best_piece = None
                min_dist = float('inf')
                dists = []
                
                for p in pieces:
                    b, t = p.ClosestPoint(pt_pick)
                    dist = p.PointAt(t).DistanceTo(pt_pick)
                    dists.append(dist)
                    if dist < min_dist:
                        min_dist = dist
                        best_piece = p
                        
                # Detect if the pick point was exactly on the split (tie distance)
                if len(dists) > 1 and abs(dists[0] - dists[1]) <= sc.doc.ModelAbsoluteTolerance:
                    msg = "Notice: Curve {} was picked within {} of the intersection. Therefore, an arbitrary segment may be the result.".format(i+1, sc.doc.ModelAbsoluteTolerance)
                    if sLog == "": sLog = msg
                    else: sLog += "\n" + msg

                rgCs_Out[i] = best_piece if best_piece else working_crv
            else:
                rgCs_Out[i] = working_crv 
        else:
            rgCs_Out[i] = working_crv 
            
    return rgCs_Out, sLog


def processCurveObjects(rhCrv_In_A, rhCrv_In_B, curveEnd_A, curveEnd_B, bReplace=True, bEcho=True, bDebug=False):
    """
    """

    rdC_In_A = rs.coercerhinoobject(rhCrv_In_A)
    rdC_In_B = rs.coercerhinoobject(rhCrv_In_B)
    rgC_In_A = rdC_In_A.Geometry
    rgC_In_B = rdC_In_B.Geometry

    pick_pts = [rhCrv_In_A.SelectionPoint(), rhCrv_In_B.SelectionPoint()]

    rv = processCurves(
        rgCrvs_In=(rgC_In_A, rgC_In_B),
        curveEnds=(curveEnd_A, curveEnd_B),
        pick_pts=pick_pts, # Pass them here
        tolerance=0.1*sc.doc.ModelAbsoluteTolerance,
        bDebug=bDebug,
        )
    if rv is None:
        return

    rgCs_Res, sLog = rv

    if not any(rgCs_Res):
        print("{} Neither curve was modified.".format(sLog))
        return


    rdCs_In = (rdC_In_A, rdC_In_B)


    gOuts = [None, None]

    for iC, rgC_Out in enumerate(rgCs_Res):
        if not rgC_Out:
            continue

        if bReplace:
            gOut = rdCs_In[iC].Id
            bReplaced = sc.doc.Objects.Replace(gOut, rgC_Out)
            if bReplaced:
                gOuts[iC] = gOut
            else:
                if bEcho: print("Curve could not be replaced.")
        else:
            gOut = sc.doc.Objects.AddCurve(rgC_Out)
            if gOut == Guid.Empty:
                if bEcho: print("Curve could not be added.")
            else:
                gOuts[iC] = gOut


    if bEcho:
        if sLog: print(sLog)
        
        # Dynamically find the newly formed joint by measuring all 4 endpoints
        crvA_out = rgCs_Res[0] if rgCs_Res[0] else rgC_In_A
        crvB_out = rgCs_Res[1] if rgCs_Res[1] else rgC_In_B
        
        ptsA = [crvA_out.PointAtStart, crvA_out.PointAtEnd]
        ptsB = [crvB_out.PointAtStart, crvB_out.PointAtEnd]
        
        final_dist = float('inf')
        for pa in ptsA:
            for pb in ptsB:
                dist = pa.DistanceTo(pb)
                if dist < final_dist:
                    final_dist = dist
                    
        print("Distance between ends: {} -> {}".format(
            _formatDistance(
                _distanceBetweenEnds((rgC_In_A, rgC_In_B), (curveEnd_A, curveEnd_B))
            ),
            _formatDistance(final_dist)
        ))

    return gOuts


def _curveEnd_closestToPick(objref_Crv):
    rgCrv = objref_Crv.Curve()

    bSuccess, t = rgCrv.ClosestPoint(objref_Crv.SelectionPoint())
    if not bSuccess:
        return

    t_MidLength = rgCrv.DivideByCount(segmentCount=2, includeEnds=False)[0]

    return rg.CurveEnd.End if t >= t_MidLength else rg.CurveEnd.Start


def main():

    objrefs = getInput()
    if objrefs is None: return

    bReplace = Opts.values['bReplace']
    bEcho = Opts.values['bEcho']
    bDebug = Opts.values['bDebug']

    if not bDebug: sc.doc.Views.RedrawEnabled = False

    curveEnd_A = _curveEnd_closestToPick(objrefs[0])
    curveEnd_B = _curveEnd_closestToPick(objrefs[1])

    processCurveObjects(
        rhCrv_In_A=objrefs[0],
        rhCrv_In_B=objrefs[1],
        curveEnd_A=curveEnd_A,
        curveEnd_B=curveEnd_B,
        bReplace=bReplace,
        bEcho=bEcho,
        bDebug=bDebug,
        )

    sc.doc.Views.RedrawEnabled = True


if __name__ == '__main__': main()