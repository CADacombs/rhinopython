#! python 2
from __future__ import absolute_import, division, print_function, unicode_literals

"""
Notes on UI's _Match:
A unitized tangent vector, as obtained with Curve.CurvatureAt, seems to be used for
Tangent and Curvature matches (at least with Average disabled)
For Tangent matches, NurbsCurve.SetEndCondition results are identical.
For Curvature matches, identical results were not found but were closer when using
the unitized tangent vector than when using the 1st derivative vector of Curve B directly.

Send any questions, comments, or script development service needs to
@spb on the McNeel Forums ( https://discourse.mcneel.com/ ).
"""

"""
190708-25: Created.
190824: Now, a unit vector is used when target continuity is G1.  Otherwise, SetEndCondition may move the control point quite far from the closest possible position.
        Added curve deviation feedback.
190831: Now tests whether joint is already at desired continuity before calculating new curve(s).
190907: Refactored.  Added bLimitCrvDev and fDevTol.
190908-12: More refactoring and optimization of curves.
190913: ... Various debugging and refactoring.
190918: createForCurveA: Now curves with dev of None will not pass.
        createForBothCurves is functional for position and tangency continuities.
190919: Bug fix.
190924, 1010, 1020: Import-related update.
191208: Printed output bug fix.
200112-16: Updated Opts to latest code format.  Import-related updates.
200120: Refactored, nesting some functions for simpler outside code calling this module.
200505: Import-related updates.
200630: ... Improved printed feedback when curve is not modified.
201122, 210908: Import-related updates.
211029: Simplified curve to modify option from 3 to 2 choices.  Added fAngleTol_Deg.
220328, 0425, 1122: Import-related update.
230721: Bug fix.
230723: Bug fix.  Now, entering '0', '1', or '2' will set continuity target to 'G0', 'G1', or 'G2', respectively.
260915-16: Import-related update.
260922-23: WIP: Modified
261025: Bug fixes, refactoring, added a curve extend routine to attempt ot minimize curve deviation.
261028: Removed the curve extend routine since it may be detrimental to later matching.
261103: Import-related update.
"""

import Rhino
import Rhino.Geometry as rg
import Rhino.Input as ri
import scriptcontext as sc

from System import Enum
from System import Guid
from System.Drawing import Color

import spb_GCon
import spb_RebuildCrvUniform
import spb_Crv_inflections
import spb_Crv_radiusMinima
import spb_NurbsCrv_maximizeMinimumRadius


class Opts():

    keys = []
    values = {}
    names = {}
    riOpts = {}
    listValues = {}
    stickyKeys = {}


    key = 'iContinuity'; keys.append(key)
    values[key] = 1
    riOpts[key] = ri.Custom.OptionInteger(
        initialValue=1,
        lowerLimit=0,
        upperLimit=Enum.GetValues(rg.BlendContinuity).Count - 1)
    stickyKeys[key] = '{}({})'.format(key, __file__)

    key = 'fAngleTol'; keys.append(key)
    values[key] = 0.1 * sc.doc.ModelAngleToleranceDegrees
    riOpts[key] = ri.Custom.OptionDouble(values[key])
    stickyKeys[key] = '{}({})'.format(key, __file__)

    key = 'bSkipIfAlreadyAtContinuity'; keys.append(key)
    values[key] = True
    names[key] = 'IfAlreadyAtContinuity'
    riOpts[key] = ri.Custom.OptionToggle(values[key], 'Process', 'Skip')
    stickyKeys[key] = '{}({})'.format(key, __file__)

    key = 'iPreserveOtherEnd'; keys.append(key)
    values[key] = 2
    listValues[key] = Enum.GetNames(rg.NurbsCurve.NurbsCurveEndConditionType)
    stickyKeys[key] = '{}({})'.format(key, __file__)

    key = 'bLimitCrvDev'; keys.append(key)
    values[key] = True
    riOpts[key] = ri.Custom.OptionToggle(values[key], 'No', 'Yes')
    stickyKeys[key] = '{}({})'.format(key, __file__)

    key = 'fDevTol'; keys.append(key)
    values[key] = 0.1 * sc.doc.ModelAbsoluteTolerance
    riOpts[key] = ri.Custom.OptionDouble(initialValue=values[key])
    stickyKeys[key] = '{}({})({})'.format(key, __file__, sc.doc.Name)

    key = 'bMaximizeMinRadius'; keys.append(key)
    values[key] = False
    riOpts[key] = ri.Custom.OptionToggle(values[key], 'No', 'Yes')
    stickyKeys[key] = '{}({})'.format(key, __file__)

    key = 'bModOnly1stPicked'; keys.append(key)
    values[key] = True
    names[key] = 'ModifyCrv'
    riOpts[key] = ri.Custom.OptionToggle(initialValue=values[key], offValue='EitherOrBoth', onValue='Only1stPicked')
    stickyKeys[key] = '{}({})'.format(key, __file__)

    key = 'bDeformLines'; keys.append(key)
    values[key] = False
    riOpts[key] = ri.Custom.OptionToggle(initialValue=values[key], offValue='No', onValue='Yes')
    stickyKeys[key] = '{}({})'.format(key, __file__)

    key = 'bRebuildRationals'; keys.append(key)
    values[key] = False
    riOpts[key] = ri.Custom.OptionToggle(initialValue=values[key], offValue='No', onValue='Yes')
    stickyKeys[key] = '{}({})'.format(key, __file__)

    key = 'bReplace'; keys.append(key)
    values[key] = True
    names[key] = 'Action'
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

        if key == 'fAngleTol':
            if cls.riOpts[key].CurrentValue < 0.0:
                cls.riOpts[key].CurrentValue = cls.values[key] = cls.riOpts[key].InitialValue
            elif cls.riOpts[key].CurrentValue == 0.0:
                cls.riOpts[key].CurrentValue = cls.values[key] = Rhino.RhinoMath.ToDegrees(Rhino.RhinoMath.ZeroTolerance)
            else:
                cls.values[key] = cls.riOpts[key].CurrentValue
            sc.sticky[cls.stickyKeys[key]] = cls.values[key]
            return

        if key == 'fDevTol':
            if cls.riOpts[key].CurrentValue < 0.0:
                cls.riOpts[key].CurrentValue = cls.values[key] = cls.riOpts[key].InitialValue
            elif cls.riOpts[key].CurrentValue == 0.0:
                cls.riOpts[key].CurrentValue = cls.values[key] = Rhino.RhinoMath.ZeroTolerance
            else:
                cls.values[key] = cls.riOpts[key].CurrentValue
            sc.sticky[cls.stickyKeys[key]] = cls.values[key]
            return


        if key in cls.riOpts:
            cls.values[key] = cls.riOpts[key].CurrentValue
        elif key in cls.listValues:
            cls.values[key] = idxList
        else:
            return
        sc.sticky[cls.stickyKeys[key]] = cls.values[key]


def addGeoms(geoms, bRedraw=True):
    """ For debugging. """

    if not hasattr(geoms, '__iter__'):
        geoms = [geoms]

    for geom in geoms:
        if isinstance(geom, tuple):
            gOut = sc.doc.Objects.AddSurface(geom[1])
        elif isinstance(geom, rg.Curve):
            gOut = sc.doc.Objects.AddCurve(geom)
        elif isinstance(geom, rg.Surface):
            gOut = sc.doc.Objects.AddSurface(geom)
        elif isinstance(geom, rg.Point3d):
            gOut = sc.doc.Objects.AddPoint(geom)
        elif isinstance(geom, rg.Plane):
            intrvl = rg.Interval(-sc.doc.ModelAbsoluteTolerance*1000.0, sc.doc.ModelAbsoluteTolerance*1000.0)
            psrf = rg.PlaneSurface(geom, intrvl, intrvl)
            gOut = sc.doc.Objects.AddSurface(psrf)
        else:
            raise ValueError("Method to add {} missing from addGeoms.".format(geom))
    if bRedraw: sc.doc.Views.Redraw()
    return gOut


def getInput():
    """
    Get curve and parameter with optional input.
    """
    
    go = ri.Custom.GetObject()

    go.SetCommandPrompt("Select 2 curves near their ends to match")

    go.GeometryFilter = Rhino.DocObjects.ObjectType.Curve

    go.OneByOnePostSelect = True
    go.DisablePreSelect()

    go.AcceptNumber(True, acceptZero=True)

    idxs_Opts = {}
    def addOption(key): idxs_Opts[key] = Opts.addOption(go, key)

    while True:
        go.ClearCommandOptions()
        idxs_Opts.clear()

        addOption('iContinuity')
        addOption('fAngleTol')
        addOption('bSkipIfAlreadyAtContinuity')
        addOption('iPreserveOtherEnd')
        addOption('bLimitCrvDev')
        if Opts.values['bLimitCrvDev']: addOption('fDevTol')
        if Opts.values['iContinuity'] in (0, 1):
            addOption('bMaximizeMinRadius')
        addOption('bModOnly1stPicked')
        addOption('bDeformLines')
        addOption('bRebuildRationals')
        addOption('bReplace')
        addOption('bEcho')
        addOption('bDebug')

        res = go.GetMultiple(minimumNumber=2, maximumNumber=2)

        if res == ri.GetResult.Cancel:
            go.Dispose()
            return

        if res == ri.GetResult.Object:
            objrefs = go.Objects()
            go.Dispose()
            return objrefs

        if res == ri.GetResult.Number:
            if int(go.Number()) in range(Enum.GetValues(rg.BlendContinuity).Count):
                key = 'iContinuity'
                Opts.riOpts[key].CurrentValue = int(go.Number())
                Opts.setValue(key)
                continue

            if go.Number() > 2.0:
                print("Numeric input, {}, was ignored.".format(go.Number()))
                continue

            key = 'fDevTol'
            Opts.riOpts[key].CurrentValue = go.Number()
            Opts.setValue(key)
            continue

        # An option was selected.
        for key in idxs_Opts:
            if go.Option().Index == idxs_Opts[key]:
                Opts.setValue(key, go.Option().CurrentListOptionIndex)
                break


def getMaximumDeviation(rgCrvA, rgCrvB):
    rv = rg.Curve.GetDistancesBetweenCurves(
        rgCrvA,
        rgCrvB,
        tolerance=0.1*sc.doc.ModelAbsoluteTolerance)
    if rv[0]:
        return rv[1]


def _doCrvsMatchWithinDistDev(cA, cB, fDevTol):
    if fDevTol == 0.0:
        # 0.0 is the magic value that means to ignore the tolerance.
        return True
    if fDevTol is None:
        print("PARAMETER WARNING: In this case, fDevTol should probably be 0.0, not None.")
        return True

    fDev = getMaximumDeviation(cA, cB)
    if fDev is None:
        print("Curve is not acceptable because its deviation cannot be determined.")
        return False
    elif fDev > fDevTol:
        print("Curve is not acceptable because deviation would be {}.".format(
            formatDistance(fDev)))
        return False
    return True


def formatDistance(fDistance):
    if fDistance is None:
        return "(None)"
    if fDistance == Rhino.RhinoMath.UnsetValue:
        return "(Infinite)"
    if fDistance < 10.0**(-(sc.doc.DistanceDisplayPrecision-3)):
        return "{:.2e}".format(fDistance)
    return "{:.{}f}".format(fDistance, sc.doc.ModelDistanceDisplayPrecision)


def _rebuildRationalCurve(crv, fDevTol=-1.0):
    if not crv.IsRational:
        return

    if crv.Degree <= 3:
        degree = 3
    degree = 3 if crv.Degree < 3 else crv.Degree

    if fDevTol < 0.0:
        calc_fDev = sc.doc.ModelAbsoluteTolerance

    if fDevTol == 0.0:
        # Create Bezier.
        rv = crv.Rebuild(
            pointCount=degree+1,
            degree=degree,
            preserveTangents=True)
        return rv

    if degree >= 5:
        iPreserveEndG = 2
    elif degree >= 3:
        iPreserveEndG = 1
    else:
        iPreserveEndG = 0
    rv = spb_RebuildCrvUniform.findRebuild(
        crv,
        fDevTol=0.5*fDevTol,
        iDegree=degree,
        iPreserveEndG=iPreserveEndG,
        bFurtherTranslateCps=True,
        iMinCpCt=None,
        iMaxCpCt=40,
        bDebug=False,
        )
    if rv[0] is not None:
        return rv[0]


def _areCurvesAlreadyAtDesiredContinuity(rgCurveA, rgCurveB, bT1WorkEnd_A, bT1WorkEnd_B, iContinuity, fAngleTol_Deg, bEcho=True, bDebug=False):
    """
    """

    nc0_A = rgCurveA.ToNurbsCurve()
    if bT1WorkEnd_A:
        t_WorkEnd_A = nc0_A.Domain.T1
        crvEvalSide_A = rg.CurveEvaluationSide.Below
        idxCp_Pos_A = nc0_A.Points.Count - 1
        idxCp_Tan_A = nc0_A.Points.Count - 2
    else:
        t_WorkEnd_A = nc0_A.Domain.T0
        crvEvalSide_A = rg.CurveEvaluationSide.Above
        idxCp_Pos_A = 0
        idxCp_Tan_A = 1

    nc0_B = rgCurveB.ToNurbsCurve()
    if bT1WorkEnd_B:
        t_WorkEnd_B = nc0_B.Domain.T1
        crvEvalSide_B = rg.CurveEvaluationSide.Below
        idxCp_Pos_B = nc0_B.Points.Count - 1
        idxCp_Tan_B = nc0_B.Points.Count - 2
    else:
        t_WorkEnd_B = nc0_B.Domain.T0
        crvEvalSide_B = rg.CurveEvaluationSide.Above
        idxCp_Pos_B = 0
        idxCp_Tan_B = 1

    rv = spb_GCon.processCurves(
            nc0_A,
            nc0_B,
            bEvalT1End_A=bT1WorkEnd_A,
            bEvalT1End_B=bT1WorkEnd_B,
            fDistTol=Rhino.RhinoMath.ZeroTolerance,
            fAngleTol_Vector_Deg=fAngleTol_Deg,
            bAlignCrvDirs=True,
            bDebug=bDebug,
    )
    if not rv:
        print("Error in obtaining data from spb_GCon.processCurves.")
        return None, ""
    iContinuity0_G, iContinuity0_C, sContinuityDescr = rv
    if bDebug:
        print(sContinuityDescr)
        sEval='iContinuity'; print(sEval+': ',eval(sEval))

    if bEcho:
        s = "Starting continuity: G{}/C{}".format(iContinuity0_G, iContinuity0_C)
    if iContinuity == 0:
        if iContinuity0_G:
            if bEcho:
                s += "  Curves' endpoints already meet at G{} continuity.".format(
                        iContinuity0_G)
                print(s)
            nc0_A.Dispose()
            nc0_B.Dispose()
            return True
    elif iContinuity == 1:
        if iContinuity0_G >= 1:
            if bEcho:
                s += "  Curves' endpoints already meet at G{} continuity.".format(
                        iContinuity0_G)
                print(s)
            nc0_A.Dispose()
            nc0_B.Dispose()
            return True
    elif iContinuity == 2:
        if iContinuity0_G >= 2:
            if bEcho:
                s += "  Curves' endpoints already meet at G{} continuity.".format(
                        iContinuity0_G)
                print(s)
            nc0_A.Dispose()
            nc0_B.Dispose()
            return True

    if bEcho: print(s)

    nc0_A.Dispose()
    nc0_B.Dispose()

    return False


def _extendCrvsToIntersection(rgCrvA, rgCrvB, bT1WorkEnd_A, bT1WorkEnd_B):
    curveEnd_A = rg.CurveEnd.End if bT1WorkEnd_A else rg.CurveEnd.Start
    curveEnd_B = rg.CurveEnd.End if bT1WorkEnd_B else rg.CurveEnd.Start

    # Obtain perpendicular frames at the working ends
    bSuccessA, planeA = rgCrvA.PerpendicularFrameAt(rgCrvA.Domain.T1 if bT1WorkEnd_A else rgCrvA.Domain.T0)
    bSuccessB, planeB = rgCrvB.PerpendicularFrameAt(rgCrvB.Domain.T1 if bT1WorkEnd_B else rgCrvB.Domain.T0)
    
    if not (bSuccessA and bSuccessB): return None

    fDistBetweenEnds = planeA.Origin.DistanceTo(planeB.Origin)
    interval = rg.Interval(-1.0 * fDistBetweenEnds, 1.0 * fDistBetweenEnds)

    # Create intersection planes
    psA = rg.PlaneSurface(planeB, xExtents=interval, yExtents=interval)
    psB = rg.PlaneSurface(planeA, xExtents=interval, yExtents=interval)

    # Attempt to extend
    crvA_Ext = rgCrvA.Extend(side=curveEnd_A, style=rg.CurveExtensionStyle.Smooth, geometry=(psA,))
    crvB_Ext = rgCrvB.Extend(side=curveEnd_B, style=rg.CurveExtensionStyle.Smooth, geometry=(psB,))

    if crvA_Ext and crvB_Ext:
        return crvA_Ext, crvB_Ext
    return None


def createNurbsCurves(rgCurveA, rgCurveB, bT1WorkEnd_A, bT1WorkEnd_B, bModifyA, bModifyB, iContinuity=1, **kwargs):
    """
    Parameters:
        rgCurveA
        rgCurveB
        bT1WorkEnd_A
        bT1WorkEnd_B
        bModifyA: If both bModifyA and bModifyB are False, will return the curve with less deviation result.
        bModifyB: (See bModifyA.)
        iContinuity

    Returns:
        Success (One of the following):
            rg.NurbsCurve, rg.NurbsCurve
            rg.NurbsCurve, None
            None, rg.NurbsCurve
        Fail: None
    """


    def getOpt(key): return kwargs[key] if key in kwargs else Opts.values[key]

    fAngleTol_Deg = getOpt('fAngleTol')
    bSkipIfAlreadyAtContinuity = getOpt('bSkipIfAlreadyAtContinuity')
    iPreserveOtherEnd = getOpt('iPreserveOtherEnd')
    fDevTol = getOpt('fDevTol')
    bMaximizeMinRadius = getOpt('bMaximizeMinRadius')
    bDeformLines = getOpt('bDeformLines')
    bRebuildRationals = getOpt('bRebuildRationals')
    bEcho = getOpt('bEcho')
    bDebug = getOpt('bDebug')


    if not bModifyA and not bModifyB:
        print("Neither curve is supposed to be modified.")
        return

    rgCurveA_In = rgCurveA
    rgCurveB_In = rgCurveB
    ncA_In = rgCurveA_In.ToNurbsCurve()
    ncB_In = rgCurveB_In.ToNurbsCurve()
    ncA_WIP = ncA_In.DuplicateCurve()
    ncB_WIP = ncB_In.DuplicateCurve()

    def createForBothCurves(rgCurveA, rgCurveB, bT1WorkEnd_A, bT1WorkEnd_B):
        """
        Returns on success: (rg.NurbsCurve, rg.NurbsCurve)
        Returns on fail: None
        """

        c0_A = rgCurveA
        c0_B = rgCurveB
        c0s = [rgCurveA, rgCurveB]
        bT1WorkEnds = bT1WorkEnd_A, bT1WorkEnd_B

        ncs_PreMatch = [c0_A.ToNurbsCurve(), c0_B.ToNurbsCurve()]

        if bRebuildRationals:
            for i in 0,1:
                rv = _rebuildRationalCurve(ncs_PreMatch[i], fDevTol=fDevTol)
                if rv:
                    ncs_PreMatch[i].Dispose()
                    ncs_PreMatch[i] = rv

        nc_A_PreMatch = ncs_PreMatch[0]
        if bT1WorkEnd_A:
            t_WorkEnd_A = nc_A_PreMatch.Domain.T1
            crvEvalSide_A = rg.CurveEvaluationSide.Below
            idxCp_Pos_A = nc_A_PreMatch.Points.Count - 1
            idxCp_Tan_A = nc_A_PreMatch.Points.Count - 2
            idxCp_Crv_A = nc_A_PreMatch.Points.Count - 3
        else:
            t_WorkEnd_A = nc_A_PreMatch.Domain.T0
            crvEvalSide_A = rg.CurveEvaluationSide.Above
            idxCp_Pos_A = 0
            idxCp_Tan_A = 1
            idxCp_Crv_A = 2

        nc_B_PreMatch = ncs_PreMatch[1]
        if bT1WorkEnd_B:
            t_WorkEnd_B = nc_B_PreMatch.Domain.T1
            crvEvalSide_B = rg.CurveEvaluationSide.Below
            idxCp_Pos_B = nc_B_PreMatch.Points.Count - 1
            idxCp_Tan_B = nc_B_PreMatch.Points.Count - 2
            idxCp_Crv_B = nc_B_PreMatch.Points.Count - 3
        else:
            t_WorkEnd_B = nc_B_PreMatch.Domain.T0
            crvEvalSide_B = rg.CurveEvaluationSide.Above
            idxCp_Pos_B = 0
            idxCp_Tan_B = 1
            idxCp_Crv_B = 2


        # (PC to maintain condition type at opposite end of curve) + (PC to modify working side of curve), where PC is "required min. point count".
        iCt_Cp_MinNeeded = iPreserveOtherEnd + iContinuity + 1

        nc_WIP_A = None
        nc_WIP_B = None


        if bDeformLines:
            for i in 0,1:
                if ncs_PreMatch[i].Points.Count < iCt_Cp_MinNeeded:
                    if ncs_PreMatch[i].Points.Count == 2:
                        ts = ncs_PreMatch[i].DivideByCount(
                            segmentCount=iCt_Cp_MinNeeded-1,
                            includeEnds=True)
                        rv = rg.NurbsCurve.Create(
                            periodic=False,
                            degree=3,
                            points=[ncs_PreMatch[i].PointAt(t) for t in ts])
                        ncs_PreMatch[i].Dispose()
                        ncs_PreMatch[i] = rv
            nc_A_PreMatch = ncs_PreMatch[0]
            nc_B_PreMatch = ncs_PreMatch[1]


        if (
                nc_A_PreMatch.Points.Count < iCt_Cp_MinNeeded
                and
                nc_B_PreMatch.Points.Count < iCt_Cp_MinNeeded
        ):
            print("Neither curve has enough control points for this continuity modification.")
            for i in 0,1:
                if ncs_PreMatch[i] is not None: ncs_PreMatch[i].Dispose()
            return
        elif nc_A_PreMatch.Points.Count < iCt_Cp_MinNeeded:
            print("Curve A doesn't have enough control points for this continuity modification.")
            for i in 0,1:
                if ncs_PreMatch[i] is not None: ncs_PreMatch[i].Dispose()
            return
        elif nc_B_PreMatch.Points.Count < iCt_Cp_MinNeeded:
            print("Curve B doesn't have enough control points for this continuity modification.")
            for i in 0,1:
                if ncs_PreMatch[i] is not None: ncs_PreMatch[i].Dispose()
            return

        nc_WIP_A = nc_A_PreMatch.Duplicate()
        nc_WIP_B = nc_B_PreMatch.Duplicate()


        # First, modify position.
        pt_Average = (0.5 * nc_WIP_A.Points[idxCp_Pos_A].Location +
                      0.5 * nc_WIP_B.Points[idxCp_Pos_B].Location)
        if nc_WIP_A.Points[idxCp_Pos_A] != pt_Average:
            nc_WIP_A.Points[idxCp_Pos_A] = pt_Average
            nc_WIP_B.Points[idxCp_Pos_B] = pt_Average


        nc_WIPs = [nc_WIP_A, nc_WIP_B]

        if not (
            _doCrvsMatchWithinDistDev(nc_WIPs[0], ncA_In, fDevTol=fDevTol) and
            _doCrvsMatchWithinDistDev(nc_WIPs[1], ncB_In, fDevTol=fDevTol)
        ):
            ncs_PreMatch[0].Dispose()
            ncs_PreMatch[1].Dispose()
            nc_WIPs[0].Dispose()
            nc_WIPs[1].Dispose()
            return


        # Determine tangent vector(s).
        vectTan_A1 = nc_A_PreMatch.TangentAt(t_WorkEnd_A)
        vectTan_B1 = nc_B_PreMatch.TangentAt(t_WorkEnd_B)
        if bT1WorkEnd_A == bT1WorkEnd_B:
            vectTan_Target_B = (0.5 * -vectTan_A1) + (0.5 * vectTan_B1)
            vectTan_Target_A = -vectTan_Target_B
        else:
            vectTan_Target_A = (0.5 * vectTan_A1) + (0.5 * vectTan_B1)
            vectTan_Target_B = vectTan_Target_A


        # Modify tangency.
        if iContinuity >= 1:
            # For G1.
            bEndConditionSet_A = nc_WIP_A.SetEndCondition(
                    bSetEnd=bT1WorkEnd_A,
                    continuity=rg.NurbsCurve.NurbsCurveEndConditionType.Tangency,
                    point=pt_Average,
                    tangent=vectTan_Target_A)
            bEndConditionSet_B = nc_WIP_B.SetEndCondition(
                    bSetEnd=bT1WorkEnd_B,
                    continuity=rg.NurbsCurve.NurbsCurveEndConditionType.Tangency,
                    point=pt_Average,
                    tangent=vectTan_Target_B)

            # Deviation check.
            if not (
                _doCrvsMatchWithinDistDev(nc_WIPs[0], ncA_In, fDevTol=fDevTol) and
                _doCrvsMatchWithinDistDev(nc_WIPs[1], ncB_In, fDevTol=fDevTol)
            ):
                #addGeoms(nc_WIPs); 1/0
                ncs_PreMatch[0].Dispose()
                ncs_PreMatch[1].Dispose()
                nc_WIPs[0].Dispose()
                nc_WIPs[1].Dispose()
                return


            if bMaximizeMinRadius and iContinuity < 2:
                s = "Adjusting tangent control point spread ..."
                if bEcho: print(s)
                nc_WIPs = [nc_WIP_A.ToNurbsCurve(), nc_WIP_B.ToNurbsCurve()]
                for i in 0,1:
                    rv = spb_NurbsCrv_maximizeMinimumRadius.adjustTanCpSpread_OneEndOnly(
                            nc_WIPs[i],
                            bT1WorkEnds[i],
                            fDevTol,
                            ncs_PreMatch[i],
                            bDebug=bDebug,
                    )
                    if rv:
                        nc_WIPs[i].Dispose()
                        nc_WIPs[i] = rv[0]
                nc_WIP_A, nc_WIP_B = nc_WIPs

                # Deviation has already been checked in adjustTanCpSpread.


        if iContinuity >= 2:
            # Determine curvature vector(s).
            vectCrv_A1 = nc_A_PreMatch.CurvatureAt(t_WorkEnd_A)
            vectCrv_B1 = nc_B_PreMatch.CurvatureAt(t_WorkEnd_B)
            if bT1WorkEnd_A == bT1WorkEnd_B:
                vectCrv_Target_B = (0.5 * -vectCrv_A1) + (0.5 * vectCrv_B1)
                vectCrv_Target_A = -vectCrv_Target_B
            else:
                vectCrv_Target_A = vectCrv_Target_B = (0.5 * vectCrv_A1) + (0.5 * vectCrv_B1)


            bEndConditionSet_A = nc_WIP_A.SetEndCondition(
                    bSetEnd=bT1WorkEnd_A,
                    continuity=rg.NurbsCurve.NurbsCurveEndConditionType.Curvature,
                    point=pt_Average,
                    tangent=vectTan_Target_A,
                    curvature=vectCrv_Target_A)
            bEndConditionSet_B = nc_WIP_B.SetEndCondition(
                    bSetEnd=bT1WorkEnd_B,
                    continuity=rg.NurbsCurve.NurbsCurveEndConditionType.Curvature,
                    point=pt_Average,
                    tangent=vectTan_Target_B,
                    curvature=vectCrv_Target_B)

        # Deviation check.
        if not (
            _doCrvsMatchWithinDistDev(nc_WIPs[0], ncA_In, fDevTol=fDevTol) and
            _doCrvsMatchWithinDistDev(nc_WIPs[1], ncB_In, fDevTol=fDevTol)
        ):
            ncs_PreMatch[0].Dispose()
            ncs_PreMatch[1].Dispose()
            nc_WIPs[0].Dispose()
            nc_WIPs[1].Dispose()
            return

        # Curve is within tolerance.
        devA = getMaximumDeviation(ncA_In, nc_WIPs[0])
        devB = getMaximumDeviation(ncB_In, nc_WIPs[1])
        max_dev = max(devA, devB)

        for i in 0,1:
            nc_Original = ncA_In if i == 0 else ncA_In
            if nc_WIPs[i].EpsilonEquals(nc_Original, Rhino.RhinoMath.ZeroTolerance):
                print("Curve was not modified.")
                ncs_PreMatch[0].Dispose()
                ncs_PreMatch[1].Dispose()
                nc_WIPs[0].Dispose()
                nc_WIPs[1].Dispose()
                return

        ncs_PreMatch[0].Dispose()
        ncs_PreMatch[1].Dispose()

        return nc_WIPs[0], nc_WIPs[1], max_dev


    def createForOneCurve(rgCurve_One, rgCurve_Ref, rgCurve_One_In, bT1WorkEnd_One, bT1WorkEnd_Ref):
        """
        Parameters:
            rgCurve_One: For which to create a new curve.
            rgCurve_Ref: Reference.
        Returns:
            Single NurbsCurve on success.
            None on fail.
        """
        
        kwargs_reviewDuringDebug = kwargs

        ncOne_PreMatch = rgCurve_One.ToNurbsCurve()


        # (PC to maintain condition type at opposite end of curve) + (PC to modify working side of curve), where PC is "required min. point count".
        iCt_Cp_MinNeeded = iPreserveOtherEnd + iContinuity + 1


        if bDeformLines:
            if ncOne_PreMatch.Points.Count < iCt_Cp_MinNeeded:
                if ncOne_PreMatch.Points.Count == 2:
                    ts = ncOne_PreMatch.DivideByCount(
                        segmentCount=iCt_Cp_MinNeeded-1,
                        includeEnds=True)
                    rv = rg.NurbsCurve.Create(
                        periodic=False,
                        degree=3,
                        points=[ncOne_PreMatch.PointAt(t) for t in ts])
                    ncOne_PreMatch.Dispose()
                    ncOne_PreMatch = rv


        if bRebuildRationals and ncOne_PreMatch.IsRational:
            rv = _rebuildRationalCurve(ncOne_PreMatch, fDevTol=fDevTol)
            if rv:
                ncOne_PreMatch.Dispose()
                ncOne_PreMatch = rv
            else:
                print("Rational curve was not rebuilt.")
                return


        if bT1WorkEnd_One:
            t_WorkEnd_One = ncOne_PreMatch.Domain.T1
            crvEvalSide_One = rg.CurveEvaluationSide.Below
            idxCp_Pos_One = ncOne_PreMatch.Points.Count - 1
            idxCp_Tan_One = ncOne_PreMatch.Points.Count - 2
            idxCp_Crv_One = ncOne_PreMatch.Points.Count - 3
        else:
            t_WorkEnd_One = ncOne_PreMatch.Domain.T0
            crvEvalSide_One = rg.CurveEvaluationSide.Above
            idxCp_Pos_One = 0
            idxCp_Tan_One = 1
            idxCp_Crv_One = 2
    
        nc_Ref = rgCurve_Ref.ToNurbsCurve()
        if bT1WorkEnd_Ref:
            t_WorkEnd_Ref = nc_Ref.Domain.T1
            crvEvalSide_Ref = rg.CurveEvaluationSide.Below
            idxCp_Pos_Ref = nc_Ref.Points.Count - 1
            idxCp_Tan_Ref = nc_Ref.Points.Count - 2
            idxCp_Crv_Ref = nc_Ref.Points.Count - 3
        else:
            t_WorkEnd_Ref = nc_Ref.Domain.T0
            crvEvalSide_Ref = rg.CurveEvaluationSide.Above
            idxCp_Pos_Ref = 0
            idxCp_Tan_Ref = 1
            idxCp_Crv_Ref = 2


        #vectsDerivatives_A = nc0_A.DerivativeAt(
        #        t_WorkEnd_A,
        #        derivativeCount=2,
        #        side=crvEvalSide_A)
        #print(vectsDerivatives_A[2], nc0_A.CurvatureAt(t_WorkEnd_A))

        vectsDerivatives_B = nc_Ref.DerivativeAt(
                t_WorkEnd_Ref,
                derivativeCount=2,
                side=crvEvalSide_Ref)
        #print(vectsDerivatives_B[2], nc0_B.CurvatureAt(t_WorkEnd_B))


        if ncOne_PreMatch.Points.Count < iCt_Cp_MinNeeded:
            # Testing nc_Ref.Points.Count is not a logic flaw.
            # It reports to the user whether it would pass the test
            # if it were the curve to modify.
            if nc_Ref.Points.Count < iCt_Cp_MinNeeded:
                print("Neither curve has enough control points" \
                    " for this continuity modification.")
                ncOne_PreMatch.Dispose()
                nc_Ref.Dispose()
                return
            if bEcho:
                s = "Curve A has {} control points, but needs {}.".format(
                        ncOne_PreMatch.Points.Count,
                        iCt_Cp_MinNeeded)
                if nc_Ref.Points.Count < iCt_Cp_MinNeeded:
                    s += "  Curve B also doesn't have enough."
                    if bRebuildRationals and nc_Ref.IsRational:
                        s += ", but unrationalization was not performed on rational B yet."
                    else:
                        s += "."
                else:
                    s += ", but Curve B does."
                print(s)
            ncOne_PreMatch.Dispose()
            nc_Ref.Dispose()
            return


        def createForCurvature():
            rgNurbsCrv_WIP_A = ncOne_PreMatch.Duplicate()
            vectTanForA = nc_Ref.TangentAt(t_WorkEnd_Ref)
        
            if bT1WorkEnd_One == bT1WorkEnd_Ref:
                bReversedTanForA = vectTanForA.Reverse()
                if bDebug: sEval='bReversedTanForA'; print(sEval+': ',eval(sEval))

            bEndConditionSet_A = rgNurbsCrv_WIP_A.SetEndCondition(
                    bSetEnd=bT1WorkEnd_One,
                    continuity=rg.NurbsCurve.NurbsCurveEndConditionType.Curvature,
                    point=nc_Ref.PointAtEnd if bT1WorkEnd_Ref else nc_Ref.PointAtStart,
                    tangent=vectTanForA,
                    curvature=nc_Ref.CurvatureAt(t_WorkEnd_Ref))
            return [rgNurbsCrv_WIP_A]


        def createForTangency():
            ncs = []

            #
            # Version: Move tangency control point to closest point inline with
            # tangency line of Curve B.
            ncs.append(ncOne_PreMatch.Duplicate())

            # First, modify the end control point's position.
            if ncs[-1].Points[idxCp_Pos_One] != nc_Ref.Points[idxCp_Pos_Ref]:
                ncs[-1].Points[idxCp_Pos_One] = nc_Ref.Points[idxCp_Pos_Ref]

            # Now, modify the tangent (second from end) control point's position
            # to be inline with the 2 end ones of Curve B.
            # Cannot modify the ControlPoint Location directly.  Use SetPoint instead.
            line = rg.Line(
                    nc_Ref.Points[idxCp_Pos_Ref].Location,
                    nc_Ref.Points[idxCp_Tan_Ref].Location)
            pt_Target = line.ClosestPoint(
                    ncs[-1].Points[idxCp_Tan_One].Location,
                    limitToFiniteSegment=False)
            ncs[-1].Points.SetPoint(idxCp_Tan_One, pt_Target)
            #sc.doc.Objects.AddCurve(ncs[-1]); sc.doc.Views.Redraw(); return
            #

            #
            # Version: Using NurbsCurve.SetEndCondition.
            ncs.append(ncOne_PreMatch.Duplicate())

            vectTanForA = nc_Ref.TangentAt(t_WorkEnd_Ref)
            if bT1WorkEnd_One == bT1WorkEnd_Ref:
                bReversedTanForA = vectTanForA.Reverse()
                if bDebug: sEval='bReversedTanForA'; print(sEval+': ',eval(sEval))
            
            bEndConditionSet_A = ncs[-1].SetEndCondition(
                    bSetEnd=bT1WorkEnd_One,
                    continuity=rg.NurbsCurve.NurbsCurveEndConditionType.Tangency,
                    point=nc_Ref.PointAtEnd if bT1WorkEnd_Ref else nc_Ref.PointAtStart,
                    tangent=vectTanForA)
            #sc.doc.Objects.AddCurve(ncs[-1]); sc.doc.Views.Redraw(); return
            #

            return ncs


        def createForPosition():
            ncs = []

            # Version: Move only end control point.
            ncs.append(ncOne_PreMatch.Duplicate())
            ncs[-1].Points[idxCp_Pos_One] = nc_Ref.Points[idxCp_Pos_Ref]

            #fRadius_Min_MoveEndCp = spb_Crv_radiusMinima.getMinimumRadius(ncs[-1])

            # Version: Using Curve.SetStartPoint / SetEndPoint method.
            ncs.append(ncOne_PreMatch.Duplicate())
            if bT1WorkEnd_One:
                ncs[-1].SetEndPoint(nc_Ref.Points[idxCp_Pos_Ref].Location)
            else:
                ncs[-1].SetStartPoint(nc_Ref.Points[idxCp_Pos_Ref].Location)

            #fRadius_Min_RcSet = spb_Crv_radiusMinima.getMinimumRadius(ncs[-1])

            #if fRadius_Min_MoveEndCp >= fRadius_Min_RcSet:
            #    print("Moving just the end control point produces a result with" \
            #        " minimum radius >= that from Curve.SetStartPoint/SetEndPoint.")

            return ncs


        if iContinuity == 2:
            ncs = createForCurvature()
        elif iContinuity == 1:
            ncs = createForTangency()
        elif iContinuity == 0:
            ncs = createForPosition()

        if not ncs:
            ncOne_PreMatch.Dispose()
            nc_Ref.Dispose()
            return

        #for nc in ncs: sc.doc.Objects.AddCurve(nc)
        #sc.doc.Views.Redraw()

        if bEcho: print("{} curves initially generated.".format(len(ncs)))

        if bMaximizeMinRadius:
            s = "Adjusting tangent control point spread ..."
            if bEcho: print(s) #Rhino.RhinoApp.CommandPrompt = s
            nc_MaxMinRads = []
            for nc in ncs:
                rv = spb_NurbsCrv_maximizeMinimumRadius.adjustTanCpSpread_OneEndOnly(
                        nc,
                        bT1WorkEnd_One,
                        fDevTol,
                        ncOne_PreMatch,
                        bDebug=bDebug,
                )
                #sc.doc.Objects.AddCurve(nc); sc.doc.Views.Redraw()
                if rv[0]: nc_MaxMinRads.append(rv[0])

            ncs.extend(nc_MaxMinRads)
            if bDebug: sEval='len(ncs)'; print(sEval+': ',eval(sEval))

        curve_data = [] # List of tuples: (curve, deviation, min_radius)
        for nc in ncs:
            dev = getMaximumDeviation(rgCurve_One_In, nc)
            min_rad = spb_Crv_radiusMinima.getMinimumRadius(nc)
            curve_data.append((nc, dev, min_rad))
            
        # Re-inserted diagnostic check for G0
        if iContinuity == 0 and len(curve_data) >= 2:
            if curve_data[0][2] >= curve_data[1][2]:
                print("Moving just the end control point produces a result with minimum radius >= that from Curve.SetStartPoint/SetEndPoint.")
                
        if bDebug: 
            print("devs:", [d[1] for d in curve_data])
            print("minRadii:", [d[2] for d in curve_data])

        passing_data = [] # Will hold tuples of (curve, deviation, min_radius) that pass tolerance

        # Eliminate those curve which do not fall within the deviation tolerance, if any.
        for nc, dev, min_rad in curve_data:
            if dev is None:
                # Bad curve.
                nc.Dispose()
                continue
            elif fDevTol == 0.0:
                # There is no set deviation tolerance, so the curve passes!
                pass
            elif fDevTol is None:
                # All deviations except None will pass.
                print("PARAMETER WARNING: In this case, fDevTol should probably be 0.0, not None.")
                pass
            elif dev > fDevTol:
                nc.Dispose()
                continue

            passing_data.append((nc, dev, min_rad))

        if not passing_data:
            # Extract lists for printing the failure message
            all_devs = [d[1] for d in curve_data]
            all_rads = [d[2] for d in curve_data]
            
            min_dev = min(d for d in all_devs if d is not None)
            idx_minDev = all_devs.index(min_dev)
            max_minRad = max(all_rads)
            idx_max_minRad = all_rads.index(max_minRad)

            s  = "No curves pass tolerances.  In set of curves,"
            s += "\nMinimumDev:{}".format(formatDistance(min_dev))
            s += " with MinRadius:{}".format(formatDistance(all_rads[idx_minDev]))
            s += "\nMaxMinRadius:{}".format(formatDistance(max_minRad))
            s += " with Dev:{}".format(formatDistance(all_devs[idx_max_minRad]))
            print(s)

            ncOne_PreMatch.Dispose()
            nc_Ref.Dispose()
            return

        if len(passing_data) == 1:
            ncOne_PreMatch.Dispose()
            nc_Ref.Dispose()
            return passing_data[0][0], passing_data[0][1] # Return: nc, dev


        abs_tol = sc.doc.ModelAbsoluteTolerance

        if bMaximizeMinRadius:
            # Primary: Maximize Radius. Secondary: Minimize Deviation.
            rad_band = 10.0 * abs_tol
            max_rad = max(d[2] for d in passing_data)
            
            # Filter candidates within the practical radius range
            top_tier = [d for d in passing_data if d[2] >= max_rad - rad_band]
            
            # Among the top tier, find the one with the smallest deviation
            winning_data = min(top_tier, key=lambda x: x[1])
            idx_Winner = passing_data.index(winning_data)
        else:
            # Primary: Minimize Deviation. Secondary: Maximize Radius.
            dev_band = 0.1 * abs_tol
            min_dev = min(d[1] for d in passing_data)
            
            # Filter candidates within the practical deviation range
            top_tier = [d for d in passing_data if d[1] <= min_dev + dev_band]
            
            # Among the top tier, find the one with the largest minimum radius
            winning_data = max(top_tier, key=lambda x: x[2])
            idx_Winner = passing_data.index(winning_data)

        winning_nc, winning_dev, winning_rad = passing_data[idx_Winner]

        for idx, data in enumerate(passing_data):
            if idx != idx_Winner:
                data[0].Dispose()

        if winning_nc.EpsilonEquals(rgCurve_One_In, Rhino.RhinoMath.ZeroTolerance):
            if bDebug:
                print("New curve is within {} of old. The curve will not be modified.".format(Rhino.RhinoMath.ZeroTolerance))
            ncOne_PreMatch.Dispose()
            nc_Ref.Dispose()
            winning_nc.Dispose()
            return

        ncOne_PreMatch.Dispose()
        nc_Ref.Dispose()

        return winning_nc, winning_dev


    def createNcWithLessDevResult(rgCurveA, rgCurveB, bT1WorkEnd_A, bT1WorkEnd_B):
        """
        Returns on success:
            (NurbsCurve, NurbsCurve), (NurbsCurve, None), or (None, NurbsCurve)
        Returns on fail: None
        """

        c0_A = rgCurveA
        c0_B = rgCurveB


        ncs_Both = createForBothCurves(
            rgCurveA=rgCurveA,
            rgCurveB=rgCurveB,
            bT1WorkEnd_A=bT1WorkEnd_A,
            bT1WorkEnd_B=bT1WorkEnd_B,
            )

        ncA_Alone = createForOneCurve(
            rgCurve_One=c0_A,
            rgCurve_Ref=c0_B,
            rgCurve_One_In=ncA_In,
            bT1WorkEnd_One=bT1WorkEnd_A,
            bT1WorkEnd_Ref=bT1WorkEnd_B,
            )

        ncB_Alone = createForOneCurve(
            rgCurve_One=c0_B,
            rgCurve_Ref=c0_A,
            rgCurve_One_In=ncB_In,
            bT1WorkEnd_One=bT1WorkEnd_B,
            bT1WorkEnd_Ref=bT1WorkEnd_A,
            )


        if not any((ncA_Alone, ncB_Alone, ncs_Both)):
            if bDebug: print("No curve could be created (within deviation?).")
            return

        if ncs_Both and (not ncA_Alone) and (not ncB_Alone):
            return ncs_Both[0], ncs_Both[1]

        if ncA_Alone and (not ncB_Alone) and (not ncs_Both):
            if bDebug:
                print("Curve could only be created for A (Deviation:{}).".format(formatDistance(ncA_Alone[1])))
            return ncA_Alone[0], None

        if ncB_Alone and (not ncA_Alone) and (not ncs_Both):
            if bDebug:
                devB = getMaximumDeviation(c0_B, ncB_Alone)
                print("Curve could only be created for B (Deviation:{}).".format(formatDistance(ncB_Alone[1])))
            return None, ncB_Alone[0]


        # There are 2 or 3 sets of results.

        devA_Alone = ncA_Alone[1] if ncA_Alone else None
        devB_Alone = ncB_Alone[1] if ncB_Alone else None
        devs_Both_Max = ncs_Both[2] if ncs_Both else None

        devs = [devA_Alone, devB_Alone, devs_Both_Max]
        dev_min = min(_ for _ in devs if _ is not None)

        if bDebug:
            print("devA_Alone: {}".format(devA_Alone))
            print("devB_Alone: {}".format(devB_Alone))
            print("devs_Both_Max: {}".format(devs_Both_Max))

        idx_dev_min = devs.index(dev_min)

        if idx_dev_min == 0:
            if ncB_Alone: ncB_Alone[0].Dispose()
            if ncs_Both: ncs_Both[0].Dispose(), ncs_Both[1].Dispose()
            return ncA_Alone[0], None

        if idx_dev_min == 1:
            if ncA_Alone: ncA_Alone[0].Dispose()
            if ncs_Both: ncs_Both[0].Dispose(), ncs_Both[1].Dispose()
            return None, ncB_Alone[0]

        if idx_dev_min == 2:
            if ncA_Alone: ncA_Alone[0].Dispose()
            if ncB_Alone: ncB_Alone[0].Dispose()
            return ncs_Both[0], ncs_Both[1]


    if bSkipIfAlreadyAtContinuity:
        if _areCurvesAlreadyAtDesiredContinuity(
            rgCurveA=ncA_WIP,
            rgCurveB=ncB_WIP,
            bT1WorkEnd_A=bT1WorkEnd_A,
            bT1WorkEnd_B=bT1WorkEnd_B,
            iContinuity=iContinuity,
            fAngleTol_Deg=fAngleTol_Deg,
            bEcho=bEcho,
            bDebug=bDebug
        ):
            return


    if bModifyA and not bModifyB:
        if bDebug: print("Modifying A and not B ...")
        rv = createForOneCurve(
            rgCurve_One=ncA_WIP,
            rgCurve_Ref=ncB_WIP,
            rgCurve_One_In=ncA_In,
            bT1WorkEnd_One=bT1WorkEnd_A,
            bT1WorkEnd_Ref=bT1WorkEnd_B,
            )
        if rv is None:
            return
        return rv[0], None
    elif not bModifyA and bModifyB:
        if bDebug: print("Modifying B and not A ...")
        rv = createForOneCurve(
            rgCurve_One=ncB_WIP,
            rgCurve_Ref=ncA_WIP,
            rgCurve_One_In=ncB_In,
            bT1WorkEnd_One=bT1WorkEnd_B,
            bT1WorkEnd_Ref=bT1WorkEnd_A,
            )
        if rv is None:
            return
        return None, rv[0]
    else:
        # not bModifyA and not bModifyB
        if bDebug: print("Will look for result with less deviation ...")
        rv = createNcWithLessDevResult(
            rgCurveA=ncA_WIP,
            rgCurveB=ncB_WIP,
            bT1WorkEnd_A=bT1WorkEnd_A,
            bT1WorkEnd_B=bT1WorkEnd_B,
            )
        if rv is None:
            if bDebug:
                print("None from createNcWithLessDevResult.")
            return
        return rv


def processCurveObjects(objrefs, iContinuity=1, **kwargs):

    def getOpt(key): return kwargs[key] if key in kwargs else Opts.values[key]

    fAngleTol_Deg = getOpt('fAngleTol')
    bSkipIfAlreadyAtContinuity = getOpt('bSkipIfAlreadyAtContinuity')
    iPreserveOtherEnd = getOpt('iPreserveOtherEnd')
    fDevTol = getOpt('fDevTol')
    bMaximizeMinRadius = getOpt('bMaximizeMinRadius')
    bModOnly1stPicked = getOpt('bModOnly1stPicked')
    bDeformLines = getOpt('bDeformLines')
    bRebuildRationals = getOpt('bRebuildRationals')
    bReplace = getOpt('bReplace')
    bEcho = getOpt('bEcho')
    bDebug = getOpt('bDebug')
    
    if bDebug:
        for key in kwargs: print(key, kwargs[key])

    gCrv0_A = objrefs[0].ObjectId
    c0_A = objrefs[0].Curve()
    
    if not bRebuildRationals:
        if isinstance(c0_A, rg.ArcCurve):
            print("ArcCurve skipped.")
            c0_A.Dispose()
            return
        elif isinstance(c0_A, rg.NurbsCurve) and c0_A.IsRational and c0_A.IsArc(1e-9):
            print("Arc-shaped (within 1e-9), Rational NurbsCurve skipped.")
            c0_A.Dispose()
            return


    bSuccess, tA = c0_A.ClosestPoint(objrefs[0].SelectionPoint())
    if not bSuccess:
        c0_A.Dispose()
        return
    

    gCrv0_B = objrefs[1].ObjectId
    c0_B = objrefs[1].Curve()
    bSuccess, tB = c0_B.ClosestPoint(objrefs[1].SelectionPoint())
    if not bSuccess:
        c0_A.Dispose()
        c0_B.Dispose()
        return
    
    bT1WorkEnd_A = tA > c0_A.Domain.Mid
    bT1WorkEnd_B = tB > c0_B.Domain.Mid

    if bModOnly1stPicked:
        bModifyA = True
        bModifyB = False
    else:
        bModifyA = True
        bModifyB = True


    rv = createNurbsCurves(
        rgCurveA=c0_A,
        rgCurveB=c0_B,
        bT1WorkEnd_A=bT1WorkEnd_A,
        bT1WorkEnd_B=bT1WorkEnd_B,
        bModifyA = bModifyA,
        bModifyB = bModifyB,
        iContinuity=iContinuity,
        fAngleTol_Deg=fAngleTol_Deg,
        bSkipIfAlreadyAtContinuity=bSkipIfAlreadyAtContinuity,
        iPreserveOtherEnd=iPreserveOtherEnd,
        fDevTol=fDevTol,
        bMaximizeMinRadius=bMaximizeMinRadius,
        bDeformLines=bDeformLines,
        bRebuildRationals=bRebuildRationals,
        bEcho=bEcho,
        bDebug=bDebug,
        )

    if rv is None:
        c0_A.Dispose()
        c0_B.Dispose()
        return
    rgNurbsCrv1_A, rgNurbsCrv1_B = rv


    if rgNurbsCrv1_A is None and rgNurbsCrv1_B is None:
        print("Curve(s) within tolerance not created, so they were not modified.")

    def processResults(gCrv0_ToMod, rgCrv0_ToMod, rgNurbsCrv1):

        g1 = None

        if bReplace:
            if sc.doc.Objects.Replace(gCrv0_ToMod, rgNurbsCrv1):
                if bEcho: print("Curve was replaced.")
                g1 = gCrv0_ToMod
            else:
                g1 = None
        else:
            g1 = sc.doc.Objects.AddCurve(rgNurbsCrv1)
            if g1 == Guid.Empty: g1 = None 
            if not g1:
                if bEcho: print("Curve was added.")

        sc.doc.Views.Redraw()

        rv = spb_Crv_inflections.getInflectionParameters(rgCrv0_ToMod)
        i_Infl_Ct_Pre = len(rv) if rv else None
        rv = spb_Crv_inflections.getInflectionParameters(rgNurbsCrv1)
        i_Infl_Ct_Post = len(rv) if rv else None
        s = "InflectionCount: {} -> {}".format(i_Infl_Ct_Pre, i_Infl_Ct_Post)
    
        rv = spb_Crv_radiusMinima.getMinimumRadius(rgCrv0_ToMod)
        fRadius_Min_Original = rv if rv is not None else None
        rv = spb_Crv_radiusMinima.getMinimumRadius(rgNurbsCrv1)
        fRadius_Min_New = rv if rv is not None else None
        sRadius_Min_Original = formatDistance(fRadius_Min_Original)
        if bDebug: sEval='fRadius_Min_New'; print(sEval+': ',eval(sEval))
        sRadius_Min_New = formatDistance(fRadius_Min_New)
        #sRadius_Min_New = '{:.{}f}'.format(fRadius_Min_New, sc.doc.ModelDistanceDisplayPrecision)

        s += "    MinimumRadius: {} -> {}".format(sRadius_Min_Original, sRadius_Min_New)
    
        fDev = getMaximumDeviation(rgCrv0_ToMod, rgNurbsCrv1)
        s += "    Deviation: {}".format(formatDistance(fDev))
        print(s)

        return g1


    gs1 = []
    if rgNurbsCrv1_A:
        g1 = processResults(gCrv0_A, c0_A, rgNurbsCrv1_A)
        if g1: gs1.append(g1)
        rgNurbsCrv1_A.Dispose()
    if rgNurbsCrv1_B:
        g1 = processResults(gCrv0_B, c0_B, rgNurbsCrv1_B)
        if g1: gs1.append(g1)
        rgNurbsCrv1_B.Dispose()


    c0_A.Dispose()
    c0_B.Dispose()

    return gs1


def main():

    objrefs = getInput()
    if objrefs is None: return

    iContinuity = Opts.values['iContinuity']
    fAngleTol = Opts.values['fAngleTol']
    bSkipIfAlreadyAtContinuity = Opts.values['bSkipIfAlreadyAtContinuity']
    iPreserveOtherEnd = Opts.values['iPreserveOtherEnd']
    bLimitCrvDev = Opts.values['bLimitCrvDev']
    fDevTol = Opts.values['fDevTol']
    bMaximizeMinRadius = Opts.values['bMaximizeMinRadius']
    bModOnly1stPicked = Opts.values['bModOnly1stPicked']
    bDeformLines = Opts.values['bDeformLines']
    bRebuildRationals = Opts.values['bRebuildRationals']
    bReplace = Opts.values['bReplace']
    bEcho = Opts.values['bEcho']
    bDebug = Opts.values['bDebug']



    if not bDebug: sc.doc.Views.RedrawEnabled = False

    rv = processCurveObjects(
        objrefs,
        iContinuity=iContinuity,
        fDevTol=fDevTol if bLimitCrvDev else 0.0,
        )

    if not rv: print("No curves were modified.")

    sc.doc.Views.RedrawEnabled = True


if __name__ == '__main__': main()