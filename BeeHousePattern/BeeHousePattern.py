"""
BeeHousePattern.py
-------------------
Fusion 360 script (Python API) that creates randomly distributed holes with
a hemispherical entrance pocket on a selected planar face (front panel of an
insect house).

GEOMETRY PER POINT:
- A hemispherical pocket is cut INTO the panel (no raised boss anymore -
  real material is removed).
- A straight cylindrical bore behind it, on the same axis, reaching through
  the rest of the panel thickness.
- The bore diameter is chosen randomly per hole between HOLE_DIAMETER_MIN
  and HOLE_DIAMETER_MAX (default 5-10 mm).

DISTRIBUTION:
Random but densely packed via Poisson-disc sampling (Bridson's algorithm) -
new holes keep getting placed until there is no more room left on the face
while respecting the spacing rules. The hemispherical pockets are allowed to
overlap a bit on purpose (POCKET_OVERLAP); the actual bores themselves stay
separated by HOLE_GAP so they don't merge into each other. On top of that, a
minimum distance to the real edge of the face applies (EDGE_MARGIN).

INSTALLATION / RUNNING:
1. Fusion 360 -> UTILITIES -> ADD-INS -> "Scripts and Add-Ins" (Shift+S)
2. "Scripts" tab -> select "BeeHousePattern" -> "Run"
   (already lives in the Scripts folder: .../API/Scripts/BeeHousePattern/)
3. Click the FRONT FACE of the panel in the model when prompted.

IMPORTANT:
- All lengths are in centimeters (Fusion API standard). 1.0 cm = 10 mm.
- This part uses more advanced Fusion API functionality (TemporaryBRep-
  Manager for sphere/cylinder primitives + BaseFeature for insertion) that
  I could not test in a real Fusion environment. Please try it on a copy of
  your file first.
- If the bore ends up going FORWARD (out of the material) instead of
  BACKWARD (into the material): set FLIP_DIRECTION to True and rerun.
- Points where a valid pocket/bore can't be created for whatever reason are
  skipped automatically (try/except per point). If NO point works at all,
  the final message shows the last error traceback for diagnosis.
"""

import traceback
import random, math

try:
    import adsk.core, adsk.fusion
except ImportError:
    # Module is being imported outside of Fusion 360, e.g. for the unit tests
    # of the pure geometry/sampling functions (_point_in_face, _generate_points,
    # etc.) that don't need adsk. Anything that actually calls adsk.* (run(),
    # _insert_temp_body, ...) obviously won't work then - and the tests don't
    # call those either.
    adsk = None

# ---------------------------------------------------------------------------
# PARAMETERS - adjust here (values in cm)
# ---------------------------------------------------------------------------
HOLE_DIAMETER_MIN      = 0.5   # smallest bore diameter (5 mm)
HOLE_DIAMETER_MAX      = 1.0   # largest bore diameter (10 mm)
POCKET_EXTRA_DIAMETER  = 0.6   # pocket is this much wider than the bore

POCKET_DEPTH_RATIO = 0.5   # pocket depth relative to its opening radius.
                            # 1.0 = true hemisphere (depth = radius, old behavior),
                            # smaller = flatter/more bowl-shaped, e.g. 0.5 = half as
                            # deep as a hemisphere at the same opening width

POCKET_OVERLAP = 0.35   # how much neighboring hemispherical pockets are allowed
                         # to overlap (cm) - larger = more overlap/denser
HOLE_GAP       = 0.1    # minimum web of material between the actual bores,
                         # so they don't merge into each other despite overlapping pockets
MIN_SPACING    = 0.3    # absolute lower bound for the center-to-center distance (safety
                         # net, only kicks in if POCKET_OVERLAP/HOLE_GAP would give a smaller value)

EDGE_MARGIN = 1.0    # minimum distance of every hole center to the real edge of the face

MAX_POINTS               = None   # None = as many as fit; otherwise e.g. 30
SAMPLES_PER_ACTIVE_POINT = 60     # Poisson-disc parameter: attempts per active point
                                   # before it's considered "exhausted" (higher = more
                                   # thoroughly saturated, also finds tight leftover gaps;
                                   # Bridson's default would be 30, we use more for denser packing)
INITIAL_SEED_ATTEMPTS    = 500    # attempts to place the very first seed point
BOUNDARY_TOLERANCE       = 0.01   # accuracy of the boundary sampling (cm) for the edge check

TUNNEL_DEPTH    = 3.0     # length of the straight bore behind the pocket (generous,
                           # so it reliably reaches through the panel thickness)
FLIP_DIRECTION  = False   # True = reverse the drilling direction if it ends up
                           # going forward instead of backward (into the material)


def _get_boundary_loops(face, sketch, tolerance):
    """Reads the real boundary curves of the face and returns them as a list
    of polygons (lists of (x, y) tuples in sketch coordinates) - one polygon
    per loop (outer contour + any existing inner holes)."""
    loopsAsPolylines = []
    for loop in face.loops:
        loopPts = []
        for coEdge in loop.coEdges:
            edge = coEdge.edge
            (ok, strokePoints) = edge.evaluator.getStrokes(tolerance)
            if not ok:
                continue
            for p in strokePoints:
                sp = sketch.modelToSketchSpace(p)
                loopPts.append((sp.x, sp.y))
        if len(loopPts) >= 3:
            loopsAsPolylines.append(loopPts)
    return loopsAsPolylines


def _point_in_polygon(px, py, poly):
    inside = False
    n = len(poly)
    for i in range(n):
        x1, y1 = poly[i]
        x2, y2 = poly[(i + 1) % n]
        if (y1 > py) != (y2 > py):
            xIntersect = x1 + (py - y1) * (x2 - x1) / (y2 - y1)
            if px < xIntersect:
                inside = not inside
    return inside


def _point_in_face(px, py, loops):
    """Even-odd rule across all loops - this way any existing inner cutouts
    of the face are correctly treated as 'outside' too."""
    count = 0
    for poly in loops:
        if _point_in_polygon(px, py, poly):
            count += 1
    return (count % 2) == 1


def _dist_point_to_segment(px, py, x1, y1, x2, y2):
    dx, dy = x2 - x1, y2 - y1
    if dx == 0 and dy == 0:
        return math.hypot(px - x1, py - y1)
    t = ((px - x1) * dx + (py - y1) * dy) / (dx * dx + dy * dy)
    t = max(0.0, min(1.0, t))
    closestX, closestY = x1 + t * dx, y1 + t * dy
    return math.hypot(px - closestX, py - closestY)


def _dist_to_boundary(px, py, loops):
    minDist = float('inf')
    for poly in loops:
        n = len(poly)
        for i in range(n):
            x1, y1 = poly[i]
            x2, y2 = poly[(i + 1) % n]
            d = _dist_point_to_segment(px, py, x1, y1, x2, y2)
            if d < minDist:
                minDist = d
    return minDist


def _random_hole_radii():
    holeDiameter = random.uniform(HOLE_DIAMETER_MIN, HOLE_DIAMETER_MAX)
    holeRadius = holeDiameter / 2.0
    pocketRadius = holeRadius + POCKET_EXTRA_DIAMETER / 2.0
    return holeRadius, pocketRadius


def _required_center_distance(pocketRadiusA, holeRadiusA, pocketRadiusB, holeRadiusB):
    """Minimum distance between two hole centers: pockets are allowed to
    overlap by POCKET_OVERLAP, but the actual bores must stay separated by
    HOLE_GAP - whichever (stricter) value is larger wins, additionally
    floored by MIN_SPACING."""
    pocketReq = pocketRadiusA + pocketRadiusB - POCKET_OVERLAP
    holeReq = holeRadiusA + holeRadiusB + HOLE_GAP
    return max(pocketReq, holeReq, MIN_SPACING)


def _point_valid(cand, samples, boundaryLoops):
    cx, cy, _holeR, _pocketR = cand
    if not _point_in_face(cx, cy, boundaryLoops):
        return False
    if _dist_to_boundary(cx, cy, boundaryLoops) < EDGE_MARGIN:
        return False
    for (sx, sy, sHoleR, sPocketR) in samples:
        reqDist = _required_center_distance(cand[3], cand[2], sPocketR, sHoleR)
        if math.hypot(cx - sx, cy - sy) < reqDist:
            return False
    return True


def _generate_points(xMin, xMax, yMin, yMax, boundaryLoops):
    """Poisson-disc sampling per Bridson: grows from a seed point and keeps
    placing new points around existing ones until there's no room left
    anywhere - this saturates the face much more thoroughly than plain
    dart-throwing."""
    samples = []  # list of (x, y, holeRadius, pocketRadius)
    active = []

    for _ in range(INITIAL_SEED_ATTEMPTS):
        holeR, pocketR = _random_hole_radii()
        cand = (random.uniform(xMin, xMax), random.uniform(yMin, yMax), holeR, pocketR)
        if _point_valid(cand, samples, boundaryLoops):
            samples.append(cand)
            active.append(cand)
            break

    while active:
        if MAX_POINTS is not None and len(samples) >= MAX_POINTS:
            break

        baseIdx = random.randrange(len(active))
        bx, by, _bHoleR, bPocketR = active[baseIdx]
        placed = False

        for _ in range(SAMPLES_PER_ACTIVE_POINT):
            if MAX_POINTS is not None and len(samples) >= MAX_POINTS:
                break

            holeR, pocketR = _random_hole_radii()
            minDist = _required_center_distance(pocketR, holeR, bPocketR, holeR)
            maxDist = minDist * 2.0
            angle = random.uniform(0.0, 2.0 * math.pi)
            dist = random.uniform(minDist, maxDist)
            cand = (bx + dist * math.cos(angle), by + dist * math.sin(angle), holeR, pocketR)

            if _point_valid(cand, samples, boundaryLoops):
                samples.append(cand)
                active.append(cand)
                placed = True
                break

        if not placed:
            # This active point is "exhausted" - nothing else fits around it
            active.pop(baseIdx)

    return samples


def _insert_temp_body(rootComp, design, tempBody):
    """Inserts a temporary BRep body (from TemporaryBRepManager) as a real
    feature into the timeline and returns (baseFeat, body) (baseFeat is None
    for direct-modeling designs). The caller is responsible for calling
    baseFeat.deleteMe() if a subsequent step (e.g. the combine/cut) fails -
    otherwise the body stays behind on the model as an un-cut "boss".

    Important: the reference that bRepBodies.add() returns while the edit is
    still active becomes invalid as soon as finishEdit() commits the feature.
    That's why the body is fetched fresh afterwards from the BaseFeature."""
    if design.designType == adsk.fusion.DesignTypes.ParametricDesignType:
        baseFeat = rootComp.features.baseFeatures.add()
        baseFeat.startEdit()
        rootComp.bRepBodies.add(tempBody, baseFeat)
        baseFeat.finishEdit()
        return baseFeat, baseFeat.bodies.item(0)
    else:
        return None, rootComp.bRepBodies.add(tempBody)


def run(context):
    ui = None
    try:
        app = adsk.core.Application.get()
        ui = app.userInterface
        design = adsk.fusion.Design.cast(app.activeProduct)
        if not design:
            ui.messageBox('Kein aktives Fusion-360-Design gefunden.')
            return

        rootComp = design.rootComponent

        # --- 1) Select the front face ----------------------------------------------------
        # Note: ui.selectEntity raises a RuntimeError instead of returning None
        # when the selection is cancelled (Esc, clicking elsewhere, clicking too
        # late). We catch that here and show a clear message.
        try:
            selection = ui.selectEntity('Waehle die Frontflaeche der Platte aus', 'PlanarFaces')
        except Exception:
            ui.messageBox('Auswahl abgebrochen - es wurde keine Flaeche ausgewaehlt.\n'
                           'Bitte das Skript erneut starten und direkt im 3D-Modell auf '
                           'die Frontflaeche der Platte klicken.')
            return

        face = adsk.fusion.BRepFace.cast(selection.entity)
        if not face:
            ui.messageBox('Keine gueltige ebene Flaeche ausgewaehlt.')
            return

        targetBody = face.body
        tempMgr = adsk.fusion.TemporaryBRepManager.get()

        # Read the normal direction ONCE up front from the plain plane geometry
        # (not via face.evaluator!). The face is planar, so the normal is the
        # same everywhere - and unlike the "face" reference itself, this
        # vector, once read, stays valid even when later cuts invalidate the
        # original BRepFace reference ("InternalValidationError: face" when
        # reusing face.evaluator repeatedly).
        planeGeom = adsk.core.Plane.cast(face.geometry)
        faceNormal = planeGeom.normal

        # --- 2) Reference sketch, only for coordinate conversion + boundary contour -----
        refSketch = rootComp.sketches.add(face)
        bbox = face.boundingBox
        minPt = refSketch.modelToSketchSpace(bbox.minPoint)
        maxPt = refSketch.modelToSketchSpace(bbox.maxPoint)
        xMin, xMax = sorted([minPt.x, maxPt.x])
        yMin, yMax = sorted([minPt.y, maxPt.y])

        try:
            boundaryLoops = _get_boundary_loops(face, refSketch, BOUNDARY_TOLERANCE)
            if not boundaryLoops:
                raise RuntimeError('no boundary points found')
        except Exception:
            # Fallback: use the rectangular bounding box as the "contour"
            boundaryLoops = [[(xMin, yMin), (xMax, yMin), (xMax, yMax), (xMin, yMax)]]

        # --- 3) Points via Poisson-disc sampling until the face is saturated ------------
        points = _generate_points(xMin, xMax, yMin, yMax, boundaryLoops)

        if not points:
            ui.messageBox('Es konnten keine Punkte platziert werden - MIN_SPACING/EDGE_MARGIN pruefen.')
            return

        # --- 4) Per point: create sphere (pocket) + cylinder (bore), union them, --------
        #        subtract from the panel body ------------------------------------------
        successfulPoints = []
        firstError = None
        lastError = None
        failCount = 0
        dirSign = 1.0 if FLIP_DIRECTION else -1.0

        for (px, py, holeRadius, pocketRadius) in points:
            baseFeat = None
            try:
                skPt = adsk.core.Point3D.create(px, py, 0)
                modelPt = refSketch.sketchToModelSpace(skPt)

                intoMaterial = faceNormal.copy()
                intoMaterial.scaleBy(dirSign)
                outward = intoMaterial.copy()
                outward.scaleBy(-1.0)

                # Flat, bowl-shaped pocket: a (larger) sphere is placed in front
                # of the surface so that only a shallow cap cuts into the
                # material - standard spherical-cap geometry: for the desired
                # opening radius a=pocketRadius and depth h, the required sphere
                # radius is R=(a^2+h^2)/(2h) and the outward offset of the
                # center is c=(a^2-h^2)/(2h). For h=a (POCKET_DEPTH_RATIO=1.0),
                # c=0 and you get back the plain hemisphere from before.
                pocketDepth = max(POCKET_DEPTH_RATIO * pocketRadius, 0.01)
                sphereRadius = (pocketRadius ** 2 + pocketDepth ** 2) / (2.0 * pocketDepth)
                centerOffset = (pocketRadius ** 2 - pocketDepth ** 2) / (2.0 * pocketDepth)

                sphereCenterPt = modelPt.copy()
                shift = outward.copy()
                shift.scaleBy(centerOffset)
                sphereCenterPt.translateBy(shift)

                sphereBody = tempMgr.createSphere(sphereCenterPt, sphereRadius)

                # Straight bore behind it
                endPt = modelPt.copy()
                travel = intoMaterial.copy()
                travel.scaleBy(TUNNEL_DEPTH)
                endPt.translateBy(travel)
                cylinderBody = tempMgr.createCylinderOrCone(modelPt, holeRadius, endPt, holeRadius)

                # Union pocket + bore into a single tool body
                tempMgr.booleanOperation(sphereBody, cylinderBody, adsk.fusion.BooleanTypes.UnionBooleanType)

                baseFeat, toolBodyInDesign = _insert_temp_body(rootComp, design, sphereBody)

                tools = adsk.core.ObjectCollection.create()
                tools.add(toolBodyInDesign)
                combineInput = rootComp.features.combineFeatures.createInput(targetBody, tools)
                combineInput.isKeepToolBodies = False
                combineInput.operation = adsk.fusion.FeatureOperations.CutFeatureOperation
                combineFeature = rootComp.features.combineFeatures.add(combineInput)

                # Keep the reference fresh: after the cut, the old targetBody
                # reference can become invalid for the next point (same
                # principle as with the edge/body references further above).
                if combineFeature.bodies.count > 0:
                    targetBody = combineFeature.bodies.item(0)

                successfulPoints.append((px, py))
            except Exception:
                failCount += 1
                lastError = traceback.format_exc()
                if firstError is None:
                    firstError = lastError
                # If the combine/cut failed, a sphere/cylinder body ("boss")
                # may already be sitting on the model uncombined - remove it
                # right away instead of leaving geometry corpses behind.
                if baseFeat is not None:
                    try:
                        baseFeat.deleteMe()
                    except Exception:
                        pass
                continue

        try:
            refSketch.deleteMe()
        except Exception:
            pass

        if not successfulPoints:
            msg = 'Es konnten keine Taschen/Bohrungen erzeugt werden.'
            if lastError:
                msg += '\n\nLetzter Fehler:\n' + lastError
            ui.messageBox(msg)
            return

        msg = 'Fertig: {} von {} platzierten Punkten erzeugt.'.format(
            len(successfulPoints), len(points))
        if failCount > 0:
            msg += '\n\n{} Punkte sind fehlgeschlagen.'.format(failCount)
            msg += '\n\nErster Fehler:\n' + firstError
            if lastError != firstError:
                msg += '\n\nLetzter Fehler:\n' + lastError
        ui.messageBox(msg)

    except Exception:
        if ui:
            ui.messageBox('Fehler:\n{}'.format(traceback.format_exc()))
