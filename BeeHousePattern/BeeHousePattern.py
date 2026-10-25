"""
BeeHousePattern.py
-------------------
Fusion 360 script (Python API) that creates randomly distributed holes with
a hemispherical entrance pocket inside a selected sketch outline or on a selected
planar face (front panel of an insect house).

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
minimum rim of material between each pocket and the edge applies
(EDGE_RIM); the outermost holes are placed as a row along the edge first
(slightly irregular, EDGE_JITTER), a final pass fills any leftover gaps.

INSTALLATION / RUNNING:
1. Fusion 360 -> UTILITIES -> ADD-INS -> "Scripts and Add-Ins" (Shift+S)
2. "Scripts" tab -> select "BeeHousePattern" -> "Run"
   (already lives in the Scripts folder: .../API/Scripts/BeeHousePattern/)
3. When prompted, click either
   - an OUTLINE: a closed profile in a sketch drawn on the panel's front
     face. The holes are placed only inside that outline (EDGE_RIM is
     measured to the outline). Inner closed shapes in the sketch (islands)
     are left free. The body is taken from the face the sketch sits on, or
     else the body with material right next to the outline; only if none
     is found, a second prompt asks for the body. The drilling direction is found by probing which side of the
     sketch has material.
   - or the FRONT FACE of the panel itself: the whole face is filled.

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
POCKET_EXTRA_DIAMETER  = 0.9   # pocket opening is this much wider than the bore

POCKET_DEPTH_RATIO = 0.5    # pocket depth relative to (bore radius + POCKET_DEPTH_EXTRA/2).
POCKET_DEPTH_EXTRA = 0.6    # The depth is deliberately NOT tied to the pocket
                            # opening, so a wider POCKET_EXTRA_DIAMETER makes the
                            # pocket wider and flatter, not deeper. With
                            # POCKET_DEPTH_EXTRA == POCKET_EXTRA_DIAMETER and ratio 1.0
                            # you get a true hemisphere.

POCKET_OVERLAP = 0.5    # how much neighboring pockets are allowed to overlap (cm) -
                         # larger = more overlap/denser
HOLE_GAP       = 0.1    # minimum web of material between the actual bores,
                         # so they don't merge into each other despite overlapping pockets
MIN_SPACING    = 0.3    # absolute lower bound for the center-to-center distance (safety
                         # net, only kicks in if POCKET_OVERLAP/HOLE_GAP would give a smaller value)

EDGE_RIM = 0.3       # minimum material between a pocket's rim and the edge of the
                      # outline/face.
EDGE_JITTER = 0.3    # holes of the border row sit between EDGE_RIM and
                      # EDGE_RIM + EDGE_JITTER away from the edge (random per hole),
                      # so the row follows the outline without looking ruler-straight.
                      # 0 = all border holes exactly at EDGE_RIM.

MAX_POINTS               = None   # None = as many as fit; otherwise e.g. 30
SAMPLES_PER_ACTIVE_POINT = 60     # Poisson-disc parameter: attempts per active point
                                   # before it's considered "exhausted"
SPREAD                   = 1.25   # new holes are placed between 1x and SPREAD x the
                                   # minimum distance from their neighbor - close to 1 =
                                   # tighter, more even packing; 2.0 = classic Bridson
EDGE_STEP                = 0.05   # step along the outline when placing the border row
FILL_STEP                = 0.05   # grid step of the final gap-filling pass
INITIAL_SEED_ATTEMPTS    = 500    # attempts to place a first seed point if the border
                                   # row couldn't place anything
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
        edgeChains = []
        for coEdge in loop.coEdges:
            evaluator = coEdge.edge.evaluator
            (ok, startParam, endParam) = evaluator.getParameterExtents()
            if not ok:
                raise RuntimeError('could not read parameter extents of a boundary edge')
            (ok, strokePoints) = evaluator.getStrokes(startParam, endParam, tolerance)
            if not ok:
                raise RuntimeError('could not sample a boundary edge')
            pts = []
            for p in strokePoints:
                sp = sketch.modelToSketchSpace(p)
                pts.append((sp.x, sp.y))
            edgeChains.append((pts, coEdge.isOpposedToEdge))
        loopPts = _stitch_loop(edgeChains)
        if len(loopPts) >= 3:
            loopsAsPolylines.append(loopPts)
    return loopsAsPolylines


def _stitch_loop(edgeChains):
    """Joins the sampled edges of one loop into a single polygon.
    edgeChains is a list of (points, isOpposedToEdge) in loop order. An edge's
    own direction can run against the loop direction - those get reversed,
    otherwise the polygon zig-zags back and forth and the inside/outside
    test gives wrong results. Points shared by neighboring edges are
    only kept once."""
    loopPts = []
    for pts, isOpposed in edgeChains:
        if isOpposed:
            pts = list(reversed(pts))
        for p in pts:
            if loopPts and math.hypot(p[0] - loopPts[-1][0], p[1] - loopPts[-1][1]) < 1e-9:
                continue
            loopPts.append(p)
    if len(loopPts) > 1 and math.hypot(loopPts[0][0] - loopPts[-1][0],
                                       loopPts[0][1] - loopPts[-1][1]) < 1e-9:
        loopPts.pop()
    return loopPts


def _chain_curves(curvePointLists):
    """Joins the sampled curves of one profile loop into a single polygon.
    Unlike face loops, profile curves carry no direction flag, so the curves
    are chained by their endpoints: starting with the first curve, the next
    one is always the remaining curve whose start or end is closest to the
    current end point (reversed if needed)."""
    remaining = [list(pts) for pts in curvePointLists if pts]
    if not remaining:
        return []
    chain = [remaining.pop(0)]
    while remaining:
        ex, ey = chain[-1][-1]
        bestIdx, bestDist, bestReverse = None, float('inf'), False
        for i, pts in enumerate(remaining):
            dStart = math.hypot(pts[0][0] - ex, pts[0][1] - ey)
            dEnd = math.hypot(pts[-1][0] - ex, pts[-1][1] - ey)
            if dStart < bestDist:
                bestIdx, bestDist, bestReverse = i, dStart, False
            if dEnd < bestDist:
                bestIdx, bestDist, bestReverse = i, dEnd, True
        pts = remaining.pop(bestIdx)
        chain.append(list(reversed(pts)) if bestReverse else pts)
    return _stitch_loop([(pts, False) for pts in chain])


def _points_fit_sketch_bbox(points3d, bboxMin, bboxMax, tol):
    """True if all (x, y, z) points lie in the given sketch-space bounding
    box and on the sketch plane (z ~ 0)."""
    for (x, y, z) in points3d:
        if abs(z) > tol:
            return False
        if not (bboxMin[0] - tol <= x <= bboxMax[0] + tol and
                bboxMin[1] - tol <= y <= bboxMax[1] + tol):
            return False
    return True


def _get_profile_loops(profile, tolerance):
    """Reads the loops of a sketch profile as polygons in sketch coordinates
    (outer outline + any inner islands, combined via even-odd rule later)."""
    sketch = profile.parentSketch
    rawLoops = []
    for profileLoop in profile.profileLoops:
        curves = []
        for profileCurve in profileLoop.profileCurves:
            evaluator = profileCurve.geometry.evaluator
            (ok, startParam, endParam) = evaluator.getParameterExtents()
            if not ok:
                raise RuntimeError('could not read parameter extents of a profile curve')
            (ok, strokePoints) = evaluator.getStrokes(startParam, endParam, tolerance)
            if not ok:
                raise RuntimeError('could not sample a profile curve')
            curves.append([(p.x, p.y, p.z) for p in strokePoints])
        rawLoops.append(curves)

    # The API docs don't say for sure which space ProfileCurve.geometry is
    # in. Profile.boundingBox is documented as sketch space, so use it to
    # check: if the raw points don't fit it, treat them as model space.
    bbox = profile.boundingBox
    bboxMin = (bbox.minPoint.x, bbox.minPoint.y)
    bboxMax = (bbox.maxPoint.x, bbox.maxPoint.y)
    allPts = [p for curves in rawLoops for pts in curves for p in pts]
    if not _points_fit_sketch_bbox(allPts, bboxMin, bboxMax, 10 * tolerance):
        def toSketch(p):
            sp = sketch.modelToSketchSpace(adsk.core.Point3D.create(p[0], p[1], p[2]))
            return (sp.x, sp.y, sp.z)
        rawLoops = [[[toSketch(p) for p in pts] for pts in curves] for curves in rawLoops]

    loops = []
    for curves in rawLoops:
        poly = _chain_curves([[(x, y) for (x, y, _z) in pts] for pts in curves])
        if len(poly) >= 3:
            loops.append(poly)
    return loops


def _loops_bbox(loops):
    xs = [p[0] for poly in loops for p in poly]
    ys = [p[1] for poly in loops for p in poly]
    return min(xs), max(xs), min(ys), max(ys)


def _find_body_at_sketch(rootComp, sketch, points, normal):
    """Finds the solid body that has material right next to the outline.
    Looks in the sketch's own component first, then in the root component.
    Returns (body, sign) or (None, None)."""
    comps = [sketch.parentComponent]
    if rootComp not in comps:
        comps.append(rootComp)
    for comp in comps:
        for body in comp.bRepBodies:
            if not body.isSolid:
                continue
            sign = _find_into_material_sign(body, sketch, points, normal)
            if sign is not None:
                return body, sign
    return None, None


def _find_into_material_sign(body, sketch, points, normal):
    """Probes the body next to the hole positions on both sides of the
    sketch plane. Returns +1/-1 for the side where the material is (along
    the sketch normal), or None if no material was found on either side."""
    inside = adsk.fusion.PointContainment.PointInsidePointContainment
    for (px, py, _h, _p) in points[:10]:
        modelPt = sketch.sketchToModelSpace(adsk.core.Point3D.create(px, py, 0))
        for d in (0.02, 0.05, 0.1, 0.2, 0.5, 1.0):
            for sign in (-1.0, 1.0):
                probe = modelPt.copy()
                v = normal.copy()
                v.scaleBy(sign * d)
                probe.translateBy(v)
                if body.pointContainment(probe) == inside:
                    return sign
    return None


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


class _SampleSet:
    """The placed holes plus a coarse spatial grid, so the spacing check
    only looks at nearby holes instead of all of them."""

    def __init__(self, boundaryLoops):
        self.boundaryLoops = boundaryLoops
        self.samples = []  # list of (x, y, holeRadius, pocketRadius)
        maxHoleR = HOLE_DIAMETER_MAX / 2.0
        maxPocketR = maxHoleR + POCKET_EXTRA_DIAMETER / 2.0
        self.cell = max(_required_center_distance(maxPocketR, maxHoleR, maxPocketR, maxHoleR), 1e-3)
        self.grid = {}

    def _key(self, x, y):
        return (int(math.floor(x / self.cell)), int(math.floor(y / self.cell)))

    def full(self):
        return MAX_POINTS is not None and len(self.samples) >= MAX_POINTS

    def valid(self, cand):
        cx, cy, holeR, pocketR = cand
        kx, ky = self._key(cx, cy)
        for gx in (kx - 1, kx, kx + 1):
            for gy in (ky - 1, ky, ky + 1):
                for (sx, sy, sHoleR, sPocketR) in self.grid.get((gx, gy), ()):
                    reqDist = _required_center_distance(pocketR, holeR, sPocketR, sHoleR)
                    if math.hypot(cx - sx, cy - sy) < reqDist:
                        return False
        if not _point_in_face(cx, cy, self.boundaryLoops):
            return False
        if _dist_to_boundary(cx, cy, self.boundaryLoops) < pocketR + EDGE_RIM:
            return False
        return True

    def add(self, cand):
        self.samples.append(cand)
        self.grid.setdefault(self._key(cand[0], cand[1]), []).append(cand)


def _point_valid(cand, samples, boundaryLoops):
    """Single check without the spatial grid (used by the tests)."""
    s = _SampleSet(boundaryLoops)
    for p in samples:
        s.add(p)
    return s.valid(cand)


def _place_border_row(sampleSet):
    """Walks along every loop of the outline and places holes so their
    pocket rim sits EDGE_RIM to EDGE_RIM + EDGE_JITTER away from the edge -
    this gives a row that follows the border closely (no gaps at the edge)
    but with a slightly irregular inward offset per hole."""
    placed = []
    # The size of the next hole is chosen once and kept until it fits -
    # otherwise small holes would win most spots (they fit earlier while
    # walking along the edge) and the border would get mostly small bores.
    holeR, pocketR = _random_hole_radii()
    jitter = random.uniform(0.0, EDGE_JITTER)
    for poly in sampleSet.boundaryLoops:
        n = len(poly)
        for i in range(n):
            x1, y1 = poly[i]
            x2, y2 = poly[(i + 1) % n]
            segLen = math.hypot(x2 - x1, y2 - y1)
            if segLen < 1e-9:
                continue
            ux, uy = (x2 - x1) / segLen, (y2 - y1) / segLen
            steps = max(1, int(segLen / EDGE_STEP))
            for k in range(steps + 1):
                if sampleSet.full():
                    return placed
                t = k * segLen / steps
                bx, by = x1 + ux * t, y1 + uy * t
                offset = pocketR + EDGE_RIM + jitter + 1e-6
                # The inside of the outline is on one of the two normals
                for nx, ny in ((-uy, ux), (uy, -ux)):
                    cand = (bx + nx * offset, by + ny * offset, holeR, pocketR)
                    if sampleSet.valid(cand):
                        sampleSet.add(cand)
                        placed.append(cand)
                        holeR, pocketR = _random_hole_radii()
                        jitter = random.uniform(0.0, EDGE_JITTER)
                        break
    return placed


def _fill_gaps(sampleSet, xMin, xMax, yMin, yMax):
    """Final pass: tries every point of a fine grid (in random order) and
    puts a hole wherever one still fits - first with a random size, then
    with the smallest size. Closes the leftover gaps the growth missed."""
    cands = []
    nx = int((xMax - xMin) / FILL_STEP) + 1
    ny = int((yMax - yMin) / FILL_STEP) + 1
    for i in range(nx):
        for j in range(ny):
            cands.append((xMin + i * FILL_STEP, yMin + j * FILL_STEP))
    random.shuffle(cands)
    minHoleR = HOLE_DIAMETER_MIN / 2.0
    minPocketR = minHoleR + POCKET_EXTRA_DIAMETER / 2.0
    for (x, y) in cands:
        if sampleSet.full():
            return
        holeR, pocketR = _random_hole_radii()
        for radii in ((holeR, pocketR), (minHoleR, minPocketR)):
            cand = (x, y, radii[0], radii[1])
            if sampleSet.valid(cand):
                sampleSet.add(cand)
                break


def _generate_points(xMin, xMax, yMin, yMax, boundaryLoops):
    """Fills the outline with holes in three steps:
    1. an even row of holes along the border,
    2. Poisson-disc growth (Bridson) inward from that row, placing new
       holes close to their neighbors for an even packing,
    3. a gap-filling pass over a fine grid."""
    sampleSet = _SampleSet(boundaryLoops)
    active = _place_border_row(sampleSet)

    if not active:
        for _ in range(INITIAL_SEED_ATTEMPTS):
            holeR, pocketR = _random_hole_radii()
            cand = (random.uniform(xMin, xMax), random.uniform(yMin, yMax), holeR, pocketR)
            if sampleSet.valid(cand):
                sampleSet.add(cand)
                active.append(cand)
                break

    while active and not sampleSet.full():
        baseIdx = random.randrange(len(active))
        bx, by, bHoleR, bPocketR = active[baseIdx]
        placed = False

        for _ in range(SAMPLES_PER_ACTIVE_POINT):
            if sampleSet.full():
                break
            holeR, pocketR = _random_hole_radii()
            minDist = _required_center_distance(pocketR, holeR, bPocketR, bHoleR)
            angle = random.uniform(0.0, 2.0 * math.pi)
            dist = random.uniform(minDist, minDist * SPREAD)
            cand = (bx + dist * math.cos(angle), by + dist * math.sin(angle), holeR, pocketR)
            if sampleSet.valid(cand):
                sampleSet.add(cand)
                active.append(cand)
                placed = True
                break

        if not placed:
            # This active point is "exhausted" - nothing else fits around it
            active.pop(baseIdx)

    _fill_gaps(sampleSet, xMin, xMax, yMin, yMax)
    return sampleSet.samples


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

        # --- 1) Select an outline (sketch profile) or the front face -------------------
        # Note: ui.selectEntity raises a RuntimeError instead of returning None
        # when the selection is cancelled (Esc, clicking elsewhere, clicking too
        # late). We catch that here and show a clear message.
        try:
            selection = ui.selectEntity(
                'Waehle den Umriss (Skizzenprofil) oder die Frontflaeche der Platte aus',
                'Profiles,PlanarFaces')
        except Exception:
            ui.messageBox('Auswahl abgebrochen - es wurde nichts ausgewaehlt.\n'
                           'Bitte das Skript erneut starten und auf den Umriss in der Skizze '
                           'oder auf die Frontflaeche der Platte klicken.')
            return

        profile = adsk.fusion.Profile.cast(selection.entity)
        face = None if profile else adsk.fusion.BRepFace.cast(selection.entity)
        if not profile and not face:
            ui.messageBox('Weder ein Skizzenprofil noch eine ebene Flaeche ausgewaehlt.')
            return

        tempMgr = adsk.fusion.TemporaryBRepManager.get()
        boundaryWarning = None
        directionWarning = None

        if profile:
            # --- 2a) Outline mode: boundary = the selected sketch profile ---------------
            sketch = profile.parentSketch
            deleteSketch = False   # the user's sketch stays

            # Panel body: taken from the face the sketch was drawn on. Fusion
            # refuses to return that face if later features changed it
            # ("need to roll timeline back before sketch") - then the body is
            # found further below by probing for material next to the outline.
            targetBody = None
            try:
                refFace = adsk.fusion.BRepFace.cast(sketch.referencePlane)
                if refFace:
                    targetBody = refFace.body
            except Exception:
                targetBody = None

            boundaryLoops = _get_profile_loops(profile, BOUNDARY_TOLERANCE)
            if not boundaryLoops:
                ui.messageBox('Der Umriss des Profils konnte nicht gelesen werden.')
                return
            xMin, xMax, yMin, yMax = _loops_bbox(boundaryLoops)
            sketchNormal = sketch.xDirection.crossProduct(sketch.yDirection)
            sketchNormal.normalize()
        else:
            # --- 2b) Face mode: boundary = the edges of the selected face ---------------
            targetBody = face.body

            # Read the normal direction ONCE up front from the plain plane geometry
            # (not via face.evaluator!). The face is planar, so the normal is the
            # same everywhere - and unlike the "face" reference itself, this
            # vector, once read, stays valid even when later cuts invalidate the
            # original BRepFace reference ("InternalValidationError: face" when
            # reusing face.evaluator repeatedly).
            planeGeom = adsk.core.Plane.cast(face.geometry)
            faceNormal = planeGeom.normal

            # Reference sketch, only for coordinate conversion + boundary contour
            sketch = rootComp.sketches.add(face)
            deleteSketch = True
            bbox = face.boundingBox
            minPt = sketch.modelToSketchSpace(bbox.minPoint)
            maxPt = sketch.modelToSketchSpace(bbox.maxPoint)
            xMin, xMax = sorted([minPt.x, maxPt.x])
            yMin, yMax = sorted([minPt.y, maxPt.y])

            try:
                boundaryLoops = _get_boundary_loops(face, sketch, BOUNDARY_TOLERANCE)
                if not boundaryLoops:
                    raise RuntimeError('no boundary points found')
            except Exception:
                # Fallback: use the rectangular bounding box as the "contour".
                # Only correct for rectangular faces, so tell the user about it.
                boundaryLoops = [[(xMin, yMin), (xMax, yMin), (xMax, yMax), (xMin, yMax)]]
                boundaryWarning = ('WARNUNG: Die Kontur der Flaeche konnte nicht gelesen werden, '
                                   'es wurde das umschliessende Rechteck verwendet. Bei nicht-'
                                   'rechteckigen Flaechen koennen Loecher ueber den Rand laufen.\n\n'
                                   + traceback.format_exc())

        # --- 3) Points via Poisson-disc sampling until the outline is saturated ---------
        points = _generate_points(xMin, xMax, yMin, yMax, boundaryLoops)

        if not points:
            if deleteSketch:
                sketch.deleteMe()
            ui.messageBox('Es konnten keine Punkte platziert werden - MIN_SPACING/EDGE_RIM pruefen.')
            return

        # Drilling direction (into the material)
        if profile:
            sign = None
            if not targetBody:
                targetBody, sign = _find_body_at_sketch(rootComp, sketch, points, sketchNormal)
            if not targetBody:
                try:
                    bodySel = ui.selectEntity('Waehle den Koerper (Platte), der gebohrt werden soll',
                                              'SolidBodies')
                except Exception:
                    ui.messageBox('Auswahl abgebrochen - kein Koerper ausgewaehlt.')
                    return
                targetBody = adsk.fusion.BRepBody.cast(bodySel.entity)
                if not targetBody:
                    ui.messageBox('Kein gueltiger Koerper ausgewaehlt.')
                    return
            if sign is None:
                sign = _find_into_material_sign(targetBody, sketch, points, sketchNormal)
            if sign is None:
                sign = -1.0
                directionWarning = ('WARNUNG: Neben der Skizze wurde kein Material gefunden - '
                                    'liegt die Skizze auf der Plattenoberflaeche? Falls die '
                                    'Bohrungen in die falsche Richtung gehen: FLIP_DIRECTION aendern.')
            intoMaterial = sketchNormal.copy()
            intoMaterial.scaleBy(sign)
        else:
            intoMaterial = faceNormal.copy()
            intoMaterial.scaleBy(-1.0)
        if FLIP_DIRECTION:
            intoMaterial.scaleBy(-1.0)

        # --- 4) Per point: create sphere (pocket) + cylinder (bore), union them, --------
        #        subtract from the panel body ------------------------------------------
        successfulPoints = []
        firstError = None
        lastError = None
        failCount = 0

        for (px, py, holeRadius, pocketRadius) in points:
            baseFeat = None
            try:
                skPt = adsk.core.Point3D.create(px, py, 0)
                modelPt = sketch.sketchToModelSpace(skPt)

                outward = intoMaterial.copy()
                outward.scaleBy(-1.0)

                # Flat, bowl-shaped pocket: a (larger) sphere is placed in front
                # of the surface so that only a shallow cap cuts into the
                # material - standard spherical-cap geometry: for the desired
                # opening radius a=pocketRadius and depth h, the required sphere
                # radius is R=(a^2+h^2)/(2h) and the outward offset of the
                # center is c=(a^2-h^2)/(2h). For h=a
                # c=0 and you get back the plain hemisphere from before.
                pocketDepth = max(POCKET_DEPTH_RATIO * (holeRadius + POCKET_DEPTH_EXTRA / 2.0), 0.01)
                pocketDepth = min(pocketDepth, pocketRadius)  # at most a hemisphere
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

        if deleteSketch:
            try:
                sketch.deleteMe()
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
        for warning in (boundaryWarning, directionWarning):
            if warning:
                msg += '\n\n' + warning
        ui.messageBox(msg)

    except Exception:
        if ui:
            ui.messageBox('Fehler:\n{}'.format(traceback.format_exc()))
