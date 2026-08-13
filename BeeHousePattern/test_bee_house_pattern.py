#!/usr/bin/env python3
"""
test_bee_house_pattern.py
--------------------------
Tests for BeeHousePattern.py, in two tiers:

1. Pure geometry/sampling logic (point-in-polygon, distance calculations,
   Poisson-disc sampling) - runs with plain `unittest`, no `adsk` at all.
   Importing BeeHousePattern.py works outside of Fusion because its `adsk`
   import is guarded by try/except.

2. The adsk API surface that BeeHousePattern.py actually uses (class/method
   names, argument counts, attributes), checked against the real "adsk"
   stub package from PyPI (see requirements.txt, installed in .venv/).
   IMPORTANT: the stubs are pure signature placeholders with no real
   geometry engine (e.g. Point3D.create(1,2,3).x always returns 0.0, not
   1.0 - verified). So they catch typos and wrong arguments/attributes, but
   NONE of the Fusion-internal runtime errors like the three "stale
   reference" bugs the script had to work through when it was first built
   (ALL_TOOL_BODY_REFERENCE_LOST, "InternalValidationError: pEdge",
   "InternalValidationError: face"). That stays manual testing in real
   Fusion. This test class is skipped automatically if `adsk` isn't
   installed.

USAGE:
    python3 test_bee_house_pattern.py                  # pure logic + (if installed) adsk stubs
    .venv/bin/python3 BeeHousePattern/test_bee_house_pattern.py -v   # from the repo root, with adsk stubs
"""

import math
import os
import random
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import BeeHousePattern as bhp

try:
    import adsk.core
    import adsk.fusion
    ADSK_STUB_AVAILABLE = True
except ImportError:
    ADSK_STUB_AVAILABLE = False


SQUARE = [(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]
# Square with a square "hole" in the middle (inner loop, clockwise or
# counter-clockwise doesn't matter for the even-odd rule)
SQUARE_WITH_HOLE = [SQUARE, [(4.0, 4.0), (6.0, 4.0), (6.0, 6.0), (4.0, 6.0)]]


# =============================================================================
# Tier 1: pure geometry/sampling logic, no adsk needed
# =============================================================================

class PointInPolygonTests(unittest.TestCase):
    def test_point_clearly_inside(self):
        self.assertTrue(bhp._point_in_polygon(5.0, 5.0, SQUARE))

    def test_point_clearly_outside(self):
        self.assertFalse(bhp._point_in_polygon(15.0, 5.0, SQUARE))
        self.assertFalse(bhp._point_in_polygon(-1.0, 5.0, SQUARE))

    def test_point_outside_above_and_below(self):
        self.assertFalse(bhp._point_in_polygon(5.0, 15.0, SQUARE))
        self.assertFalse(bhp._point_in_polygon(5.0, -1.0, SQUARE))


class PointInFaceWithHoleTests(unittest.TestCase):
    def test_point_in_outer_area_but_not_in_hole(self):
        self.assertTrue(bhp._point_in_face(1.0, 1.0, SQUARE_WITH_HOLE))

    def test_point_inside_inner_hole_counts_as_outside(self):
        self.assertFalse(bhp._point_in_face(5.0, 5.0, SQUARE_WITH_HOLE))

    def test_point_outside_everything(self):
        self.assertFalse(bhp._point_in_face(20.0, 20.0, SQUARE_WITH_HOLE))


class DistancePointToSegmentTests(unittest.TestCase):
    def test_point_on_segment_is_zero(self):
        d = bhp._dist_point_to_segment(5.0, 0.0, 0.0, 0.0, 10.0, 0.0)
        self.assertAlmostEqual(d, 0.0)

    def test_perpendicular_distance_to_midpoint(self):
        d = bhp._dist_point_to_segment(5.0, 3.0, 0.0, 0.0, 10.0, 0.0)
        self.assertAlmostEqual(d, 3.0)

    def test_clamped_to_nearest_endpoint(self):
        # Point lies "behind" the start of the segment -> distance to the endpoint, not to the line
        d = bhp._dist_point_to_segment(-4.0, 3.0, 0.0, 0.0, 10.0, 0.0)
        self.assertAlmostEqual(d, 5.0)  # 3-4-5 triangle

    def test_degenerate_segment_is_point_distance(self):
        d = bhp._dist_point_to_segment(3.0, 4.0, 0.0, 0.0, 0.0, 0.0)
        self.assertAlmostEqual(d, 5.0)


class DistanceToBoundaryTests(unittest.TestCase):
    def test_center_of_square_is_half_side_length(self):
        d = bhp._dist_to_boundary(5.0, 5.0, [SQUARE])
        self.assertAlmostEqual(d, 5.0)

    def test_near_corner_is_small(self):
        d = bhp._dist_to_boundary(0.5, 0.5, [SQUARE])
        self.assertAlmostEqual(d, 0.5)

    def test_uses_closest_of_multiple_loops(self):
        # Near the inner hole, the distance to the hole must apply, not to
        # the farther-away outer contour.
        d = bhp._dist_to_boundary(4.5, 5.0, SQUARE_WITH_HOLE)
        self.assertAlmostEqual(d, 0.5)


class RandomHoleRadiiTests(unittest.TestCase):
    def setUp(self):
        # Override module constants with deterministic, easily verifiable values
        self._orig = (bhp.HOLE_DIAMETER_MIN, bhp.HOLE_DIAMETER_MAX, bhp.POCKET_EXTRA_DIAMETER)
        bhp.HOLE_DIAMETER_MIN = 0.5
        bhp.HOLE_DIAMETER_MAX = 1.0
        bhp.POCKET_EXTRA_DIAMETER = 0.6

    def tearDown(self):
        (bhp.HOLE_DIAMETER_MIN, bhp.HOLE_DIAMETER_MAX, bhp.POCKET_EXTRA_DIAMETER) = self._orig

    def test_radii_within_configured_bounds(self):
        random.seed(42)
        for _ in range(200):
            holeR, pocketR = bhp._random_hole_radii()
            self.assertGreaterEqual(holeR, bhp.HOLE_DIAMETER_MIN / 2.0)
            self.assertLessEqual(holeR, bhp.HOLE_DIAMETER_MAX / 2.0)
            self.assertAlmostEqual(pocketR, holeR + bhp.POCKET_EXTRA_DIAMETER / 2.0)


class RequiredCenterDistanceTests(unittest.TestCase):
    def setUp(self):
        self._orig = (bhp.POCKET_OVERLAP, bhp.HOLE_GAP, bhp.MIN_SPACING)
        bhp.POCKET_OVERLAP = 0.2
        bhp.HOLE_GAP = 0.1
        bhp.MIN_SPACING = 0.3

    def tearDown(self):
        (bhp.POCKET_OVERLAP, bhp.HOLE_GAP, bhp.MIN_SPACING) = self._orig

    def test_pocket_rule_dominates_for_large_pockets(self):
        # pocketReq = 1+1-0.2=1.8, holeReq=0.2+0.2+0.1=0.5, MIN_SPACING=0.3 -> 1.8 wins
        d = bhp._required_center_distance(1.0, 0.2, 1.0, 0.2)
        self.assertAlmostEqual(d, 1.8)

    def test_hole_rule_dominates_for_large_holes_small_pockets(self):
        # pocketReq = 0.3+0.3-0.2=0.4, holeReq=0.5+0.5+0.1=1.1 -> 1.1 wins
        d = bhp._required_center_distance(0.3, 0.5, 0.3, 0.5)
        self.assertAlmostEqual(d, 1.1)

    def test_min_spacing_floor_wins_for_tiny_values(self):
        # pocketReq = 0.05+0.05-0.2 = -0.1, holeReq=0.01+0.01+0.1=0.12 -> MIN_SPACING=0.3 wins
        d = bhp._required_center_distance(0.05, 0.01, 0.05, 0.01)
        self.assertAlmostEqual(d, 0.3)


class GeneratePointsTests(unittest.TestCase):
    def setUp(self):
        self._orig = dict(
            HOLE_DIAMETER_MIN=bhp.HOLE_DIAMETER_MIN,
            HOLE_DIAMETER_MAX=bhp.HOLE_DIAMETER_MAX,
            POCKET_EXTRA_DIAMETER=bhp.POCKET_EXTRA_DIAMETER,
            POCKET_OVERLAP=bhp.POCKET_OVERLAP,
            HOLE_GAP=bhp.HOLE_GAP,
            MIN_SPACING=bhp.MIN_SPACING,
            EDGE_MARGIN=bhp.EDGE_MARGIN,
            MAX_POINTS=bhp.MAX_POINTS,
            SAMPLES_PER_ACTIVE_POINT=bhp.SAMPLES_PER_ACTIVE_POINT,
            INITIAL_SEED_ATTEMPTS=bhp.INITIAL_SEED_ATTEMPTS,
        )
        bhp.HOLE_DIAMETER_MIN = 0.5
        bhp.HOLE_DIAMETER_MAX = 1.0
        bhp.POCKET_EXTRA_DIAMETER = 0.6
        bhp.POCKET_OVERLAP = 0.35
        bhp.HOLE_GAP = 0.1
        bhp.MIN_SPACING = 0.3
        bhp.EDGE_MARGIN = 1.0
        bhp.MAX_POINTS = None
        bhp.SAMPLES_PER_ACTIVE_POINT = 40
        bhp.INITIAL_SEED_ATTEMPTS = 200

    def tearDown(self):
        for key, value in self._orig.items():
            setattr(bhp, key, value)

    def test_saturates_a_square_with_valid_non_overlapping_spacing(self):
        random.seed(1234)
        points = bhp._generate_points(0.0, 20.0, 0.0, 20.0, [SQUARE_WITH_HOLE[0]])

        self.assertGreater(len(points), 20, "should noticeably fill a 20x20 face")

        eps = 1e-9
        for (x, y, holeR, pocketR) in points:
            self.assertTrue(bhp._point_in_face(x, y, [SQUARE]))
            self.assertGreaterEqual(bhp._dist_to_boundary(x, y, [SQUARE]), bhp.EDGE_MARGIN - eps)

        for i in range(len(points)):
            xi, yi, holeRi, pocketRi = points[i]
            for j in range(i + 1, len(points)):
                xj, yj, holeRj, pocketRj = points[j]
                actual = math.hypot(xi - xj, yi - yj)
                required = bhp._required_center_distance(pocketRi, holeRi, pocketRj, holeRj)
                self.assertGreaterEqual(
                    actual, required - eps,
                    f"points {i} and {j} are too close together ({actual:.4f} < {required:.4f})")

    def test_respects_inner_hole_as_forbidden_area(self):
        random.seed(7)
        points = bhp._generate_points(0.0, 10.0, 0.0, 10.0, SQUARE_WITH_HOLE)
        for (x, y, _holeR, _pocketR) in points:
            self.assertTrue(bhp._point_in_face(x, y, SQUARE_WITH_HOLE))

    def test_max_points_cap_is_respected(self):
        random.seed(99)
        bhp.MAX_POINTS = 5
        points = bhp._generate_points(0.0, 20.0, 0.0, 20.0, [SQUARE])
        self.assertLessEqual(len(points), 5)

    def test_no_space_left_returns_empty_list_gracefully(self):
        # Tiny square, huge EDGE_MARGIN -> there's no room anywhere
        bhp.EDGE_MARGIN = 100.0
        points = bhp._generate_points(0.0, 1.0, 0.0, 1.0, [[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]])
        self.assertEqual(points, [])


# =============================================================================
# Tier 2: adsk API surface against the real stub package (pip install adsk)
# =============================================================================

@unittest.skipUnless(
    ADSK_STUB_AVAILABLE,
    "adsk stub package not installed - see requirements.txt (`pip install -r requirements.txt`)")
class AdskApiSurfaceTests(unittest.TestCase):
    """Calls every adsk API call used in BeeHousePattern.py once with
    plausible arguments (call patterns copied 1:1 from the script). An
    AttributeError/TypeError here means the script would fail with the same
    error in real Fusion right away. The stubs don't verify real values/
    geometry though (see the module docstring above)."""

    def test_point3d_create_copy_translateBy(self):
        # BeeHousePattern.py: modelPt.copy() / sphereCenterPt.translateBy(shift) / endPt.translateBy(travel)
        p = adsk.core.Point3D.create(1.0, 2.0, 3.0)
        p2 = p.copy()
        p2.translateBy(adsk.core.Vector3D.create(1.0, 0.0, 0.0))

    def test_vector3d_create_copy_scaleBy(self):
        # BeeHousePattern.py: faceNormal.copy() / intoMaterial.scaleBy(dirSign) / outward.scaleBy(-1.0)
        v = adsk.core.Vector3D.create(1.0, 0.0, 0.0)
        v2 = v.copy()
        v2.scaleBy(-1.0)

    def test_plane_cast(self):
        # BeeHousePattern.py: adsk.core.Plane.cast(face.geometry)
        adsk.core.Plane.cast(None)

    def test_object_collection_create_add_count(self):
        # BeeHousePattern.py: tools = adsk.core.ObjectCollection.create(); tools.add(toolBodyInDesign)
        oc = adsk.core.ObjectCollection.create()
        oc.add(1)
        oc.count  # just access, no value comparison - the stub doesn't do real bookkeeping

    def test_application_get(self):
        # BeeHousePattern.py: app = adsk.core.Application.get()
        adsk.core.Application.get()

    def test_design_cast(self):
        # BeeHousePattern.py: design = adsk.fusion.Design.cast(app.activeProduct)
        adsk.fusion.Design.cast(None)

    def test_brepface_cast(self):
        # BeeHousePattern.py: face = adsk.fusion.BRepFace.cast(selection.entity)
        adsk.fusion.BRepFace.cast(None)

    def test_design_types_parametric_enum(self):
        # BeeHousePattern.py: design.designType == adsk.fusion.DesignTypes.ParametricDesignType
        self.assertIsNotNone(adsk.fusion.DesignTypes.ParametricDesignType)

    def test_feature_operations_cut_enum(self):
        # BeeHousePattern.py: combineInput.operation = adsk.fusion.FeatureOperations.CutFeatureOperation
        self.assertIsNotNone(adsk.fusion.FeatureOperations.CutFeatureOperation)

    def test_boolean_types_union_enum(self):
        # BeeHousePattern.py: tempMgr.booleanOperation(sphereBody, cylinderBody, adsk.fusion.BooleanTypes.UnionBooleanType)
        self.assertIsNotNone(adsk.fusion.BooleanTypes.UnionBooleanType)

    def test_temporary_brep_manager_sphere_cylinder_union(self):
        # BeeHousePattern.py: tempMgr = adsk.fusion.TemporaryBRepManager.get(); .createSphere(...);
        # .createCylinderOrCone(...); .booleanOperation(...)
        mgr = adsk.fusion.TemporaryBRepManager.get()
        sphere = mgr.createSphere(adsk.core.Point3D.create(0.0, 0.0, 0.0), 1.0)
        cylinder = mgr.createCylinderOrCone(
            adsk.core.Point3D.create(0.0, 0.0, 0.0), 0.5,
            adsk.core.Point3D.create(0.0, 0.0, -1.0), 0.5)
        mgr.booleanOperation(sphere, cylinder, adsk.fusion.BooleanTypes.UnionBooleanType)


if __name__ == "__main__":
    unittest.main(verbosity=2)
