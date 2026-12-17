#! /usr/bin/env python

import unittest
import os
import sys
import logging
import math

from pycoevolity import errors 
from pycoevolity import partition
from pycoevolity.test import TestLevel
from pycoevolity.test.support.pycoevolity_test_case import PycoevolityTestCase

_LOG = logging.getLogger(__name__)


class TestStandardizePartition(unittest.TestCase):
    def test_simple(self):
        elements = ['c', 'c', 'a', 'b', 'c', 'a']
        p, v = partition.standardize_partition(elements)
        self.assertEqual(p, tuple([0, 0, 1, 2, 0, 1]))
        self.assertEqual(v, {0: ['c'], 1: ['a'], 2: ['b']})

class TestSubset(unittest.TestCase):
    def test_simple(self):
        s = partition.Subset()
        self.assertEqual(s.value, None)
        self.assertEqual(s.set_of_indices, set())
        self.assertEqual(s.list_of_indices, [])
        self.assertEqual(s.number_of_elements, 0)

        s.add_index(3)
        s.add_index(1)
        s.add_index(5)

        self.assertEqual(s.value, None)
        self.assertEqual(s.set_of_indices, set([1,3,5]))
        self.assertEqual(s.list_of_indices, [1,3,5])
        self.assertEqual(s.number_of_elements, 3)
        self.assertRaises(Exception, s.add_index, 3)

        s = partition.Subset([5,1,3], 1.1)
        self.assertEqual(s.value, 1.1) 
        self.assertEqual(s.set_of_indices, set([1,3,5]))
        self.assertEqual(s.list_of_indices, [1,3,5])
        self.assertEqual(s.number_of_elements, 3)
        self.assertRaises(Exception, s.add_index, 3)

    def test_ops(self):
        s1 = partition.Subset()
        s2 = partition.Subset()
        self.assertEqual(s1 == s2, True)
        self.assertEqual(s1 <= s2, True)
        self.assertEqual(s1 >= s2, True)
        self.assertEqual(s1 < s2, False)
        self.assertEqual(s1 > s2, False)

        s1.add_index(0)
        self.assertEqual(s1 == s2, False)
        self.assertEqual(s1 <= s2, False)
        self.assertEqual(s1 >= s2, True)
        self.assertEqual(s1 < s2, False)
        self.assertEqual(s1 > s2, True)

        s2.add_index(0)
        self.assertEqual(s1 == s2, True)
        self.assertEqual(s1 <= s2, True)
        self.assertEqual(s1 >= s2, True)
        self.assertEqual(s1 < s2, False)
        self.assertEqual(s1 > s2, False)

        s2 = partition.Subset()
        s2.add_index(1)
        s1.add_index(2)
        self.assertEqual(s1 == s2, False)
        self.assertEqual(s1 <= s2, True)
        self.assertEqual(s1 >= s2, False)
        self.assertEqual(s1 < s2, True)
        self.assertEqual(s1 > s2, False)


class TestSetPartition(unittest.TestCase):
    def test_missing_index(self):
        s1 = partition.Subset([0, 1])
        s2 = partition.Subset([3, 4])
        self.assertRaises(errors.InvalidSetPartitionError, partition.SetPartition, [s1, s2])

    def test_duplicate_index(self):
        s1 = partition.Subset([0, 1])
        s2 = partition.Subset([1, 2])
        self.assertRaises(errors.InvalidSetPartitionError, partition.SetPartition, [s1, s2])

    def test_missing_indices_listed_in_message(self):
        s1 = partition.Subset([0, 1])
        s2 = partition.Subset([3, 5])
        with self.assertRaises(errors.InvalidSetPartitionError) as cm:
            partition.SetPartition([s1, s2])
        self.assertIn("Missing indices: 2, 4", str(cm.exception))
        self.assertNotIn("Duplicate", str(cm.exception))

    def test_constructors(self):
        s1 = partition.Subset([0, 2])
        s2 = partition.Subset([1, 3])
        p1 = partition.SetPartition([s1, s2])
        p2 = partition.SetPartition.get_from_indices(("a", "b", "a", "b"))

        indices1 = []
        for ss in p1.subsets:
            indices1.append(ss.list_of_indices)
        indices2 = []
        for ss in p2.subsets:
            indices2.append(ss.list_of_indices)
        self.assertEqual(sorted(indices1), sorted(indices2))

        self.assertTrue(p1 == p2)

        self.assertEqual(p1.as_indices(), (0, 1, 0, 1))
        self.assertEqual(p2.as_indices(), (0, 1, 0, 1))

        self.assertEqual(p1.number_of_elements, 4)
        self.assertEqual(p1.number_of_subsets, 2)
        self.assertEqual(p2.number_of_elements, 4)
        self.assertEqual(p2.number_of_subsets, 2)

    def test_as_indices(self):
        s1 = partition.Subset([0, 3])
        s2 = partition.Subset([1, 4])
        s3 = partition.Subset([2, 5])

        p1 = partition.SetPartition()
        p1.add_subset(s1)
        p1.add_subset(s2)
        p1.add_subset(s3)
        self.assertEqual(p1.as_indices(), (0, 1, 2, 0, 1, 2))

        p2 = partition.SetPartition()
        p2.add_subset(s3)
        p2.add_subset(s2)
        p2.add_subset(s1)
        self.assertEqual(p2.as_indices(), (0, 1, 2, 0, 1, 2))

        p3 = partition.SetPartition()
        p3.add_subset(s2)
        p3.add_subset(s3)
        p3.add_subset(s1)
        self.assertEqual(p3.as_indices(), (0, 1, 2, 0, 1, 2))

        self.assertTrue(p1 == p2)
        self.assertTrue(p1 == p3)
        self.assertFalse(p1 is p2)
        self.assertFalse(p1 is p3)

    def test_distance_zero(self):
        s1 = partition.Subset([0, 2])
        s2 = partition.Subset([1, 3])
        p1 = partition.SetPartition([s1, s2])
        p2 = partition.SetPartition.get_from_indices(("a", "b", "a", "b"))

        self.assertEqual(p1.distance(p2), 0)
        self.assertEqual(p2.distance(p1), 0)
        self.assertEqual(p1.as_indices(), (0, 1, 0, 1))
        self.assertEqual(p2.as_indices(), (0, 1, 0, 1))

    def test_distance_one(self):
        p1 = partition.SetPartition.get_from_indices((0, 1, 2))
        p2 = partition.SetPartition.get_from_indices((0, 1, 1))

        self.assertEqual(p1.distance(p2), 1)
        self.assertEqual(p2.distance(p1), 1)

        self.assertEqual(p1.number_of_elements, 3)
        self.assertEqual(p1.number_of_subsets, 3)
        self.assertEqual(p2.number_of_elements, 3)
        self.assertEqual(p2.number_of_subsets, 2)

        p1 = partition.SetPartition.get_from_indices((0, 1, 2))
        p2 = partition.SetPartition.get_from_indices((0, 0, 1))

        self.assertEqual(p1.distance(p2), 1)
        self.assertEqual(p2.distance(p1), 1)

        self.assertEqual(p1.number_of_elements, 3)
        self.assertEqual(p1.number_of_subsets, 3)
        self.assertEqual(p2.number_of_elements, 3)
        self.assertEqual(p2.number_of_subsets, 2)

        # We can remove the first element from both in this case
        p1 = partition.SetPartition.get_from_indices((0, 1, 0))
        p2 = partition.SetPartition.get_from_indices((0, 0, 1))

        self.assertEqual(p1.distance(p2), 1)
        self.assertEqual(p2.distance(p1), 1)

        self.assertEqual(p1.number_of_elements, 3)
        self.assertEqual(p1.number_of_subsets, 2)
        self.assertEqual(p2.number_of_elements, 3)
        self.assertEqual(p2.number_of_subsets, 2)

    def test_distance_two(self):
        p1 = partition.SetPartition.get_from_indices((0, 1, 2))
        p2 = partition.SetPartition.get_from_indices((0, 0, 0))

        self.assertEqual(p1.distance(p2), 2)
        self.assertEqual(p2.distance(p1), 2)

        p1 = partition.SetPartition.get_from_indices((0, 0, 1, 1, 2))
        p2 = partition.SetPartition.get_from_indices((0, 1, 2, 2, 2))

        self.assertEqual(p1.distance(p2), 2)
        self.assertEqual(p2.distance(p1), 2)

        p1 = partition.SetPartition.get_from_indices((0, 0, 0, 0, 1, 0))
        p2 = partition.SetPartition.get_from_indices((0, 0, 0, 0, 0, 1))

        self.assertEqual(p1.distance(p2), 2)
        self.assertEqual(p2.distance(p1), 2)
        self.assertEqual(p1.as_indices(), (0, 0, 0, 0, 1, 0))
        self.assertEqual(p2.as_indices(), (0, 0, 0, 0, 0, 1))


class TestVariationOfInfoDistance(unittest.TestCase):
    def test_identity(self):
        p1 = [0, 1, 1, 0, 2, 3, 0, 0, 1]
        p2 = [0, 1, 1, 0, 2, 3, 0, 0, 1]
        d = partition.variation_of_info_distance(p1, p2)
        self.assertTrue(d == 0.0)

    def test_identity_label_switch(self):
        p1 = [0, 1, 1, 0, 2, 3, 0, 0, 1]
        p2 = [1, 0, 0, 1, 2, 3, 1, 1, 0]
        d = partition.variation_of_info_distance(p1, p2)
        self.assertTrue(d == 0.0)
        d2 = partition.variation_of_info_distance(p2, p1)
        self.assertEqual(d, d2)

    def test_nesting_extremes(self):
        # Test is from: https://stats.stackexchange.com/a/25001
        p1 = [0] * 100
        p2 = list(range(100))
        d = partition.variation_of_info_distance(p1, p2)
        ds = f"{d:.3f}"
        expected_d = "4.605"
        self.assertEqual(ds, expected_d)
        d2 = partition.variation_of_info_distance(p2, p1)
        self.assertEqual(d, d2)

    def test_micans_c1_c2(self):
        # Test is from: https://stats.stackexchange.com/a/25001
        c1 = [0,0,0,0,0,0,0,0,1,1,1,1,1,1,1,1]
        c2 = [0,0,0,0,0,0,0,0,0,0,1,1,1,1,1,1]
        d = partition.variation_of_info_distance(c1, c2)
        ds = f"{d:.3f}"
        expected_d = "0.594"
        self.assertEqual(ds, expected_d)
        d2 = partition.variation_of_info_distance(c2, c1)
        self.assertEqual(d, d2)

    def test_micans_c3_c4(self):
        # Test is from: https://stats.stackexchange.com/a/25001
        c3 = [0,0,0,0,1,1,1,1,1,1,2,2,2,2,2,2]
        c4 = [0,0,0,0,1,1,1,1,1,1,1,1,2,2,2,2]
        d = partition.variation_of_info_distance(c3, c4)
        ds = f"{d:.3f}"
        expected_d = "0.520"
        self.assertEqual(ds, expected_d)
        d2 = partition.variation_of_info_distance(c4, c3)
        self.assertEqual(d, d2)

    def test_micans_c3_c4_labels(self):
        # Test is from: https://stats.stackexchange.com/a/25001
        c3 = [2,2,2,2,1,1,1,1,1,1,0,0,0,0,0,0]
        c4 = [0,0,0,0,3,3,3,3,3,3,3,3,2,2,2,2]
        d = partition.variation_of_info_distance(c3, c4)
        ds = f"{d:.3f}"
        expected_d = "0.520"
        self.assertEqual(ds, expected_d)
        d2 = partition.variation_of_info_distance(c4, c3)
        self.assertEqual(d, d2)

class TestAdjustedRandIndexDistance(unittest.TestCase):
    def test_identity(self):
        p1 = [0, 1, 1, 0, 2, 3, 0, 0, 1]
        p2 = [0, 1, 1, 0, 2, 3, 0, 0, 1]
        d = partition.adjusted_rand_index(p1, p2)
        self.assertTrue(d == 1.0)

    def test_identity_label_switch(self):
        p1 = [0, 1, 1, 0, 2, 3, 0, 0, 1]
        p2 = [1, 0, 0, 1, 2, 3, 1, 1, 0]
        d = partition.adjusted_rand_index(p1, p2)
        self.assertTrue(d == 1.0)
        d2 = partition.adjusted_rand_index(p2, p1)
        self.assertEqual(d, d2)

    def test_neg(self):
        # test from https://scikit-learn.org/stable/modules/generated/sklearn.metrics.adjusted_rand_score.html
        p1 = [0, 0, 1, 1]
        p2 = [0, 1, 0, 1]
        d = partition.adjusted_rand_index(p1, p2)
        self.assertAlmostEqual(d, -0.5)
        d2 = partition.adjusted_rand_index(p2, p1)
        self.assertEqual(d, d2)

    def test_pos(self):
        # test from https://scikit-learn.org/stable/modules/generated/sklearn.metrics.adjusted_rand_score.html
        p1 = [0, 0, 1, 1]
        p2 = [0, 0, 1, 2]
        d = partition.adjusted_rand_index(p1, p2)
        ds = f"{d:.2f}"
        self.assertEqual(ds, "0.57")
        d2 = partition.adjusted_rand_index(p2, p1)
        self.assertEqual(d, d2)

    def test_zero(self):
        # test from https://scikit-learn.org/stable/modules/generated/sklearn.metrics.adjusted_rand_score.html
        p1 = [0, 0, 0, 0]
        p2 = [0, 1, 2, 3]
        d = partition.adjusted_rand_index(p1, p2)
        self.assertAlmostEqual(d, 0.0)
        d2 = partition.adjusted_rand_index(p2, p1)
        self.assertEqual(d, d2)


# ---------------------------------------------------------------------------
# Tests for partition-comparison helpers (partition distance CLI support).
#
# All expected values below are derived by hand from the definitions:
#   PD  (Gusfield 2002): n - (max total overlap of a one-to-one matching of
#       blocks of p1 to blocks of p2).
#   VI  (Meila 2003): H(p1) + H(p2) - 2 * MI(p1, p2), natural logs, where
#       H(p) = -sum_k (n_k/n) ln(n_k/n) and
#       MI = sum_ij (n_ij/n) ln(n * n_ij / (a_i * b_j)).
#   NVI: VI / ln(n).
#   ARI (Hubert & Arabie 1985): (S - E) / (M - E), where
#       S = sum_ij C(n_ij, 2), A = sum_i C(a_i, 2), B = sum_j C(b_j, 2),
#       E = A * B / C(n, 2), M = (A + B) / 2.
# ---------------------------------------------------------------------------

LN2 = math.log(2.0)
LN3 = math.log(3.0)

# Case "crossed": (0,0,1,1) vs (0,1,0,1), n = 4
#   Contingency [[1,1],[1,1]]; best matching overlap = 2 -> PD = 4 - 2 = 2
#   H1 = H2 = ln2; every cell: (1/4) ln(4*1/(2*2)) = 0 -> MI = 0
#   VI = 2 ln2; NVI = 2 ln2 / ln4 = 1.0
#   S = 0, A = 2, B = 2, E = 2*2/6 = 2/3, M = 2 -> ARI = (-2/3)/(4/3) = -0.5
CROSSED = {
    "partition_distance": 2,
    "vi_distance": 2.0 * LN2,
    "normalized_vi_distance": 1.0,
    "adjusted_rand_index": -0.5,
}

# Case "refined": (0,0,1,1) vs (0,0,1,2), n = 4
#   Contingency [[2,0,0],[0,1,1]]; best overlap = 2 + 1 = 3 -> PD = 1
#   H1 = ln2; H2 = -(1/2 ln 1/2 + 2 * 1/4 ln 1/4) = 1.5 ln2
#   p2 refines p1 so MI = H1 = ln2 -> VI = ln2 + 1.5 ln2 - 2 ln2 = 0.5 ln2
#   NVI = 0.5 ln2 / (2 ln2) = 0.25
#   S = 1, A = 2, B = 1, E = 2/6 = 1/3, M = 1.5 -> ARI = (2/3)/(7/6) = 4/7
REFINED = {
    "partition_distance": 1,
    "vi_distance": 0.5 * LN2,
    "normalized_vi_distance": 0.25,
    "adjusted_rand_index": 4.0 / 7.0,
}

# Case "shifted": (0,1,0,1) vs (0,0,1,2), n = 4
#   p1 blocks {0,2},{1,3}; p2 blocks {0,1},{2},{3}
#   Contingency [[1,1,0],[1,0,1]]; best overlap = 2 -> PD = 2
#   H1 = ln2, H2 = 1.5 ln2
#   MI: cells (A,X): (1/4) ln(4/(2*2)) = 0; (A,Y): (1/4) ln(4/(2*1)) = ln2/4;
#       (B,X): 0; (B,Z): ln2/4 -> MI = 0.5 ln2
#   VI = ln2 + 1.5 ln2 - ln2 = 1.5 ln2; NVI = 1.5 ln2 / (2 ln2) = 0.75
#   S = 0, A = 2, B = 1, E = 1/3, M = 1.5 -> ARI = (-1/3)/(7/6) = -2/7
SHIFTED = {
    "partition_distance": 2,
    "vi_distance": 1.5 * LN2,
    "normalized_vi_distance": 0.75,
    "adjusted_rand_index": -2.0 / 7.0,
}

# Case "six": (0,0,0,1,1,1) vs (0,0,1,1,2,2), n = 6
#   p1 blocks A={0,1,2}, B={3,4,5}; p2 blocks X={0,1}, Y={2,3}, Z={4,5}
#   Contingency A:[2,1,0], B:[0,1,2]; best overlap A-X + B-Z = 4 -> PD = 2
#   H1 = ln2, H2 = ln3
#   MI: (A,X): (2/6) ln(6*2/(3*2)) = (1/3) ln2; (A,Y): (1/6) ln(6/(3*2)) = 0;
#       (B,Y): 0; (B,Z): (1/3) ln2 -> MI = (2/3) ln2
#   VI = ln2 + ln3 - (4/3) ln2 = ln3 - (1/3) ln2 (~0.867563)
#   NVI = VI / ln6
#   S = 1 + 1 = 2, A = 3 + 3 = 6, B = 1 + 1 + 1 = 3, C(6,2) = 15,
#   E = 18/15 = 1.2, M = 4.5 -> ARI = 0.8/3.3 = 8/33
SIX = {
    "partition_distance": 2,
    "vi_distance": LN3 - (LN2 / 3.0),
    "normalized_vi_distance": (LN3 - (LN2 / 3.0)) / math.log(6.0),
    "adjusted_rand_index": 8.0 / 33.0,
}

# Case "extremes": all singletons (0,1,2,3) vs one block (0,0,0,0), n = 4
#   Best overlap = 1 -> PD = 3
#   H1 = ln4, H2 = 0, MI = 0 -> VI = ln4; NVI = ln4/ln4 = 1.0
#   S = 0, A = 0, B = 6, E = 0, M = 3 -> ARI = 0/3 = 0.0
EXTREMES = {
    "partition_distance": 3,
    "vi_distance": math.log(4.0),
    "normalized_vi_distance": 1.0,
    "adjusted_rand_index": 0.0,
}


def _sp(labels):
    return partition.SetPartition.get_from_indices(labels)


class TestPartitionStatisticsConstant(unittest.TestCase):
    def test_exact_value(self):
        self.assertEqual(
            partition.PARTITION_STATISTICS,
            (
                "partition_distance",
                "vi_distance",
                "normalized_vi_distance",
                "adjusted_rand_index",
            ),
        )
        self.assertIsInstance(partition.PARTITION_STATISTICS, tuple)


class TestNormalizedVariationOfInfoDistance(unittest.TestCase):
    def test_identical(self):
        p = [0, 1, 1, 0, 2, 3, 0, 0, 1]
        self.assertAlmostEqual(
            partition.normalized_variation_of_info_distance(p, p), 0.0)

    def test_identical_label_switch(self):
        p1 = [0, 1, 1, 0, 2, 3, 0, 0, 1]
        p2 = [1, 0, 0, 1, 2, 3, 1, 1, 0]
        self.assertAlmostEqual(
            partition.normalized_variation_of_info_distance(p1, p2), 0.0)

    def test_extremes_is_one(self):
        # VI(all singletons, one block) = ln n, so NVI = 1 for any n > 1
        for n in (2, 3, 4, 10, 100):
            singletons = list(range(n))
            one_block = [0] * n
            self.assertAlmostEqual(
                partition.normalized_variation_of_info_distance(
                    singletons, one_block),
                1.0)
            self.assertAlmostEqual(
                partition.normalized_variation_of_info_distance(
                    one_block, singletons),
                1.0)

    def test_single_element(self):
        # ln(1) = 0; defined to be 0.0 rather than dividing by zero
        d = partition.normalized_variation_of_info_distance([0], [0])
        self.assertEqual(d, 0.0)

    def test_crossed(self):
        self.assertAlmostEqual(
            partition.normalized_variation_of_info_distance(
                [0, 0, 1, 1], [0, 1, 0, 1]),
            CROSSED["normalized_vi_distance"])

    def test_refined_and_symmetry(self):
        d1 = partition.normalized_variation_of_info_distance(
            [0, 0, 1, 1], [0, 0, 1, 2])
        d2 = partition.normalized_variation_of_info_distance(
            [0, 0, 1, 2], [0, 0, 1, 1])
        self.assertAlmostEqual(d1, REFINED["normalized_vi_distance"])
        self.assertAlmostEqual(d2, REFINED["normalized_vi_distance"])

    def test_shifted(self):
        self.assertAlmostEqual(
            partition.normalized_variation_of_info_distance(
                [0, 1, 0, 1], [0, 0, 1, 2]),
            SHIFTED["normalized_vi_distance"])

    def test_six(self):
        self.assertAlmostEqual(
            partition.normalized_variation_of_info_distance(
                [0, 0, 0, 1, 1, 1], [0, 0, 1, 1, 2, 2]),
            SIX["normalized_vi_distance"])

    def test_micans_c1_c2(self):
        # VI for this pair is 0.594 (see TestVariationOfInfoDistance);
        # derived: n = 16, p1 = 8/8, p2 = 10/6, contingency [[8,0],[2,6]]
        #   H1 = ln2
        #   H2 = -(10/16 ln(10/16) + 6/16 ln(6/16))
        #   MI = 8/16 ln(16*8/(8*10)) + 2/16 ln(16*2/(8*10))
        #        + 6/16 ln(16*6/(8*6))
        c1 = [0] * 8 + [1] * 8
        c2 = [0] * 10 + [1] * 6
        h1 = LN2
        h2 = -((10/16) * math.log(10/16) + (6/16) * math.log(6/16))
        mi = ((8/16) * math.log(16*8/(8*10))
              + (2/16) * math.log(16*2/(8*10))
              + (6/16) * math.log(16*6/(8*6)))
        expected = (h1 + h2 - 2 * mi) / math.log(16)
        self.assertAlmostEqual(
            partition.normalized_variation_of_info_distance(c1, c2),
            expected)
        # sanity check on our own hand derivation against the known VI
        self.assertAlmostEqual(h1 + h2 - 2 * mi, 0.594, places=3)

    def test_string_labels(self):
        self.assertAlmostEqual(
            partition.normalized_variation_of_info_distance(
                ["a", "a", "b", "b"], ["x", "y", "x", "y"]),
            1.0)


class TestSetPartitionNviDistance(unittest.TestCase):
    def test_identical(self):
        p1 = _sp((0, 0, 1, 2, 2))
        p2 = _sp(("b", "b", "a", "c", "c"))
        self.assertAlmostEqual(p1.nvi_distance(p2), 0.0)
        self.assertAlmostEqual(p2.nvi_distance(p1), 0.0)

    def test_six(self):
        p1 = _sp((0, 0, 0, 1, 1, 1))
        p2 = _sp((0, 0, 1, 1, 2, 2))
        self.assertAlmostEqual(p1.nvi_distance(p2),
                SIX["normalized_vi_distance"])
        self.assertAlmostEqual(p2.nvi_distance(p1),
                SIX["normalized_vi_distance"])

    def test_extremes(self):
        p1 = _sp((0, 1, 2, 3, 4))
        p2 = _sp((0, 0, 0, 0, 0))
        self.assertAlmostEqual(p1.nvi_distance(p2), 1.0)

    def test_single_element(self):
        p1 = _sp(("a",))
        p2 = _sp(("z",))
        self.assertEqual(p1.nvi_distance(p2), 0.0)

    def test_nvi_is_vi_over_ln_n(self):
        p1 = _sp((0, 1, 0, 1))
        p2 = _sp((0, 0, 1, 2))
        self.assertAlmostEqual(p1.vi_distance(p2), SHIFTED["vi_distance"])
        self.assertAlmostEqual(p1.nvi_distance(p2),
                SHIFTED["vi_distance"] / math.log(4.0))


class TestParsePartitionString(unittest.TestCase):
    def test_numbers(self):
        self.assertEqual(partition.parse_partition_string("0,0,1,1"),
                ("0", "0", "1", "1"))

    def test_returns_tuple_of_str(self):
        p = partition.parse_partition_string("0,1,2")
        self.assertIsInstance(p, tuple)
        for label in p:
            self.assertIsInstance(label, str)

    def test_letters(self):
        self.assertEqual(partition.parse_partition_string("A,A,B,C"),
                ("A", "A", "B", "C"))

    def test_single_label(self):
        self.assertEqual(partition.parse_partition_string("A"), ("A",))

    def test_strips_whitespace(self):
        self.assertEqual(
            partition.parse_partition_string("  a , b,c ,\td  "),
            ("a", "b", "c", "d"))

    def test_internal_spaces_kept(self):
        self.assertEqual(
            partition.parse_partition_string("pop A, pop B ,pop A"),
            ("pop A", "pop B", "pop A"))

    def test_exact_string_labels(self):
        self.assertEqual(
            partition.parse_partition_string("01,1,1.0,a,A"),
            ("01", "1", "1.0", "a", "A"))

    def test_exact_labels_give_distinct_blocks(self):
        # "01", "1", and "1.0" are three different labels, as are "a"/"A"
        p = _sp(partition.parse_partition_string("01,1,1.0,a,A"))
        self.assertEqual(p.number_of_subsets, 5)
        self.assertEqual(p.as_indices(), (0, 1, 2, 3, 4))

    def test_empty_string(self):
        self.assertRaises(errors.InvalidSetPartitionError,
                partition.parse_partition_string, "")

    def test_whitespace_only(self):
        self.assertRaises(errors.InvalidSetPartitionError,
                partition.parse_partition_string, "   \t ")

    def test_empty_middle_label(self):
        self.assertRaises(errors.InvalidSetPartitionError,
                partition.parse_partition_string, "0,,1")

    def test_trailing_comma(self):
        self.assertRaises(errors.InvalidSetPartitionError,
                partition.parse_partition_string, "0,1,")

    def test_leading_comma(self):
        self.assertRaises(errors.InvalidSetPartitionError,
                partition.parse_partition_string, ",0,1")

    def test_whitespace_label(self):
        self.assertRaises(errors.InvalidSetPartitionError,
                partition.parse_partition_string, " , ")
        self.assertRaises(errors.InvalidSetPartitionError,
                partition.parse_partition_string, "0, ,1")


class TestParsePartitionTable(PycoevolityTestCase):
    def setUp(self):
        self.set_up()

    def tearDown(self):
        self.tear_down()

    def write_table(self, text, newline=None):
        path = self.get_test_path(prefix="partition-table-")
        with open(path, "w", newline=newline) as out:
            out.write(text)
        return path

    def test_simple_tab(self):
        path = self.write_table(
            "element\ttrue\test\n"
            "a\t0\t0\n"
            "b\t0\t1\n"
            "c\t1\t1\n")
        elements, parts = partition.parse_partition_table(path)
        self.assertEqual(elements, ("a", "b", "c"))
        self.assertIsInstance(elements, tuple)
        self.assertEqual(list(parts.keys()), ["true", "est"])
        self.assertEqual(parts["true"], ("0", "0", "1"))
        self.assertEqual(parts["est"], ("0", "1", "1"))
        self.assertIsInstance(parts["true"], tuple)

    def test_column_order_preserved(self):
        # keys must follow column order, not sorted order
        path = self.write_table(
            "id\tzeta\talpha\tmid\n"
            "a\t0\t0\t0\n"
            "b\t1\t0\t1\n")
        _, parts = partition.parse_partition_table(path)
        self.assertEqual(list(parts.keys()), ["zeta", "alpha", "mid"])
        self.assertEqual(parts["zeta"], ("0", "1"))
        self.assertEqual(parts["alpha"], ("0", "0"))
        self.assertEqual(parts["mid"], ("0", "1"))

    def test_first_header_ignored(self):
        # The first column holds element names whatever its header says,
        # even if the header looks like a partition name.
        path = self.write_table(
            "p0\tp1\n"
            "x\tA\n"
            "y\tB\n")
        elements, parts = partition.parse_partition_table(path)
        self.assertEqual(elements, ("x", "y"))
        self.assertEqual(list(parts.keys()), ["p1"])

    def test_single_partition_column_valid(self):
        path = self.write_table(
            "element\tonly\n"
            "a\t0\n"
            "b\t1\n")
        elements, parts = partition.parse_partition_table(path)
        self.assertEqual(elements, ("a", "b"))
        self.assertEqual(parts, {"only": ("0", "1")})

    def test_numeric_looking_names_are_strings(self):
        path = self.write_table(
            "element\t2\t1\n"
            "1\t01\t1.0\n"
            "2\t1\t1\n")
        elements, parts = partition.parse_partition_table(path)
        self.assertEqual(elements, ("1", "2"))
        self.assertEqual(list(parts.keys()), ["2", "1"])
        self.assertEqual(parts["2"], ("01", "1"))
        self.assertEqual(parts["1"], ("1.0", "1"))

    def test_comments_and_blank_lines(self):
        path = self.write_table(
            "# a leading comment\n"
            "\n"
            "   \n"
            "  # indented comment\n"
            "element\tp1\tp2\n"
            "# between rows\n"
            "a\tA\tB\n"
            "\n"
            "b\tA\tA\n"
            "\t  \n"
            "c\tB\tA\n"
            "# trailing comment\n"
            "\n")
        elements, parts = partition.parse_partition_table(path)
        self.assertEqual(elements, ("a", "b", "c"))
        self.assertEqual(parts["p1"], ("A", "A", "B"))
        self.assertEqual(parts["p2"], ("B", "A", "A"))
        self.assertEqual(list(parts.keys()), ["p1", "p2"])

    def test_no_trailing_newline(self):
        path = self.write_table(
            "element\tp1\tp2\n"
            "a\t0\t1\n"
            "b\t0\t0")
        elements, parts = partition.parse_partition_table(path)
        self.assertEqual(elements, ("a", "b"))
        self.assertEqual(parts["p2"], ("1", "0"))

    def test_crlf_line_endings(self):
        path = self.write_table(
            "element\tp1\tp2\r\n"
            "a\t0\t1\r\n"
            "b\t0\t0\r\n",
            newline="")
        elements, parts = partition.parse_partition_table(path)
        self.assertEqual(elements, ("a", "b"))
        self.assertEqual(list(parts.keys()), ["p1", "p2"])
        self.assertEqual(parts["p1"], ("0", "0"))
        self.assertEqual(parts["p2"], ("1", "0"))

    def test_fields_stripped(self):
        path = self.write_table(
            "element \t p1\tp2  \n"
            "  a\t 0 \t1\n"
            "b  \t0\t  0\n")
        elements, parts = partition.parse_partition_table(path)
        self.assertEqual(elements, ("a", "b"))
        self.assertEqual(list(parts.keys()), ["p1", "p2"])
        self.assertEqual(parts["p1"], ("0", "0"))
        self.assertEqual(parts["p2"], ("1", "0"))

    def test_spaces_inside_fields_kept_with_tab_sep(self):
        path = self.write_table(
            "element\tmodel one\tmodel two\n"
            "pop A\tgroup 1\tg\n"
            "pop B\tgroup 1\th\n"
            "pop C\tgroup 2\th\n")
        elements, parts = partition.parse_partition_table(path)
        self.assertEqual(elements, ("pop A", "pop B", "pop C"))
        self.assertEqual(list(parts.keys()), ["model one", "model two"])
        self.assertEqual(parts["model one"], ("group 1", "group 1", "group 2"))
        self.assertEqual(parts["model two"], ("g", "h", "h"))

    def test_comma_sep(self):
        path = self.write_table(
            "element,p1,p2\n"
            "# comment\n"
            "a, 0,1\n"
            "b ,0 , 0\n"
            "c,1,0\n")
        elements, parts = partition.parse_partition_table(path, sep=",")
        self.assertEqual(elements, ("a", "b", "c"))
        self.assertEqual(list(parts.keys()), ["p1", "p2"])
        self.assertEqual(parts["p1"], ("0", "0", "1"))
        self.assertEqual(parts["p2"], ("1", "0", "0"))

    def test_comma_sep_keyword_and_positional(self):
        path = self.write_table(
            "element,p1\n"
            "a,0\n"
            "b,1\n")
        r1 = partition.parse_partition_table(path, ",")
        r2 = partition.parse_partition_table(path, sep=",")
        self.assertEqual(r1, (("a", "b"), {"p1": ("0", "1")}))
        self.assertEqual(r2, (("a", "b"), {"p1": ("0", "1")}))

    def test_comma_file_with_default_sep_fails(self):
        # With the default tab separator the header is a single field,
        # so there is no partition column.
        path = self.write_table(
            "element,p1,p2\n"
            "a,0,1\n"
            "b,0,0\n")
        self.assertRaises(errors.PycoevolityError,
                partition.parse_partition_table, path)

    def test_tab_file_with_comma_sep_fails(self):
        # sep is honored: a tab file read with sep="," has one field per
        # line, so there is no partition column
        path = self.write_table(
            "element\tp1\n"
            "a\t0\n")
        self.assertRaises(errors.PycoevolityError,
                partition.parse_partition_table, path, sep=",")

    def test_parsed_partitions_compare(self):
        path = self.write_table(
            "element\tp1\tp2\n"
            "a\t0\t0\n"
            "b\t0\t0\n"
            "c\t0\t1\n"
            "d\t1\t1\n"
            "e\t1\t2\n"
            "f\t1\t2\n")
        _, parts = partition.parse_partition_table(path)
        p1 = _sp(parts["p1"])
        p2 = _sp(parts["p2"])
        self.assertEqual(p1.distance(p2), SIX["partition_distance"])
        self.assertAlmostEqual(p1.vi_distance(p2), SIX["vi_distance"])

    def test_error_header_only_one_field(self):
        path = self.write_table(
            "element\n"
            "a\n"
            "b\n")
        self.assertRaises(errors.PycoevolityError,
                partition.parse_partition_table, path)

    def test_error_duplicate_partition_names(self):
        path = self.write_table(
            "element\tp1\tp1\n"
            "a\t0\t0\n"
            "b\t1\t0\n")
        self.assertRaises(errors.PycoevolityError,
                partition.parse_partition_table, path)

    def test_error_duplicate_partition_names_after_strip(self):
        path = self.write_table(
            "element\tp1\t p1 \n"
            "a\t0\t0\n"
            "b\t1\t0\n")
        self.assertRaises(errors.PycoevolityError,
                partition.parse_partition_table, path)

    def test_error_duplicate_element_names(self):
        path = self.write_table(
            "element\tp1\tp2\n"
            "a\t0\t0\n"
            "b\t1\t0\n"
            "a\t1\t1\n")
        self.assertRaises(errors.PycoevolityError,
                partition.parse_partition_table, path)

    def test_error_empty_label_field(self):
        path = self.write_table(
            "element\tp1\tp2\n"
            "a\t0\t\n"
            "b\t1\t0\n")
        self.assertRaises(errors.PycoevolityError,
                partition.parse_partition_table, path)

    def test_error_whitespace_label_field(self):
        path = self.write_table(
            "element\tp1\tp2\n"
            "a\t  \t0\n"
            "b\t1\t0\n")
        self.assertRaises(errors.PycoevolityError,
                partition.parse_partition_table, path)

    def test_error_empty_element_name(self):
        path = self.write_table(
            "element\tp1\tp2\n"
            "\t0\t0\n"
            "b\t1\t0\n")
        self.assertRaises(errors.PycoevolityError,
                partition.parse_partition_table, path)

    def test_error_empty_partition_name(self):
        path = self.write_table(
            "element\tp1\t\tp3\n"
            "a\t0\t0\t0\n"
            "b\t1\t0\t1\n")
        self.assertRaises(errors.PycoevolityError,
                partition.parse_partition_table, path)

    def test_error_row_too_few_fields(self):
        path = self.write_table(
            "element\tp1\tp2\n"
            "a\t0\t0\n"
            "b\t1\n")
        self.assertRaises(errors.PycoevolityError,
                partition.parse_partition_table, path)

    def test_error_row_too_many_fields(self):
        path = self.write_table(
            "element\tp1\tp2\n"
            "a\t0\t0\t0\n"
            "b\t1\t0\n")
        self.assertRaises(errors.PycoevolityError,
                partition.parse_partition_table, path)

    def test_error_no_data_rows(self):
        path = self.write_table(
            "element\tp1\tp2\n")
        self.assertRaises(errors.PycoevolityError,
                partition.parse_partition_table, path)

    def test_error_no_data_rows_only_comments_after_header(self):
        path = self.write_table(
            "element\tp1\tp2\n"
            "# nothing here\n"
            "\n")
        self.assertRaises(errors.PycoevolityError,
                partition.parse_partition_table, path)

    def test_error_empty_file(self):
        path = self.write_table("")
        self.assertRaises(errors.PycoevolityError,
                partition.parse_partition_table, path)

    def test_error_only_comments_and_blanks(self):
        path = self.write_table(
            "# comment\n"
            "\n"
            "   \n"
            "# another\n")
        self.assertRaises(errors.PycoevolityError,
                partition.parse_partition_table, path)

    def test_error_empty_sep(self):
        path = self.write_table(
            "element\tp1\tp2\n"
            "a\t0\t0\n")
        self.assertRaises(errors.PycoevolityError,
                partition.parse_partition_table, path, sep = "")

    def test_error_not_utf8_text(self):
        path = self.get_test_path(prefix = "partition-table-")
        with open(path, "wb") as out:
            out.write(b"element\tp1\tp2\na\t\xff\xfe\t0\n")
        self.assertRaises(errors.PycoevolityError,
                partition.parse_partition_table, path)


class TestGetPartitionPairs(unittest.TestCase):
    def test_all_pairs_three(self):
        self.assertEqual(
            partition.get_partition_pairs(("a", "b", "c")),
            [("a", "b"), ("a", "c"), ("b", "c")])

    def test_all_pairs_two(self):
        self.assertEqual(
            partition.get_partition_pairs(["x", "y"]),
            [("x", "y")])

    def test_all_pairs_four_order(self):
        # follows input order, not sorted order
        self.assertEqual(
            partition.get_partition_pairs(["d", "b", "c", "a"]),
            [("d", "b"), ("d", "c"), ("d", "a"),
             ("b", "c"), ("b", "a"),
             ("c", "a")])

    def test_all_pairs_one_name(self):
        self.assertEqual(partition.get_partition_pairs(["a"]), [])

    def test_all_pairs_reference_none_explicit(self):
        self.assertEqual(
            partition.get_partition_pairs(("a", "b", "c"), reference=None),
            [("a", "b"), ("a", "c"), ("b", "c")])

    def test_reference_middle(self):
        self.assertEqual(
            partition.get_partition_pairs(("a", "b", "c"), reference="b"),
            [("b", "a"), ("b", "c")])

    def test_reference_first(self):
        self.assertEqual(
            partition.get_partition_pairs(("a", "b", "c", "d"),
                    reference="a"),
            [("a", "b"), ("a", "c"), ("a", "d")])

    def test_reference_last(self):
        self.assertEqual(
            partition.get_partition_pairs(("a", "b", "c", "d"),
                    reference="d"),
            [("d", "a"), ("d", "b"), ("d", "c")])

    def test_reference_two_names(self):
        self.assertEqual(
            partition.get_partition_pairs(("1", "2"), reference="2"),
            [("2", "1")])

    def test_reference_numeric_string_names(self):
        self.assertEqual(
            partition.get_partition_pairs(("1", "2", "3"), reference="3"),
            [("3", "1"), ("3", "2")])

    def test_reference_not_in_names(self):
        self.assertRaises(errors.PycoevolityError,
                partition.get_partition_pairs, ("a", "b", "c"), reference="z")

    def test_reference_exact_match_required(self):
        self.assertRaises(errors.PycoevolityError,
                partition.get_partition_pairs, ("a", "b", "c"), reference="A")
        self.assertRaises(errors.PycoevolityError,
                partition.get_partition_pairs, ("1", "2"), reference=1)


class TestComparePartitions(unittest.TestCase):
    def assert_stats(self, result, expected):
        self.assertEqual(list(result.keys()), list(expected.keys()))
        for k, v in expected.items():
            if k == "partition_distance":
                self.assertEqual(result[k], v)
                self.assertEqual(int(result[k]), result[k])
            else:
                self.assertAlmostEqual(result[k], v)

    def test_all_stats_default(self):
        r = partition.compare_partitions(_sp((0, 0, 1, 1)), _sp((0, 1, 0, 1)))
        self.assertEqual(tuple(r.keys()), partition.PARTITION_STATISTICS)
        self.assert_stats(r, CROSSED)

    def test_explicit_none(self):
        r = partition.compare_partitions(_sp((0, 0, 1, 1)), _sp((0, 0, 1, 2)),
                statistics=None)
        self.assert_stats(r, REFINED)

    def test_refined_symmetric(self):
        r1 = partition.compare_partitions(_sp((0, 0, 1, 1)), _sp((0, 0, 1, 2)))
        r2 = partition.compare_partitions(_sp((0, 0, 1, 2)), _sp((0, 0, 1, 1)))
        self.assert_stats(r1, REFINED)
        self.assert_stats(r2, REFINED)

    def test_shifted(self):
        r = partition.compare_partitions(_sp((0, 1, 0, 1)), _sp((0, 0, 1, 2)))
        self.assert_stats(r, SHIFTED)

    def test_six(self):
        r = partition.compare_partitions(
                _sp((0, 0, 0, 1, 1, 1)), _sp((0, 0, 1, 1, 2, 2)))
        self.assert_stats(r, SIX)
        r = partition.compare_partitions(
                _sp((0, 0, 1, 1, 2, 2)), _sp((0, 0, 0, 1, 1, 1)))
        self.assert_stats(r, SIX)

    def test_extremes(self):
        r = partition.compare_partitions(_sp((0, 1, 2, 3)), _sp((0, 0, 0, 0)))
        self.assert_stats(r, EXTREMES)

    def test_identical(self):
        expected = {
            "partition_distance": 0,
            "vi_distance": 0.0,
            "normalized_vi_distance": 0.0,
            "adjusted_rand_index": 1.0,
        }
        p1 = _sp((0, 1, 1, 0, 2, 3, 0, 0, 1))
        p2 = _sp(("b", "a", "a", "b", "c", "d", "b", "b", "a"))
        self.assert_stats(partition.compare_partitions(p1, p2), expected)
        self.assert_stats(partition.compare_partitions(p1, p1), expected)

    def test_single_element(self):
        # n = 1: everything is trivially identical
        expected = {
            "partition_distance": 0,
            "vi_distance": 0.0,
            "normalized_vi_distance": 0.0,
            "adjusted_rand_index": 1.0,
        }
        r = partition.compare_partitions(_sp(("a",)), _sp(("q",)))
        self.assert_stats(r, expected)

    def test_label_invariance(self):
        r_num = partition.compare_partitions(
                _sp(partition.parse_partition_string("0,0,1,1")),
                _sp(partition.parse_partition_string("0,1,0,1")))
        r_str = partition.compare_partitions(
                _sp(partition.parse_partition_string("A,A,B,B")),
                _sp(partition.parse_partition_string("y,x,y,x")))
        self.assert_stats(r_num, CROSSED)
        self.assert_stats(r_str, CROSSED)

    def test_exact_string_labels(self):
        # "1" and "01" are different labels: (1,01,1,01) is two blocks
        # {0,2},{1,3}, identical in structure to (0,1,0,1)
        p1 = _sp(partition.parse_partition_string("1,01,1,01"))
        p2 = _sp(partition.parse_partition_string("0,0,1,2"))
        self.assert_stats(partition.compare_partitions(p1, p2), SHIFTED)
        # whereas "1" vs " 1 " are the same label after stripping
        p3 = _sp(partition.parse_partition_string("1, 1 ,2,2"))
        self.assert_stats(partition.compare_partitions(p3, p2), REFINED)

    def test_case_sensitive_labels(self):
        # "a" and "A" are different labels -> all singletons
        p1 = _sp(partition.parse_partition_string("a,A,b,B"))
        p2 = _sp(partition.parse_partition_string("x,x,x,x"))
        self.assert_stats(partition.compare_partitions(p1, p2), EXTREMES)

    def test_single_statistic(self):
        p1 = _sp((0, 0, 0, 1, 1, 1))
        p2 = _sp((0, 0, 1, 1, 2, 2))
        for stat in partition.PARTITION_STATISTICS:
            r = partition.compare_partitions(p1, p2, statistics=[stat])
            self.assertEqual(list(r.keys()), [stat])
            self.assert_stats(r, {stat: SIX[stat]})

    def test_statistics_order_follows_constant(self):
        p1 = _sp((0, 0, 1, 1))
        p2 = _sp((0, 0, 1, 2))
        r = partition.compare_partitions(p1, p2,
                statistics=["adjusted_rand_index", "partition_distance"])
        self.assert_stats(r, {
            "partition_distance": REFINED["partition_distance"],
            "adjusted_rand_index": REFINED["adjusted_rand_index"],
        })
        r = partition.compare_partitions(p1, p2,
                statistics=("normalized_vi_distance", "vi_distance",
                        "adjusted_rand_index"))
        self.assert_stats(r, {
            "vi_distance": REFINED["vi_distance"],
            "normalized_vi_distance": REFINED["normalized_vi_distance"],
            "adjusted_rand_index": REFINED["adjusted_rand_index"],
        })
        r = partition.compare_partitions(p1, p2,
                statistics=reversed(partition.PARTITION_STATISTICS))
        self.assert_stats(r, REFINED)

    def test_statistics_generator(self):
        p1 = _sp((0, 1, 0, 1))
        p2 = _sp((0, 0, 1, 2))
        r = partition.compare_partitions(p1, p2,
                statistics=(s for s in ["vi_distance", "partition_distance"]))
        self.assert_stats(r, {
            "partition_distance": SHIFTED["partition_distance"],
            "vi_distance": SHIFTED["vi_distance"],
        })

    def test_unknown_statistic(self):
        p1 = _sp((0, 0, 1, 1))
        p2 = _sp((0, 1, 0, 1))
        self.assertRaises(errors.PycoevolityError,
                partition.compare_partitions, p1, p2, statistics=["rand"])
        self.assertRaises(errors.PycoevolityError,
                partition.compare_partitions, p1, p2,
                statistics=["vi_distance", "nvi"])

    def test_different_number_of_elements(self):
        p1 = _sp((0, 0, 1, 1))
        p2 = _sp((0, 0, 1))
        self.assertRaises(errors.InvalidSetPartitionError,
                partition.compare_partitions, p1, p2)
        self.assertRaises(errors.InvalidSetPartitionError,
                partition.compare_partitions, p2, p1)
        self.assertRaises(errors.InvalidSetPartitionError,
                partition.compare_partitions, p1, p2,
                statistics=["adjusted_rand_index"])
