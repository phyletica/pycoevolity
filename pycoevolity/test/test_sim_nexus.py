#! /usr/bin/env python

"""
Tests of `pycoevolity.sim_nexus`, which reads and writes the NEXUS files
simcoevolity writes with `--nexus` (and `--charsets`), and makes copies of
them with one variable site per locus.

The hand-written fixtures are in test/data/sim-nexus (0-based column indices
below; '?' and '-' are missing):

``mixed.nex``
    4 taxa ('pop1 0000', 'pop1 0001', 'pop2 0000', 'pop2 0001'), 10 sites,
    charsets locus1=1-4, locus2=5-7, locus3=8-10. Columns:

    index  0     1     2     3     4     5     6     7     8     9
    column 0000  0101  0?0-  0?1?  1111  ????  1100  0000  1111  ----

    so the variable sites are 1, 3 (locus1) and 6 (locus2); locus3 has none.

``forced.nex``
    4 taxa (as mixed.nex), 8 sites, charsets locus1=1-3, locus2=4-5,
    locus3=6-8. Columns: 0000, 0110, 1?11, 1111, 0-0?, ????, 1111, 0?01:
    one variable site in locus1 (1) and in locus3 (7), none in locus2.

``several.nex``
    4 taxa (as mixed.nex), 14 sites, charsets locus1=1-5, locus2=6-8,
    locus3=9-14. Every site of locus1 and locus3 is variable; locus2's are
    not (columns 000- -> constant, 1111, ???-).

``invariant.nex``
    3 taxa, 5 sites, charsets locus1=1-2, locus2=3-5, no variable site.

``no-sets.nex``
    3 taxa with unquoted labels (a, b, c), lower-case keywords, no sets
    block.

Expected values are written out by hand from these files.
"""

import os
import shutil
import unittest
import logging

from pycoevolity import errors
from pycoevolity.test.support import package_paths
from pycoevolity.test.support.pycoevolity_test_case import PycoevolityTestCase

_LOG = logging.getLogger(__name__)

FIXTURE_DIR = package_paths.data_path("sim-nexus")

def fixture_path(name):
    return os.path.join(FIXTURE_DIR, name)

def sim_nexus():
    # Imported here, so that the other tests of the suite run (and these
    # fail one by one) when the module is missing
    from pycoevolity import sim_nexus
    return sim_nexus

FORMAT_LINE = 'Format datatype=standard symbols="01" missing=? gap=-;'
LABELS = ["pop1 0000", "pop1 0001", "pop2 0000", "pop2 0001"]

MIXED_SEQUENCES = [
    "00001?101-",
    "01??1?101-",
    "00011?001-",
    "01-?1?001-",
]

# The columns of several.nex, by hand, as strings of the 4 taxa's
# characters
SEVERAL_LOCUS1_COLUMNS = {"0010", "1011", "0100", "1101", "0001"}
SEVERAL_LOCUS3_COLUMNS = {"0110", "1011", "1101", "0100", "100?", "0011"}


class StubRng(object):
    """
    An `rng` whose `choice` records the sequence it is given and returns the
    element at `index`.
    """
    def __init__(self, index = 0):
        self.index = index
        self.calls = []

    def choice(self, seq):
        self.calls.append(list(seq))
        return seq[self.index]


def columns(sequences):
    """The columns of equal-length sequences, as strings."""
    return ["".join(s[i] for s in sequences)
        for i in range(len(sequences[0]))]


class ReadNexusTestCase(PycoevolityTestCase):

    def setUp(self):
        self.set_up()

    def tearDown(self):
        self.tear_down()

    def test_mixed(self):
        self.assertEqual(sim_nexus().read_nexus(fixture_path("mixed.nex")), {
            "format": FORMAT_LINE,
            "labels": LABELS,
            "sequences": MIXED_SEQUENCES,
            "charsets": [("locus1", 1, 4), ("locus2", 5, 7),
                ("locus3", 8, 10)],
        })

    def test_charsets_are_tuples_or_lists(self):
        d = sim_nexus().read_nexus(fixture_path("forced.nex"))
        self.assertEqual([tuple(c) for c in d["charsets"]],
            [("locus1", 1, 3), ("locus2", 4, 5), ("locus3", 6, 8)])
        for name, start, end in d["charsets"]:
            self.assertIsInstance(start, int)
            self.assertIsInstance(end, int)

    def test_no_sets_block_unquoted_labels_lower_case(self):
        self.assertEqual(sim_nexus().read_nexus(fixture_path("no-sets.nex")), {
            "format":
                'format datatype=standard symbols="01" missing=? gap=-;',
            "labels": ["a", "b", "c"],
            "sequences": ["0101", "0011", "0?10"],
            "charsets": [],
        })

    def write(self, text):
        path = self.get_test_path(prefix = "bad-")
        with open(path, "w") as f:
            f.write(text)
        return path

    def forced_text(self):
        with open(fixture_path("forced.nex")) as f:
            return f.read()

    def assert_error(self, text):
        path = self.write(text)
        with self.assertRaises(errors.SimulationStudyError) as cm:
            sim_nexus().read_nexus(path)
        self.assertIn(path, str(cm.exception))

    def replaced(self, old, new):
        text = self.forced_text()
        self.assertEqual(text.count(old), 1, msg = old)
        return text.replace(old, new)

    def test_fixture_text_is_valid(self):
        # The text the error cases are made from
        path = self.write(self.forced_text())
        d = sim_nexus().read_nexus(path)
        self.assertEqual(d["labels"], LABELS)

    def test_not_nexus(self):
        self.assert_error(self.replaced("#NEXUS\n", "#NEXUX\n"))
        self.assert_error(self.replaced("#NEXUS\n", ""))

    def test_sequence_length_not_nchar(self):
        # One sequence too short
        self.assert_error(self.replaced("'pop2 0000'  01110?10",
            "'pop2 0000'  01110?1"))
        # All sequences shorter than nchar
        self.assert_error(self.replaced("nchar=8", "nchar=9"))
        # All longer
        self.assert_error(self.replaced("nchar=8", "nchar=7"))

    def test_number_of_sequences_not_ntax(self):
        self.assert_error(self.replaced("ntax=4", "ntax=5"))
        self.assert_error(self.replaced("ntax=4", "ntax=3"))

    def test_bad_charsets(self):
        sets = ("Begin sets;\n"
                "    Charset locus1=1-3;\n"
                "    Charset locus2=4-5;\n"
                "    Charset locus3=6-8;\n"
                "End;\n")
        for bad in (
                # Not a single contiguous range
                "    Charset locus1=1-2 4-5;\n",
                # Start below 1
                "    Charset locus1=0-3;\n",
                # Start after end
                "    Charset locus1=3-2;\n",
                # End beyond nchar (8)
                "    Charset locus1=6-9;\n",
                # Overlapping charsets
                "    Charset locus1=1-4;\n    Charset locus2=4-5;\n",
                "    Charset locus1=1-8;\n    Charset locus2=3-3;\n",
                ):
            with self.subTest(charsets = bad):
                self.assert_error(self.replaced(sets,
                    "Begin sets;\n" + bad + "End;\n"))


class VariableSiteIndicesTestCase(unittest.TestCase):

    def test_ranges_of_mixed(self):
        # Variable sites of mixed.nex: 1, 3, 6 (0-based)
        for start, end, expected in (
                (1, 10, [1, 3, 6]),
                (1, 4, [1, 3]),
                (5, 7, [6]),
                (8, 10, []),
                (2, 2, [1]),
                (3, 3, []),
                (4, 7, [3, 6]),
                (7, 10, [6]),
                (10, 10, []),
                (1, 1, []),
                ):
            with self.subTest(start = start, end = end):
                self.assertEqual(sim_nexus().variable_site_indices(
                    MIXED_SEQUENCES, start, end), expected)

    def test_single_columns(self):
        for column, expected in (
                ("0000", []),
                ("0101", [0]),
                ("0?0-", []),
                ("0?1?", [0]),
                ("????", []),
                ("-?-?", []),
                ("1", []),
                ("?1-0", [0]),
                ):
            with self.subTest(column = column):
                self.assertEqual(sim_nexus().variable_site_indices(
                    list(column), 1, 1), expected)

    def test_missing_argument(self):
        # '?' counts as a character when it is not missing
        self.assertEqual(sim_nexus().variable_site_indices(
            ["0", "?"], 1, 1, missing = ("-",)), [0])
        self.assertEqual(sim_nexus().variable_site_indices(
            ["0", "N", "0"], 1, 1, missing = ("N",)), [])
        self.assertEqual(sim_nexus().variable_site_indices(
            ["0", "N", "0"], 1, 1), [0])


class ChooseOneVariableSitePerLocusTestCase(unittest.TestCase):

    def test_mixed(self):
        charsets = [("locus1", 1, 4), ("locus2", 5, 7), ("locus3", 8, 10)]
        for index, expected in ((0, [1, 6]), (-1, [3, 6])):
            with self.subTest(index = index):
                rng = StubRng(index)
                self.assertEqual(
                    sim_nexus().choose_one_variable_site_per_locus(
                        MIXED_SEQUENCES, charsets, rng),
                    expected)
                # One call per locus with variable sites; none for locus3
                self.assertEqual(rng.calls, [[1, 3], [6]])

    def test_charsets_in_given_order(self):
        charsets = [("locus3", 8, 10), ("locus2", 5, 7), ("locus1", 1, 4)]
        rng = StubRng(-1)
        self.assertEqual(sim_nexus().choose_one_variable_site_per_locus(
            MIXED_SEQUENCES, charsets, rng), [6, 3])
        self.assertEqual(rng.calls, [[6], [1, 3]])

    def test_no_variable_sites(self):
        rng = StubRng()
        self.assertEqual(sim_nexus().choose_one_variable_site_per_locus(
            MIXED_SEQUENCES, [("locus3", 8, 10), ("x", 1, 1)], rng), [])
        self.assertEqual(rng.calls, [])

    def test_several(self):
        # several.nex: locus1 sites 0-4 and locus3 sites 8-13 are variable
        d = {
            "sequences": [
                "0101001?011010",
                "0011001?101100",
                "11000-1?110001",
                "0101101-0110?1",
            ],
            "charsets": [("locus1", 1, 5), ("locus2", 6, 8),
                ("locus3", 9, 14)],
        }
        rng = StubRng(2)
        self.assertEqual(sim_nexus().choose_one_variable_site_per_locus(
            d["sequences"], d["charsets"], rng), [2, 10])
        self.assertEqual(rng.calls,
            [[0, 1, 2, 3, 4], [8, 9, 10, 11, 12, 13]])

    def test_missing_argument_is_used(self):
        # With only '-' missing, '?' is a character, so column 3 of mixed
        # (0?1?) is still variable and column 2 (0?0-) becomes variable
        rng = StubRng(0)
        sim_nexus().choose_one_variable_site_per_locus(
            MIXED_SEQUENCES, [("locus1", 1, 4)], rng, missing = ("-",))
        self.assertEqual(rng.calls, [[1, 2, 3]])


class WriteNexusTestCase(PycoevolityTestCase):

    def setUp(self):
        self.set_up()

    def tearDown(self):
        self.tear_down()

    def test_write(self):
        path = self.get_test_path(prefix = "out-")
        sim_nexus().write_nexus(path, ["pop1 0000", "it's"], ["01?", "1-0"],
            FORMAT_LINE)
        with open(path) as f:
            text = f.read()
        self.assertEqual(text,
            "#NEXUS\n"
            "Begin data;\n"
            "    Dimensions ntax=2 nchar=3;\n"
            '    Format datatype=standard symbols="01" missing=? gap=-;\n'
            "    Matrix\n"
            "'pop1 0000'  01?\n"
            "'it''s'  1-0\n"
            "    ;\n"
            "End;\n")

    def test_written_file_is_read_back(self):
        path = self.get_test_path(prefix = "out-")
        sim_nexus().write_nexus(path, LABELS, MIXED_SEQUENCES, FORMAT_LINE)
        self.assertEqual(sim_nexus().read_nexus(path), {
            "format": FORMAT_LINE,
            "labels": LABELS,
            "sequences": MIXED_SEQUENCES,
            "charsets": [],
        })


class OneSnpPerLocusPathTestCase(unittest.TestCase):

    def test_paths(self):
        for path, expected in (
                ("a/b-sim-0-c.nex", "a/b-sim-0-c-one-snp-per-locus.nex"),
                ("x.nex", "x-one-snp-per-locus.nex"),
                ("/abs/dir.v2/file.nexus",
                    "/abs/dir.v2/file-one-snp-per-locus.nex"),
                ("dir.v2/file", "dir.v2/file-one-snp-per-locus.nex"),
                ("seed-1-simcoevolity-sim-0-comp1.nex",
                    "seed-1-simcoevolity-sim-0-comp1-one-snp-per-locus.nex"),
                ):
            with self.subTest(path = path):
                self.assertEqual(sim_nexus().one_snp_per_locus_path(path),
                    expected)


class WriteOneSnpPerLocusCopyTestCase(PycoevolityTestCase):

    def setUp(self):
        self.set_up()
        self.dir = self.get_test_subdir(prefix = "copies-")

    def tearDown(self):
        for path, dirs, files in os.walk(self.temp_fs.base_dir):
            for f in files:
                self.register_file(os.path.join(path, f))
        self.tear_down()

    def copy_fixture(self, name, new_name = None):
        path = os.path.join(self.dir, new_name or name)
        shutil.copyfile(fixture_path(name), path)
        return path

    def read(self, path):
        with open(path) as f:
            return f.read()

    def test_forced_choice(self):
        # One variable site in locus1 (index 1) and locus3 (index 7); none
        # in locus2. Columns 0110 and 0?01.
        path = self.copy_fixture("forced.nex", "seed-1-sim-0-comp1.nex")
        before = self.read(path)
        expected_path = os.path.join(self.dir,
            "seed-1-sim-0-comp1-one-snp-per-locus.nex")
        for seed in (1, 2, 12345):
            with self.subTest(seed = seed):
                ret = sim_nexus().write_one_snp_per_locus_copy(path, seed)
                self.assertEqual(ret, expected_path)
                self.assertEqual(self.read(expected_path),
                    "#NEXUS\n"
                    "Begin data;\n"
                    "    Dimensions ntax=4 nchar=2;\n"
                    '    Format datatype=standard symbols="01" missing=? gap=-;\n'
                    "    Matrix\n"
                    "'pop1 0000'  00\n"
                    "'pop1 0001'  1?\n"
                    "'pop2 0000'  10\n"
                    "'pop2 0001'  01\n"
                    "    ;\n"
                    "End;\n")
                # The original is unchanged
                self.assertEqual(self.read(path), before)

    def test_several_variable_sites_per_locus(self):
        path = self.copy_fixture("several.nex")
        copy_path = os.path.join(self.dir, "several-one-snp-per-locus.nex")
        texts = {}
        chosen = set()
        for seed in range(1, 31):
            ret = sim_nexus().write_one_snp_per_locus_copy(path, seed)
            self.assertEqual(ret, copy_path)
            text = self.read(copy_path)
            texts[seed] = text
            self.assertTrue(text.startswith("#NEXUS\n"))
            self.assertNotIn("sets", text.lower())
            self.assertNotIn("charset", text.lower())
            self.assertIn("    Dimensions ntax=4 nchar=2;\n", text)
            self.assertIn("    " + FORMAT_LINE + "\n", text)
            rows = [l for l in text.splitlines() if l.startswith("'")]
            self.assertEqual(len(rows), 4)
            labels = [r.split("'")[1] for r in rows]
            self.assertEqual(labels, LABELS)
            seqs = [r.split("'  ")[1] for r in rows]
            for s in seqs:
                self.assertEqual(len(s), 2)
            # One column per locus with a variable site, in locus order
            first, second = columns(seqs)
            self.assertIn(first, SEVERAL_LOCUS1_COLUMNS)
            self.assertIn(second, SEVERAL_LOCUS3_COLUMNS)
            chosen.add((first, second))
        # The same seed gives the same file
        for seed in (1, 7):
            sim_nexus().write_one_snp_per_locus_copy(path, seed)
            self.assertEqual(self.read(copy_path), texts[seed])
        # The sites are chosen at random (30 seeds giving the same choice
        # from 5 x 6 would be a bug)
        self.assertGreater(len(chosen), 1)

    def test_no_charsets_is_error(self):
        path = self.copy_fixture("no-sets.nex")
        with self.assertRaises(errors.SimulationStudyError) as cm:
            sim_nexus().write_one_snp_per_locus_copy(path, 1)
        self.assertIn(path, str(cm.exception))

    def test_no_variable_sites_is_error(self):
        path = self.copy_fixture("invariant.nex")
        with self.assertRaises(errors.SimulationStudyError) as cm:
            sim_nexus().write_one_snp_per_locus_copy(path, 1)
        self.assertIn(path, str(cm.exception))


if __name__ == '__main__':
    unittest.main()
