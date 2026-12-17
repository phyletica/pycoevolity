#! /usr/bin/env python

"""
End-to-end tests of the ``pyco-compare-partitions`` CLI
(pycoevolity.cli.compare_partitions).

Expected statistic values are derived by hand from the definitions; see the
comments on the module-level case dictionaries below.
"""

import unittest
import io
import os
import math
import contextlib
import logging

from pycoevolity.cli import compare_partitions
from pycoevolity.test.support.pycoevolity_test_case import PycoevolityTestCase

_LOG = logging.getLogger(__name__)

LN2 = math.log(2.0)
LN3 = math.log(3.0)

ALL_STATS = [
    "partition_distance",
    "vi_distance",
    "normalized_vi_distance",
    "adjusted_rand_index",
]

# Definitions (natural logs):
#   PD  = n - max one-to-one block overlap
#   VI  = H(p1) + H(p2) - 2 MI;  NVI = VI / ln(n)
#   ARI = (S - E) / (M - E), S = sum C(n_ij,2), A = sum C(a_i,2),
#         B = sum C(b_j,2), E = A B / C(n,2), M = (A + B) / 2

# (0,0,1,1) vs (0,1,0,1): contingency [[1,1],[1,1]] -> PD = 2;
# H1 = H2 = ln2, MI = 0 -> VI = 2 ln2, NVI = 2ln2/ln4 = 1;
# S=0, A=2, B=2, E=2/3, M=2 -> ARI = -0.5
CROSSED = {
    "partition_distance": 2,
    "vi_distance": 2.0 * LN2,
    "normalized_vi_distance": 1.0,
    "adjusted_rand_index": -0.5,
}

# (0,0,1,1) vs (0,0,1,2): contingency [[2,0,0],[0,1,1]] -> PD = 1;
# H1 = ln2, H2 = 1.5 ln2, MI = ln2 -> VI = 0.5 ln2, NVI = 0.25;
# S=1, A=2, B=1, E=1/3, M=1.5 -> ARI = 4/7
REFINED = {
    "partition_distance": 1,
    "vi_distance": 0.5 * LN2,
    "normalized_vi_distance": 0.25,
    "adjusted_rand_index": 4.0 / 7.0,
}

# (0,1,0,1) vs (0,0,1,2): contingency [[1,1,0],[1,0,1]] -> PD = 2;
# H1 = ln2, H2 = 1.5 ln2, MI = 0.5 ln2 -> VI = 1.5 ln2, NVI = 0.75;
# S=0, A=2, B=1, E=1/3, M=1.5 -> ARI = -2/7
SHIFTED = {
    "partition_distance": 2,
    "vi_distance": 1.5 * LN2,
    "normalized_vi_distance": 0.75,
    "adjusted_rand_index": -2.0 / 7.0,
}

# (0,0,0,1,1,1) vs (0,0,1,1,2,2): contingency [[2,1,0],[0,1,2]] -> PD = 2;
# H1 = ln2, H2 = ln3, MI = (2/3) ln2 -> VI = ln3 - ln2/3, NVI = VI/ln6;
# S=2, A=6, B=3, E=18/15, M=4.5 -> ARI = 0.8/3.3 = 8/33
SIX = {
    "partition_distance": 2,
    "vi_distance": LN3 - (LN2 / 3.0),
    "normalized_vi_distance": (LN3 - (LN2 / 3.0)) / math.log(6.0),
    "adjusted_rand_index": 8.0 / 33.0,
}

# (0,1,2,3) vs (0,0,0,0): PD = 3; VI = ln4, NVI = 1; S=0, A=0 -> ARI = 0
EXTREMES = {
    "partition_distance": 3,
    "vi_distance": math.log(4.0),
    "normalized_vi_distance": 1.0,
    "adjusted_rand_index": 0.0,
}

IDENTICAL = {
    "partition_distance": 0,
    "vi_distance": 0.0,
    "normalized_vi_distance": 0.0,
    "adjusted_rand_index": 1.0,
}


class ComparePartitionsCliTestCase(PycoevolityTestCase):
    def setUp(self):
        self.set_up()

    def tearDown(self):
        self.tear_down()

    # ---- helpers ---------------------------------------------------------

    def run_cli(self, argv):
        """Run the CLI expecting success; return (stdout, stderr)."""
        out = io.StringIO()
        err = io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            try:
                compare_partitions.main(argv=argv)
            except SystemExit as e:
                # An explicit successful exit is acceptable; anything else
                # is a failure.
                if e.code not in (None, 0):
                    self.fail(
                        "CLI exited with code {0!r}\nstderr:\n{1}".format(
                            e.code, err.getvalue()))
        return out.getvalue(), err.getvalue()

    def run_cli_error(self, argv):
        """Run the CLI expecting an error exit; return (stdout, stderr)."""
        out = io.StringIO()
        err = io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            with self.assertRaises(SystemExit) as cm:
                compare_partitions.main(argv=argv)
        self.assertNotIn(cm.exception.code, (None, 0),
                "expected a non-zero exit code")
        # No results table should have been written.
        self.assertNotIn("partition_1", out.getvalue())
        return out.getvalue(), err.getvalue()

    def get_error_messages(self, stderr):
        """
        Return the (lower-cased) text following "error" on each stderr line
        that reports an error, e.g. the message part of argparse's
        "prog: error: message" line.

        Usage lines are skipped, and only the text after "error" is kept,
        because the usage text and program name contain words such as
        "table", "sep", "reference", and "partition"; matching keywords
        anywhere in stderr would make the checks pass regardless of the
        actual error message.
        """
        messages = []
        for line in stderr.splitlines():
            low = line.lower()
            if low.lstrip().startswith("usage:"):
                continue
            i = low.find("error")
            if i >= 0:
                messages.append(low[i + len("error"):])
        return messages

    def assert_error_mentions(self, stderr, *keywords):
        messages = self.get_error_messages(stderr)
        self.assertTrue(messages,
                "stderr has no error message line:\n{0}".format(stderr))
        self.assertTrue(
            any(k.lower() in m for m in messages for k in keywords),
            "error message does not mention any of {0!r}:\n{1}".format(
                keywords, stderr))

    def parse_output(self, stdout):
        lines = stdout.rstrip("\n").split("\n")
        header = lines[0].split("\t")
        rows = [line.split("\t") for line in lines[1:]]
        for r in rows:
            self.assertEqual(len(r), len(header))
        return header, rows

    def assert_row(self, row, header, name1, name2, expected):
        self.assertEqual(row[0], name1)
        self.assertEqual(row[1], name2)
        self.assertEqual(header[2:], [s for s in ALL_STATS if s in expected])
        for col, stat in enumerate(header[2:], start=2):
            if stat == "partition_distance":
                self.assertEqual(int(row[col]), expected[stat])
            else:
                self.assertAlmostEqual(float(row[col]), expected[stat],
                        places=5)

    def assert_results(self, stdout, expected_rows, stats=None):
        """
        expected_rows: list of (name1, name2, expected_stat_dict).
        stats: names of the statistics expected as columns (default all).
        """
        if stats is None:
            stats = ALL_STATS
        header, rows = self.parse_output(stdout)
        self.assertEqual(header,
                ["partition_1", "partition_2"] +
                [s for s in ALL_STATS if s in stats])
        self.assertEqual(len(rows), len(expected_rows))
        for row, (n1, n2, exp) in zip(rows, expected_rows):
            exp = {k: v for k, v in exp.items() if k in stats}
            self.assert_row(row, header, n1, n2, exp)

    def write_table(self, text):
        path = self.get_test_path(prefix="partition-table-")
        with open(path, "w") as out:
            out.write(text)
        return path


class TestInlinePartitions(ComparePartitionsCliTestCase):
    def test_two_partitions(self):
        out, _ = self.run_cli(["0,0,1,1", "0,1,0,1"])
        self.assert_results(out, [("1", "2", CROSSED)])

    def test_two_partitions_reversed_symmetric(self):
        out, _ = self.run_cli(["0,0,1,2", "0,0,1,1"])
        self.assert_results(out, [("1", "2", REFINED)])

    def test_six_elements(self):
        out, _ = self.run_cli(["0,0,0,1,1,1", "0,0,1,1,2,2"])
        self.assert_results(out, [("1", "2", SIX)])

    def test_extremes(self):
        out, _ = self.run_cli(["0,1,2,3", "0,0,0,0"])
        self.assert_results(out, [("1", "2", EXTREMES)])

    def test_identical_different_labels(self):
        out, _ = self.run_cli(["A,B,B,A,C", "x,y,y,x,z"])
        self.assert_results(out, [("1", "2", IDENTICAL)])

    def test_label_invariance(self):
        out_num, _ = self.run_cli(["0,0,1,1", "0,1,0,1"])
        out_str, _ = self.run_cli(["A,A,B,B", "y,x,y,x"])
        self.assert_results(out_num, [("1", "2", CROSSED)])
        self.assert_results(out_str, [("1", "2", CROSSED)])

    def test_exact_string_labels(self):
        # "1" and "01" are different labels -> structure (0,1,0,1)
        out, _ = self.run_cli(["1,01,1,01", "0,0,1,2"])
        self.assert_results(out, [("1", "2", SHIFTED)])

    def test_case_sensitive_labels(self):
        out, _ = self.run_cli(["a,A,b,B", "x,x,x,x"])
        self.assert_results(out, [("1", "2", EXTREMES)])

    def test_single_element(self):
        out, _ = self.run_cli(["a", "b"])
        self.assert_results(out, [("1", "2", IDENTICAL)])

    def test_three_partitions_all_pairs(self):
        out, _ = self.run_cli(["0,0,1,1", "0,1,0,1", "0,0,1,2"])
        self.assert_results(out, [
            ("1", "2", CROSSED),
            ("1", "3", REFINED),
            ("2", "3", SHIFTED),
        ])

    def test_four_partitions_all_pairs(self):
        out, _ = self.run_cli(["0,0,1,1", "0,1,0,1", "0,0,1,2", "a,b,a,b"])
        self.assert_results(out, [
            ("1", "2", CROSSED),
            ("1", "3", REFINED),
            ("1", "4", CROSSED),
            ("2", "3", SHIFTED),
            ("2", "4", IDENTICAL),
            ("3", "4", SHIFTED),
        ])

    def test_reference_position(self):
        out, _ = self.run_cli(
                ["--reference", "2", "0,0,1,1", "0,1,0,1", "0,0,1,2"])
        self.assert_results(out, [
            ("2", "1", CROSSED),
            ("2", "3", SHIFTED),
        ])

    def test_reference_position_first(self):
        out, _ = self.run_cli(
                ["0,0,1,1", "0,1,0,1", "0,0,1,2", "--reference", "1"])
        self.assert_results(out, [
            ("1", "2", CROSSED),
            ("1", "3", REFINED),
        ])

    def test_reference_position_last(self):
        out, _ = self.run_cli(
                ["--reference", "3", "0,0,1,1", "0,1,0,1", "0,0,1,2"])
        self.assert_results(out, [
            ("3", "1", REFINED),
            ("3", "2", SHIFTED),
        ])

    def test_reference_with_two_partitions(self):
        out, _ = self.run_cli(["--reference", "2", "0,0,1,1", "0,1,0,1"])
        self.assert_results(out, [("2", "1", CROSSED)])


class TestStatisticFlags(ComparePartitionsCliTestCase):
    PARTS = ["0,0,1,1", "0,1,0,1", "0,0,1,2"]
    EXPECTED = [
        ("1", "2", CROSSED),
        ("1", "3", REFINED),
        ("2", "3", SHIFTED),
    ]

    def test_pd_only(self):
        out, _ = self.run_cli(["--pd"] + self.PARTS)
        self.assert_results(out, self.EXPECTED, stats=["partition_distance"])

    def test_vi_only(self):
        out, _ = self.run_cli(["--vi"] + self.PARTS)
        self.assert_results(out, self.EXPECTED, stats=["vi_distance"])

    def test_nvi_only(self):
        out, _ = self.run_cli(["--nvi"] + self.PARTS)
        self.assert_results(out, self.EXPECTED,
                stats=["normalized_vi_distance"])

    def test_ari_only(self):
        out, _ = self.run_cli(["--ari"] + self.PARTS)
        self.assert_results(out, self.EXPECTED,
                stats=["adjusted_rand_index"])

    def test_ari_and_nvi(self):
        out, _ = self.run_cli(["--ari", "--nvi"] + self.PARTS)
        self.assert_results(out, self.EXPECTED,
                stats=["normalized_vi_distance", "adjusted_rand_index"])

    def test_flag_order_does_not_change_columns(self):
        out1, _ = self.run_cli(["--ari", "--pd"] + self.PARTS)
        out2, _ = self.run_cli(["--pd", "--ari"] + self.PARTS)
        stats = ["partition_distance", "adjusted_rand_index"]
        self.assert_results(out1, self.EXPECTED, stats=stats)
        self.assert_results(out2, self.EXPECTED, stats=stats)
        self.assertEqual(out1, out2)

    def test_three_flags(self):
        out, _ = self.run_cli(["--nvi", "--pd", "--vi"] + self.PARTS)
        self.assert_results(out, self.EXPECTED,
                stats=["partition_distance", "vi_distance",
                        "normalized_vi_distance"])

    def test_all_flags_same_as_none(self):
        out_all, _ = self.run_cli(
                ["--ari", "--nvi", "--vi", "--pd"] + self.PARTS)
        out_none, _ = self.run_cli(self.PARTS)
        self.assert_results(out_all, self.EXPECTED)
        self.assert_results(out_none, self.EXPECTED)
        self.assertEqual(out_all, out_none)

    def test_flags_with_reference(self):
        out, _ = self.run_cli(
                ["--vi", "--reference", "3", "--pd"] + self.PARTS)
        self.assert_results(out, [
            ("3", "1", REFINED),
            ("3", "2", SHIFTED),
        ], stats=["partition_distance", "vi_distance"])


class TestTableInput(ComparePartitionsCliTestCase):
    def test_tab_table_two_columns(self):
        path = self.write_table(
            "element\ttrue\testimated\n"
            "a\t0\t0\n"
            "b\t0\t1\n"
            "c\t1\t0\n"
            "d\t1\t1\n")
        out, _ = self.run_cli(["--table", path])
        self.assert_results(out, [("true", "estimated", CROSSED)])

    def test_tab_table_three_columns_all_pairs(self):
        path = self.write_table(
            "element\tp1\tp2\tp3\n"
            "a\t0\t0\t0\n"
            "b\t0\t1\t0\n"
            "c\t1\t0\t1\n"
            "d\t1\t1\t2\n")
        out, _ = self.run_cli(["--table", path])
        self.assert_results(out, [
            ("p1", "p2", CROSSED),
            ("p1", "p3", REFINED),
            ("p2", "p3", SHIFTED),
        ])

    def test_column_order_not_sorted(self):
        path = self.write_table(
            "element\tzz\taa\tmm\n"
            "a\t0\t0\t0\n"
            "b\t0\t1\t0\n"
            "c\t1\t0\t1\n"
            "d\t1\t1\t2\n")
        out, _ = self.run_cli(["--table", path])
        self.assert_results(out, [
            ("zz", "aa", CROSSED),
            ("zz", "mm", REFINED),
            ("aa", "mm", SHIFTED),
        ])

    def test_comments_blanks_and_spaces_in_names(self):
        path = self.write_table(
            "# partitions of six populations\n"
            "\n"
            "population\tmodel one\tmodel two\n"
            "pop A\tg 1\tx\n"
            "# a comment between rows\n"
            "pop B\tg 1\tx\n"
            "\n"
            "pop C\tg 1\ty\n"
            "pop D\tg 2\ty\n"
            "pop E\tg 2\tz\n"
            "pop F\tg 2\tz\n"
            "# trailing comment\n")
        out, _ = self.run_cli(["--table", path])
        self.assert_results(out, [("model one", "model two", SIX)])

    def test_comma_sep(self):
        path = self.write_table(
            "element,p1,p2,p3\n"
            "# comment\n"
            "a, 0,0,0\n"
            "b,0 ,1,0\n"
            "c,1,0,1\n"
            "d,1,1,2\n")
        out, _ = self.run_cli(["--table", path, "--sep", ","])
        self.assert_results(out, [
            ("p1", "p2", CROSSED),
            ("p1", "p3", REFINED),
            ("p2", "p3", SHIFTED),
        ])

    def test_literal_backslash_t_sep_is_tab(self):
        # From a shell, --sep '\t' passes two characters (backslash, t);
        # the tool treats that as a tab.
        path = self.write_table(
            "element\tp1\tp2\n"
            "a\t0\t0\n"
            "b\t0\t1\n"
            "c\t1\t0\n"
            "d\t1\t1\n")
        out, _ = self.run_cli(["--table", path, "--sep", "\\t"])
        self.assert_results(out, [("p1", "p2", CROSSED)])

    def test_actual_tab_sep(self):
        path = self.write_table(
            "element\tp1\tp2\n"
            "a\t0\t0\n"
            "b\t0\t1\n"
            "c\t1\t0\n"
            "d\t1\t1\n")
        out, _ = self.run_cli(["--table", path, "--sep", "\t"])
        self.assert_results(out, [("p1", "p2", CROSSED)])

    def test_comma_file_with_default_sep_is_error(self):
        # With the default tab separator this file has no partition columns
        path = self.write_table(
            "element,p1,p2\n"
            "a,0,0\n"
            "b,0,1\n")
        self.run_cli_error(["--table", path])

    def test_exact_string_labels_in_table(self):
        path = self.write_table(
            "element\tp1\tp2\n"
            "a\t1\t0\n"
            "b\t01\t0\n"
            "c\t1\t1\n"
            "d\t01\t2\n")
        out, _ = self.run_cli(["--table", path])
        self.assert_results(out, [("p1", "p2", SHIFTED)])

    def test_reference_name(self):
        path = self.write_table(
            "element\tp1\tp2\tp3\n"
            "a\t0\t0\t0\n"
            "b\t0\t1\t0\n"
            "c\t1\t0\t1\n"
            "d\t1\t1\t2\n")
        out, _ = self.run_cli(["--table", path, "--reference", "p3"])
        self.assert_results(out, [
            ("p3", "p1", REFINED),
            ("p3", "p2", SHIFTED),
        ])

    def test_reference_numeric_column_name_is_name_not_position(self):
        # Column "1" is the THIRD partition column; with --table the
        # reference is always a column name.
        path = self.write_table(
            "element\t3\t2\t1\n"
            "a\t0\t0\t0\n"
            "b\t0\t1\t0\n"
            "c\t1\t0\t1\n"
            "d\t1\t1\t2\n")
        out, _ = self.run_cli(["--table", path, "--reference", "1"])
        self.assert_results(out, [
            ("1", "3", REFINED),
            ("1", "2", SHIFTED),
        ])

    def test_reference_position_not_accepted_with_table(self):
        path = self.write_table(
            "element\tp1\tp2\n"
            "a\t0\t0\n"
            "b\t0\t1\n")
        _, err = self.run_cli_error(["--table", path, "--reference", "1"])
        self.assert_error_mentions(err, "reference")

    def test_unknown_reference_name(self):
        path = self.write_table(
            "element\tp1\tp2\n"
            "a\t0\t0\n"
            "b\t0\t1\n")
        _, err = self.run_cli_error(["--table", path, "--reference", "p9"])
        self.assert_error_mentions(err, "reference")

    def test_reference_name_case_sensitive(self):
        path = self.write_table(
            "element\tp1\tp2\n"
            "a\t0\t0\n"
            "b\t0\t1\n")
        _, err = self.run_cli_error(["--table", path, "--reference", "P1"])
        self.assert_error_mentions(err, "reference")

    def test_table_with_stat_flags(self):
        path = self.write_table(
            "element\tp1\tp2\n"
            "a\t0\t0\n"
            "b\t0\t0\n"
            "c\t0\t1\n"
            "d\t1\t1\n"
            "e\t1\t2\n"
            "f\t1\t2\n")
        out, _ = self.run_cli(["--ari", "--table", path, "--pd"])
        self.assert_results(out, [("p1", "p2", SIX)],
                stats=["partition_distance", "adjusted_rand_index"])


class TestSepWarning(ComparePartitionsCliTestCase):
    def test_sep_without_table_warns_and_runs(self):
        _, err_base = self.run_cli(["0,0,1,1", "0,1,0,1"])
        out, err = self.run_cli(["--sep", ",", "0,0,1,1", "0,1,0,1"])
        self.assert_results(out, [("1", "2", CROSSED)])
        # The warning must be a stderr line that only appears when --sep is
        # given and that says why it matters (ignored / needs --table).
        # Requiring more than "sep" keeps an echo of the command line
        # (which would contain "--sep") from satisfying this check.
        base_lines = set(err_base.splitlines())
        new_lines = [l.lower() for l in err.splitlines()
                if l not in base_lines]
        self.assertTrue(
            any(("sep" in l) and
                any(k in l for k in ("ignor", "table", "warn"))
                for l in new_lines),
            "no --sep warning found in stderr:\n{0}".format(err))

    def test_no_sep_warning_by_default(self):
        _, err = self.run_cli(["0,0,1,1", "0,1,0,1"])
        self.assertNotIn("--sep", err)


class TestErrors(ComparePartitionsCliTestCase):
    def test_table_and_inline_partitions(self):
        path = self.write_table(
            "element\tp1\tp2\n"
            "a\t0\t0\n"
            "b\t0\t1\n")
        _, err = self.run_cli_error(
                ["--table", path, "0,0", "0,1"])
        self.assert_error_mentions(err, "table")

    def test_table_and_one_inline_partition(self):
        path = self.write_table(
            "element\tp1\tp2\n"
            "a\t0\t0\n"
            "b\t0\t1\n")
        _, err = self.run_cli_error(["0,0", "--table", path])
        self.assert_error_mentions(err, "table")

    def test_no_partitions(self):
        _, err = self.run_cli_error([])
        self.assert_error_mentions(err, "partition")

    def test_one_inline_partition(self):
        _, err = self.run_cli_error(["0,0,1,1"])
        self.assert_error_mentions(err, "partition")

    def test_table_with_one_partition_column(self):
        path = self.write_table(
            "element\tonly\n"
            "a\t0\n"
            "b\t1\n")
        _, err = self.run_cli_error(["--table", path])
        self.assert_error_mentions(err, "partition")

    def test_inline_different_lengths(self):
        _, err = self.run_cli_error(["0,0,1,1", "0,1,0"])
        self.assert_error_mentions(err, "length", "element", "number")

    def test_inline_different_lengths_third(self):
        _, err = self.run_cli_error(["0,0,1", "0,1,0", "0,1,1,1"])
        self.assert_error_mentions(err, "length", "element", "number")

    def test_invalid_inline_partition_empty_label(self):
        _, err = self.run_cli_error(["0,,1", "0,1,1"])
        self.assert_error_mentions(err, "invalid", "empty", "label")

    def test_invalid_inline_partition_trailing_comma(self):
        _, err = self.run_cli_error(["0,1,1", "0,1,"])
        self.assert_error_mentions(err, "invalid", "empty", "label")

    def test_reference_position_zero(self):
        _, err = self.run_cli_error(
                ["--reference", "0", "0,0,1", "0,1,1", "0,0,0"])
        self.assert_error_mentions(err, "reference")

    def test_reference_position_too_large(self):
        _, err = self.run_cli_error(
                ["--reference", "4", "0,0,1", "0,1,1", "0,0,0"])
        self.assert_error_mentions(err, "reference")

    def test_reference_position_negative(self):
        _, err = self.run_cli_error(
                ["--reference=-1", "0,0,1", "0,1,1", "0,0,0"])
        self.assert_error_mentions(err, "reference")

    def test_reference_position_not_integer(self):
        _, err = self.run_cli_error(
                ["--reference", "p1", "0,0,1", "0,1,1"])
        self.assert_error_mentions(err, "reference")

    def test_reference_position_float(self):
        _, err = self.run_cli_error(
                ["--reference", "1.5", "0,0,1", "0,1,1"])
        self.assert_error_mentions(err, "reference")

    def test_table_duplicate_element_names(self):
        path = self.write_table(
            "element\tp1\tp2\n"
            "a\t0\t0\n"
            "b\t0\t1\n"
            "a\t1\t1\n")
        _, err = self.run_cli_error(["--table", path])
        self.assert_error_mentions(err, "duplicate")

    def test_table_wrong_field_count(self):
        path = self.write_table(
            "element\tp1\tp2\n"
            "a\t0\t0\n"
            "b\t0\n")
        _, err = self.run_cli_error(["--table", path])
        self.assert_error_mentions(err, "field", "column", "line", "row")

    def test_table_duplicate_column_names(self):
        path = self.write_table(
            "element\tp1\tp1\n"
            "a\t0\t0\n"
            "b\t0\t1\n")
        _, err = self.run_cli_error(["--table", path])
        self.assert_error_mentions(err, "duplicate")

    def test_table_empty_field(self):
        path = self.write_table(
            "element\tp1\tp2\n"
            "a\t0\t\n"
            "b\t0\t1\n")
        _, err = self.run_cli_error(["--table", path])
        self.assert_error_mentions(err, "empty", "field", "missing")

    def test_table_missing_file(self):
        test_dir = self.get_test_subdir(prefix="missing-table-")
        path = os.path.join(test_dir, "no-such-table.txt")
        self.assertFalse(os.path.exists(path))
        _, err = self.run_cli_error(["--table", path])
        self.assert_error_mentions(err,
                "not a file", "exist", "no such file", "not found")

    def test_table_no_data_rows(self):
        path = self.write_table("element\tp1\tp2\n")
        _, err = self.run_cli_error(["--table", path])
        self.assert_error_mentions(err, "row", "data", "empty", "no ")

    def test_table_empty_file(self):
        path = self.write_table("# only a comment\n\n")
        _, err = self.run_cli_error(["--table", path])
        self.assert_error_mentions(err, "header", "empty", "no ")

    def test_table_empty_sep(self):
        path = self.write_table(
            "element\tp1\tp2\n"
            "a\t0\t0\n"
            "b\t0\t1\n")
        _, err = self.run_cli_error(["--table", path, "--sep", ""])
        self.assert_error_mentions(err, "sep", "separator")

    def test_table_not_utf8_text(self):
        path = self.get_test_path(prefix = "partition-table-")
        with open(path, "wb") as out:
            out.write(b"element\tp1\tp2\na\t\xff\xfe\t0\nb\t0\t1\n")
        _, err = self.run_cli_error(["--table", path])
        self.assert_error_mentions(err, "utf-8", "decode", "text")

    def test_reference_with_no_partitions(self):
        # The missing partitions are the problem, not the reference.
        _, err = self.run_cli_error(["--reference", "1"])
        self.assert_error_mentions(err, "at least 2")
        for message in self.get_error_messages(err):
            self.assertNotIn("reference", message)

    def test_reference_with_one_partition(self):
        _, err = self.run_cli_error(["--reference", "1", "0,0,1"])
        self.assert_error_mentions(err, "at least 2")


if __name__ == '__main__':
    unittest.main()
