#! /usr/bin/env python

"""
Tests of the parsing, summarizing, and simulation-setup functions in
pycoevolity.ecoevolity. Most do not run ecoevolity's programs (they mock
`pycoevolity.interop.run_cmd` or the functions that run them); the few that
do (GetPopulationLabelsTestCase) are skipped if the programs are not found.

Most tests use the hand-made files in test/data/ecoevolity:

``hand-state-run-1.log``, ``hand-state-run-2.log``
    Two MCMC chains for two pairs of populations, comparison ``a1`` (``a1``,
    ``a2``) and comparison ``b1`` (``b1``, ``b2``). Each chain has one burn-in
    row followed by four samples:

    chain  root_height_a1  root_height_b1  model  concentration  pop_size_a1
    1      1 2 3 4         10 20 3 40      01 01 00 01   1 2 3 4   1 2 3 4
    2      5 6 7 8         5 60 70 8       00 01 01 00   2 3 4 5   5 6 7 8

    pop_size_a2 is always 1; pop_size_root_a1 is 3 except the last sample (5);
    the sizes of b1, b2, and the root of b1 are equal: 1 except the last
    sample (2). mutation rates, freq_1, and time_prior_parameter_0 are fixed.

``hand-short-state-run-2.log``
    The header and first three rows of ``hand-state-run-2.log`` (3 samples,
    counting the first row), for tests of a burn-in that leaves no samples.

``hand-true-values.txt``
    True model (0, 1) (2 events), root_height_a1 = 2.5, root_height_b1 = 9,
    pop_size_a1 = 3, pop_size_a2 = 1, pop_size_root_a1 = 4, sizes of b = 1.5,
    concentration = 2.

    ln_likelihood is -101 to -104 in chain 1 and -105 to -108 in chain 2
    (true value -100); the per-comparison log-likelihoods are half of it.

``hand-singleton-state-run-1.log``
    A pair (a1, a2) with fixed, equal sizes, and a single-population
    comparison s1 whose descendant and ancestral sizes both vary. The
    log-likelihoods are constant.

Expected values are derived by hand in the comments of each test.
"""

import os
import io
import math
import gzip
import json
import random
import shutil
import threading
import subprocess
import contextlib
import unittest
from unittest import mock
import logging

from pycoevolity import ecoevolity
from pycoevolity import ecoevolity_config as eco_config
from pycoevolity import errors
from pycoevolity.test.support import package_paths
from pycoevolity.test.support.pycoevolity_test_case import PycoevolityTestCase
from pycoevolity.test.support.ecoevolity_utils import (
    ECOEVOLITY_DIR,
    requires_ecoevolity,
)

_LOG = logging.getLogger(__name__)

FIXTURE_DIR = package_paths.data_path("ecoevolity")

def fixture_path(name):
    return os.path.join(FIXTURE_DIR, name)

HAND_LOGS = (
    fixture_path("hand-state-run-1.log"),
    fixture_path("hand-state-run-2.log"),
)
HAND_TRUE_VALUES = fixture_path("hand-true-values.txt")

# The parameters of the hand-made logs that are free to vary: the event
# times, concentration, pop_size_a1 (pop_size_a2 is fixed), the root size of
# a1, and the root size of b1 (b1 and b2 are constrained to equal it), plus
# the total log-likelihood (kept as an MCMC diagnostic). Fixed parameters,
# per-comparison log-likelihoods, the model, and the number of events are
# excluded.
HAND_FREE_PARAMETERS = {
    "ln_likelihood",
    "root_height_a1",
    "root_height_b1",
    "concentration",
    "pop_size_a1",
    "pop_size_root_a1",
    "pop_size_root_b1",
}


class ParseInfoFromOutputTestCase(unittest.TestCase):
    """
    The captured outputs are from analyses of test/data/ecoevolity/study,
    whose three comparisons have 500, 400, and 300 variable sites (see
    regenerate_ecoevolity_fixtures.py); both runs took 0 seconds.
    """

    def read(self, name):
        with open(fixture_path(name)) as f:
            return f.read()

    def test_ecoevolity_stdout(self):
        run_time, num_var_sites = ecoevolity.parse_info_from_output(
            self.read("ecoevolity-stdout.txt"))
        self.assertEqual(run_time, 0)
        self.assertEqual(num_var_sites, [500, 400, 300])

    def test_simcoevolity_stderr(self):
        run_time, num_var_sites = ecoevolity.parse_info_from_output(
            self.read("simcoevolity-stderr.txt"))
        self.assertEqual(run_time, 0)
        self.assertEqual(num_var_sites, [500, 400, 300])

    def test_nonzero_runtime(self):
        out = (
            "Summary of data from 2 comparisons:\n"
            "        Number of variable sites: 12\n"
            "        Number of variable sites: 7\n"
            "Runtime: 137 seconds.\n"
        )
        self.assertEqual(ecoevolity.parse_info_from_output(out), (137, [12, 7]))

    def test_missing_runtime_is_error(self):
        out = (
            "Summary of data from 1 comparisons:\n"
            "        Number of variable sites: 12\n"
        )
        with self.assertRaises(errors.PycoevolityError):
            ecoevolity.parse_info_from_output(out)

    def test_mismatched_number_of_comparisons_is_error(self):
        out = (
            "Summary of data from 2 comparisons:\n"
            "        Number of variable sites: 12\n"
            "Runtime: 1 seconds.\n"
        )
        with self.assertRaises(errors.PycoevolityError):
            ecoevolity.parse_info_from_output(out)


class CleanUpEcoevolityOutputTestCase(PycoevolityTestCase):

    def setUp(self):
        self.set_up()

    def tearDown(self):
        self.tear_down()

    def check_clean_up(self, parent_dir, prefix):
        state = os.path.join(parent_dir, f"{prefix}state-run-1.log")
        operator = os.path.join(parent_dir, f"{prefix}operator-run-1.log")
        for p in (state, operator):
            with open(p, "w") as f:
                f.write("x\n")
            self.register_file(p)
        ecoevolity.clean_up_ecoevolity_output(state)
        self.assertFalse(os.path.exists(state))
        self.assertFalse(os.path.exists(operator))

    def test_clean_up(self):
        d = self.get_test_subdir(prefix = "output-")
        self.check_clean_up(d, "run-1-config-")

    def test_state_in_directory_name(self):
        d = self.get_test_subdir(prefix = "states-")
        self.check_clean_up(d, "run-1-config-")

    def test_state_in_config_name(self):
        d = self.get_test_subdir(prefix = "output-")
        self.check_clean_up(d, "run-1-estate-")


STUDY_CONFIG_DIR = os.path.join(FIXTURE_DIR, "study", "configs")

# The population labels of the study's comparisons (test/data/ecoevolity/
# study/data), read by hand from the data files: the YAML files list them as
# 'population_labels'; the NEXUS files have sequences labeled, e.g.,
# 'c1sp1_a' to 'c1sp1_d' and 'c1sp2_a' to 'c1sp2_d'.
STUDY_LABELS = (
    ("c1sp1", "c1sp2"),
    ("c2sp1", "c2sp2"),
    ("c3sp1", "c3sp2"),
)


class ParsePopulationLabelsTestCase(unittest.TestCase):
    """
    Expected values are read by hand from the 'Summary of data' sections of
    the captured outputs.
    """

    def read(self, name):
        with open(fixture_path(name)) as f:
            return f.read()

    def test_ecoevolity_stdout(self):
        # The YAML-data study (exp.yml)
        self.assertEqual(
            ecoevolity.parse_population_labels(
                self.read("ecoevolity-stdout.txt")),
            (
                ("../data/comp1.yml", ("c1sp1", "c1sp2")),
                ("../data/comp2.yml", ("c2sp1", "c2sp2")),
                ("../data/comp3.yml", ("c3sp1", "c3sp2")),
            ))

    def test_dry_run_stdout(self):
        # The NEXUS-data study (nexus.yml)
        self.assertEqual(
            ecoevolity.parse_population_labels(
                self.read("ecoevolity-dry-run-stdout.txt")),
            (
                ("../data/comp1.nex", ("c1sp1", "c1sp2")),
                ("../data/comp2.nex", ("c2sp1", "c2sp2")),
                ("../data/comp3.nex", ("c3sp1", "c3sp2")),
            ))

    def summary(self, *blocks, number_of_comparisons = None):
        """
        Build a data summary like ecoevolity's from (path, number of
        populations, label lines) for each comparison.
        """
        if number_of_comparisons is None:
            number_of_comparisons = len(blocks)
        lines = [
            "Configuring model...",
            "",
            "-" * 70,
            f"Summary of data from {number_of_comparisons} comparisons:",
        ]
        for path, num_pops, label_lines in blocks:
            lines.extend([
                f"    Summary of data from '{path}':",
                "        Genotypes: haploid",
                "        Markers are dominant? false",
                f"        Number of populations: {num_pops}",
                "        Number of sites: 20",
                "        Number of variable sites: 10",
                "        Number of patterns: 3",
                "        Patterns folded? true",
            ])
            if label_lines is not None:
                lines.append(
                    "        Population label (max # of alleles sampled):")
                lines.extend(f"            {l}" for l in label_lines)
        lines.extend([
            "-" * 70,
            "",
            "Number of threads: 1",
            "",
        ])
        return "\n".join(lines)

    def test_labels_with_spaces(self):
        out = self.summary(
            ("data/a b.nex", 2, ["pop 1 (4)", "pop 2 (12)"]),
            ("x.yml", 2, ["x1 (10)", "x 2 y (3)"]),
        )
        self.assertEqual(ecoevolity.parse_population_labels(out), (
            ("data/a b.nex", ("pop 1", "pop 2")),
            ("x.yml", ("x1", "x 2 y")),
        ))

    def test_single_population_comparison(self):
        out = self.summary(
            ("s.yml", 1, ["s1 (6)"]),
            ("p.yml", 2, ["p1 (4)", "p2 (8)"]),
        )
        self.assertEqual(ecoevolity.parse_population_labels(out), (
            ("s.yml", ("s1",)),
            ("p.yml", ("p1", "p2")),
        ))

    def test_one_comparison(self):
        out = self.summary(("s.yml", 1, ["s1 (6)"]))
        self.assertEqual(ecoevolity.parse_population_labels(out),
            (("s.yml", ("s1",)),))

    def test_no_summary_is_error(self):
        out = (
            "Configuring model...\n"
            "    Summary of data from 'a.yml':\n"
            "        Number of populations: 1\n"
            "        Population label (max # of alleles sampled):\n"
            "            a1 (4)\n"
        )
        with self.assertRaises(errors.EcoevolityRunError):
            ecoevolity.parse_population_labels(out)

    def test_empty_output_is_error(self):
        with self.assertRaises(errors.EcoevolityRunError):
            ecoevolity.parse_population_labels("")

    def test_too_few_comparisons_is_error(self):
        out = self.summary(
            ("a.yml", 2, ["a1 (4)", "a2 (4)"]),
            number_of_comparisons = 2,
        )
        with self.assertRaises(errors.EcoevolityRunError):
            ecoevolity.parse_population_labels(out)

    def test_too_many_comparisons_is_error(self):
        out = self.summary(
            ("a.yml", 2, ["a1 (4)", "a2 (4)"]),
            ("b.yml", 2, ["b1 (4)", "b2 (4)"]),
            number_of_comparisons = 1,
        )
        with self.assertRaises(errors.EcoevolityRunError):
            ecoevolity.parse_population_labels(out)

    def test_no_labels_is_error(self):
        # No label header
        out = self.summary(
            ("a.yml", 2, ["a1 (4)", "a2 (4)"]),
            ("b.yml", 2, None),
        )
        with self.assertRaises(errors.EcoevolityRunError):
            ecoevolity.parse_population_labels(out)
        # A label header with no labels after it
        out = self.summary(
            ("a.yml", 2, ["a1 (4)", "a2 (4)"]),
            ("b.yml", 2, []),
        )
        with self.assertRaises(errors.EcoevolityRunError):
            ecoevolity.parse_population_labels(out)

    def test_wrong_number_of_labels_is_error(self):
        out = self.summary(
            ("a.yml", 2, ["a1 (4)", "a2 (4)"]),
            ("b.yml", 2, ["b1 (4)"]),
        )
        with self.assertRaises(errors.EcoevolityRunError):
            ecoevolity.parse_population_labels(out)
        out = self.summary(
            ("a.yml", 1, ["a1 (4)", "a2 (4)"]),
        )
        with self.assertRaises(errors.EcoevolityRunError):
            ecoevolity.parse_population_labels(out)


def run_output(*blocks, number_of_comparisons = None, run_time = 3):
    """
    Build the output of an ecoevolity run (data summary and run time) from
    (path, label lines, number of variable sites) for each comparison. A
    `label lines` of None leaves out the label header, and a number of
    variable sites of None leaves out its line.
    """
    if number_of_comparisons is None:
        number_of_comparisons = len(blocks)
    lines = [
        "Configuring model...",
        "",
        "-" * 70,
        f"Summary of data from {number_of_comparisons} comparisons:",
    ]
    for path, label_lines, num_var_sites in blocks:
        num_pops = len(label_lines) if label_lines else 2
        lines.extend([
            f"    Summary of data from '{path}':",
            "        Genotypes: haploid",
            "        Markers are dominant? false",
            f"        Number of populations: {num_pops}",
            "        Number of sites: 500",
        ])
        if num_var_sites is not None:
            lines.append(f"        Number of variable sites: {num_var_sites}")
        lines.extend([
            "        Number of patterns: 3",
            "        Patterns folded? true",
        ])
        if label_lines is not None:
            lines.append(
                "        Population label (max # of alleles sampled):")
            lines.extend(f"            {l}" for l in label_lines)
    lines.extend([
        "-" * 70,
        "",
        "Number of threads: 1",
        "",
        "Running MCMC...",
        f"Runtime: {run_time} seconds.",
        "",
    ])
    return "\n".join(lines)


class ParseVariableSitesTestCase(unittest.TestCase):
    """
    Expected values are read by hand from the captured output and the
    hand-written outputs.
    """

    def test_ecoevolity_stdout(self):
        # The 'Summary of data' section of the captured run output of the
        # YAML-data study (exp.yml): comp1 (c1sp1, c1sp2) has 500 variable
        # sites, comp2 (c2sp1, c2sp2) 400, and comp3 (c3sp1, c3sp2) 300
        with open(fixture_path("ecoevolity-stdout.txt")) as f:
            out = f.read()
        self.assertEqual(ecoevolity.parse_variable_sites(out), (
            (("c1sp1", "c1sp2"), 500),
            (("c2sp1", "c2sp2"), 400),
            (("c3sp1", "c3sp2"), 300),
        ))

    def test_printed_order(self):
        out = run_output(
            ("a.yml", ["a1 (4)", "a2 (6)"], 41),
            ("b.yml", ["b1 (4)", "b2 (4)"], 37),
            ("s.yml", ["s1 (8)"], 5),
        )
        self.assertEqual(ecoevolity.parse_variable_sites(out), (
            (("a1", "a2"), 41),
            (("b1", "b2"), 37),
            (("s1",), 5),
        ))
        # The same comparisons printed in another order
        out = run_output(
            ("s.yml", ["s1 (8)"], 5),
            ("b.yml", ["b2 (4)", "b1 (4)"], 37),
            ("a.yml", ["a1 (4)", "a2 (6)"], 41),
        )
        self.assertEqual(ecoevolity.parse_variable_sites(out), (
            (("s1",), 5),
            (("b2", "b1"), 37),
            (("a1", "a2"), 41),
        ))

    def test_labels_with_spaces(self):
        out = run_output(
            ("x.nex", ["pop 1 (4)", "pop 2 (12)"], 0),
            ("y.yml", ["y1 (3)", "y 2 z (3)"], 1234),
        )
        self.assertEqual(ecoevolity.parse_variable_sites(out), (
            (("pop 1", "pop 2"), 0),
            (("y1", "y 2 z"), 1234),
        ))

    def test_missing_labels_is_error(self):
        out = run_output(
            ("a.yml", ["a1 (4)", "a2 (4)"], 41),
            ("b.yml", None, 37),
        )
        with self.assertRaises(errors.EcoevolityRunError):
            ecoevolity.parse_variable_sites(out)

    def test_missing_number_of_variable_sites_is_error(self):
        out = run_output(
            ("a.yml", ["a1 (4)", "a2 (4)"], 41),
            ("b.yml", ["b1 (4)", "b2 (4)"], None),
        )
        with self.assertRaises(errors.EcoevolityRunError):
            ecoevolity.parse_variable_sites(out)
        out = run_output(
            ("a.yml", ["a1 (4)", "a2 (4)"], None),
            ("b.yml", ["b1 (4)", "b2 (4)"], None),
        )
        with self.assertRaises(errors.EcoevolityRunError):
            ecoevolity.parse_variable_sites(out)

    def test_no_summary_is_error(self):
        with self.assertRaises(errors.EcoevolityRunError):
            ecoevolity.parse_variable_sites("Runtime: 3 seconds.\n")
        with self.assertRaises(errors.EcoevolityRunError):
            ecoevolity.parse_variable_sites("")


def completed(cmd, stdout = "", stderr = "", returncode = 0):
    return subprocess.CompletedProcess(cmd, returncode, stdout, stderr)


class RunEcoevolityMockedTestCase(PycoevolityTestCase):
    """
    run_ecoevolity with `pycoevolity.interop.run_cmd` mocked to return a
    given stdout (and the state log not compressed, so no log is needed).
    """

    def setUp(self):
        self.set_up()
        self.out_dir = self.get_test_subdir(prefix = "output-")

    def tearDown(self):
        self.tear_down()

    def run_mocked(self, stdout):
        def fake_run_cmd(cmd, *args, **kw):
            return completed(cmd, stdout = stdout, stderr = "some stderr")
        with mock.patch("pycoevolity.interop.run_cmd",
                side_effect = fake_run_cmd):
            return ecoevolity.run_ecoevolity(
                config_path = "infer.yml",
                seed = 7,
                output_dir = self.out_dir,
                compress_log_path = False,
                extra_returns = ("x", "y"),
            )

    def test_returns_variable_sites_with_labels(self):
        # Read by hand from the captured output (see ParseVariableSitesTestCase)
        with open(fixture_path("ecoevolity-stdout.txt")) as f:
            out = f.read()
        ret = self.run_mocked(out)
        self.assertEqual(len(ret), 5)
        run_time, variable_sites, state_log_path, x, y = ret
        self.assertEqual(run_time, 0)
        self.assertEqual(variable_sites, (
            (("c1sp1", "c1sp2"), 500),
            (("c2sp1", "c2sp2"), 400),
            (("c3sp1", "c3sp2"), 300),
        ))
        self.assertEqual(state_log_path,
            os.path.join(self.out_dir, "run-7-infer-state-run-1.log"))
        self.assertEqual((x, y), ("x", "y"))

    def test_unparsable_output_is_error(self):
        # No population labels for the second comparison
        out = run_output(
            ("a.yml", ["a1 (4)", "a2 (4)"], 41),
            ("b.yml", None, 37),
        )
        with self.assertRaises(errors.EcoevolityRunError) as cm:
            self.run_mocked(out)
        # The run's stdout and stderr are reported
        self.assertIn("some stderr", str(cm.exception))
        self.assertIn("Number of variable sites: 37", str(cm.exception))

class GetPopulationLabelsMockedTestCase(unittest.TestCase):
    """
    `get_population_labels` with `pycoevolity.interop.run_cmd` mocked to
    return the captured dry-run output of study/configs/nexus.yml (whose
    data paths are '../data/comp<n>.nex').
    """

    def setUp(self):
        with open(fixture_path("ecoevolity-dry-run-stdout.txt")) as f:
            self.dry_run_stdout = f.read()
        with open(fixture_path("ecoevolity-stdout.txt")) as f:
            self.yaml_stdout = f.read()

    def run_mocked(self, stdout, **kwargs):
        calls = []
        def fake_run_cmd(cmd, *args, **kw):
            calls.append((list(cmd), args, kw))
            return completed(cmd, stdout = stdout)
        with mock.patch("pycoevolity.interop.run_cmd",
                side_effect = fake_run_cmd):
            labels = ecoevolity.get_population_labels(**kwargs)
        return labels, calls

    def test_command_defaults(self):
        labels, calls = self.run_mocked(self.dry_run_stdout,
            config_path = "nexus.yml",
            working_dir = STUDY_CONFIG_DIR,
        )
        self.assertEqual(labels, STUDY_LABELS)
        self.assertEqual(len(calls), 1)
        cmd, args, kw = calls[0]
        self.assertEqual(cmd, ["ecoevolity", "--dry-run", "nexus.yml"])
        self.assertEqual(kw.get("cwd"), STUDY_CONFIG_DIR)

    def test_command_with_options(self):
        exe_dir = os.path.join(os.sep, "opt", "eco", "bin")
        for relax, flags in (
                ((True, False, False), ["--relax-constant-sites"]),
                ((False, True, False), ["--relax-missing-sites"]),
                ((False, False, True), ["--relax-triallelic-sites"]),
                ((True, True, True), [
                    "--relax-constant-sites",
                    "--relax-missing-sites",
                    "--relax-triallelic-sites",
                ])):
            with self.subTest(relax = relax):
                labels, calls = self.run_mocked(self.dry_run_stdout,
                    config_path = "nexus.yml",
                    eco_exe_dir = exe_dir,
                    working_dir = STUDY_CONFIG_DIR,
                    relax_constant_sites = relax[0],
                    relax_missing_sites = relax[1],
                    relax_triallelic_sites = relax[2],
                )
                self.assertEqual(labels, STUDY_LABELS)
                self.assertEqual(len(calls), 1)
                cmd, args, kw = calls[0]
                self.assertEqual(cmd, [
                    os.path.join(exe_dir, "ecoevolity"),
                    "--dry-run",
                    *flags,
                    "nexus.yml",
                ])
                self.assertEqual(kw.get("cwd"), STUDY_CONFIG_DIR)

    def test_path_mismatch_is_error(self):
        # The output of the YAML-data config (paths '../data/comp<n>.yml')
        # does not match the data paths of nexus.yml
        with self.assertRaises(errors.EcoevolityRunError):
            self.run_mocked(self.yaml_stdout,
                config_path = "nexus.yml",
                working_dir = STUDY_CONFIG_DIR,
            )

    def test_path_order_mismatch_is_error(self):
        # The same paths in a different order
        swapped = self.dry_run_stdout.replace(
            "'../data/comp1.nex'", "'TEMP'").replace(
            "'../data/comp2.nex'", "'../data/comp1.nex'").replace(
            "'TEMP'", "'../data/comp2.nex'")
        self.assertNotEqual(swapped, self.dry_run_stdout)
        with self.assertRaises(errors.EcoevolityRunError):
            self.run_mocked(swapped,
                config_path = "nexus.yml",
                working_dir = STUDY_CONFIG_DIR,
            )

    def test_nonzero_exit_is_config_error(self):
        # pycoevolity.interop.run_cmd raises CalledProcessError when the
        # program exits with a non-zero status
        def fake_run_cmd(cmd, *args, **kw):
            raise subprocess.CalledProcessError(134, cmd,
                output = "Configuring model...\n",
                stderr = "EcoevolityMissingDataError: no data in a column\n")
        with mock.patch("pycoevolity.interop.run_cmd",
                side_effect = fake_run_cmd):
            with self.assertRaises(errors.EcoevolityConfigError) as cm:
                ecoevolity.get_population_labels(
                    config_path = "nexus.yml",
                    working_dir = STUDY_CONFIG_DIR,
                )
        msg = str(cm.exception)
        self.assertIn("nexus.yml", msg)
        self.assertIn("EcoevolityMissingDataError: no data in a column", msg)


@requires_ecoevolity
class GetPopulationLabelsTestCase(PycoevolityTestCase):
    """
    `get_population_labels` running ecoevolity (--dry-run writes no files,
    so the study's configs are used in place).
    """

    def setUp(self):
        self.set_up()

    def tearDown(self):
        self.tear_down()

    def labels(self, config_path, **kwargs):
        return ecoevolity.get_population_labels(config_path,
            eco_exe_dir = ECOEVOLITY_DIR, **kwargs)

    def test_yaml_config(self):
        self.assertEqual(
            self.labels(os.path.join(STUDY_CONFIG_DIR, "exp.yml")),
            STUDY_LABELS)

    def test_nexus_config(self):
        self.assertEqual(
            self.labels(os.path.join(STUDY_CONFIG_DIR, "nexus.yml")),
            STUDY_LABELS)

    def test_working_dir(self):
        self.assertEqual(
            self.labels("nexus.yml", working_dir = STUDY_CONFIG_DIR),
            STUDY_LABELS)

    def test_working_dir_with_config_in_other_dir(self):
        # As prepare_simulations uses it: the config path is relative to the
        # working directory, but the config is not in it
        study_dir = os.path.dirname(STUDY_CONFIG_DIR)
        self.assertEqual(
            self.labels(os.path.join("configs", "exp.yml"),
                working_dir = study_dir),
            STUDY_LABELS)
        data_dir = os.path.join(study_dir, "data")
        self.assertEqual(
            self.labels(os.path.join(os.pardir, "configs", "nexus.yml"),
                working_dir = data_dir),
            STUDY_LABELS)

    def test_missing_column_needs_relax_missing_sites(self):
        # Comparison 1 of missing.yml has a column with no data
        config = os.path.join(STUDY_CONFIG_DIR, "missing.yml")
        with self.assertRaises(errors.EcoevolityConfigError) as cm:
            self.labels(config)
        self.assertIn("missing.yml", str(cm.exception))
        # ecoevolity's error message (written to stderr)
        self.assertIn("have no data across all populations",
            str(cm.exception))
        self.assertEqual(
            self.labels(config, relax_missing_sites = True),
            STUDY_LABELS)

    def test_missing_data_file_is_error(self):
        config_dir = self.get_test_subdir(prefix = "configs-")
        config_path = os.path.join(config_dir, "bad.yml")
        with open(os.path.join(STUDY_CONFIG_DIR, "nexus.yml")) as f:
            text = f.read()
        self.assertIn('"../data/comp2.nex"', text)
        with open(config_path, "w") as f:
            f.write(text.replace('"../data/comp2.nex"',
                '"does-not-exist.nex"'))
        self.register_file(config_path)
        with self.assertRaises(errors.EcoevolityConfigError) as cm:
            self.labels(config_path)
        self.assertIn("bad.yml", str(cm.exception))


class GetComparisonMapTestCase(unittest.TestCase):
    """
    The map goes from inference-config comparison index to the index of the
    simulation-config comparison with the same set of population labels.
    """

    A = ("a1", "a2")
    B = ("b1", "b2")
    C = ("c1", "c2")

    def test_same_order(self):
        m = ecoevolity.get_comparison_map((self.A, self.B), (self.A, self.B))
        self.assertEqual(m, {0: 0, 1: 1})

    def test_different_order(self):
        m = ecoevolity.get_comparison_map(
            (self.A, self.B, self.C),
            (self.C, self.A, self.B))
        self.assertEqual(m, {0: 2, 1: 0, 2: 1})

    def test_labels_in_different_order(self):
        m = ecoevolity.get_comparison_map(
            (("a1", "a2"), ("b1", "b2")),
            (("b2", "b1"), ("a2", "a1")))
        self.assertEqual(m, {0: 1, 1: 0})

    def test_single_population_comparisons(self):
        m = ecoevolity.get_comparison_map(
            (("s1",), self.A, ("s2",)),
            (("s2",), ("s1",), ("a2", "a1")))
        self.assertEqual(m, {0: 2, 1: 0, 2: 1})

    def test_lists(self):
        # Lists of labels work too
        m = ecoevolity.get_comparison_map(
            [list(self.A), list(self.B)],
            [list(self.B), list(self.A)])
        self.assertEqual(m, {0: 1, 1: 0})

    def assert_error(self, sim_labels, infer_labels, expected_in_message):
        with self.assertRaises(errors.EcoevolityConfigError) as cm:
            ecoevolity.get_comparison_map(sim_labels, infer_labels,
                simulation_config = "sim-config.yml",
                inference_config = "infer-config.yml")
        msg = str(cm.exception)
        for s in ("sim-config.yml", "infer-config.yml", *expected_in_message):
            self.assertIn(s, msg)
        # The config paths are optional
        with self.assertRaises(errors.EcoevolityConfigError):
            ecoevolity.get_comparison_map(sim_labels, infer_labels)

    def test_different_number_of_comparisons_is_error(self):
        self.assert_error((self.A, self.B), (self.A,), ())
        self.assert_error((self.A,), (self.A, self.B), ())

    def test_unmatched_comparison_is_error(self):
        self.assert_error((self.A, self.B), (self.A, self.C), ("c1", "c2"))

    def test_subset_of_labels_does_not_match(self):
        self.assert_error(
            (("a1", "a2"), self.B),
            (("a1",), self.B),
            ("a1",))
        self.assert_error(
            (("a1",), self.B),
            (("a1", "a2"), self.B),
            ("a1", "a2"))

    def test_inference_comparison_matching_two_is_error(self):
        # Inference comparison 0 matches simulation comparisons 0 and 1
        self.assert_error(
            (("a1", "a2"), ("a2", "a1")),
            (self.A, self.A),
            ("a1", "a2"))

    def test_two_inference_comparisons_matching_one_is_error(self):
        self.assert_error(
            (self.A, self.B),
            (("a1", "a2"), ("a2", "a1")),
            ("a1", "a2"))


class CreateSimConfigsTestCase(PycoevolityTestCase):
    """
    create_sim_configs writes, for each analysis (name, inference config,
    data treatment), a copy of the inference config next to the simulation
    config, named '<sim config path without .yml>-<analysis name>.yml',
    with each comparison's data path and data-format settings taken from the
    simulation comparison that `comparison_maps` maps it to (then, for
    variable_sites_only and one_snp_per_locus, constant_sites_removed set to
    true, and for one_snp_per_locus the path of the copy with one SNP per
    locus). The simulated files' names ('x.nex', 'y.nex') do not match the
    inference configs' data files ('a.yml', 'b.yml').
    """

    def setUp(self):
        self.set_up()
        self.sim_dir = self.get_test_subdir(prefix = "sims-")
        self.infer_dir = self.get_test_subdir(prefix = "configs-")
        self.sim_path = os.path.join(self.sim_dir,
            "seed-1-simcoevolity-sim-0-config.yml")
        self.infer_path = os.path.join(self.infer_dir, "infer.yml")
        self.infer2_path = os.path.join(self.infer_dir, "infer2.yml")
        sim_comp = lambda name, flag, delim: {"comparison": {
            "path": f"seed-1-simcoevolity-sim-0-{name}",
            "ploidy": 2,
            "genotypes_are_diploid": flag,
            "markers_are_dominant": False,
            "population_name_delimiter": delim,
            "population_name_is_prefix": True,
            "constant_sites_removed": flag,
            "equal_population_sizes": True,
        }}
        eco_config.write_yaml_config(
            {"comparisons": [
                sim_comp("x.nex", True, " "),
                sim_comp("y.nex", False, "_"),
            ]},
            self.sim_path)
        infer_comp = lambda name, ploidy: {"comparison": {
            "path": f"../data/{name}",
            "ploidy": ploidy,
            "genotypes_are_diploid": None,
            "markers_are_dominant": None,
            "population_name_delimiter": "-",
            "population_name_is_prefix": False,
            "constant_sites_removed": None,
            "equal_population_sizes": False,
            "parameters": {"freq_1": {"value": 0.5, "estimate": False}},
        }}
        self.infer_config = {
            "event_time_prior": {"exponential_distribution": {"mean": 0.1}},
            "comparisons": [infer_comp("b.yml", 1), infer_comp("a.yml", 2)],
        }
        self.infer2_config = {
            "event_time_prior": {"exponential_distribution": {"mean": 0.3}},
            "comparisons": [infer_comp("a.yml", 2), infer_comp("b.yml", 1)],
        }
        eco_config.write_yaml_config(self.infer_config, self.infer_path)
        eco_config.write_yaml_config(self.infer2_config, self.infer2_path)
        for p in (self.sim_path, self.infer_path, self.infer2_path):
            self.register_file(p)

    def tearDown(self):
        for path, dirs, files in os.walk(self.temp_fs.base_dir):
            for f in files:
                self.register_file(os.path.join(path, f))
        self.tear_down()

    def check_config(self, path, event_time_prior, expected_comps,
            constant_sites_removed = None):
        """
        expected_comps: (simulated file, settings flag, delimiter, ploidy)
        for each comparison of the written config. The expected
        constant_sites_removed of each comparison is its settings flag,
        unless given (one per comparison) in `constant_sites_removed`.
        """
        if constant_sites_removed is None:
            constant_sites_removed = [flag for _, flag, _, _ in expected_comps]
        c = eco_config.get_yaml_config(path)
        self.assertEqual(c["event_time_prior"], event_time_prior)
        self.assertEqual(len(c["comparisons"]), len(expected_comps))
        for comp, (name, flag, delim, ploidy), removed in zip(
                (x["comparison"] for x in c["comparisons"]), expected_comps,
                constant_sites_removed):
            self.assertEqual(comp["path"], f"seed-1-simcoevolity-sim-0-{name}")
            self.assertEqual(comp["genotypes_are_diploid"], flag)
            self.assertEqual(comp["markers_are_dominant"], False)
            self.assertEqual(comp["population_name_delimiter"], delim)
            self.assertEqual(comp["population_name_is_prefix"], True)
            self.assertEqual(comp["constant_sites_removed"], removed)
            # Modeling settings come from the inference config
            self.assertEqual(comp["ploidy"], ploidy)
            self.assertEqual(comp["equal_population_sizes"], False)
            self.assertEqual(comp["parameters"],
                {"freq_1": {"value": 0.5, "estimate": False}})

    def test_create_sim_configs(self):
        # infer.yml: b.yml matches y.nex (sim comparison 1) and a.yml
        # matches x.nex (sim comparison 0)
        ret = ecoevolity.create_sim_configs(self.sim_path,
            [("infer", self.infer_path, "as_simulated")],
            comparison_maps = [{0: 1, 1: 0}])
        expected_path = os.path.join(self.sim_dir,
            "seed-1-simcoevolity-sim-0-config-infer.yml")
        self.assertEqual(ret, [(expected_path, "infer")])
        self.check_config(expected_path,
            self.infer_config["event_time_prior"], (
                ("y.nex", False, "_", 1),
                ("x.nex", True, " ", 2),
            ))

    def test_named_by_analysis_not_config(self):
        # The replicate config is named after the analysis, not the
        # inference config's file
        ret = ecoevolity.create_sim_configs(self.sim_path,
            [("fixed-mean", self.infer_path, "as_simulated")],
            comparison_maps = [{0: 1, 1: 0}])
        expected_path = os.path.join(self.sim_dir,
            "seed-1-simcoevolity-sim-0-config-fixed-mean.yml")
        self.assertEqual(ret, [(expected_path, "fixed-mean")])
        self.assertFalse(os.path.exists(os.path.join(self.sim_dir,
            "seed-1-simcoevolity-sim-0-config-infer.yml")))
        self.check_config(expected_path,
            self.infer_config["event_time_prior"], (
                ("y.nex", False, "_", 1),
                ("x.nex", True, " ", 2),
            ))

    def test_maps_are_used_not_file_names(self):
        # The opposite matching (by map) from test_create_sim_configs
        ecoevolity.create_sim_configs(self.sim_path,
            [("infer", self.infer_path, "as_simulated")],
            comparison_maps = [{0: 0, 1: 1}])
        self.check_config(
            os.path.join(self.sim_dir,
                "seed-1-simcoevolity-sim-0-config-infer.yml"),
            self.infer_config["event_time_prior"], (
                ("x.nex", True, " ", 1),
                ("y.nex", False, "_", 2),
            ))

    def test_two_inference_configs(self):
        ret = ecoevolity.create_sim_configs(self.sim_path,
            [("infer", self.infer_path, "as_simulated"),
             ("infer2", self.infer2_path, "as_simulated")],
            comparison_maps = [{0: 1, 1: 0}, {0: 0, 1: 1}])
        expected1 = os.path.join(self.sim_dir,
            "seed-1-simcoevolity-sim-0-config-infer.yml")
        expected2 = os.path.join(self.sim_dir,
            "seed-1-simcoevolity-sim-0-config-infer2.yml")
        self.assertEqual(ret, [
            (expected1, "infer"),
            (expected2, "infer2"),
        ])
        self.check_config(expected1,
            self.infer_config["event_time_prior"], (
                ("y.nex", False, "_", 1),
                ("x.nex", True, " ", 2),
            ))
        self.check_config(expected2,
            self.infer2_config["event_time_prior"], (
                ("x.nex", True, " ", 2),
                ("y.nex", False, "_", 1),
            ))

    def test_same_inference_config_in_two_analyses(self):
        # Two analyses of the same config (with different data) get their
        # own replicate configs
        ret = ecoevolity.create_sim_configs(self.sim_path,
            [("a", self.infer_path, "as_simulated"),
             ("b", self.infer_path, "variable_sites_only")],
            comparison_maps = [{0: 1, 1: 0}, {0: 1, 1: 0}])
        expected = [
            (os.path.join(self.sim_dir,
                f"seed-1-simcoevolity-sim-0-config-{n}.yml"), n)
            for n in ("a", "b")]
        self.assertEqual(ret, expected)
        self.check_config(expected[0][0],
            self.infer_config["event_time_prior"], (
                ("y.nex", False, "_", 1),
                ("x.nex", True, " ", 2),
            ))
        self.check_config(expected[1][0],
            self.infer_config["event_time_prior"], (
                ("y.nex", False, "_", 1),
                ("x.nex", True, " ", 2),
            ), constant_sites_removed = (True, True))

    # For each data treatment, the (path, constant_sites_removed) of each
    # comparison of the replicate config of infer.yml with the map
    # {0: 1, 1: 0} (comparison 0 of infer.yml is y.nex, whose
    # constant_sites_removed is false in the simulation config; comparison
    # 1 is x.nex, true), by hand
    TREATMENTS = {
        "as_simulated": (
            ("seed-1-simcoevolity-sim-0-y.nex", False),
            ("seed-1-simcoevolity-sim-0-x.nex", True),
        ),
        "variable_sites_only": (
            ("seed-1-simcoevolity-sim-0-y.nex", True),
            ("seed-1-simcoevolity-sim-0-x.nex", True),
        ),
        "one_snp_per_locus": (
            ("seed-1-simcoevolity-sim-0-y-one-snp-per-locus.nex", True),
            ("seed-1-simcoevolity-sim-0-x-one-snp-per-locus.nex", True),
        ),
    }

    def check_treatment(self, path, data):
        c = eco_config.get_yaml_config(path)
        comps = [x["comparison"] for x in c["comparisons"]]
        self.assertEqual(
            [(comp["path"], comp["constant_sites_removed"]) for comp in comps],
            [tuple(x) for x in self.TREATMENTS[data]],
            msg = data)
        # The other data settings are copied as for as_simulated, and the
        # modeling settings come from the inference config
        self.assertEqual(
            [(comp["genotypes_are_diploid"],
              comp["population_name_delimiter"],
              comp["markers_are_dominant"],
              comp["population_name_is_prefix"],
              comp["ploidy"]) for comp in comps],
            [(False, "_", False, True, 1), (True, " ", False, True, 2)],
            msg = data)
        self.assertEqual(c["event_time_prior"],
            self.infer_config["event_time_prior"])

    def test_each_data_treatment(self):
        for data in self.TREATMENTS:
            with self.subTest(data = data):
                ret = ecoevolity.create_sim_configs(self.sim_path,
                    [(f"an-{data}", self.infer_path, data)],
                    comparison_maps = [{0: 1, 1: 0}])
                path = os.path.join(self.sim_dir,
                    f"seed-1-simcoevolity-sim-0-config-an-{data}.yml")
                self.assertEqual(ret, [(path, f"an-{data}")])
                self.check_treatment(path, data)

    def test_data_treatments_in_one_call(self):
        names = {"as_simulated": "plain", "variable_sites_only": "vso",
            "one_snp_per_locus": "one-snp"}
        analyses = [(names[d], self.infer_path, d) for d in (
            "one_snp_per_locus", "as_simulated", "variable_sites_only")]
        ret = ecoevolity.create_sim_configs(self.sim_path, analyses,
            comparison_maps = [{0: 1, 1: 0}] * 3)
        self.assertEqual([n for _, n in ret], ["one-snp", "plain", "vso"])
        for data, name in names.items():
            path = os.path.join(self.sim_dir,
                f"seed-1-simcoevolity-sim-0-config-{name}.yml")
            self.assertIn((path, name), ret)
            self.check_treatment(path, data)

    def test_one_snp_per_locus_path_is_not_made_absolute(self):
        # The path as written in the simulation config (here with a
        # directory), transformed
        c = eco_config.get_yaml_config(self.sim_path)
        c["comparisons"][0]["comparison"]["path"] = "sub.d/x.nex"
        eco_config.write_yaml_config(c, self.sim_path)
        ecoevolity.create_sim_configs(self.sim_path,
            [("one", self.infer_path, "one_snp_per_locus")],
            comparison_maps = [{0: 0, 1: 1}])
        out = eco_config.get_yaml_config(os.path.join(self.sim_dir,
            "seed-1-simcoevolity-sim-0-config-one.yml"))
        self.assertEqual(
            [x["comparison"]["path"] for x in out["comparisons"]],
            ["sub.d/x-one-snp-per-locus.nex",
             "seed-1-simcoevolity-sim-0-y-one-snp-per-locus.nex"])


class RunSimcoevolityCommandTestCase(PycoevolityTestCase):
    """
    The simcoevolity command line built by run_simcoevolity, with
    `pycoevolity.interop.run_cmd` mocked to record the command and return a
    failed run (so nothing after the run is needed).
    """

    def setUp(self):
        self.set_up()
        self.out_dir = self.get_test_subdir(prefix = "sims-")

    def tearDown(self):
        self.tear_down()

    def command(self, **kwargs):
        calls = []
        def fake_run_cmd(cmd, *args, **kw):
            calls.append(list(cmd))
            return completed(cmd, stderr = "simcoevolity failed\n",
                returncode = 1)
        with mock.patch("pycoevolity.interop.run_cmd",
                side_effect = fake_run_cmd):
            with self.assertRaises(errors.EcoevolityRunError):
                ecoevolity.run_simcoevolity(
                    sim_config_path = "sim.yml",
                    analyses = [("infer", "infer.yml", "as_simulated")],
                    seed = 7,
                    output_dir = self.out_dir,
                    number_of_replicates = 3,
                    comparison_maps = [{0: 0}],
                    eco_exe_dir = os.path.join(os.sep, "opt", "eco", "bin"),
                    **kwargs)
        self.assertEqual(len(calls), 1)
        cmd = calls[0]
        self.assertEqual(cmd[:5], [
            os.path.join(os.sep, "opt", "eco", "bin", "simcoevolity"),
            "--seed=7",
            "--number-of-replicates=3",
            f"--output-directory={self.out_dir}",
            "--prefix=seed-7-",
        ])
        self.assertEqual(cmd[-1], "sim.yml")
        # The optional options, in any order
        return sorted(cmd[5:-1])

    def test_defaults(self):
        self.assertEqual(self.command(), [])

    def test_singleton_sample_probability(self):
        self.assertEqual(self.command(singleton_sample_prob = 0.25),
            ["--singleton-sample-probability=0.25"])
        # Zero is passed (it is not None)
        self.assertEqual(self.command(singleton_sample_prob = 0.0),
            ["--singleton-sample-probability=0.0"])

    def test_locus_size(self):
        self.assertEqual(
            self.command(locus_size = 10, max_one_variable_site_per_locus = True),
            ["--locus-size=10", "--max-one-variable-site-per-locus"])

    def test_nexus_charsets(self):
        self.assertEqual(
            self.command(
                output_nexus = True,
                charsets = True,
                max_one_variable_site_per_locus = True),
            sorted([
                "--nexus",
                "--charsets",
                "--max-one-variable-site-per-locus",
            ]))

    def test_relax_options(self):
        self.assertEqual(self.command(relax_missing_sites = True),
            ["--relax-missing-sites"])
        self.assertEqual(
            self.command(
                relax_constant_sites = True,
                relax_missing_sites = True,
                relax_triallelic_sites = True),
            sorted([
                "--relax-constant-sites",
                "--relax-missing-sites",
                "--relax-triallelic-sites",
            ]))

    def test_all_options(self):
        self.assertEqual(
            self.command(
                singleton_sample_prob = 0.5,
                locus_size = 100,
                max_one_variable_site_per_locus = True,
                charsets = True,
                relax_constant_sites = True,
                relax_missing_sites = True,
                relax_triallelic_sites = True,
                output_nexus = True),
            sorted([
                "--singleton-sample-probability=0.5",
                "--locus-size=100",
                "--max-one-variable-site-per-locus",
                "--charsets",
                "--relax-constant-sites",
                "--relax-missing-sites",
                "--relax-triallelic-sites",
                "--nexus",
            ]))


# Simulated NEXUS files for RunSimcoevolityOneSnpTestCase, in simcoevolity's
# layout, each with at most one variable site per locus (so the copy with one
# site per locus is known): comparison 1 is test/data/sim-nexus/forced.nex
# (variable sites 1 and 7, 0-based, in loci 1 and 3); comparison 2 has
# columns 00, 11, 00, 10 (one variable site, 3, in locus 2).
SIM_NEXUS_2 = (
    "#NEXUS\n"
    "Begin data;\n"
    "    Dimensions ntax=2 nchar=4;\n"
    '    Format datatype=standard symbols="01" missing=? gap=-;\n'
    "    Matrix\n"
    "'pop3 0000'  0101\n"
    "'pop4 0000'  0100\n"
    "    ;\n"
    "End;\n"
    "\n"
    "Begin sets;\n"
    "    Charset locus1=1-2;\n"
    "    Charset locus2=3-4;\n"
    "End;\n"
)
# Their copies with one site per locus, by hand
SIM_NEXUS_1_COPY = (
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
    "End;\n"
)
SIM_NEXUS_2_COPY = (
    "#NEXUS\n"
    "Begin data;\n"
    "    Dimensions ntax=2 nchar=1;\n"
    '    Format datatype=standard symbols="01" missing=? gap=-;\n'
    "    Matrix\n"
    "'pop3 0000'  1\n"
    "'pop4 0000'  0\n"
    "    ;\n"
    "End;\n"
)


class RunSimcoevolityOneSnpTestCase(PycoevolityTestCase):
    """
    run_simcoevolity with `pycoevolity.interop.run_cmd` mocked by a fake
    simcoevolity that writes, for each replicate i, the files simcoevolity
    would ('seed-<s>-simcoevolity-sim-<i>-{true-values.txt,config.yml,
    c1.nex,c2.nex}'), with the NEXUS data above. The simulation config's
    comparisons have constant_sites_removed: false; the replicate configs of
    one_snp_per_locus analyses point to the copies.

    `pycoevolity.sim_nexus.write_one_snp_per_locus_copy` is wrapped to
    record the (data path, seed) of each call (and still write the copy).
    """

    NUM_REPS = 3

    def setUp(self):
        self.set_up()
        self.base = self.temp_fs.base_dir
        self.work_dir = self.get_test_subdir(prefix = "work-")
        self.infer_path = os.path.join(self.work_dir, "infer.yml")
        eco_config.write_yaml_config({
            "event_time_prior": {"exponential_distribution": {"mean": 0.1}},
            "comparisons": [
                {"comparison": {"path": "../data/c1.nex", "ploidy": 2}},
                {"comparison": {"path": "../data/c2.nex", "ploidy": 1}},
            ]}, self.infer_path)
        with open(package_paths.data_path(
                os.path.join("sim-nexus", "forced.nex"))) as f:
            self.nexus_1 = f.read()
        self.copy_calls = []

    def tearDown(self):
        for path, dirs, files in os.walk(self.base):
            for d in dirs:
                self.register_dir(os.path.join(path, d))
            for f in files:
                self.register_file(os.path.join(path, f))
        self.tear_down()

    def fake_run_cmd(self, cmd, *args, **kwargs):
        opts = dict(a[2:].split("=", 1) for a in cmd[1:-1] if "=" in a)
        out_dir = opts["output-directory"]
        cwd = kwargs.get("cwd")
        if cwd and not os.path.isabs(out_dir):
            out_dir = os.path.join(cwd, out_dir)
        prefix = os.path.join(out_dir, opts["prefix"])
        n = int(opts["number-of-replicates"])
        with open(f"{prefix}simcoevolity-model-used-for-sims.yml", "w") as f:
            f.write("---\n")
        for i in range(n):
            sim = f"{opts['prefix']}simcoevolity-sim-{i}"
            with open(f"{prefix}simcoevolity-sim-{i}-true-values.txt",
                    "w") as f:
                f.write(f"root_height_c1\troot_height_c2\n0.{i}\t0.5\n")
            with open(f"{prefix}simcoevolity-sim-{i}-c1.nex", "w") as f:
                f.write(self.nexus_1)
            with open(f"{prefix}simcoevolity-sim-{i}-c2.nex", "w") as f:
                f.write(SIM_NEXUS_2)
            comp = lambda name: {"comparison": {
                "path": f"{sim}-{name}.nex",
                "ploidy": 1,
                "genotypes_are_diploid": False,
                "markers_are_dominant": False,
                "population_name_delimiter": " ",
                "population_name_is_prefix": True,
                "constant_sites_removed": False,
            }}
            eco_config.write_yaml_config(
                {"comparisons": [comp("c1"), comp("c2")]},
                f"{prefix}simcoevolity-sim-{i}-config.yml")
        stderr = (
            "Summary of data from 2 comparisons:\n"
            "    Number of variable sites: 2\n"
            "    Number of variable sites: 1\n"
            "Runtime: 0 seconds.\n")
        return completed(cmd, stderr = stderr)

    def run_sim(self, output_dir, working_dir = None, **kwargs):
        from pycoevolity import sim_nexus
        original = sim_nexus.write_one_snp_per_locus_copy
        def wrapper(nexus_path, seed):
            self.copy_calls.append((nexus_path, seed))
            return original(nexus_path, seed)
        patches = [mock.patch("pycoevolity.interop.run_cmd",
                side_effect = self.fake_run_cmd),
            mock.patch("pycoevolity.sim_nexus.write_one_snp_per_locus_copy",
                side_effect = wrapper)]
        # In case it was imported into the ecoevolity module by name
        if hasattr(ecoevolity, "write_one_snp_per_locus_copy"):
            patches.append(mock.patch(
                "pycoevolity.ecoevolity.write_one_snp_per_locus_copy",
                side_effect = wrapper))
        with contextlib.ExitStack() as stack:
            for p in patches:
                stack.enter_context(p)
            return ecoevolity.run_simcoevolity(
                sim_config_path = "sim.yml",
                analyses = [
                    ("plain", self.infer_path, "as_simulated"),
                    ("one", self.infer_path, "one_snp_per_locus"),
                ],
                seed = 7,
                output_dir = output_dir,
                number_of_replicates = self.NUM_REPS,
                comparison_maps = [{0: 0, 1: 1}, {0: 0, 1: 1}],
                working_dir = working_dir,
                **kwargs)

    def read(self, path):
        with open(path) as f:
            return f.read()

    def check_copies(self, sim_dir, seeds):
        for i in range(self.NUM_REPS):
            stem = os.path.join(sim_dir, f"seed-7-simcoevolity-sim-{i}")
            self.assertEqual(self.read(f"{stem}-c1-one-snp-per-locus.nex"),
                SIM_NEXUS_1_COPY)
            self.assertEqual(self.read(f"{stem}-c2-one-snp-per-locus.nex"),
                SIM_NEXUS_2_COPY)
            # The simulated files are kept as they were
            self.assertEqual(self.read(f"{stem}-c1.nex"), self.nexus_1)
            self.assertEqual(self.read(f"{stem}-c2.nex"), SIM_NEXUS_2)
            # The simcoevolity config of the data set is removed, as before
            self.assertFalse(os.path.exists(f"{stem}-config.yml"))
        # One copy per comparison of each data set, with the data set's
        # seed (in the order of the simulation numbers)
        self.assertEqual(
            sorted((os.path.abspath(p), s) for p, s in self.copy_calls),
            sorted((os.path.join(sim_dir,
                    f"seed-7-simcoevolity-sim-{i}-{c}.nex"), seeds[i])
                for i in range(self.NUM_REPS) for c in ("c1", "c2")))

    def check_replicates(self, replicates, sim_dir, seeds, rel_to = None):
        def path(p):
            return os.path.relpath(p, rel_to) if rel_to else p
        self.assertEqual(len(replicates), self.NUM_REPS)
        for i, rep in enumerate(replicates):
            stem = os.path.join(sim_dir, f"seed-7-simcoevolity-sim-{i}")
            self.assertEqual(len(rep), 3)
            self.assertEqual(rep[0], path(f"{stem}-true-values.txt.gz"))
            self.assertEqual(tuple(tuple(x) for x in rep[1]), (
                (path(f"{stem}-config-plain.yml"), "plain"),
                (path(f"{stem}-config-one.yml"), "one"),
            ))
            self.assertEqual(rep[2], seeds[i] if seeds else None)
            plain = eco_config.get_yaml_config(f"{stem}-config-plain.yml")
            one = eco_config.get_yaml_config(f"{stem}-config-one.yml")
            self.assertEqual(
                [(c["comparison"]["path"],
                  c["comparison"]["constant_sites_removed"])
                    for c in plain["comparisons"]],
                [(f"seed-7-simcoevolity-sim-{i}-c1.nex", False),
                 (f"seed-7-simcoevolity-sim-{i}-c2.nex", False)])
            self.assertEqual(
                [(c["comparison"]["path"],
                  c["comparison"]["constant_sites_removed"])
                    for c in one["comparisons"]],
                [(f"seed-7-simcoevolity-sim-{i}-c1-one-snp-per-locus.nex",
                    True),
                 (f"seed-7-simcoevolity-sim-{i}-c2-one-snp-per-locus.nex",
                    True)])

    def test_copies_with_seeds(self):
        sim_dir = self.get_test_subdir(prefix = "sims-")
        seeds = [11, 22, 33]
        ret = self.run_sim(sim_dir, one_snp_per_locus_seeds = seeds)
        self.assertEqual(ret[0], 0)
        self.check_replicates(ret[1], sim_dir, seeds)
        self.check_copies(sim_dir, seeds)

    def test_copies_with_working_dir(self):
        # The data paths of a simcoevolity config are relative to its
        # directory
        sim_dir = os.path.join(self.work_dir, "sims")
        os.mkdir(sim_dir)
        seeds = (5, 4, 3)
        ret = self.run_sim("sims", working_dir = self.work_dir,
            one_snp_per_locus_seeds = seeds)
        self.check_replicates(ret[1], sim_dir, seeds, rel_to = self.work_dir)
        self.check_copies(sim_dir, seeds)

    def test_no_copies_without_seeds(self):
        for kwargs in ({}, {"one_snp_per_locus_seeds": None}):
            with self.subTest(kwargs = kwargs):
                sim_dir = self.get_test_subdir(prefix = "sims-")
                ret = self.run_sim(sim_dir, **kwargs)
                self.assertEqual(len(ret[1]), self.NUM_REPS)
                for rep in ret[1]:
                    self.assertEqual(len(rep), 3)
                    self.assertIsNone(rep[2])
                self.assertEqual(self.copy_calls, [])
                self.assertEqual(
                    [n for n in os.listdir(sim_dir) if "one-snp" in n], [])

    def test_wrong_number_of_seeds_is_error(self):
        for seeds in ([1, 2], [1, 2, 3, 4], []):
            with self.subTest(seeds = seeds):
                sim_dir = self.get_test_subdir(prefix = "sims-")
                with self.assertRaises(errors.PycoevolityError):
                    self.run_sim(sim_dir, one_snp_per_locus_seeds = seeds)


class CountingRng(object):
    """
    An `rng` for seeds: each call of `randint(1, 2**31 - 1)` (as made by
    `pycoevolity.rng_utils.get_safe_seed`) returns 1000 + the number of
    calls so far (1001, 1002, ...).
    """
    def __init__(self):
        self.count = 0

    def randint(self, a, b):
        assert (a, b) == (1, 2**31 - 1), (a, b)
        self.count += 1
        return 1000 + self.count


class PrepareSimulationsTestCase(PycoevolityTestCase):
    """
    prepare_simulations with `get_population_labels` and `run_simcoevolity`
    mocked. The fake run_simcoevolity returns, for each replicate i of seed
    s, the true-values path 'tv-<s>-<i>', for each analysis named n the
    replicate config 'rep-<s>-<i>-<n>', and the i-th of the
    `one_snp_per_locus_seeds` it was given (or None).

    The configs (s1.yml, i1.yml, ...) need not exist; the fakes identify
    them by file name (prepare_simulations may pass them relative to the
    working directory or as absolute paths).
    """

    A = ("a1", "a2")
    B = ("b1", "b2")
    C = ("c1", "c2")
    ECO_DIR = os.path.join(os.sep, "opt", "eco", "bin")
    RELAX_KEYS = ("relax_constant_sites", "relax_missing_sites",
        "relax_triallelic_sites")
    ALL_RELAX = (True, True, True)

    def setUp(self):
        self.set_up()
        self.work_dir = self.get_test_subdir(prefix = "study-")
        os.mkdir(os.path.join(self.work_dir, "sims"))
        self.register_dir(os.path.join(self.work_dir, "sims"))
        self.label_calls = []
        self.sim_calls = []
        self.lock = threading.Lock()

    def tearDown(self):
        self.tear_down()

    def config_name(self, path):
        """The file name of a config given as `path`, checking where it is."""
        if os.path.isabs(path):
            self.assertEqual(os.path.normpath(os.path.dirname(path)),
                os.path.normpath(self.work_dir))
        else:
            self.assertEqual(os.path.dirname(path), "")
        return os.path.basename(path)

    def fake_get_population_labels(self, labels):
        names = ("config_path", "eco_exe_dir", "working_dir",
            "relax_constant_sites", "relax_missing_sites",
            "relax_triallelic_sites")
        def fake(*args, **kwargs):
            kwargs = dict(kwargs)
            kwargs.update(zip(names, args))
            config = self.config_name(kwargs.pop("config_path"))
            relax = tuple(kwargs.get(k, False) for k in self.RELAX_KEYS)
            with self.lock:
                self.label_calls.append((config, relax, kwargs))
            if isinstance(labels[config], Exception):
                raise labels[config]
            return labels[config]
        return fake

    def fake_run_simcoevolity(self, **kwargs):
        with self.lock:
            self.sim_calls.append(kwargs)
        seed = kwargs["seed"]
        n = kwargs["number_of_replicates"]
        one_snp_seeds = kwargs.get("one_snp_per_locus_seeds")
        if one_snp_seeds is not None:
            self.assertEqual(len(one_snp_seeds), n)
        reps = []
        for i in range(n):
            reps.append((f"tv-{seed}-{i}", tuple(
                (f"rep-{seed}-{i}-{name}", name)
                    for name, _, _ in kwargs["analyses"]),
                None if one_snp_seeds is None else one_snp_seeds[i]))
        return (0, tuple(reps), *kwargs["extra_returns"])

    @staticmethod
    def simco_options(**kwargs):
        options = {
            "singleton_sample_probability": None,
            "locus_size": None,
            "max_one_variable_site_per_locus": False,
            "charsets": False,
            "nexus": False,
            "relax_constant_sites": False,
            "relax_missing_sites": False,
            "relax_triallelic_sites": False,
        }
        options.update(kwargs)
        return options

    def make_study(self, simulations = (("s1", "s1.yml", {}),),
            analyses = (("a1", "i1.yml"), ("a2", "i2.yml")),
            number_of_chains = 2):
        """
        The "study" dict: `simulations` are (name, config, simcoevolity
        options that differ from the defaults); `analyses` are (name,
        config) or (name, config, data). Labels are upper-case names.
        """
        return {
            "simulations": [
                {
                    "name": name,
                    "label": name.upper(),
                    "config": config,
                    "simcoevolity_options": self.simco_options(**options),
                } for name, config, options in simulations],
            "analyses": [
                {
                    "name": a[0],
                    "label": a[0].upper(),
                    "config": a[1],
                    "data": a[2] if len(a) > 2 else "as_simulated",
                } for a in analyses],
            "number_of_chains": number_of_chains,
            "burnin": 5,
        }

    def prepare(self, labels, rng_seed = 1, study = None, **kwargs):
        if study is None:
            study = self.make_study()
        args = dict(
            rng = random.Random(rng_seed),
            study = study,
            output_dir = "sims",
            working_dir = self.work_dir,
            eco_exe_dir = self.ECO_DIR,
            number_of_sims = 4,
            number_of_procs = 2,
        )
        args.update(kwargs)
        with mock.patch("pycoevolity.ecoevolity.get_population_labels",
                    side_effect = self.fake_get_population_labels(labels)), \
                mock.patch("pycoevolity.ecoevolity.run_simcoevolity",
                    side_effect = self.fake_run_simcoevolity):
            with contextlib.redirect_stdout(io.StringIO()):
                return ecoevolity.prepare_simulations(**args)

    def label_checks(self):
        """The (config name, relax options) of the label checks."""
        for _, _, kwargs in self.label_calls:
            self.assertEqual(kwargs.get("eco_exe_dir"), self.ECO_DIR)
            self.assertEqual(kwargs.get("working_dir"), self.work_dir)
        return sorted((c, r) for c, r, _ in self.label_calls)

    def test_label_check_options(self):
        # Each simulation config is checked with its own simulation's relax
        # options; each inference config with all three
        labels = {
            "s1.yml": (self.A, self.B),
            "s2.yml": (self.B, self.A),
            "i1.yml": (self.B, self.A),
            "i2.yml": (self.A, self.B),
        }
        for relax1, relax2 in (
                ((False, False, False), (False, False, False)),
                ((True, False, False), (False, True, False)),
                ((False, False, True), (True, True, False)),
                ((True, True, True), (False, False, False))):
            with self.subTest(relax1 = relax1, relax2 = relax2):
                self.label_calls = []
                self.sim_calls = []
                study = self.make_study(simulations = (
                    ("s1", "s1.yml", dict(zip(self.RELAX_KEYS, relax1))),
                    ("s2", "s2.yml", dict(zip(self.RELAX_KEYS, relax2))),
                ))
                self.prepare(labels, study = study)
                self.assertEqual(self.label_checks(), sorted([
                    ("s1.yml", relax1),
                    ("s2.yml", relax2),
                    ("i1.yml", self.ALL_RELAX),
                    ("i2.yml", self.ALL_RELAX),
                ]))
                # The relax options also reach simcoevolity, per simulation
                self.assertEqual(len(self.sim_calls), 4)
                for kwargs in self.sim_calls:
                    expected = {"s1.yml": relax1, "s2.yml": relax2}[
                        self.config_name(kwargs["sim_config_path"])]
                    self.assertEqual(
                        tuple(kwargs[k] for k in self.RELAX_KEYS), expected)

    def test_each_label_check_is_done_once(self):
        # s1.yml is the config of two simulations (with the same relax
        # options) and of an analysis; i1.yml of two analyses
        labels = {
            "s1.yml": (self.A, self.B),
            "i1.yml": (self.B, self.A),
        }
        study = self.make_study(
            simulations = (
                ("s1", "s1.yml", {"relax_missing_sites": True}),
                ("s1-again", "s1.yml", {"relax_missing_sites": True,
                    "nexus": True}),
            ),
            analyses = (("a1", "i1.yml"),
                ("a2", "i1.yml", "variable_sites_only"),
                ("a3", "s1.yml")))
        self.prepare(labels, study = study)
        self.assertEqual(self.label_checks(), sorted([
            ("s1.yml", (False, True, False)),
            ("s1.yml", self.ALL_RELAX),
            ("i1.yml", self.ALL_RELAX),
        ]))

        # A simulation config checked with all three relax options is the
        # same check as for an inference config
        self.label_calls = []
        study = self.make_study(
            simulations = (("s1", "s1.yml",
                dict(zip(self.RELAX_KEYS, self.ALL_RELAX))),),
            analyses = (("a1", "i1.yml"), ("a3", "s1.yml")))
        self.prepare(labels, study = study)
        self.assertEqual(self.label_checks(), sorted([
            ("s1.yml", self.ALL_RELAX),
            ("i1.yml", self.ALL_RELAX),
        ]))

    def test_simcoevolity_options_per_simulation(self):
        labels = {
            "s1.yml": (self.A, self.B),
            "s2.yml": (self.A, self.B),
            "i1.yml": (self.B, self.A),
            "i2.yml": (self.A, self.B),
        }
        options1 = dict(singleton_sample_probability = 0.25, nexus = True,
            charsets = True, max_one_variable_site_per_locus = True,
            relax_triallelic_sites = True)
        options2 = dict(locus_size = 10)
        study = self.make_study(simulations = (
            ("s1", "s1.yml", options1),
            ("s2", "s2.yml", options2),
        ))
        self.prepare(labels, study = study)
        # simcoevolity option -> run_simcoevolity keyword argument
        kwarg_names = {
            "singleton_sample_probability": "singleton_sample_prob",
            "locus_size": "locus_size",
            "max_one_variable_site_per_locus":
                "max_one_variable_site_per_locus",
            "charsets": "charsets",
            "nexus": "output_nexus",
            "relax_constant_sites": "relax_constant_sites",
            "relax_missing_sites": "relax_missing_sites",
            "relax_triallelic_sites": "relax_triallelic_sites",
        }
        expected = {
            "s1.yml": self.simco_options(**options1),
            "s2.yml": self.simco_options(**options2),
        }
        self.assertEqual(len(self.sim_calls), 4)
        for kwargs in self.sim_calls:
            options = expected[self.config_name(kwargs["sim_config_path"])]
            for key, kwarg in kwarg_names.items():
                self.assertEqual(kwargs[kwarg], options[key], msg = kwarg)

    def test_comparison_maps(self):
        # Inference comparison index -> simulation comparison index, by hand:
        # s1 (A, B, C) and s2 (C, A, B); i1 (B, A, C) and i2 (A, B, C); some
        # labels are reversed within comparisons. Analyses a1 and a3 both
        # use i1.yml.
        labels = {
            "s1.yml": (self.A, self.B, self.C),
            "s2.yml": (self.C, ("a2", "a1"), self.B),
            "i1.yml": (self.B, self.A, ("c2", "c1")),
            "i2.yml": (self.A, self.B, self.C),
        }
        expected = {
            "s1.yml": [{0: 1, 1: 0, 2: 2}, {0: 0, 1: 1, 2: 2},
                {0: 1, 1: 0, 2: 2}],
            "s2.yml": [{0: 2, 1: 1, 2: 0}, {0: 1, 1: 2, 2: 0},
                {0: 2, 1: 1, 2: 0}],
        }
        study = self.make_study(
            simulations = (("s1", "s1.yml", {}), ("s2", "s2.yml", {})),
            analyses = (("a1", "i1.yml"), ("a2", "i2.yml"),
                ("a3", "i1.yml", "variable_sites_only")))
        self.prepare(labels, study = study)
        self.assertEqual(
            sorted(c for c, _ in self.label_checks()),
            ["i1.yml", "i2.yml", "s1.yml", "s2.yml"])
        # 2 simulations x 2 procs
        self.assertEqual(len(self.sim_calls), 4)
        for kwargs in self.sim_calls:
            self.assertEqual(
                [(n, self.config_name(c), d)
                    for n, c, d in kwargs["analyses"]],
                [("a1", "i1.yml", "as_simulated"),
                 ("a2", "i2.yml", "as_simulated"),
                 ("a3", "i1.yml", "variable_sites_only")])
            self.assertEqual(list(kwargs["comparison_maps"]),
                expected[self.config_name(kwargs["sim_config_path"])])

    def test_label_mismatch_is_error_before_simulating(self):
        labels = {
            "s1.yml": (self.A, self.B),
            "i1.yml": (self.B, self.A),
            "i2.yml": (self.A, self.C),
        }
        with self.assertRaises(errors.EcoevolityConfigError):
            self.prepare(labels)
        self.assertEqual(self.sim_calls, [])

    def test_different_number_of_comparisons_is_error_before_simulating(self):
        labels = {
            "s1.yml": (self.A, self.B),
            "i1.yml": (self.B, self.A),
            "i2.yml": (self.A,),
        }
        with self.assertRaises(errors.EcoevolityConfigError):
            self.prepare(labels)
        self.assertEqual(self.sim_calls, [])

    def test_label_error_is_raised_before_simulating(self):
        labels = {
            "s1.yml": (self.A, self.B),
            "i1.yml": errors.EcoevolityConfigError("bad data"),
            "i2.yml": (self.A, self.B),
        }
        with self.assertRaises(errors.EcoevolityConfigError):
            self.prepare(labels)
        self.assertEqual(self.sim_calls, [])

    def test_seeds(self):
        # The label check does not draw from the rng. The seeds are drawn,
        # each with rng.randint(1, 2**31 - 1), in this order (see
        # round1-spec.md): one simcoevolity seed per process (number_of_sims
        # = 4 over 2 processes, so 2 replicates per seed) for each
        # simulation (in study order: s2, then s1); then, for each
        # simulation (study order), each simcoevolity seed (in the order
        # drawn), each replicate (in the order simcoevolity returns them),
        # and each analysis (study order: b, then a), the seeds of the 2
        # chains followed by the (unused) sumcoevolity seed.
        labels = {
            "s1.yml": (self.A, self.B),
            "s2.yml": (self.B, self.A),
            "i1.yml": (self.B, self.A),
            "i2.yml": (self.A, self.B),
        }
        study = self.make_study(
            simulations = (("s2", "s2.yml", {}), ("s1", "s1.yml", {})),
            analyses = (("b", "i2.yml"), ("a", "i1.yml")))
        ret = self.prepare(labels, rng_seed = 2468, study = study)
        r = random.Random(2468)
        num_sim_seeds = 2 * 2
        num_chain_seeds = 2 * 2 * 2 * 2 * 3
        draws = [r.randint(1, 2**31 - 1)
            for _ in range(num_sim_seeds + num_chain_seeds)]
        self.assertEqual(len(set(draws)), len(draws))
        sim_seeds = {"s2": draws[0:2], "s1": draws[2:4]}
        self.assertEqual(
            sorted((self.config_name(k["sim_config_path"]), k["seed"],
                k["number_of_replicates"]) for k in self.sim_calls),
            sorted([("s2.yml", s, 2) for s in sim_seeds["s2"]] +
                [("s1.yml", s, 2) for s in sim_seeds["s1"]]))
        # No analysis is one_snp_per_locus, so no copies
        for k in self.sim_calls:
            self.assertIsNone(k.get("one_snp_per_locus_seeds"))
        self.assertEqual(list(ret), ["s2", "s1"])
        i = num_sim_seeds
        for sim in ("s2", "s1"):
            reps = ret[sim]
            expected_tv = [f"tv-{s}-{j}" for s in sim_seeds[sim]
                for j in range(2)]
            self.assertEqual(list(reps), expected_tv)
            for tv in expected_tv:
                seed, rep = tv.split("-")[1:]
                self.assertEqual(set(reps[tv]),
                    {"one_snp_per_locus_seed", "analyses"})
                self.assertIsNone(reps[tv]["one_snp_per_locus_seed"])
                # The variable sites are recorded per analysis
                self.assertNotIn("variable_sites", reps[tv])
                self.assertNotIn("numbers_of_variable_sites", reps[tv])
                analyses = reps[tv]["analyses"]
                self.assertEqual(list(analyses), ["b", "a"])
                for name in ("b", "a"):
                    a = analyses[name]
                    self.assertEqual(a["replicate_inference_config"],
                        f"rep-{seed}-{rep}-{name}")
                    # No analysis has run yet
                    self.assertIn("variable_sites", a)
                    self.assertIsNone(a["variable_sites"])
                    self.assertEqual(list(a["chains"]), draws[i:i + 2])
                    for chain in a["chains"].values():
                        self.assertEqual(chain,
                            {"run_time": None, "state_log_path": None})
                    self.assertEqual(a["sumcoevolity"], {
                        "seed": draws[i + 2],
                        "nevents_summary_path": None,
                        "model_summary_path": None,
                    })
                    i += 3
        self.assertEqual(i, len(draws))

    def test_number_of_chains_from_study(self):
        labels = {
            "s1.yml": (self.A, self.B),
            "i1.yml": (self.B, self.A),
            "i2.yml": (self.A, self.B),
        }
        ret = self.prepare(labels,
            study = self.make_study(number_of_chains = 3))
        for rep in ret["s1"].values():
            for a in rep["analyses"].values():
                self.assertEqual(len(a["chains"]), 3)

    def test_same_seed_same_result(self):
        labels = {
            "s1.yml": (self.A, self.B),
            "i1.yml": (self.B, self.A),
            "i2.yml": (self.A, self.B),
        }
        ret1 = self.prepare(labels, rng_seed = 11)
        ret2 = self.prepare(labels, rng_seed = 11)
        self.assertEqual(ret1, ret2)

    def test_one_snp_per_locus_seeds(self):
        # With a one_snp_per_locus analysis, right after each simcoevolity
        # seed, the seeds of the task's data sets are drawn (see
        # round2-spec.md). The rng counts its draws, so the k-th draw is
        # 1000 + k. number_of_sims = 5 over 2 processes: tasks of 2 and 3
        # replicates per simulation (study order: s2, then s1).
        labels = {
            "s1.yml": (self.A, self.B),
            "s2.yml": (self.B, self.A),
            "i1.yml": (self.B, self.A),
            "i2.yml": (self.A, self.B),
        }
        study = self.make_study(
            simulations = (("s2", "s2.yml", {}), ("s1", "s1.yml", {})),
            analyses = (("b", "i2.yml", "one_snp_per_locus"),
                ("a", "i1.yml", "as_simulated")))
        rng = CountingRng()
        ret = self.prepare(labels, rng = rng, study = study,
            number_of_sims = 5, number_of_procs = 2)
        d = lambda k: 1000 + k
        # (config, simcoevolity seed, replicates, one-SNP-per-locus seeds)
        tasks = {
            "s2": [(d(1), 2, [d(2), d(3)]), (d(4), 3, [d(5), d(6), d(7)])],
            "s1": [(d(8), 2, [d(9), d(10)]),
                (d(11), 3, [d(12), d(13), d(14)])],
        }
        self.assertEqual(
            sorted((self.config_name(k["sim_config_path"]), k["seed"],
                k["number_of_replicates"],
                list(k["one_snp_per_locus_seeds"])) for k in self.sim_calls),
            sorted((f"{sim}.yml", *t) for sim in tasks for t in tasks[sim]))
        # Then the chain and sumcoevolity seeds, as in round 1
        k = 15
        self.assertEqual(list(ret), ["s2", "s1"])
        for sim in ("s2", "s1"):
            reps = ret[sim]
            expected_tv = [(f"tv-{seed}-{j}", one_snp[j])
                for seed, n, one_snp in tasks[sim] for j in range(n)]
            self.assertEqual(list(reps), [tv for tv, _ in expected_tv])
            for tv, one_snp_seed in expected_tv:
                self.assertEqual(set(reps[tv]),
                    {"one_snp_per_locus_seed", "analyses"})
                self.assertEqual(reps[tv]["one_snp_per_locus_seed"],
                    one_snp_seed)
                analyses = reps[tv]["analyses"]
                self.assertEqual(list(analyses), ["b", "a"])
                for name in ("b", "a"):
                    a = analyses[name]
                    self.assertEqual(list(a["chains"]), [d(k), d(k + 1)])
                    self.assertEqual(a["sumcoevolity"]["seed"], d(k + 2))
                    k += 3
        self.assertEqual(rng.count, k - 1)

    def test_one_snp_per_locus_seeds_are_drawn_once_per_data_set(self):
        # Two one_snp_per_locus analyses share each data set's seed
        labels = {
            "s1.yml": (self.A, self.B),
            "i1.yml": (self.B, self.A),
            "i2.yml": (self.A, self.B),
        }
        study = self.make_study(
            analyses = (("a1", "i1.yml", "one_snp_per_locus"),
                ("a2", "i2.yml", "one_snp_per_locus")))
        rng = CountingRng()
        ret = self.prepare(labels, rng = rng, study = study,
            number_of_sims = 4, number_of_procs = 2)
        d = lambda k: 1000 + k
        self.assertEqual(
            sorted((k["seed"], list(k["one_snp_per_locus_seeds"]))
                for k in self.sim_calls),
            [(d(1), [d(2), d(3)]), (d(4), [d(5), d(6)])])
        self.assertEqual(
            [rep["one_snp_per_locus_seed"] for rep in ret["s1"].values()],
            [d(2), d(3), d(5), d(6)])
        # 4 data sets x 2 analyses x (2 chains + sumcoevolity)
        self.assertEqual(rng.count, 6 + 4 * 2 * 3)

    def test_no_one_snp_per_locus_seeds_without_such_analysis(self):
        # as_simulated and variable_sites_only analyses: no extra draws
        labels = {
            "s1.yml": (self.A, self.B),
            "i1.yml": (self.B, self.A),
            "i2.yml": (self.A, self.B),
        }
        study = self.make_study(
            analyses = (("a1", "i1.yml", "variable_sites_only"),
                ("a2", "i2.yml", "as_simulated")))
        rng = CountingRng()
        ret = self.prepare(labels, rng = rng, study = study,
            number_of_sims = 4, number_of_procs = 2)
        d = lambda k: 1000 + k
        self.assertEqual(
            sorted(k["seed"] for k in self.sim_calls), [d(1), d(2)])
        for k in self.sim_calls:
            self.assertIsNone(k.get("one_snp_per_locus_seeds"))
        self.assertEqual(rng.count, 2 + 4 * 2 * 3)
        for rep in ret["s1"].values():
            self.assertIn("one_snp_per_locus_seed", rep)
            self.assertIsNone(rep["one_snp_per_locus_seed"])
        # null in the JSON file
        self.assertIn('"one_snp_per_locus_seed": null',
            json.dumps(ret))


class RunAnalysesOnSimsTestCase(unittest.TestCase):
    """
    run_analyses_on_sims with `run_ecoevolity` mocked, on simulation data
    built by hand in the JSON format (as loaded, so chain seeds are strings):
    simulation 'sim', data sets TV1 and TV2, each with analyses 'a1' (chains
    '<tag>1', '<tag>2') and 'a2' (chains '<tag>3', '<tag>4'). The fake
    run_ecoevolity returns the (labels, number of variable sites) pairs given
    in `self.counts` for the chain's seed or, if the seed is not there, for
    its replicate inference config.
    """

    TV1 = "simulation-files/seed-1-simcoevolity-sim-0-true-values.txt.gz"
    TV2 = "simulation-files/seed-1-simcoevolity-sim-1-true-values.txt.gz"
    SIM = "sim"

    def setUp(self):
        self.calls = []
        self.lock = threading.Lock()
        self.counts = {}

    def analysis(self, rep_config, seeds, logged = False,
            variable_sites = None):
        return {
            "replicate_inference_config": rep_config,
            "variable_sites": variable_sites,
            "chains": {s: {
                    "run_time": 1 if (s in logged) else None,
                    "state_log_path":
                        f"logs/run-{s}.log.gz" if (s in logged) else None,
                } for s in seeds},
            "sumcoevolity": {
                "seed": 99,
                "nevents_summary_path": None,
                "model_summary_path": None,
            },
        }

    def replicate(self, tag, a1_variable_sites = None, a1_logged = (),
            a2_variable_sites = None, a2_logged = ()):
        return {
            "analyses": {
                "a1": self.analysis(
                    f"simulation-files/{tag}-a1.yml", [f"{tag}1", f"{tag}2"],
                    logged = a1_logged, variable_sites = a1_variable_sites),
                "a2": self.analysis(
                    f"simulation-files/{tag}-a2.yml", [f"{tag}3", f"{tag}4"],
                    logged = a2_logged, variable_sites = a2_variable_sites),
            },
        }

    def fake_run_ecoevolity(self, **kwargs):
        with self.lock:
            self.calls.append(kwargs)
        seed = kwargs["seed"]
        counts = self.counts.get(seed, self.counts.get(kwargs["config_path"]))
        return (5, counts,
            f"simulation-files/run-{seed}-state-run-1.log.gz",
            *kwargs["extra_returns"])

    def run_analyses(self, sim_data, **kwargs):
        with mock.patch("pycoevolity.ecoevolity.run_ecoevolity",
                side_effect = self.fake_run_ecoevolity):
            with contextlib.redirect_stdout(io.StringIO()):
                return ecoevolity.run_analyses_on_sims(
                    sim_data,
                    working_dir = None,
                    number_of_procs = 2,
                    output_dir = "simulation-files",
                    **kwargs,
                )

    @staticmethod
    def json_format(pairs):
        """The design's JSON format of (labels, count) pairs, by hand."""
        return [{"population_labels": list(labels),
                 "number_of_variable_sites": n} for labels, n in pairs]

    @staticmethod
    def as_json(value):
        # As it would be written to (and read from) the JSON file
        return json.loads(json.dumps(value))

    def relax_by_seed(self):
        """Seed -> (relax constant, missing, triallelic) of each call."""
        return {c["seed"]: (
                c.get("relax_constant_sites", False),
                c.get("relax_missing_sites", False),
                c.get("relax_triallelic_sites", False))
            for c in self.calls}

    def treatment_sim_data(self):
        counts = ((("a1", "a2"), 4), (("b1", "b2"), 3))
        self.counts = {
            "simulation-files/r1-a1.yml": counts,
            "simulation-files/r1-a2.yml": counts,
            "simulation-files/r2-a1.yml": counts,
            "simulation-files/r2-a2.yml": counts,
        }
        return {self.SIM: {
            self.TV1: self.replicate("r1"),
            self.TV2: self.replicate("r2"),
        }}

    def test_variable_sites_only_chains_relax_constant_sites(self):
        # a1 is variable_sites_only: its chains (<tag>1, <tag>2) are run
        # with relax_constant_sites; a2's (<tag>3, <tag>4) with the
        # argument's value. The other relax options are the arguments'.
        for other, relax_constant, relax_missing, relax_triallelic in (
                ("as_simulated", False, False, False),
                ("as_simulated", True, False, False),
                ("one_snp_per_locus", False, True, False),
                ("one_snp_per_locus", False, False, True),
                ("as_simulated", False, True, True)):
            with self.subTest(other = other, relax_constant = relax_constant,
                    relax_missing = relax_missing,
                    relax_triallelic = relax_triallelic):
                self.calls = []
                sim_data = self.treatment_sim_data()
                n = self.run_analyses(sim_data,
                    relax_constant_sites = relax_constant,
                    relax_missing_sites = relax_missing,
                    relax_triallelic_sites = relax_triallelic,
                    data_treatments = {"a1": "variable_sites_only",
                        "a2": other})
                self.assertEqual(n, 8)
                expected = {}
                for tag in ("r1", "r2"):
                    for i in (1, 2):
                        expected[f"{tag}{i}"] = (True, relax_missing,
                            relax_triallelic)
                    for i in (3, 4):
                        expected[f"{tag}{i}"] = (relax_constant,
                            relax_missing, relax_triallelic)
                self.assertEqual(self.relax_by_seed(), expected)

    def test_no_data_treatments_means_as_simulated(self):
        for relax_constant in (False, True):
            for kwargs in ({}, {"data_treatments": None}):
                with self.subTest(relax_constant = relax_constant,
                        kwargs = kwargs):
                    self.calls = []
                    sim_data = self.treatment_sim_data()
                    self.run_analyses(sim_data,
                        relax_constant_sites = relax_constant, **kwargs)
                    self.assertEqual(len(self.calls), 8)
                    for relax in self.relax_by_seed().values():
                        self.assertEqual(relax,
                            (relax_constant, False, False))

    def test_all_as_simulated(self):
        sim_data = self.treatment_sim_data()
        self.run_analyses(sim_data, data_treatments = {
            "a1": "as_simulated", "a2": "as_simulated"})
        self.assertEqual(len(self.calls), 8)
        for relax in self.relax_by_seed().values():
            self.assertEqual(relax, (False, False, False))

    def test_each_analysis_records_its_own_counts(self):
        # The analyses of a data set can have different data (round 2), so
        # their counts are recorded separately and not compared
        a1 = ((("a1", "a2"), 41), (("b1", "b2"), 37), (("s1",), 5))
        a2 = ((("s1",), 2), (("b2", "b1"), 3), (("a1", "a2"), 4))
        a1_r2 = ((("a1", "a2"), 3), (("b1", "b2"), 2), (("s1",), 1))
        a2_r2 = ((("b1", "b2"), 2), (("a1", "a2"), 3), (("s1",), 1))
        self.counts = {
            "simulation-files/r1-a1.yml": a1,
            "simulation-files/r1-a2.yml": a2,
            "simulation-files/r2-a1.yml": a1_r2,
            "simulation-files/r2-a2.yml": a2_r2,
        }
        sim_data = {self.SIM: {
            self.TV1: self.replicate("r1"),
            self.TV2: self.replicate("r2"),
        }}
        n = self.run_analyses(sim_data)
        self.assertEqual(n, 8)
        self.assertEqual(len(self.calls), 8)
        for tv, first, second in ((self.TV1, a1, a2),
                (self.TV2, a1_r2, a2_r2)):
            rep = self.as_json(sim_data[self.SIM][tv])
            self.assertNotIn("variable_sites", rep)
            self.assertNotIn("numbers_of_variable_sites", rep)
            self.assertEqual(rep["analyses"]["a1"]["variable_sites"],
                self.json_format(first))
            self.assertEqual(rep["analyses"]["a2"]["variable_sites"],
                self.json_format(second))
            for analysis in rep["analyses"].values():
                for seed, chain in analysis["chains"].items():
                    self.assertEqual(chain["run_time"], 5)
                    self.assertEqual(chain["state_log_path"],
                        f"simulation-files/run-{seed}-state-run-1.log.gz")

    def test_chains_with_different_comparison_orders_are_accepted(self):
        # The two chains of a1 report the same counts in different orders
        # (with the labels of one comparison in another order too)
        first = ((("a1", "a2"), 41), (("b1", "b2"), 37), (("s1",), 5))
        second = ((("s1",), 5), (("b2", "b1"), 37), (("a1", "a2"), 41))
        self.counts = {
            "r11": first,
            "r12": second,
            "simulation-files/r1-a2.yml": first,
        }
        sim_data = {self.SIM: {self.TV1: self.replicate("r1")}}
        self.assertEqual(self.run_analyses(sim_data), 4)
        rep = self.as_json(sim_data[self.SIM][self.TV1])
        # The counts of the first chain to finish, in its order
        self.assertIn(rep["analyses"]["a1"]["variable_sites"],
            (self.json_format(first), self.json_format(second)))
        self.assertEqual(rep["analyses"]["a2"]["variable_sites"],
            self.json_format(first))

    def test_entries_are_dicts_with_two_keys(self):
        a1 = ((("a1", "a2"), 41), (("b1", "b2"), 37))
        self.counts = {
            "simulation-files/r1-a1.yml": a1,
            "simulation-files/r1-a2.yml": a1,
        }
        sim_data = {self.SIM: {self.TV1: self.replicate("r1")}}
        self.run_analyses(sim_data)
        for name in ("a1", "a2"):
            vs = sim_data[self.SIM][self.TV1]["analyses"][name][
                "variable_sites"]
            self.assertIsInstance(vs, list)
            self.assertEqual(len(vs), 2)
            for entry in vs:
                self.assertIsInstance(entry, dict)
                self.assertEqual(set(entry),
                    {"population_labels", "number_of_variable_sites"})
                self.assertIsInstance(entry["number_of_variable_sites"], int)
            self.assertEqual(self.as_json(vs), self.json_format(a1))

    def assert_mismatch_is_error(self, chain1, chain2, expected_in_message):
        # The chains of a1 differ; those of a2 agree
        self.counts = {
            "r11": chain1,
            "r12": chain2,
            "simulation-files/r1-a2.yml": chain1,
        }
        sim_data = {self.SIM: {self.TV1: self.replicate("r1")}}
        with self.assertRaises(errors.EcoevolityRunError) as cm:
            self.run_analyses(sim_data)
        msg = str(cm.exception)
        self.assertIn(self.TV1, msg)
        # The seed of one of the chains of a1
        self.assertTrue(any(s in msg for s in ("r11", "r12")), msg = msg)
        for s in expected_in_message:
            self.assertIn(s, msg)
        return sim_data

    def test_different_count_is_error(self):
        c1 = ((("a1", "a2"), 41), (("b1", "b2"), 37))
        c2 = ((("b1", "b2"), 38), (("a1", "a2"), 41))
        self.assert_mismatch_is_error(c1, c2, ["37", "38", "b1", "b2"])

    def test_different_labels_is_error(self):
        c1 = ((("a1", "a2"), 41), (("b1", "b2"), 37))
        c2 = ((("a1", "a2"), 41), (("b1", "b3"), 37))
        self.assert_mismatch_is_error(c1, c2, ["b2", "b3"])

    def test_different_number_of_comparisons_is_error(self):
        c1 = ((("a1", "a2"), 41), (("b1", "b2"), 37))
        c2 = ((("a1", "a2"), 41),)
        self.assert_mismatch_is_error(c1, c2, ["b1", "b2", "37"])

    def test_counts_recorded_by_a_previous_run(self):
        # Chain r11 of a1 finished in a previous run, which recorded the
        # counts in its order; the remaining chain of a1 reports them in
        # another order. a2 has not run, and gets other counts.
        recorded = [
            {"population_labels": ["b2", "b1"], "number_of_variable_sites": 37},
            {"population_labels": ["a1", "a2"], "number_of_variable_sites": 41},
        ]
        a2 = ((("a1", "a2"), 7), (("b1", "b2"), 8))
        self.counts = {
            "simulation-files/r1-a1.yml":
                ((("a1", "a2"), 41), (("b1", "b2"), 37)),
            "simulation-files/r1-a2.yml": a2,
        }
        sim_data = {self.SIM: {self.TV1: self.replicate("r1",
            a1_variable_sites = self.as_json(recorded),
            a1_logged = ("r11",))}}
        self.assertEqual(self.run_analyses(sim_data), 3)
        self.assertEqual(sorted(c["seed"] for c in self.calls),
            ["r12", "r13", "r14"])
        analyses = sim_data[self.SIM][self.TV1]["analyses"]
        self.assertEqual(self.as_json(analyses["a1"]["variable_sites"]),
            recorded)
        self.assertEqual(self.as_json(analyses["a2"]["variable_sites"]),
            self.json_format(a2))

    def test_counts_differing_from_a_previous_run_is_error(self):
        recorded = [
            {"population_labels": ["b2", "b1"], "number_of_variable_sites": 37},
            {"population_labels": ["a1", "a2"], "number_of_variable_sites": 41},
        ]
        self.counts = {
            "simulation-files/r1-a1.yml":
                ((("a1", "a2"), 40), (("b1", "b2"), 37)),
        }
        sim_data = {self.SIM: {self.TV1: self.replicate("r1",
            a1_variable_sites = self.as_json(recorded),
            a1_logged = ("r11",),
            a2_variable_sites = self.as_json(recorded),
            a2_logged = ("r13", "r14"))}}
        with self.assertRaises(errors.EcoevolityRunError) as cm:
            self.run_analyses(sim_data)
        self.assertIn(self.TV1, str(cm.exception))
        self.assertIn("40", str(cm.exception))
        self.assertIn("41", str(cm.exception))
        # The recorded counts are kept
        self.assertEqual(
            self.as_json(sim_data[self.SIM][self.TV1]["analyses"]["a1"][
                "variable_sites"]),
            recorded)


class CheckSimulationDataFormatTestCase(unittest.TestCase):

    def results(self):
        """A simulation-data file in the format of round1-spec.md."""
        analysis = {
            "replicate_inference_config":
                "simulation-files/seed-1-simcoevolity-sim-1-config-i1.yml",
            "variable_sites": None,
            "chains": {"11": {"run_time": None, "state_log_path": None}},
            "sumcoevolity": {"seed": 3, "nevents_summary_path": None,
                "model_summary_path": None},
        }
        return {
            "study": {
                "simulations": [
                    {
                        "name": n,
                        "label": n,
                        "config": f"../configs/{n}.yml",
                        "simcoevolity_options": {
                            "singleton_sample_probability": None,
                            "locus_size": None,
                            "max_one_variable_site_per_locus": False,
                            "charsets": False,
                            "nexus": False,
                            "relax_constant_sites": False,
                            "relax_missing_sites": False,
                            "relax_triallelic_sites": False,
                        },
                    } for n in ("s1", "s2")],
                "analyses": [{"name": "i1", "label": "I1",
                    "config": "../configs/i1.yml", "data": "as_simulated"}],
                "number_of_chains": 1,
                "burnin": 10,
            },
            "seeds": [1],
            "simulation_files_dir": "simulation-files",
            "simulations": {
                "s1": {
                    "simulation-files/seed-1-simcoevolity-sim-0-true-values.txt.gz":
                        {"analyses": {}},
                },
                "s2": {
                    "simulation-files/seed-1-simcoevolity-sim-1-true-values.txt.gz":
                        {"analyses": {"i1": analysis}},
                },
            },
        }

    def test_new_format_is_accepted(self):
        r = self.results()
        ecoevolity.check_simulation_data_format(r)
        ecoevolity.check_simulation_data_format(r,
            path = "out/simulation-data.json")

    def test_no_simulations_is_accepted(self):
        r = self.results()
        r["simulations"] = {}
        ecoevolity.check_simulation_data_format(r)

    def assert_rejected(self, r):
        path = os.path.join("some", "dir", "simulation-data.json")
        with self.assertRaises(errors.SimulationStudyError) as cm:
            ecoevolity.check_simulation_data_format(r, path = path)
        msg = str(cm.exception)
        self.assertIn(path, msg)
        self.assertIn("pyco-eco-prep-sims", msg)
        with self.assertRaises(errors.SimulationStudyError) as cm:
            ecoevolity.check_simulation_data_format(r)
        self.assertIn("pyco-eco-prep-sims", str(cm.exception))

    def test_no_study_is_error(self):
        for simulations in (None, {}):
            with self.subTest(simulations = simulations):
                r = self.results()
                del r["study"]
                if simulations is not None:
                    r["simulations"] = simulations
                self.assert_rejected(r)

    def test_previous_format_is_error(self):
        # As written before the study file (configs, chains, burn-in, and
        # simcoevolity options at the top level; variable sites per data
        # set)
        r = {
            "seeds": [1],
            "simulation_configs": ["../configs/s1.yml"],
            "inference_configs": ["../configs/i1.yml"],
            "number_of_chains": 1,
            "burnin": 10,
            "simcoevolity_options": {},
            "simulation_files_dir": "simulation-files",
            "simulations": {
                "../configs/s1.yml": {
                    "simulation-files/seed-1-simcoevolity-sim-0-true-values.txt.gz":
                        {"analyses": {}, "variable_sites": None},
                },
            },
        }
        self.assert_rejected(r)
        # Older still: numbers of variable sites without labels
        r["simulations"]["../configs/s1.yml"][
            "simulation-files/seed-1-simcoevolity-sim-0-true-values.txt.gz"] = {
                "analyses": {}, "numbers_of_variable_sites": [41, 37]}
        del r["simcoevolity_options"]
        self.assert_rejected(r)


class ParseSimIdTestCase(unittest.TestCase):

    def test_parse(self):
        self.assertEqual(
            ecoevolity.parse_sim_id("seed-123-simcoevolity-sim-4-true-values.txt"),
            "123-4")

    def test_gzipped_path(self):
        self.assertEqual(
            ecoevolity.parse_sim_id(
                "sims/seed-123-simcoevolity-sim-17-true-values.txt.gz"),
            "123-17")

    def test_unexpected_name_is_error(self):
        with self.assertRaises(errors.PycoevolityError):
            ecoevolity.parse_sim_id("true-values.txt")


class ParseTrueValuesTestCase(unittest.TestCase):

    def test_parse(self):
        tv = ecoevolity.parse_true_values(HAND_TRUE_VALUES)
        self.assertEqual(float(tv["root_height_a1"][0]), 2.5)
        self.assertEqual(float(tv["root_height_b1"][0]), 9.0)
        self.assertEqual(int(tv["number_of_events"][0]), 2)
        for v in tv.values():
            self.assertEqual(len(v), 1)


class GetFreeParameterLabelsTestCase(unittest.TestCase):

    def analyses(self, *log_names):
        return {"infer.yml": {"chains": {
            str(i): {"state_log_path": n} for i, n in enumerate(log_names)}}}

    def test_hand_logs(self):
        labels = ecoevolity.get_free_parameter_labels(
            self.analyses("hand-state-run-1.log", "hand-state-run-2.log"),
            FIXTURE_DIR,
            include_time_in_coal_units = False,
        )
        self.assertEqual(set(labels), HAND_FREE_PARAMETERS)

    def test_hand_logs_with_coal_units(self):
        labels = ecoevolity.get_free_parameter_labels(
            self.analyses("hand-state-run-1.log", "hand-state-run-2.log"),
            FIXTURE_DIR,
            include_time_in_coal_units = True,
        )
        self.assertEqual(set(labels), HAND_FREE_PARAMETERS | {
            "coal_root_height_a1", "coal_root_height_b1"})

    def test_single_population_comparison(self):
        labels = ecoevolity.get_free_parameter_labels(
            self.analyses("hand-singleton-state-run-1.log"),
            FIXTURE_DIR,
            include_time_in_coal_units = False,
        )
        self.assertEqual(set(labels), {
            "root_height_a1",
            "root_height_s1",
            "concentration",
            "pop_size_s1",
            "pop_size_root_s1",
        })


class ParseSimRepResultsTestCase(unittest.TestCase):
    """
    Burn-in of 1 leaves 8 samples (chain 1 then chain 2).

    root_height_a1 = 1..8: mean = median = 4.5; variance = 42/7 = 6.
        95% HPD: n * 0.05 - 0.5 rounds to 0 samples excluded -> (1, 8).
        95% ETI (linear interpolation at (n-1)p): p = 0.025 -> 1.175,
        p = 0.975 -> 7.825.
        Rank of the true value 2.5: 2 of 8 samples are below -> 0.25.
        PSRF (Brooks & Gelman 1998, eq. 1.1, square root): per-chain
        variances 5/3, so W = 5/3; chain means 2.5 and 6.5, so B = 8;
        V = (3/4) W + B + B/2 = 13.25; PSRF = sqrt(13.25 / (5/3)).
        ESS (batch means, batch size floor(sqrt(n))):
            each chain (n = 4, 2 batches): batch means differ from the
            chain mean by 1, so var_hat = 2 * 2 / 1 = 4, se^2 = 1, and
            ESS = variance / se^2 = 5/3; ess_sum = 10/3.
            both chains (n = 8, 4 batches of 2): batch means 1.5, 3.5,
            5.5, 7.5; var_hat = 2 * 20 / 3, se^2 = var_hat / 8 = 5/3;
            ESS = 6 / (5/3) = 3.6.
    root_height_b1 = 10 20 3 40 5 60 70 8 (sorted 3 5 8 10 20 40 60 70):
        mean = 216/8 = 27; median = (10 + 20)/2 = 15.
        Rank of the true value 9: 3 of 8 below -> 0.375.
        50% HPD: n * 0.5 - 0.5 = 3.5 rounds to 4 excluded; windows of 4
        sorted samples have widths 7, 15, 32, 50, 50 -> (3, 10).
        50% ETI: p = 0.25 -> 5 * 0.25 + 8 * 0.75 = 7.25;
        p = 0.75 -> 40 * 0.75 + 60 * 0.25 = 45.
    concentration = 1 2 3 4 | 2 3 4 5: mean 3;
        W = 5/3, chain means 2.5 and 3.5, B = 0.5; V = 1.25 + 0.5 + 0.25 = 2;
        PSRF = sqrt(2 / (5/3)) = sqrt(1.2).
    Models: (0,1) in 5 of 8 samples, (0,0) in 3.
        True model (0,1): p = 0.625, credibility level 0 (it is the most
        probable model). Number of events: 2 (p = 0.625) or 1 (p = 0.375).
        95% credible set of the number of events: {2, 1} -> (1, 2);
        50% set: {2} -> (2, 2).
        Edit distances from the true model: 0 (x5), 1 (x3): mean 0.375,
        median 0, variance (5 * 0.375^2 + 3 * 0.625^2) / 7 = 1.875 / 7.
        VI distance between (0,0) and (0,1) is ln 2.
    Root sizes: a1 = 3 (x7), 5: mean 26/8 = 3.25 (true 4);
        b1 = 1 (x7), 2: mean 9/8 (true 1.5).
    Sums of absolute errors of posterior means:
        event times |2.5 - 4.5| + |9 - 27| = 20;
        root sizes |4 - 3.25| + |1.5 - 1.125| = 1.125.
    Event times in coalescent units, t / (2 * mean descendant size):
        true a1 = 2.5 / (2 * 2) = 0.625; true b1 = 9 / (2 * 1.5) = 3.
        a1 samples: t / (2 * (t + 1) / 2) = t / (t + 1), t = 1..8.
        b1 samples: 5 10 1.5 20 2.5 30 35 2 -> mean 106 / 8 = 13.25.
    """

    def parse(self, **kwargs):
        args = dict(
            sim_id = "1-0",
            simulation_label = "Sim label",
            analysis_label = "Analysis label",
            true_values = ecoevolity.parse_true_values(HAND_TRUE_VALUES),
            state_log_paths = HAND_LOGS,
            run_times = [10, 20],
            parameter_names = HAND_FREE_PARAMETERS,
            variable_sites = [
                {"population_labels": ["a1", "a2"],
                 "number_of_variable_sites": 100},
                {"population_labels": ["b1", "b2"],
                 "number_of_variable_sites": 200},
            ],
            include_time_in_coal_units = False,
            burnin = 1,
        )
        args.update(kwargs)
        return ecoevolity.parse_sim_rep_results(**args)

    def test_run_info(self):
        r = self.parse()
        self.assertEqual(r["simulation_id"], "1-0")
        self.assertEqual(r["simulation"], "Sim label")
        self.assertEqual(r["analysis"], "Analysis label")
        self.assertNotIn("simulation_config", r)
        self.assertNotIn("inference_config", r)
        self.assertEqual(r["mean_run_time"], 15)
        self.assertEqual(r["median_run_time"], 15)
        self.assertEqual(r["min_run_time"], 10)
        self.assertEqual(r["sample_size"], 8)
        self.assertEqual(r["n_var_sites_a1"], 100)
        self.assertEqual(r["n_var_sites_b1"], 200)

    # The comparisons of the hand-made logs are a1 (pop_size_a1,
    # pop_size_a2) and b1 (pop_size_b1, pop_size_b2), in that order

    def test_variable_sites_in_other_order(self):
        r = self.parse(variable_sites = [
            {"population_labels": ["b1", "b2"],
             "number_of_variable_sites": 200},
            {"population_labels": ["a1", "a2"],
             "number_of_variable_sites": 100},
        ])
        self.assertEqual(r["n_var_sites_a1"], 100)
        self.assertEqual(r["n_var_sites_b1"], 200)

    def test_labels_in_other_order_within_entry(self):
        r = self.parse(variable_sites = [
            {"population_labels": ["b2", "b1"],
             "number_of_variable_sites": 7},
            {"population_labels": ["a2", "a1"],
             "number_of_variable_sites": 3},
        ])
        self.assertEqual(r["n_var_sites_a1"], 3)
        self.assertEqual(r["n_var_sites_b1"], 7)

    def test_no_variable_sites(self):
        r = self.parse(variable_sites = None)
        self.assertFalse(any(k.startswith("n_var_sites") for k in r))

    def test_unmatched_comparison_is_error(self):
        with self.assertRaises(errors.SimulationStudyError) as cm:
            self.parse(variable_sites = [
                {"population_labels": ["a1", "a2"],
                 "number_of_variable_sites": 100},
                {"population_labels": ["b1", "b3"],
                 "number_of_variable_sites": 200},
            ])
        # Names the labels of the comparison with no match
        self.assertIn("b1", str(cm.exception))
        self.assertIn("b2", str(cm.exception))
        with self.assertRaises(errors.SimulationStudyError):
            # Only one of the labels
            self.parse(variable_sites = [
                {"population_labels": ["a1"],
                 "number_of_variable_sites": 100},
                {"population_labels": ["b1", "b2"],
                 "number_of_variable_sites": 200},
            ])

    def test_different_number_of_entries_is_error(self):
        entries = [
            {"population_labels": ["a1", "a2"],
             "number_of_variable_sites": 100},
            {"population_labels": ["b1", "b2"],
             "number_of_variable_sites": 200},
            {"population_labels": ["c1", "c2"],
             "number_of_variable_sites": 300},
        ]
        for vs in (entries[:1], entries[1:2], entries):
            with self.subTest(variable_sites = vs):
                with self.assertRaises(errors.SimulationStudyError):
                    self.parse(variable_sites = vs)

    def test_old_keyword_is_removed(self):
        with self.assertRaises(TypeError):
            self.parse(variable_sites = None,
                numbers_of_variable_sites = [100, 200])

    # Burn-in. Each hand-made log has 5 samples (data rows); the short log
    # (hand-short-state-run-2.log) has the first 3 of hand-state-run-2.log.

    def test_burnin_leaving_fewer_than_two_samples_is_error(self):
        # The summary statistics (e.g., the ESS) need at least 2 samples per
        # chain, so a burn-in leaving 0 or 1 samples in any log is an error.
        short = fixture_path("hand-short-state-run-2.log")
        for logs, burnin, bad_log, num_samples in (
                ((HAND_LOGS[0], short), 2, short, 3),
                ((HAND_LOGS[0], short), 3, short, 3),
                # The logs are checked in order, so the first log that is
                # too short is named
                ((HAND_LOGS[0], short), 4, HAND_LOGS[0], 5),
                ((short, HAND_LOGS[0]), 4, short, 3),
                (HAND_LOGS, 4, HAND_LOGS[0], 5),
                (HAND_LOGS, 5, HAND_LOGS[0], 5),
                (HAND_LOGS, 9, HAND_LOGS[0], 5),
                ((short,), 3, short, 3)):
            with self.subTest(logs = logs, burnin = burnin):
                with self.assertRaises(errors.SimulationStudyError) as cm:
                    self.parse(state_log_paths = logs,
                        run_times = [1] * len(logs),
                        burnin = burnin)
                msg = str(cm.exception)
                self.assertIn(bad_log, msg)
                self.assertRegex(msg, r"(?<![\d.])" + str(num_samples) + r"(?![\d.])")
                self.assertRegex(msg, r"(?<![\d.])" + str(burnin) + r"(?![\d.])")
                # How to fix it: the burn-in (now set in the study file, so the
                # message may name the setting or the old option)
                self.assertIn("burnin", msg)
                self.assertTrue(any(s in msg for s in
                    ("pyco-eco-prep-sims", "study file")), msg = msg)

    def test_burnin_leaving_samples_works(self):
        # Burn-in of 3 leaves the last 2 samples of each chain:
        # root_height_a1 3 4 | 7 8 -> mean 5.5
        r = self.parse(burnin = 3)
        self.assertEqual(r["sample_size"], 4)
        self.assertAlmostEqual(r["mean_root_height_a1"], 5.5)

    def test_burnin_leaving_two_samples_in_short_log_works(self):
        # Burn-in of 1 leaves the last 4 samples of hand-state-run-1.log and
        # the last 2 of the short log (rows 2-3 of hand-state-run-2.log):
        # root_height_a1 1 2 3 4 | 5 6 -> mean 21 / 6 = 3.5
        short = fixture_path("hand-short-state-run-2.log")
        r = self.parse(state_log_paths = (HAND_LOGS[0], short),
            run_times = [1, 1], burnin = 1)
        self.assertEqual(r["sample_size"], 6)
        self.assertAlmostEqual(r["mean_root_height_a1"], 3.5)

    def test_config_labels_keyword_is_removed(self):
        with self.assertRaises(TypeError):
            self.parse(config_labels = {"sim.yml": "Sim", "infer.yml": "Infer"})

    def test_positional_arguments(self):
        # The order of round1-spec.md: sim_id, simulation_label,
        # analysis_label, true_values, state_log_paths, run_times,
        # parameter_names, variable_sites
        r = ecoevolity.parse_sim_rep_results(
            "1-0",
            "S",
            "A",
            ecoevolity.parse_true_values(HAND_TRUE_VALUES),
            HAND_LOGS,
            [10, 20],
            HAND_FREE_PARAMETERS,
            [
                {"population_labels": ["a1", "a2"],
                 "number_of_variable_sites": 100},
                {"population_labels": ["b1", "b2"],
                 "number_of_variable_sites": 200},
            ],
            include_time_in_coal_units = False,
            burnin = 1,
        )
        self.assertEqual(r["simulation"], "S")
        self.assertEqual(r["analysis"], "A")
        self.assertEqual(r["n_var_sites_b1"], 200)
        self.assertEqual(r["sample_size"], 8)

    def test_model_results(self):
        r = self.parse()
        self.assertEqual(r["true_model"], "0,1")
        self.assertEqual(r["map_model"], "0,1")
        self.assertAlmostEqual(r["true_model_p"], 0.625)
        self.assertAlmostEqual(r["map_model_p"], 0.625)
        self.assertAlmostEqual(r["true_model_cred_level"], 0.0)
        self.assertEqual(r["true_num_events"], 2)
        self.assertEqual(r["map_num_events"], 2)
        self.assertAlmostEqual(r["true_num_events_p"], 0.625)
        self.assertAlmostEqual(r["map_num_events_p"], 0.625)
        self.assertAlmostEqual(r["true_num_events_cred_level"], 0.0)
        self.assertEqual(r["hpdi_95_lower_num_events"], 1)
        self.assertEqual(r["hpdi_95_upper_num_events"], 2)
        self.assertEqual(r["number_of_map_models"], 1)
        self.assertEqual(r["number_of_map_num_events"], 1)

    def test_tied_map_models(self):
        # Chain 2 alone (after burn-in): models 00 01 01 00, so (0,0) and
        # (0,1) are tied, as are 1 and 2 events. The true model (0,1) and
        # true number of events (2) are among the MAP estimates, so they are
        # reported as the MAP estimates.
        r = self.parse(state_log_paths = HAND_LOGS[1:], run_times = [20])
        self.assertEqual(r["sample_size"], 4)
        self.assertEqual(r["map_model"], "0,1")
        self.assertAlmostEqual(r["map_model_p"], 0.5)
        self.assertEqual(r["number_of_map_models"], 2)
        self.assertEqual(r["map_num_events"], 2)
        self.assertAlmostEqual(r["map_num_events_p"], 0.5)
        self.assertEqual(r["number_of_map_num_events"], 2)

    def test_edit_model_distance(self):
        r = self.parse()
        self.assertAlmostEqual(r["mean_model_distance"], 0.375)
        self.assertAlmostEqual(r["median_model_distance"], 0.0)
        self.assertAlmostEqual(r["std_dev_model_distance"],
            math.sqrt(1.875 / 7.0))
        self.assertAlmostEqual(r["mean_map_model_distance"], 0.0)
        self.assertAlmostEqual(r["median_map_model_distance"], 0.0)

    def test_vi_model_distance(self):
        r = self.parse(model_distance_stat = "vi")
        self.assertAlmostEqual(r["mean_model_distance"], 3.0 * math.log(2.0) / 8.0)
        self.assertAlmostEqual(r["mean_map_model_distance"], 0.0)

    def test_invalid_model_distance_is_error(self):
        with self.assertRaises(errors.PycoevolityError):
            self.parse(model_distance_stat = "bogus")

    def test_root_height_a1(self):
        r = self.parse()
        p = "root_height_a1"
        self.assertEqual(r[f"true_{p}"], 2.5)
        self.assertAlmostEqual(r[f"true_{p}_rank"], 0.25)
        self.assertAlmostEqual(r[f"mean_{p}"], 4.5)
        self.assertAlmostEqual(r[f"median_{p}"], 4.5)
        self.assertAlmostEqual(r[f"stddev_{p}"], math.sqrt(6.0))
        self.assertAlmostEqual(r[f"hpdi_95_lower_{p}"], 1.0)
        self.assertAlmostEqual(r[f"hpdi_95_upper_{p}"], 8.0)
        self.assertAlmostEqual(r[f"eti_95_lower_{p}"], 1.175)
        self.assertAlmostEqual(r[f"eti_95_upper_{p}"], 7.825)
        self.assertAlmostEqual(r[f"psrf_{p}"], math.sqrt(13.25 / (5.0 / 3.0)))
        self.assertAlmostEqual(r[f"ess_{p}"], 3.6)
        self.assertAlmostEqual(r[f"ess_sum_{p}"], 10.0 / 3.0)

    def test_root_height_b1(self):
        r = self.parse()
        p = "root_height_b1"
        self.assertEqual(r[f"true_{p}"], 9.0)
        self.assertAlmostEqual(r[f"true_{p}_rank"], 0.375)
        self.assertAlmostEqual(r[f"mean_{p}"], 27.0)
        self.assertAlmostEqual(r[f"median_{p}"], 15.0)

    def test_concentration(self):
        r = self.parse()
        self.assertEqual(r["true_concentration"], 2.0)
        self.assertAlmostEqual(r["mean_concentration"], 3.0)
        self.assertAlmostEqual(r["psrf_concentration"], math.sqrt(1.2))

    def test_ln_likelihood(self):
        # mean of -101..-108 = -104.5
        r = self.parse()
        self.assertEqual(r["true_ln_likelihood"], -100.0)
        self.assertAlmostEqual(r["mean_ln_likelihood"], -104.5)
        self.assertIn("ess_ln_likelihood", r)
        self.assertIn("psrf_ln_likelihood", r)
        self.assertFalse(any(k.endswith("ln_likelihood_a1") for k in r))

    def test_sums_of_absolute_errors(self):
        r = self.parse()
        self.assertAlmostEqual(r["sum_of_abs_mean_error_root_height"], 20.0)
        self.assertAlmostEqual(r["sum_of_abs_mean_error_pop_size_root"], 1.125)

    def test_interval_percent(self):
        r = self.parse(interval_percent = 50)
        self.assertAlmostEqual(r["hpdi_50_lower_root_height_b1"], 3.0)
        self.assertAlmostEqual(r["hpdi_50_upper_root_height_b1"], 10.0)
        self.assertAlmostEqual(r["eti_50_lower_root_height_b1"], 7.25)
        self.assertAlmostEqual(r["eti_50_upper_root_height_b1"], 45.0)
        self.assertEqual(r["hpdi_50_lower_num_events"], 2)
        self.assertEqual(r["hpdi_50_upper_num_events"], 2)
        self.assertFalse(any(k.startswith("hpdi_95") for k in r))

    def test_time_in_coal_units(self):
        r = self.parse(
            include_time_in_coal_units = True,
            parameter_names = HAND_FREE_PARAMETERS | {
                "coal_root_height_a1", "coal_root_height_b1"},
        )
        self.assertAlmostEqual(r["true_coal_root_height_a1"], 0.625)
        self.assertAlmostEqual(r["true_coal_root_height_b1"], 3.0)
        self.assertAlmostEqual(r["mean_coal_root_height_a1"],
            sum(t / (t + 1.0) for t in range(1, 9)) / 8.0)
        self.assertAlmostEqual(r["mean_coal_root_height_b1"], 13.25)
        # Event times in substitution units are still reported
        self.assertAlmostEqual(r["mean_root_height_a1"], 4.5)


class ParseSimRepResultsGzipTestCase(PycoevolityTestCase):
    """The burn-in check of parse_sim_rep_results on gzipped logs."""

    def setUp(self):
        self.set_up()

    def tearDown(self):
        self.tear_down()

    def gzip_copy(self, path):
        gz_path = self.get_test_path(prefix = "state-") + ".log.gz"
        with open(path, "rb") as src, gzip.open(gz_path, "wb") as dst:
            dst.write(src.read())
        self.register_file(gz_path)
        return gz_path

    def parse(self, logs, burnin):
        return ecoevolity.parse_sim_rep_results(
            sim_id = "1-0",
            simulation_label = "sim",
            analysis_label = "infer",
            true_values = ecoevolity.parse_true_values(HAND_TRUE_VALUES),
            state_log_paths = logs,
            run_times = [1] * len(logs),
            parameter_names = HAND_FREE_PARAMETERS,
            include_time_in_coal_units = False,
            burnin = burnin,
        )

    def test_gzipped_logs(self):
        long_gz = self.gzip_copy(HAND_LOGS[0])
        short_gz = self.gzip_copy(fixture_path("hand-short-state-run-2.log"))
        # 5 and 3 samples
        with self.assertRaises(errors.SimulationStudyError) as cm:
            self.parse((long_gz, short_gz), 3)
        self.assertIn(short_gz, str(cm.exception))
        # A burn-in leaving 1 sample (fewer than the 2 needed)
        with self.assertRaises(errors.SimulationStudyError) as cm:
            self.parse((long_gz, short_gz), 2)
        self.assertIn(short_gz, str(cm.exception))
        with self.assertRaises(errors.SimulationStudyError) as cm:
            self.parse((long_gz, self.gzip_copy(HAND_LOGS[1])), 5)
        self.assertIn(long_gz, str(cm.exception))
        # Burn-in of 1 leaves 8 samples (see ParseSimRepResultsTestCase)
        r = self.parse((long_gz, self.gzip_copy(HAND_LOGS[1])), 1)
        self.assertEqual(r["sample_size"], 8)
        self.assertAlmostEqual(r["mean_root_height_a1"], 4.5)


class ParseSimResultsTestCase(PycoevolityTestCase):
    """
    parse_sim_results on a hand-made simulation-data file whose two
    simulations (s1, labeled 'Sim B', and s2, labeled 'Sim A') each have one
    data set (true values: hand-true-values.txt), analyzed by two analyses
    ('first', labeled 'Zeta', and 'second', labeled 'Alpha') whose chains
    are the hand-made logs (burn-in 1, so 8 samples; mean root_height_a1 =
    4.5, see ParseSimRepResultsTestCase). The analyses have different
    numbers of variable sites.
    """

    VARIABLE_SITES = {
        "first": {"a1": 100, "b1": 200},
        "second": {"a1": 3, "b1": 7},
    }

    def setUp(self):
        self.set_up()
        self.out_dir = self.get_test_subdir(prefix = "out-")
        self.sim_files_dir = os.path.join(self.out_dir, "simulation-files")
        os.mkdir(self.sim_files_dir)
        logs = []
        for i, log in enumerate(HAND_LOGS):
            dest = os.path.join(self.sim_files_dir, f"run-{i + 1}.log")
            shutil.copyfile(log, dest)
            logs.append(os.path.relpath(dest, self.out_dir))
        config = os.path.relpath(
            os.path.join(FIXTURE_DIR, "study", "configs", "exp.yml"),
            self.out_dir)
        simulations = {}
        for name, seed in (("s1", 1), ("s2", 2)):
            tv = os.path.join(self.sim_files_dir,
                f"seed-{seed}-simcoevolity-sim-0-true-values.txt")
            shutil.copyfile(HAND_TRUE_VALUES, tv)
            analyses = {}
            for a_name, counts in self.VARIABLE_SITES.items():
                analyses[a_name] = {
                    "replicate_inference_config": "simulation-files/x.yml",
                    "variable_sites": [
                        {"population_labels": ["a2", "a1"],
                         "number_of_variable_sites": counts["a1"]},
                        {"population_labels": ["b1", "b2"],
                         "number_of_variable_sites": counts["b1"]},
                    ],
                    "chains": {
                        str(10 * seed + j): {
                            "run_time": 10 * (j + 1),
                            "state_log_path": log,
                        } for j, log in enumerate(logs)},
                    "sumcoevolity": {"seed": 5, "nevents_summary_path": None,
                        "model_summary_path": None},
                }
            simulations[name] = {
                os.path.relpath(tv, self.out_dir): {"analyses": analyses}}
        default_options = {
            "singleton_sample_probability": None,
            "locus_size": None,
            "max_one_variable_site_per_locus": False,
            "charsets": False,
            "nexus": False,
            "relax_constant_sites": False,
            "relax_missing_sites": False,
            "relax_triallelic_sites": False,
        }
        self.sim_data = {
            "study": {
                "simulations": [
                    {"name": "s1", "label": "Sim B", "config": config,
                        "simcoevolity_options": default_options},
                    {"name": "s2", "label": "Sim A", "config": config,
                        "simcoevolity_options": default_options},
                ],
                "analyses": [
                    {"name": "first", "label": "Zeta", "config": config,
                        "data": "as_simulated"},
                    {"name": "second", "label": "Alpha", "config": config,
                        "data": "variable_sites_only"},
                ],
                "number_of_chains": 2,
                "burnin": 1,
            },
            "seeds": [1],
            "simulation_files_dir": "simulation-files",
            "simulations": simulations,
        }
        self.json_path = os.path.join(self.out_dir, "simulation-data.json")
        with open(self.json_path, "w") as f:
            json.dump(self.sim_data, f)

    def tearDown(self):
        for path, dirs, files in os.walk(self.temp_fs.base_dir):
            for f in files:
                self.register_file(os.path.join(path, f))
            for d in dirs:
                self.register_dir(os.path.join(path, d))
        self.tear_down()

    def parse(self):
        with contextlib.redirect_stdout(io.StringIO()):
            return ecoevolity.parse_sim_results(self.json_path,
                include_time_in_coal_units = False)

    def test_rows(self):
        df = self.parse()
        # Sorted by simulation label, simulation ID, and analysis label
        self.assertEqual(list(df["simulation"]),
            ["Sim A", "Sim A", "Sim B", "Sim B"])
        self.assertEqual(list(df["simulation_id"]),
            ["2-0", "2-0", "1-0", "1-0"])
        self.assertEqual(list(df["analysis"]),
            ["Alpha", "Zeta", "Alpha", "Zeta"])
        self.assertNotIn("simulation_config", df.columns)
        self.assertNotIn("inference_config", df.columns)
        # The numbers of variable sites of each analysis
        self.assertEqual(list(df["n_var_sites_a1"]), [3, 100, 3, 100])
        self.assertEqual(list(df["n_var_sites_b1"]), [7, 200, 7, 200])
        for _, row in df.iterrows():
            self.assertEqual(row["sample_size"], 8)
            self.assertAlmostEqual(row["mean_root_height_a1"], 4.5)
            self.assertAlmostEqual(row["mean_run_time"], 15)

    def test_unrun_chain_is_error(self):
        chain = self.sim_data["simulations"]["s2"][
            "simulation-files/seed-2-simcoevolity-sim-0-true-values.txt"][
            "analyses"]["second"]["chains"]["21"]
        chain["state_log_path"] = None
        chain["run_time"] = None
        with open(self.json_path, "w") as f:
            json.dump(self.sim_data, f)
        with self.assertRaises(errors.SimulationStudyError) as cm:
            self.parse()
        self.assertIn("21", str(cm.exception))

    def test_config_labels_keyword_is_removed(self):
        with self.assertRaises(TypeError):
            ecoevolity.parse_sim_results(self.json_path,
                config_labels = {"exp.yml": "Exp"})


class AppendResultsTestCase(unittest.TestCase):

    def test_append_to_existing_simulation(self):
        prev = {"simulations": {"sim": {"a.txt.gz": {"x": 1}}}}
        ecoevolity.append_results(prev, {"sim": {"b.txt.gz": {"x": 2}}})
        self.assertEqual(prev, {"simulations": {"sim": {
            "a.txt.gz": {"x": 1}, "b.txt.gz": {"x": 2}}}})

    def test_append_new_simulation(self):
        prev = {"simulations": {"sim": {"a.txt.gz": {"x": 1}}}}
        ecoevolity.append_results(prev, {"sim2": {"b.txt.gz": {"x": 2}}})
        self.assertEqual(prev, {"simulations": {
            "sim": {"a.txt.gz": {"x": 1}},
            "sim2": {"b.txt.gz": {"x": 2}}}})

    def test_one_snp_per_locus_seeds_are_kept(self):
        prev = {"simulations": {"sim": {"a.txt.gz": {
            "one_snp_per_locus_seed": 5, "analyses": {}}}}}
        ecoevolity.append_results(prev, {"sim": {"b.txt.gz": {
            "one_snp_per_locus_seed": 6, "analyses": {}}}})
        self.assertEqual(prev, {"simulations": {"sim": {
            "a.txt.gz": {"one_snp_per_locus_seed": 5, "analyses": {}},
            "b.txt.gz": {"one_snp_per_locus_seed": 6, "analyses": {}}}}})

    def test_duplicate_simulation_is_error(self):
        prev = {"simulations": {"sim": {"a.txt.gz": {"x": 1}}}}
        with self.assertRaises(errors.PycoevolityError):
            ecoevolity.append_results(prev, {"sim": {"a.txt.gz": {"x": 2}}})


if __name__ == '__main__':
    unittest.main()
