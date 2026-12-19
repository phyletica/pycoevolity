#! /usr/bin/env python

"""
Tests of the pyco-sumtimes, pyco-sumsizes, and pyco-sumevents command-line
tools.

By default sumtimes and sumsizes make ridge plots with matplotlib
(plotting.plot_ridges). With --use-r, all three tools write an R script for
the user to run, and do not run it. Every test here makes running any
program (R included) from the tools fail. The tests in RScriptsTestCase
then run the scripts with Rscript; they are skipped unless Rscript and the R
packages ggplot2 and ggridges are found (see test/support/r_utils.py).

The state logs are test/data/simcoevolity-sim-0048-config-state-run-*.log:
three comparisons (c1sp1 | c1sp2, c2sp1 | c2sp2, c3sp1 | c3sp2), 21 samples
in each log. Expected values are read from the logs with the csv module.
"""

import os
import io
import csv
import sys
import stat
import inspect
import contextlib
import subprocess
import unittest
from unittest import mock
import logging

import matplotlib
matplotlib.use("Agg")

import pycoevolity
from pycoevolity import errors
from pycoevolity import plotting
from pycoevolity.cli import sumtimes as sumtimes_cli
from pycoevolity.cli import sumsizes as sumsizes_cli
from pycoevolity.cli import sumevents as sumevents_cli
from pycoevolity.test.support import package_paths
from pycoevolity.test.support.pycoevolity_test_case import PycoevolityTestCase
from pycoevolity.test.support.r_utils import RSCRIPT_PATH, requires_r_packages

_LOG = logging.getLogger(__name__)

LOG_PATHS = [
    package_paths.data_path("simcoevolity-sim-0048-config-state-run-1.log"),
    package_paths.data_path("simcoevolity-sim-0048-config-state-run-2.log"),
]

TIME_LABELS = ["c1sp1 | c1sp2", "c2sp1 | c2sp2", "c3sp1 | c3sp2"]
SIZE_LABELS = [
    "c1sp1", "c1sp2", "root-c1sp1",
    "c2sp1", "c2sp2", "root-c2sp1",
    "c3sp1", "c3sp2", "root-c3sp1",
]
RELATIVE_SIZE_LABELS = ["root-c1sp1", "root-c2sp1", "root-c3sp1"]

NEVENTS_TABLE = (
    "number_of_events\tpost_prob\tprior_prob\tbf\n"
    "1\t0.1\t0.2\t0.44\n"
    "2\t0.6\t0.5\t1.5\n"
    "3\t0.3\t0.3\t1.0\n"
)

NO_PRIOR_NEVENTS_TABLE = (
    "number_of_events\tpost_prob\tprior_prob\tbf\n"
    "1\t0.1\tNA\tNA\n"
    "2\t0.6\tNA\tNA\n"
    "3\t0.3\tNA\tNA\n"
)

# Saved before the tests replace subprocess.Popen, for running Rscript.
_POPEN = subprocess.Popen

FILE_MAGIC = {
    "pdf": b"%PDF",
    "png": b"\x89PNG",
    "svg": b"<?xml",
}


def read_log_column(column):
    values = []
    for path in LOG_PATHS:
        with open(path, newline = "") as f:
            for row in csv.DictReader(f, delimiter = "\t"):
                values.append(float(row[column]))
    return values


def _no_programs(*args, **kwargs):
    raise AssertionError("A program was run: {0!r}".format(args))


class SumCLITestCase(PycoevolityTestCase):

    def setUp(self):
        self.set_up()
        self.out_dir = self.get_test_subdir(prefix = self.test_id + "-out-")
        self.name_prefix = self.test_id + "-"
        self.prefix = os.path.join(self.out_dir, self.name_prefix)
        self.patchers = [
            mock.patch.object(subprocess, name, side_effect = _no_programs)
            for name in ("Popen", "run", "call", "check_call",
                    "check_output")
        ]
        self.patchers.append(
                mock.patch.object(os, "system", side_effect = _no_programs))
        for p in self.patchers:
            p.start()

    def tearDown(self):
        for p in self.patchers:
            p.stop()
        self.tear_down()

    def run_cli(self, cli, argv):
        stderr = io.StringIO()
        with contextlib.redirect_stderr(stderr):
            try:
                cli.main(argv)
            except SystemExit as e:
                if e.code not in (0, None):
                    raise
        return stderr.getvalue()

    def run_capturing_ridges(self, cli, argv):
        """Run the CLI and return the arguments it passed to plot_ridges."""
        real = plotting.plot_ridges
        with mock.patch.object(plotting, "plot_ridges",
                wraps = real) as m:
            self.run_cli(cli, argv)
        self.assertEqual(m.call_count, 1)
        bound = inspect.signature(real).bind(*m.call_args.args,
                **m.call_args.kwargs)
        return bound.arguments

    def path(self, name):
        return self.prefix + name

    def outputs(self):
        """Names of the files in the output directory, without the prefix."""
        names = sorted(os.listdir(self.out_dir))
        for n in names:
            self.assertTrue(n.startswith(self.name_prefix), n)
        return [n[len(self.name_prefix):] for n in names]

    def assert_plot_file(self, path, ext):
        self.assertTrue(os.path.isfile(path), path)
        with open(path, "rb") as f:
            self.assertTrue(f.read().startswith(FILE_MAGIC[ext]), path)

    def assert_r_script(self, path, plot_name, labels = (),
            missing_labels = ()):
        self.assertTrue(os.path.isfile(path), path)
        self.assertTrue(os.stat(path).st_mode & stat.S_IXUSR)
        with open(path) as f:
            script = f.read()
        self.assertTrue(script.startswith("#! /usr/bin/env Rscript"))
        self.assertEqual(script.count("ggsave("), 1)
        self.assertIn('"{0}{1}"'.format(self.name_prefix, plot_name), script)
        for label in labels:
            self.assertIn('"{0}"'.format(label), script)
        for label in missing_labels:
            self.assertNotIn('"{0}"'.format(label), script)
        return script


class SumtimesCLITestCase(SumCLITestCase):

    def test_default_ridge_plot(self):
        self.run_cli(sumtimes_cli, ["-p", self.prefix] + LOG_PATHS)
        self.assertEqual(self.outputs(), ["pycoevolity-times.pdf"])
        self.assert_plot_file(self.path("pycoevolity-times.pdf"), "pdf")

    def test_plot_ext(self):
        self.run_cli(sumtimes_cli,
                ["-p", self.prefix, "--plot-ext", "png"] + LOG_PATHS)
        self.assertEqual(self.outputs(), ["pycoevolity-times.png"])
        self.assert_plot_file(self.path("pycoevolity-times.png"), "png")

    def test_ridge_plot_arguments(self):
        args = self.run_capturing_ridges(sumtimes_cli,
                ["-p", self.prefix] + LOG_PATHS)
        self.assertEqual(list(args["labels"]), TIME_LABELS)
        samples = [list(s) for s in args["samples"]]
        self.assertEqual(len(samples), 3)
        self.assertEqual(samples[0], read_log_column("root_height_c1sp1"))
        self.assertEqual(samples[2], read_log_column("root_height_c3sp1"))
        self.assertEqual(len(samples[1]), 42)

    def test_ridge_plot_options(self):
        # --colors takes any number of values, so the log paths go first.
        args = self.run_capturing_ridges(sumtimes_cli,
                LOG_PATHS
                + ["-p", self.prefix,
                   "-i", "c2sp1",
                   "-l", "c1sp1", "Lizard",
                   "-z",
                   "-x", "Div time",
                   "-y", "Pair",
                   "--colors", "red", "blue"])
        self.assertEqual(list(args["labels"]),
                ["Lizard | c1sp2", "c3sp1 | c3sp2"])
        self.assertEqual(list(args["colors"]), ["red", "blue"])
        self.assertTrue(args["include_zero"])
        self.assertEqual(args["x_label"], "Div time")
        self.assertEqual(args["y_label"], "Pair")

    def test_ridge_plot_x_limits(self):
        args = self.run_capturing_ridges(sumtimes_cli,
                ["-p", self.prefix, "--x-limits", "0.0", "0.05"] + LOG_PATHS)
        self.assertEqual(sorted(args["x_limits"]), [0.0, 0.05])

    def test_wrong_number_of_colors(self):
        with self.assertRaises(errors.PycoevolityError):
            self.run_cli(sumtimes_cli,
                    LOG_PATHS
                    + ["-p", self.prefix, "--colors", "red", "blue"])

    def test_wrong_number_of_colors_r(self):
        with self.assertRaises(errors.PycoevolityError):
            self.run_cli(sumtimes_cli,
                    LOG_PATHS
                    + ["-p", self.prefix, "--use-r", "--colors", "red",
                       "blue"])

    def test_violin(self):
        self.run_cli(sumtimes_cli,
                ["-p", self.prefix, "--violin", "--plot-ext", "png"]
                + LOG_PATHS)
        self.assertEqual(self.outputs(), ["pycoevolity-times.png"])
        self.assert_plot_file(self.path("pycoevolity-times.png"), "png")

    def test_use_r_writes_script_only(self):
        err = self.run_cli(sumtimes_cli,
                LOG_PATHS
                + ["-p", self.prefix, "--use-r", "--plot-ext", "png",
                   "-i", "c2sp1", "--colors", "red", "blue"])
        self.assertEqual(self.outputs(), ["pycoevolity-plot-times.R"])
        script = self.assert_r_script(
                self.path("pycoevolity-plot-times.R"),
                "pycoevolity-times.png",
                labels = ["c1sp1 | c1sp2", "c3sp1 | c3sp2", "red", "blue"],
                missing_labels = ["c2sp1 | c2sp2"])
        self.assertIn("library(ggridges)", script)
        self.assertIn("Rscript", err)

    def test_violin_and_use_r_conflict(self):
        with contextlib.redirect_stderr(io.StringIO()):
            with self.assertRaises(SystemExit) as cm:
                sumtimes_cli.main(
                        ["-p", self.prefix, "--violin", "--use-r"]
                        + LOG_PATHS)
        self.assertEqual(cm.exception.code, 2)
        self.assertEqual(self.outputs(), [])

    def test_existing_plot(self):
        plot_path = self.path("pycoevolity-times.pdf")
        with open(plot_path, "w") as f:
            f.write("old")
        with self.assertRaises(errors.PycoevolityError):
            self.run_cli(sumtimes_cli, ["-p", self.prefix] + LOG_PATHS)
        with open(plot_path) as f:
            self.assertEqual(f.read(), "old")
        self.run_cli(sumtimes_cli, ["-p", self.prefix, "-f"] + LOG_PATHS)
        self.assert_plot_file(plot_path, "pdf")

    def test_existing_r_script(self):
        r_path = self.path("pycoevolity-plot-times.R")
        with open(r_path, "w") as f:
            f.write("old")
        with self.assertRaises(errors.PycoevolityError):
            self.run_cli(sumtimes_cli,
                    ["-p", self.prefix, "--use-r"] + LOG_PATHS)
        self.run_cli(sumtimes_cli,
                ["-p", self.prefix, "--use-r", "-f"] + LOG_PATHS)
        self.assert_r_script(r_path, "pycoevolity-times.pdf")

    def test_existing_plot_does_not_block_use_r(self):
        # The R script, not this run, will write the plot.
        plot_path = self.path("pycoevolity-times.pdf")
        with open(plot_path, "w") as f:
            f.write("old")
        self.run_cli(sumtimes_cli,
                ["-p", self.prefix, "--use-r"] + LOG_PATHS)
        with open(plot_path) as f:
            self.assertEqual(f.read(), "old")
        self.assert_r_script(self.path("pycoevolity-plot-times.R"),
                "pycoevolity-times.pdf")


class SumsizesCLITestCase(SumCLITestCase):

    def test_default_ridge_plot(self):
        self.run_cli(sumsizes_cli, ["-p", self.prefix] + LOG_PATHS)
        self.assertEqual(self.outputs(), ["pycoevolity-sizes.pdf"])
        self.assert_plot_file(self.path("pycoevolity-sizes.pdf"), "pdf")

    def test_plot_ext(self):
        self.run_cli(sumsizes_cli,
                ["-p", self.prefix, "--plot-ext", "svg"] + LOG_PATHS)
        self.assertEqual(self.outputs(), ["pycoevolity-sizes.svg"])
        self.assert_plot_file(self.path("pycoevolity-sizes.svg"), "svg")

    def test_ridge_plot_arguments(self):
        args = self.run_capturing_ridges(sumsizes_cli,
                ["-p", self.prefix] + LOG_PATHS)
        self.assertEqual(list(args["labels"]), SIZE_LABELS)
        samples = [list(s) for s in args["samples"]]
        self.assertEqual(samples[1], read_log_column("pop_size_c1sp2"))
        self.assertEqual(samples[2], read_log_column("pop_size_root_c1sp1"))
        self.assertEqual(args["x_label"], "Size")
        self.assertEqual(args["y_label"], "Population")

    def test_ridge_plot_ignore(self):
        args = self.run_capturing_ridges(sumsizes_cli,
                ["-p", self.prefix, "-i", "c1sp2", "-i", "root-c2sp1"]
                + LOG_PATHS)
        expected = [l for l in SIZE_LABELS
                if l not in ("c1sp2", "root-c2sp1")]
        self.assertEqual(list(args["labels"]), expected)

    def test_ridge_plot_relative(self):
        args = self.run_capturing_ridges(sumsizes_cli,
                ["-p", self.prefix, "--relative", "-i", "root-c2sp1"]
                + LOG_PATHS)
        self.assertEqual(list(args["labels"]), ["root-c1sp1", "root-c3sp1"])
        c3sp1 = read_log_column("pop_size_c3sp1")
        c3sp2 = read_log_column("pop_size_c3sp2")
        root = read_log_column("pop_size_root_c3sp1")
        expected = [r / ((a + b) / 2.0) for r, a, b in zip(root, c3sp1, c3sp2)]
        samples = [list(s) for s in args["samples"]]
        self.assertEqual(len(samples[1]), len(expected))
        for x, y in zip(samples[1], expected):
            self.assertAlmostEqual(x, y, places = 12)
        self.assertEqual(args["x_label"],
                "Relative size of ancestral population")

    def test_ridge_plot_x_limits(self):
        args = self.run_capturing_ridges(sumsizes_cli,
                ["-p", self.prefix, "--x-limits", "0.003", "0.0"]
                + LOG_PATHS)
        self.assertEqual(sorted(args["x_limits"]), [0.0, 0.003])

    def test_violin_plot_ext(self):
        self.run_cli(sumsizes_cli,
                ["-p", self.prefix, "--violin", "--plot-ext", "png"]
                + LOG_PATHS)
        self.assertEqual(self.outputs(), ["pycoevolity-sizes.png"])
        self.assert_plot_file(self.path("pycoevolity-sizes.png"), "png")

    def test_use_r_writes_script_only(self):
        err = self.run_cli(sumsizes_cli,
                ["-p", self.prefix, "--use-r", "--plot-ext", "png",
                 "-i", "c1sp2", "-i", "root-c2sp1"] + LOG_PATHS)
        self.assertEqual(self.outputs(), ["pycoevolity-plot-sizes.R"])
        script = self.assert_r_script(
                self.path("pycoevolity-plot-sizes.R"),
                "pycoevolity-sizes.png",
                labels = ["c1sp1", "root-c1sp1", "c2sp1", "c3sp2"],
                missing_labels = ["c1sp2", "root-c2sp1"])
        self.assertIn("library(ggridges)", script)
        self.assertIn("Rscript", err)

    def test_use_r_relative_ignore(self):
        self.run_cli(sumsizes_cli,
                ["-p", self.prefix, "--use-r", "--relative",
                 "-i", "root-c2sp1"] + LOG_PATHS)
        self.assert_r_script(
                self.path("pycoevolity-plot-sizes.R"),
                "pycoevolity-sizes.pdf",
                labels = ["root-c1sp1", "root-c3sp1"],
                missing_labels = ["root-c2sp1", "c1sp1"])

    def test_violin_and_use_r_conflict(self):
        with contextlib.redirect_stderr(io.StringIO()):
            with self.assertRaises(SystemExit) as cm:
                sumsizes_cli.main(
                        ["-p", self.prefix, "--violin", "--use-r"]
                        + LOG_PATHS)
        self.assertEqual(cm.exception.code, 2)
        self.assertEqual(self.outputs(), [])

    def test_existing_plot(self):
        plot_path = self.path("pycoevolity-sizes.pdf")
        with open(plot_path, "w") as f:
            f.write("old")
        with self.assertRaises(errors.PycoevolityError):
            self.run_cli(sumsizes_cli, ["-p", self.prefix] + LOG_PATHS)
        self.run_cli(sumsizes_cli, ["-p", self.prefix, "-f"] + LOG_PATHS)
        self.assert_plot_file(plot_path, "pdf")

    def test_existing_r_script(self):
        r_path = self.path("pycoevolity-plot-sizes.R")
        with open(r_path, "w") as f:
            f.write("old")
        with self.assertRaises(errors.PycoevolityError):
            self.run_cli(sumsizes_cli,
                    ["-p", self.prefix, "--use-r"] + LOG_PATHS)
        self.run_cli(sumsizes_cli,
                ["-p", self.prefix, "--use-r", "-f"] + LOG_PATHS)
        self.assert_r_script(r_path, "pycoevolity-sizes.pdf")


class SumeventsCLITestCase(SumCLITestCase):

    def setUp(self):
        super().setUp()
        self.nevents_path = os.path.join(self.get_test_subdir(
                prefix = self.test_id + "-in-"),
                self.test_id + "-nevents.txt")
        with open(self.nevents_path, "w") as f:
            f.write(NEVENTS_TABLE)

    def test_default_plot(self):
        self.run_cli(sumevents_cli, ["-p", self.prefix, self.nevents_path])
        self.assertEqual(self.outputs(), ["pycoevolity-nevents.pdf"])
        self.assert_plot_file(self.path("pycoevolity-nevents.pdf"), "pdf")

    def test_use_r_writes_script_only(self):
        err = self.run_cli(sumevents_cli,
                ["-p", self.prefix, "--use-r", "--plot-ext", "svg",
                 self.nevents_path])
        self.assertEqual(self.outputs(), ["pycoevolity-plot-nevents.R"])
        script = self.assert_r_script(
                self.path("pycoevolity-plot-nevents.R"),
                "pycoevolity-nevents.svg")
        self.assertIn("library(ggplot2)", script)
        self.assertIn("Rscript", err)

    def test_existing_r_script(self):
        r_path = self.path("pycoevolity-plot-nevents.R")
        with open(r_path, "w") as f:
            f.write("old")
        with self.assertRaises(errors.PycoevolityError):
            self.run_cli(sumevents_cli,
                    ["-p", self.prefix, "--use-r", self.nevents_path])
        self.run_cli(sumevents_cli,
                ["-p", self.prefix, "--use-r", "-f", self.nevents_path])
        self.assert_r_script(r_path, "pycoevolity-nevents.pdf")

    def test_existing_plot(self):
        plot_path = self.path("pycoevolity-nevents.pdf")
        with open(plot_path, "w") as f:
            f.write("old")
        with self.assertRaises(errors.PycoevolityError):
            self.run_cli(sumevents_cli, ["-p", self.prefix, self.nevents_path])
        self.run_cli(sumevents_cli,
                ["-p", self.prefix, "-f", self.nevents_path])
        self.assert_plot_file(plot_path, "pdf")


@requires_r_packages
class RScriptsTestCase(SumCLITestCase):
    """
    Run the R scripts written with --use-r, and check that each makes its
    plot (and no other file, e.g., Rplots.pdf) without errors or warnings.
    """

    def write_nevents(self, table):
        path = os.path.join(self.get_test_subdir(
                prefix = self.test_id + "-in-"),
                self.test_id + "-nevents.txt")
        with open(path, "w") as f:
            f.write(table)
        return path

    def run_r_script(self, script_name, plot_name, ext):
        with _POPEN([RSCRIPT_PATH, self.name_prefix + script_name],
                cwd = self.out_dir,
                stdout = subprocess.PIPE,
                stderr = subprocess.PIPE,
                universal_newlines = True) as process:
            try:
                stdout, stderr = process.communicate(timeout = 120)
            except subprocess.TimeoutExpired:
                process.kill()
                raise
        self.assertEqual(process.returncode, 0, stderr)
        self.assertNotIn("Error", stderr)
        self.assertNotIn("Warning", stderr)
        self.assertEqual(self.outputs(), sorted([script_name, plot_name]))
        self.assert_plot_file(self.path(plot_name), ext)

    def test_sumtimes(self):
        self.run_cli(sumtimes_cli,
                LOG_PATHS
                + ["-p", self.prefix, "--use-r", "-z",
                   "-l", "c1sp1", "Lizard \"A\"",
                   "--colors", "red", "blue", "green"])
        self.run_r_script("pycoevolity-plot-times.R",
                "pycoevolity-times.pdf", "pdf")

    def test_sumtimes_x_limits_png(self):
        self.run_cli(sumtimes_cli,
                LOG_PATHS
                + ["-p", self.prefix, "--use-r", "--plot-ext", "png",
                   "-i", "c3sp1", "--include-map-model",
                   "--x-limits", "0.0", "0.04"])
        self.run_r_script("pycoevolity-plot-times.R",
                "pycoevolity-times.png", "png")

    def test_sumsizes(self):
        self.run_cli(sumsizes_cli,
                LOG_PATHS + ["-p", self.prefix, "--use-r", "-i", "c1sp2"])
        self.run_r_script("pycoevolity-plot-sizes.R",
                "pycoevolity-sizes.pdf", "pdf")

    def test_sumsizes_relative(self):
        self.run_cli(sumsizes_cli,
                LOG_PATHS + ["-p", self.prefix, "--use-r", "--relative"])
        self.run_r_script("pycoevolity-plot-sizes.R",
                "pycoevolity-sizes.pdf", "pdf")

    def test_sumevents(self):
        nevents_path = self.write_nevents(NEVENTS_TABLE)
        self.run_cli(sumevents_cli,
                ["-p", self.prefix, "--use-r", "--plot-ext", "png",
                 nevents_path])
        self.run_r_script("pycoevolity-plot-nevents.R",
                "pycoevolity-nevents.png", "png")

    def test_sumevents_no_prior(self):
        nevents_path = self.write_nevents(NO_PRIOR_NEVENTS_TABLE)
        self.run_cli(sumevents_cli,
                ["-p", self.prefix, "--use-r", "--no-legend", nevents_path])
        self.run_r_script("pycoevolity-plot-nevents.R",
                "pycoevolity-nevents.pdf", "pdf")


if __name__ == '__main__':
    unittest.main()
