#! /usr/bin/env python

"""
End-to-end tests of the pyco-eco-* command-line tools, which run
ecoevolity's programs on the tiny simulation study in
test/data/ecoevolity/study:

-   three comparisons (500, 400, and 300 sites);
-   a simulation config (hyper-exp.yml: exponential event-time prior with an
    estimated mean) and a second inference config (exp.yml: the mean is
    fixed);
-   MCMC chains of 2000 generations sampled every 20, so each state log has
    101 rows (generation 0 plus 100 samples).

Tests that run ecoevolity's programs are skipped if they are not found (see
test/support/ecoevolity_utils.py). Expected values are read directly from
the files the programs write (true values and state logs), not computed with
pycoevolity.
"""

import os
import io
import re
import csv
import sys
import json
import gzip
import glob
import time
import signal
import shutil
import statistics
import subprocess
import contextlib
import unittest
from unittest import mock
import logging

import pandas as pd
import matplotlib
matplotlib.use("Agg")

import pycoevolity
from pycoevolity import errors
from pycoevolity.tempfs import TempFileSystem
from pycoevolity.cli import ecoevolity_prepare_sims as prep_cli
from pycoevolity.cli import ecoevolity_analyze_sims as analyze_cli
from pycoevolity.cli import ecoevolity_sum_sims as sum_cli
from pycoevolity.cli import ecoevolity_viz_sims as viz_cli
from pycoevolity.cli import ecoevolity_vet_prior_sampling as vet_cli
from pycoevolity.test.support import package_paths
from pycoevolity.test.support.ecoevolity_utils import (
    ECOEVOLITY_DIR,
    requires_ecoevolity,
)

_LOG = logging.getLogger(__name__)

STUDY_DIR = package_paths.data_path(os.path.join("ecoevolity", "study"))
SIM_CONFIG = "hyper-exp.yml"
INFER_CONFIGS = ("hyper-exp.yml", "exp.yml")
COMP_LABELS = ("c1sp1", "c2sp1", "c3sp1")
ROWS_PER_LOG = 101
BURNIN = 21
SEED = 1234
NUM_SIMS = 2
NUM_CHAINS = 2


def run_cli(main, argv):
    """
    Run a CLI `main` in this process, capturing stdout and stderr, and
    restoring the SIGINT and SIGTERM handlers afterwards.
    """
    handlers = {s: signal.getsignal(s) for s in (signal.SIGINT, signal.SIGTERM)}
    out, err = io.StringIO(), io.StringIO()
    try:
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            main([str(a) for a in argv])
    finally:
        for s, h in handlers.items():
            signal.signal(s, h)
    return out.getvalue(), err.getvalue()

def read_table(path, skip_rows = 0):
    """Read a (possibly gzipped) tab-delimited file as a list of dicts."""
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as f:
        rows = list(csv.DictReader(f, delimiter = "\t"))
    return rows[skip_rows:]

def chain_paths(sim_data):
    """All (sim config, true values path, inference config, seed, chain)."""
    for sim_config, sims in sim_data["simulations"].items():
        for true_path, rep in sims.items():
            for infer_config, analysis in rep["analyses"].items():
                for seed, chain in analysis["chains"].items():
                    yield sim_config, true_path, infer_config, seed, chain


class StudyTestCase(unittest.TestCase):
    """Set up a copy of the study in a temporary directory."""

    @classmethod
    def make_study(cls):
        temp_fs = TempFileSystem(
            parent = package_paths.test_path(),
            prefix = "PycoevolityTestTemp-")
        base = temp_fs.base_dir
        shutil.copytree(os.path.join(STUDY_DIR, "configs"),
            os.path.join(base, "configs"))
        shutil.copytree(os.path.join(STUDY_DIR, "data"),
            os.path.join(base, "data"))
        return temp_fs, base

    @classmethod
    def remove_study(cls, temp_fs):
        for path, dirs, files in os.walk(temp_fs.base_dir):
            for d in dirs:
                temp_fs._register_dir(os.path.join(path, d))
            for f in files:
                temp_fs._register_file(os.path.join(path, f))
        temp_fs.purge()

    @classmethod
    def prep(cls, base, extra_args = (), infer_configs = INFER_CONFIGS):
        return run_cli(prep_cli.main, [
            "-e", ECOEVOLITY_DIR,
            "-c", os.path.join(base, "configs", SIM_CONFIG),
            "-s", NUM_SIMS,
            "-r", NUM_CHAINS,
            "-p", 2,
            "-b", BURNIN,
            "--seed", SEED,
            "-o", os.path.join(base, "out"),
            *extra_args,
            *(os.path.join(base, "configs", c) for c in infer_configs),
        ])

    @classmethod
    def analyze(cls, json_path):
        return run_cli(analyze_cli.main,
            ["-e", ECOEVOLITY_DIR, "-p", 4, json_path])


@requires_ecoevolity
class SimStudyTestCase(StudyTestCase):
    """prep -> analyze -> sum -> viz on one study, shared by the tests."""

    @classmethod
    def setUpClass(cls):
        cls.temp_fs, cls.base = cls.make_study()
        cls.out_dir = os.path.join(cls.base, "out")
        cls.json_path = os.path.join(cls.out_dir, "simulation-data.json")
        cls.sim_files_dir = os.path.join(cls.out_dir, "simulation-files")
        cls.prep_out, _ = cls.prep(cls.base)
        cls.analyze_out, _ = cls.analyze(cls.json_path)
        run_cli(sum_cli.main, ["-p", 2, cls.json_path])
        cls.summary_path = os.path.join(cls.out_dir, "results-summary.tsv.gz")
        with open(cls.json_path) as f:
            cls.sim_data = json.load(f)

    @classmethod
    def tearDownClass(cls):
        cls.remove_study(cls.temp_fs)

    def resolve(self, rel_path):
        return os.path.join(self.out_dir, rel_path)

    def test_json_settings(self):
        d = self.sim_data
        self.assertEqual(d["seeds"], [SEED])
        self.assertEqual(d["simulation_configs"], [f"../configs/{SIM_CONFIG}"])
        self.assertEqual(d["inference_configs"],
            [f"../configs/{c}" for c in INFER_CONFIGS])
        self.assertEqual(d["number_of_chains"], NUM_CHAINS)
        self.assertEqual(d["burnin"], BURNIN)
        self.assertEqual(d["simulation_files_dir"], "simulation-files")

    def test_json_simulations(self):
        sims = self.sim_data["simulations"]
        self.assertEqual(list(sims), [f"../configs/{SIM_CONFIG}"])
        reps = sims[f"../configs/{SIM_CONFIG}"]
        self.assertEqual(len(reps), NUM_SIMS)
        for true_path, rep in reps.items():
            self.assertRegex(true_path,
                r"^simulation-files/seed-\d+-simcoevolity-sim-\d+-true-values\.txt\.gz$")
            self.assertTrue(os.path.isfile(self.resolve(true_path)))
            self.assertEqual(rep["numbers_of_variable_sites"].__class__, list)
            self.assertEqual(len(rep["numbers_of_variable_sites"]), 3)
            self.assertEqual(sorted(rep["analyses"]),
                sorted(f"../configs/{c}" for c in INFER_CONFIGS))
            for infer_config, analysis in rep["analyses"].items():
                self.assertTrue(os.path.isfile(
                    self.resolve(analysis["replicate_inference_config"])))
                self.assertEqual(len(analysis["chains"]), NUM_CHAINS)
                for chain in analysis["chains"].values():
                    self.assertTrue(chain["state_log_path"].endswith(".log.gz"))
                    self.assertTrue(os.path.isfile(
                        self.resolve(chain["state_log_path"])))
                    self.assertIsInstance(chain["run_time"], int)
                    self.assertEqual(
                        len(read_table(self.resolve(chain["state_log_path"]))),
                        ROWS_PER_LOG)

    def test_chain_seeds_are_unique(self):
        seeds = [s for _, _, _, s, _ in chain_paths(self.sim_data)]
        self.assertEqual(len(seeds), NUM_SIMS * len(INFER_CONFIGS) * NUM_CHAINS)
        self.assertEqual(len(set(seeds)), len(seeds))

    def test_no_uncompressed_state_logs_left(self):
        self.assertEqual(
            glob.glob(os.path.join(self.sim_files_dir, "*-state-run-*.log")), [])

    def test_sumcoevolity_is_not_run(self):
        self.assertEqual(
            glob.glob(os.path.join(self.sim_files_dir, "*sumcoevolity*")), [])

    def test_analyze_reports_output_directory(self):
        self.assertIn(f"Analysis files output in '{self.sim_files_dir}'",
            self.analyze_out)

    def test_rerun_analyze_does_nothing(self):
        logs = glob.glob(os.path.join(self.sim_files_dir, "*-state-run-*.log.gz"))
        mtimes = {p: os.path.getmtime(p) for p in logs}
        out, _ = self.analyze(self.json_path)
        self.assertIn("already complete", out)
        self.assertEqual(
            {p: os.path.getmtime(p) for p in logs}, mtimes)

    def summary_rows(self):
        df = pd.read_csv(self.summary_path, sep = "\t")
        return df

    def test_summary_rows(self):
        df = self.summary_rows()
        self.assertEqual(len(df), NUM_SIMS * len(INFER_CONFIGS))
        self.assertEqual(set(df["simulation_config"]), {SIM_CONFIG})
        self.assertEqual(sorted(df["inference_config"]),
            sorted(INFER_CONFIGS * NUM_SIMS))
        self.assertEqual(set(df["sample_size"]),
            {NUM_CHAINS * (ROWS_PER_LOG - BURNIN)})

    def test_summary_values_match_output_files(self):
        df = self.summary_rows()
        checked = 0
        for _, true_path, infer_config, _, _ in chain_paths(self.sim_data):
            m = re.search(r"seed-(\d+)-simcoevolity-sim-(\d+)-", true_path)
            sim_id = f"{m.group(1)}-{m.group(2)}"
            rows = df[(df["simulation_id"] == sim_id) &
                (df["inference_config"] == os.path.basename(infer_config))]
            self.assertEqual(len(rows), 1)
            row = rows.iloc[0]
            true_values = read_table(self.resolve(true_path))[0]
            self.assertEqual(row["true_model"], ",".join(
                true_values[f"root_height_index_{l}"] for l in COMP_LABELS))
            self.assertEqual(row["true_num_events"],
                int(true_values["number_of_events"]))
            analysis = (self.sim_data["simulations"]
                [f"../configs/{SIM_CONFIG}"][true_path]
                ["analyses"][infer_config])
            samples = []
            for chain in analysis["chains"].values():
                samples.extend(read_table(
                    self.resolve(chain["state_log_path"]),
                    skip_rows = BURNIN))
            for l in COMP_LABELS:
                key = f"root_height_{l}"
                self.assertAlmostEqual(row[f"true_{key}"],
                    float(true_values[key]))
                self.assertAlmostEqual(row[f"mean_{key}"],
                    statistics.mean(float(s[key]) for s in samples))
            for i, l in enumerate(COMP_LABELS):
                self.assertEqual(row[f"n_var_sites_{l}"],
                    self.sim_data["simulations"][f"../configs/{SIM_CONFIG}"]
                    [true_path]["numbers_of_variable_sites"][i])
            checked += 1
        self.assertEqual(checked, NUM_SIMS * len(INFER_CONFIGS) * NUM_CHAINS)

    def test_viz(self):
        plot_dir = os.path.join(self.base, "plots")
        real_violin_grid = pycoevolity.plotting.plot_violin_grid
        with mock.patch("pycoevolity.plotting.plot_violin_grid",
                wraps = real_violin_grid) as violin_grid:
            run_cli(viz_cli.main, [
                "--output-dir", plot_dir,
                "--plot-ext", "png",
                self.summary_path,
            ])
        for call in violin_grid.call_args_list:
            self.assertEqual(call.kwargs["plot_label_template"],
                "True model: {col_name}")
        expected = [
            "nevents-heatmap-grid",
            "nevents-error-scatter-grid",
            "true-model-prob-violin-grid",
            "true-model-rank-sum-violin-grid",
            "map-nevents-abs-error-violin-grid",
            "true-nevents-prob-violin-grid",
            "true-nevents-rank-sum-violin-grid",
            "map-model-distance-violin-grid",
        ]
        for p in ("concentration", "root_height", "pop_size_root",
                "time_prior_parameter_0"):
            expected.append(f"{p}-scatter-grid")
            expected.append(f"{p}-error-scatter-grid")
        self.assertEqual(
            sorted(os.listdir(plot_dir)),
            sorted(f"{e}.png" for e in expected))


@requires_ecoevolity
class ResumeAnalysesTestCase(StudyTestCase):

    def setUp(self):
        self.temp_fs, self.base = self.make_study()
        self.json_path = os.path.join(self.base, "out", "simulation-data.json")
        self.prep(self.base)
        self.analyze(self.json_path)

    def tearDown(self):
        self.remove_study(self.temp_fs)

    def test_rerun_only_missing_chain(self):
        with open(self.json_path) as f:
            d = json.load(f)
        out_dir = os.path.dirname(self.json_path)
        chains = list(chain_paths(d))
        removed = chains[0][4]
        removed_log = os.path.join(out_dir, removed["state_log_path"])
        os.remove(removed_log)
        removed["state_log_path"] = None
        removed["run_time"] = None
        with open(self.json_path, "w") as f:
            json.dump(d, f)
        others = {os.path.join(out_dir, c[4]["state_log_path"]) for c in chains[1:]}
        mtimes = {p: os.path.getmtime(p) for p in others}

        out, _ = self.analyze(self.json_path)

        self.assertIn("Loaded 1 ecoevolity workers", out)
        with open(self.json_path) as f:
            d = json.load(f)
        chains = list(chain_paths(d))
        for c in chains:
            self.assertTrue(os.path.isfile(
                os.path.join(out_dir, c[4]["state_log_path"])))
        self.assertTrue(os.path.isfile(removed_log))
        self.assertEqual({p: os.path.getmtime(p) for p in others}, mtimes)


@requires_ecoevolity
class AppendSimulationsTestCase(StudyTestCase):

    def setUp(self):
        self.temp_fs, self.base = self.make_study()
        self.out_dir = os.path.join(self.base, "out")
        self.json_path = os.path.join(self.out_dir, "simulation-data.json")
        self.prep(self.base)

    def tearDown(self):
        self.remove_study(self.temp_fs)

    def append(self, seed):
        return run_cli(prep_cli.main, [
            "-e", ECOEVOLITY_DIR,
            "-s", 2,
            "-p", 1,
            "--seed", seed,
            "--append-to", self.json_path,
        ])

    def test_append(self):
        with open(self.json_path) as f:
            before = json.load(f)
        self.append(999)
        with open(self.json_path) as f:
            after = json.load(f)
        self.assertEqual(after["seeds"], [SEED, 999])
        sims = after["simulations"][f"../configs/{SIM_CONFIG}"]
        old = before["simulations"][f"../configs/{SIM_CONFIG}"]
        self.assertEqual(len(sims), NUM_SIMS + 2)
        for true_path, rep in old.items():
            self.assertEqual(sims[true_path], rep)
        for true_path in set(sims) - set(old):
            self.assertTrue(os.path.isfile(os.path.join(self.out_dir, true_path)))
            for analysis in sims[true_path]["analyses"].values():
                self.assertEqual(len(analysis["chains"]), NUM_CHAINS)
                for chain in analysis["chains"].values():
                    self.assertIsNone(chain["state_log_path"])

    def test_append_with_used_seed_is_error(self):
        with open(self.json_path) as f:
            before = f.read()
        files = set(os.listdir(os.path.join(self.out_dir, "simulation-files")))
        with self.assertRaises(errors.PycoevolityError):
            self.append(SEED)
        with open(self.json_path) as f:
            self.assertEqual(f.read(), before)
        self.assertEqual(
            set(os.listdir(os.path.join(self.out_dir, "simulation-files"))),
            files)


@requires_ecoevolity
class InterruptAnalysesTestCase(StudyTestCase):
    """
    Ctrl-C (SIGINT to the process group) while analyze-sims is running should
    stop it promptly, record the chains that finished, and leave no ecoevolity
    processes running.

    The study has a fast inference config (exp.yml, 2000 generations, well
    under a second) and a slow one (200000 generations, tens of seconds).
    """

    def setUp(self):
        self.temp_fs, self.base = self.make_study()
        slow = os.path.join(self.base, "configs", "slow.yml")
        with open(os.path.join(self.base, "configs", "exp.yml")) as f:
            text = f.read()
        self.assertIn("chain_length: 2000\n", text)
        with open(slow, "w") as f:
            f.write(text.replace("chain_length: 2000\n", "chain_length: 200000\n"))
        self.json_path = os.path.join(self.base, "out", "simulation-data.json")
        self.prep(self.base, infer_configs = ("exp.yml", "slow.yml"))
        self.proc = None

    def tearDown(self):
        if self.proc is not None:
            try:
                os.killpg(self.proc.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            self.proc.wait()
        self.remove_study(self.temp_fs)

    def test_interrupt(self):
        sim_files_dir = os.path.join(self.base, "out", "simulation-files")
        num_fast = NUM_SIMS * NUM_CHAINS
        self.proc = subprocess.Popen(
            [sys.executable, "-m", "pycoevolity.cli.ecoevolity_analyze_sims",
                "-e", ECOEVOLITY_DIR, "-p", str(2 * num_fast), self.json_path],
            stdout = subprocess.DEVNULL,
            stderr = subprocess.DEVNULL,
            start_new_session = True,
        )
        fast_logs = os.path.join(sim_files_dir, "*-config-exp-state-run-*.log.gz")
        deadline = time.time() + 60
        while len(glob.glob(fast_logs)) < num_fast:
            self.assertIsNone(self.proc.poll())
            self.assertLess(time.time(), deadline)
            time.sleep(0.2)
        time.sleep(1.0)

        os.killpg(self.proc.pid, signal.SIGINT)
        try:
            return_code = self.proc.wait(timeout = 20)
        except subprocess.TimeoutExpired:
            self.fail("analyze-sims did not stop within 20 s of SIGINT")
        self.assertNotEqual(return_code, 0)
        # No process of the group (e.g., ecoevolity) is left running
        time.sleep(1.0)
        with self.assertRaises(ProcessLookupError):
            os.killpg(self.proc.pid, 0)

        with open(self.json_path) as f:
            d = json.load(f)
        for _, _, infer_config, _, chain in chain_paths(d):
            if os.path.basename(infer_config) == "exp.yml":
                self.assertIsNotNone(chain["state_log_path"])
            else:
                self.assertIsNone(chain["state_log_path"])


@requires_ecoevolity
class VetPriorTestCase(StudyTestCase):
    """
    The vet config has no equal_population_sizes setting (ecoevolity's default
    is false), so each comparison has a descendant size and a relative root
    size to plot.
    """

    def setUp(self):
        self.temp_fs, self.base = self.make_study()
        self.out_dir = os.path.join(self.base, "vet")

    def tearDown(self):
        self.remove_study(self.temp_fs)

    def vet(self, *extra_args, config = "vet.yml"):
        return run_cli(vet_cli.main, [
            "-e", ECOEVOLITY_DIR,
            "-r", 2,
            "-p", 2,
            "--seed", 3,
            "--plot-ext", "png",
            "-o", self.out_dir,
            *extra_args,
            os.path.join(self.base, "configs", config),
        ])

    def plotted_parameters(self):
        params = set()
        for name in os.listdir(self.out_dir):
            m = re.match(r"^vet(-pmne)?-prior-(cdf-comparison|qq-plot)-(.+)\.png$", name)
            if m:
                params.add(m.group(3))
        return params

    def test_vet_prior(self):
        self.vet()
        self.assertTrue(os.path.isfile(os.path.join(self.out_dir,
            "vet-prior-cmf-comparison-nevents.png")))
        self.assertEqual(self.plotted_parameters(), {
            "concentration",
            "mean",
            "root_height_c1sp1",
            "root_height_c3sp1",
            "pop_size_c1sp1",
            "pop_size_c2sp1",
            "pop_size_c3sp1",
            "pop_size_root_c1sp1",
            "pop_size_root_c2sp1",
            "pop_size_root_c3sp1",
        })

    def test_sparse_pop_size_plotting(self):
        # Only the first and last comparisons' sizes are plotted.
        #
        # This run also gives the gamma prior on the concentration as shape
        # and prior mean number of events (vet-pmne.yml), which pycoevolity
        # cannot sample; the concentration and number-of-events plots are
        # skipped with a warning.
        with open(os.path.join(self.base, "configs", "vet.yml")) as f:
            text = f.read()
        old = "                        scale: 0.5\n"
        self.assertEqual(text.count(old), 1)
        with open(os.path.join(self.base, "configs", "vet-pmne.yml"), "w") as f:
            f.write(text.replace(old,
                "                        prior_mean_number_of_events: 2.0\n"))
        out, err = self.vet("--sparse-pop-size-plotting", config = "vet-pmne.yml")
        params = self.plotted_parameters()
        self.assertEqual(
            {p for p in params if p.startswith("pop_size")},
            {"pop_size_c1sp1", "pop_size_c3sp1",
             "pop_size_root_c1sp1", "pop_size_root_c3sp1"})
        self.assertNotIn("concentration", params)
        self.assertEqual(
            glob.glob(os.path.join(self.out_dir, "*nevents*")), [])
        self.assertIn("prior_mean_number_of_events", err)


class ArgumentValidationTestCase(unittest.TestCase):
    """Counts that must be positive are rejected by the argument parser."""

    config = os.path.join(STUDY_DIR, "configs", "exp.yml")

    def assert_rejected(self, main, argv):
        err = io.StringIO()
        with contextlib.redirect_stderr(err), contextlib.redirect_stdout(io.StringIO()):
            with self.assertRaises(SystemExit) as cm:
                main([str(a) for a in argv])
        self.assertEqual(cm.exception.code, 2)

    def test_prep_sims(self):
        for opt in ("-s", "-r", "-p"):
            with self.subTest(opt = opt):
                self.assert_rejected(prep_cli.main,
                    [opt, 0, "-c", self.config, self.config])

    def test_analyze_sims(self):
        for opt in ("-p", "-a"):
            with self.subTest(opt = opt):
                self.assert_rejected(analyze_cli.main, [opt, 0, self.config])

    def test_sum_sims(self):
        self.assert_rejected(sum_cli.main, ["-p", 0, self.config])

    def test_vet_prior(self):
        for opt in ("-r", "-p"):
            with self.subTest(opt = opt):
                self.assert_rejected(vet_cli.main, [opt, 0, self.config])


class ViolinGridTitleTestCase(unittest.TestCase):

    def setUp(self):
        self.df = pd.DataFrame({
            "value": [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8],
            "sim": ["s1"] * 4 + ["s2"] * 4,
            "infer": ["i1", "i2"] * 4,
            "id": ["a", "a", "b", "b", "c", "c", "d", "d"],
        })

    def titles(self, **kwargs):
        grid = pycoevolity.plotting.plot_violin_grid(
            data = self.df,
            value_col = "value",
            plot_col = "sim",
            categorical_col = "infer",
            spaghettify_col = "id",
            **kwargs,
        )
        titles = [ax.get_title() for ax in grid.axes.flat]
        matplotlib.pyplot.close(grid.figure)
        return titles

    def test_default_titles(self):
        self.assertEqual(self.titles(), ["Model = s1", "Model = s2"])

    def test_custom_titles(self):
        self.assertEqual(
            self.titles(plot_label_template = "True model: {col_name}"),
            ["True model: s1", "True model: s2"])


if __name__ == '__main__':
    unittest.main()
