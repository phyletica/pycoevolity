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
-   NEXUS versions of the data (data/comp<n>.nex: 4 haploid sequences per
    population, 200 sites in 4 charsets of 50, with singleton patterns) and
    a simulation and inference config for them (nexus.yml); the YAML-data
    configs can analyze data simulated from it, because comparisons are
    matched by population labels, not file names;
-   a config (missing.yml) like nexus.yml, but with a column with no data in
    comparison 1 (data/missing/comp1.nex), which needs
    --relax-missing-sites;
-   a copy of exp.yml with its comparisons in the order 3, 1, 2
    (exp-reordered.yml).

Some tests of pyco-eco-prep-sims's options mock
`pycoevolity.ecoevolity.prepare_simulations` and run no programs.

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

import yaml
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
# The population labels of the study's comparisons, read by hand from the
# data files
STUDY_LABELS = (
    ("c1sp1", "c1sp2"),
    ("c2sp1", "c2sp2"),
    ("c3sp1", "c3sp2"),
)
ROWS_PER_LOG = 101
BURNIN = 21
SEED = 1234
NUM_SIMS = 2
NUM_CHAINS = 2

DEFAULT_SIMCO_OPTIONS = {
    "singleton_sample_probability": None,
    "locus_size": None,
    "max_one_variable_site_per_locus": False,
    "charsets": False,
    "nexus": False,
    "relax_constant_sites": False,
    "relax_missing_sites": False,
    "relax_triallelic_sites": False,
}

# simcoevolity option (JSON key) -> prepare_simulations keyword argument
SIMCO_KWARGS = {
    "singleton_sample_probability": "singleton_sample_prob",
    "locus_size": "locus_size",
    "max_one_variable_site_per_locus": "max_one_variable_site_per_locus",
    "charsets": "charsets",
    "nexus": "output_nexus",
    "relax_constant_sites": "relax_constant_sites",
    "relax_missing_sites": "relax_missing_sites",
    "relax_triallelic_sites": "relax_triallelic_sites",
}

# The simcoevolity options of pyco-eco-prep-sims, with example arguments
SIMCO_OPTION_ARGS = {
    "--singleton-sample-probability": ["0.5"],
    "--locus-size": ["10"],
    "--max-one-variable-site-per-locus": [],
    "--charsets": [],
    "--nexus": [],
    "--relax-constant-sites": [],
    "--relax-missing-sites": [],
    "--relax-triallelic-sites": [],
}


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


def hand_made_simulations(sim_config, infer_configs = ("../configs/exp.yml",),
        variable_sites_key = "variable_sites",
        variable_sites = (None, None)):
    """
    The "simulations" of a hand-made simulation-data file: two replicates of
    `sim_config`, each analyzed (with two chains, not run) with each of
    `infer_configs`. Each replicate has `variable_sites_key` set to the
    corresponding value of `variable_sites`.
    """
    reps = {}
    for i, vs in enumerate(variable_sites):
        tv = f"simulation-files/seed-5-simcoevolity-sim-{i}-true-values.txt.gz"
        analyses = {}
        for j, c in enumerate(infer_configs):
            name = os.path.splitext(os.path.basename(c))[0]
            analyses[c] = {
                "replicate_inference_config":
                    f"simulation-files/seed-5-simcoevolity-sim-{i}-config-{name}.yml",
                "chains": {
                    str(100 * i + 10 * j + k): {
                        "run_time": None,
                        "state_log_path": None,
                    } for k in (1, 2)},
                "sumcoevolity": {
                    "seed": 1000 + i,
                    "nevents_summary_path": None,
                    "model_summary_path": None,
                },
            }
        reps[tv] = {"analyses": analyses, variable_sites_key: vs}
    return {sim_config: reps}

def new_format_simulations(sim_config):
    return hand_made_simulations(sim_config, variable_sites = (
        [
            {"population_labels": ["c1sp1", "c1sp2"],
             "number_of_variable_sites": 76},
            {"population_labels": ["c2sp1", "c2sp2"],
             "number_of_variable_sites": 77},
            {"population_labels": ["c3sp1", "c3sp2"],
             "number_of_variable_sites": 82},
        ],
        None,
    ))

def old_format_simulations(sim_config):
    """As written before the variable sites were recorded with labels."""
    return hand_made_simulations(sim_config,
        variable_sites_key = "numbers_of_variable_sites",
        variable_sites = ([76, 77, 82], None))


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
    def prep(cls, base, extra_args = (), infer_configs = INFER_CONFIGS,
            sim_config = SIM_CONFIG):
        return run_cli(prep_cli.main, [
            "-e", ECOEVOLITY_DIR,
            "-c", os.path.join(base, "configs", sim_config),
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
        try:
            cls.prep_out, _ = cls.prep(cls.base)
            cls.analyze_out, _ = cls.analyze(cls.json_path)
            run_cli(sum_cli.main, ["-p", 2, cls.json_path])
        except BaseException:
            # tearDownClass is not run if setUpClass fails
            cls.remove_study(cls.temp_fs)
            raise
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
        self.assertEqual(d["simcoevolity_options"], DEFAULT_SIMCO_OPTIONS)
        self.assertNotIn("number_of_prior_draws", d)

    def test_json_simulations(self):
        sims = self.sim_data["simulations"]
        self.assertEqual(list(sims), [f"../configs/{SIM_CONFIG}"])
        reps = sims[f"../configs/{SIM_CONFIG}"]
        self.assertEqual(len(reps), NUM_SIMS)
        for true_path, rep in reps.items():
            self.assertRegex(true_path,
                r"^simulation-files/seed-\d+-simcoevolity-sim-\d+-true-values\.txt\.gz$")
            self.assertTrue(os.path.isfile(self.resolve(true_path)))
            self.assertNotIn("numbers_of_variable_sites", rep)
            # One entry per comparison, with its population labels (as
            # ecoevolity printed them)
            vs = rep["variable_sites"]
            self.assertIsInstance(vs, list)
            self.assertEqual(len(vs), 3)
            for entry in vs:
                self.assertEqual(set(entry),
                    {"population_labels", "number_of_variable_sites"})
                self.assertIsInstance(entry["number_of_variable_sites"], int)
            self.assertEqual(
                {frozenset(e["population_labels"]) for e in vs},
                {frozenset(l) for l in STUDY_LABELS})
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
            vs = (self.sim_data["simulations"][f"../configs/{SIM_CONFIG}"]
                [true_path]["variable_sites"])
            for l in COMP_LABELS:
                entries = [e for e in vs if l in e["population_labels"]]
                self.assertEqual(len(entries), 1)
                self.assertEqual(row[f"n_var_sites_{l}"],
                    entries[0]["number_of_variable_sites"])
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


def replicate_configs(sim_data, out_dir):
    """
    All (true values path, inference config, absolute path of replicate
    inference config).
    """
    for sim_config, sims in sim_data["simulations"].items():
        for true_path, rep in sims.items():
            for infer_config, analysis in rep["analyses"].items():
                yield (true_path, infer_config, os.path.join(out_dir,
                    analysis["replicate_inference_config"]))

def read_yaml(path):
    with open(path) as f:
        return yaml.safe_load(f)

def data_paths(config_path):
    """The absolute paths of a config's data files, in comparison order."""
    config_dir = os.path.dirname(config_path)
    return [os.path.normpath(os.path.join(config_dir, c["comparison"]["path"]))
        for c in read_yaml(config_path)["comparisons"]]

def read_nexus_matrix(path):
    """
    Return (nchar, [(sequence label, sequence)]) of a NEXUS file written by
    simcoevolity (e.g., "'c1sp1 0000'  0101").
    """
    with open(path) as f:
        text = f.read()
    nchar = int(re.search(r"nchar\s*=\s*(\d+)", text, re.IGNORECASE).group(1))
    m = re.search(r"\bmatrix\b(.*?);", text, re.IGNORECASE | re.DOTALL)
    rows = []
    for line in m.group(1).strip().splitlines():
        line = line.strip()
        if not line:
            continue
        rm = re.match(r"^'([^']*)'\s+(\S+)$", line) or re.match(
            r"^(\S+)\s+(\S+)$", line)
        rows.append((rm.group(1), rm.group(2)))
    return nchar, rows

def nexus_population_labels(path):
    """
    The population labels of a NEXUS file written by simcoevolity, whose
    sequence labels are '<population label> <number>'.
    """
    _, rows = read_nexus_matrix(path)
    return {label.replace("_", " ").split(" ")[0] for label, _ in rows}

def is_nexus(path):
    with open(path) as f:
        return f.read(6).upper() == "#NEXUS"

# Comparison of the study, by the label of its first population -> the
# number of sites of the study's data files (YAML data: the sums of the
# pattern weights; NEXUS data: nchar), read by hand
YAML_NUMBER_OF_SITES = {"c1sp1": 500, "c2sp1": 400, "c3sp1": 300}
NEXUS_NUMBER_OF_SITES = {"c1sp1": 200, "c2sp1": 200, "c3sp1": 200}
NEXUS_NUMBER_OF_LOCI = 4


@requires_ecoevolity
class NexusStudyTestCase(StudyTestCase):
    """
    prep -> analyze -> sum on the NEXUS study: data simulated (as NEXUS, one
    site per charset) under nexus.yml, analyzed with nexus.yml and exp.yml
    (whose data files are YAML files with different names).
    """

    sim_config = "nexus.yml"
    infer_configs = ("nexus.yml", "exp.yml")
    simco_args = ("--nexus", "--charsets", "--max-one-variable-site-per-locus")

    @classmethod
    def setUpClass(cls):
        cls.temp_fs, cls.base = cls.make_study()
        cls.out_dir = os.path.join(cls.base, "out")
        cls.json_path = os.path.join(cls.out_dir, "simulation-data.json")
        try:
            cls.prep(cls.base,
                extra_args = cls.simco_args,
                infer_configs = cls.infer_configs,
                sim_config = cls.sim_config)
            cls.analyze(cls.json_path)
            run_cli(sum_cli.main, ["-p", 2, cls.json_path])
        except BaseException:
            # tearDownClass is not run if setUpClass fails
            cls.remove_study(cls.temp_fs)
            raise
        cls.summary_path = os.path.join(cls.out_dir, "results-summary.tsv.gz")
        with open(cls.json_path) as f:
            cls.sim_data = json.load(f)

    @classmethod
    def tearDownClass(cls):
        cls.remove_study(cls.temp_fs)

    def test_json(self):
        d = self.sim_data
        self.assertEqual(d["simulation_configs"], ["../configs/nexus.yml"])
        self.assertEqual(d["inference_configs"],
            [f"../configs/{c}" for c in self.infer_configs])
        expected = dict(DEFAULT_SIMCO_OPTIONS)
        expected.update({
            "nexus": True,
            "charsets": True,
            "max_one_variable_site_per_locus": True,
        })
        self.assertEqual(d["simcoevolity_options"], expected)
        self.assertNotIn("number_of_prior_draws", d)
        reps = d["simulations"]["../configs/nexus.yml"]
        self.assertEqual(len(reps), NUM_SIMS)
        for rep in reps.values():
            self.assertEqual(sorted(rep["analyses"]),
                sorted(f"../configs/{c}" for c in self.infer_configs))

    def test_simulated_data_are_nexus_with_one_site_per_locus(self):
        checked = 0
        for _, _, rep_config in replicate_configs(self.sim_data, self.out_dir):
            for path in data_paths(rep_config):
                self.assertTrue(is_nexus(path), msg = path)
                nchar, rows = read_nexus_matrix(path)
                self.assertLessEqual(nchar, NEXUS_NUMBER_OF_LOCI)
                # 4 sequences in each of 2 populations
                self.assertEqual(len(rows), 8)
                for _, seq in rows:
                    self.assertEqual(len(seq), nchar)
                checked += 1
        self.assertEqual(checked, NUM_SIMS * len(self.infer_configs) * 3)

    def test_replicate_configs_match_comparisons_by_labels(self):
        orig = {c: read_yaml(os.path.join(self.base, "configs", c))
            for c in self.infer_configs}
        sim_files = {}
        for true_path, infer_config, rep_config in replicate_configs(
                self.sim_data, self.out_dir):
            name = os.path.basename(infer_config)
            c = read_yaml(rep_config)
            # Modeling settings from the inference config
            self.assertEqual(c["event_time_prior"],
                orig[name]["event_time_prior"])
            paths = data_paths(rep_config)
            self.assertEqual(len(paths), 3)
            # The inference configs' comparisons are in the order c1, c2, c3
            for i, path in enumerate(paths):
                self.assertEqual(nexus_population_labels(path),
                    {f"c{i + 1}sp1", f"c{i + 1}sp2"})
                # Data settings from the simulation config
                comp = c["comparisons"][i]["comparison"]
                self.assertEqual(comp["population_name_delimiter"], " ")
                self.assertEqual(comp["genotypes_are_diploid"], False)
            self.assertTrue(all(
                os.path.dirname(p) == os.path.join(self.out_dir,
                    "simulation-files") for p in paths))
            # The analyses of a simulation use the same simulated files
            sim_files.setdefault(true_path, set()).add(tuple(paths))
        self.assertEqual(len(sim_files), NUM_SIMS)
        for paths in sim_files.values():
            self.assertEqual(len(paths), 1)

    def test_summary(self):
        df = pd.read_csv(self.summary_path, sep = "\t")
        self.assertEqual(len(df), NUM_SIMS * len(self.infer_configs))
        self.assertEqual(set(df["simulation_config"]), {"nexus.yml"})
        self.assertEqual(sorted(df["inference_config"]),
            sorted(self.infer_configs * NUM_SIMS))
        for l in COMP_LABELS:
            for col in (f"true_root_height_{l}", f"mean_root_height_{l}",
                    f"n_var_sites_{l}"):
                self.assertIn(col, df.columns)
        # At most one site per locus
        for l in COMP_LABELS:
            self.assertTrue(
                (df[f"n_var_sites_{l}"] <= NEXUS_NUMBER_OF_LOCI).all())


NEXUS_MISSING_CHARACTERS = set("?-Nn")

def count_variable_sites(path):
    """
    The number of columns of a NEXUS file's matrix with more than one state
    among the non-missing characters. This is what ecoevolity reports as the
    'Number of variable sites' of NEXUS data: it gives the counts ecoevolity
    printed for the study's NEXUS files (see CountVariableSitesTestCase).
    """
    nchar, rows = read_nexus_matrix(path)
    count = 0
    for i in range(nchar):
        states = {seq[i] for _, seq in rows} - NEXUS_MISSING_CHARACTERS
        if len(states) > 1:
            count += 1
    return count


class CountVariableSitesTestCase(unittest.TestCase):
    """
    Check of the independent count of variable sites used in the end-to-end
    tests: the 'Number of variable sites' ecoevolity printed for the study's
    NEXUS files (test/data/ecoevolity/ecoevolity-dry-run-stdout.txt, read by
    hand) are 76, 77, and 82.
    """

    def test_study_nexus_files(self):
        for name, expected in (("comp1.nex", 76), ("comp2.nex", 77),
                ("comp3.nex", 82)):
            with self.subTest(name = name):
                self.assertEqual(count_variable_sites(
                    os.path.join(STUDY_DIR, "data", name)), expected)


@requires_ecoevolity
class ReorderedComparisonsTestCase(StudyTestCase):
    """
    prep -> analyze -> sum with two inference configs that list the same
    comparisons in different orders: exp.yml (comparisons 1, 2, 3) and
    exp-reordered.yml (3, 1, 2). The data are simulated as NEXUS files
    (under nexus.yml, 200 sites per comparison), so the number of variable
    sites of each simulated comparison can be counted from its file (see
    count_variable_sites).
    """

    sim_config = "nexus.yml"
    infer_configs = ("exp.yml", "exp-reordered.yml")

    @classmethod
    def setUpClass(cls):
        cls.temp_fs, cls.base = cls.make_study()
        cls.out_dir = os.path.join(cls.base, "out")
        cls.json_path = os.path.join(cls.out_dir, "simulation-data.json")
        try:
            cls.prep(cls.base,
                extra_args = ("--nexus",),
                infer_configs = cls.infer_configs,
                sim_config = cls.sim_config)
            cls.analyze(cls.json_path)
            run_cli(sum_cli.main, ["-p", 2, cls.json_path])
        except BaseException:
            # tearDownClass is not run if setUpClass fails
            cls.remove_study(cls.temp_fs)
            raise
        cls.summary_path = os.path.join(cls.out_dir, "results-summary.tsv.gz")
        with open(cls.json_path) as f:
            cls.sim_data = json.load(f)

    @classmethod
    def tearDownClass(cls):
        cls.remove_study(cls.temp_fs)

    def expected_counts(self):
        """
        True values path -> {set of population labels: number of variable
        sites}, counted from the simulated data files.
        """
        expected = {}
        for true_path, infer_config, rep_config in replicate_configs(
                self.sim_data, self.out_dir):
            counts = {}
            for path in data_paths(rep_config):
                self.assertTrue(is_nexus(path), msg = path)
                counts[frozenset(nexus_population_labels(path))] = (
                    count_variable_sites(path))
            self.assertEqual(set(counts), {frozenset(l) for l in STUDY_LABELS})
            # The analyses of a simulation use the same simulated files
            if true_path in expected:
                self.assertEqual(counts, expected[true_path])
            expected[true_path] = counts
        self.assertEqual(len(expected), NUM_SIMS)
        return expected

    def test_replicate_configs_keep_comparison_order(self):
        orders = {
            "exp.yml": [{"c1sp1", "c1sp2"}, {"c2sp1", "c2sp2"},
                {"c3sp1", "c3sp2"}],
            "exp-reordered.yml": [{"c3sp1", "c3sp2"}, {"c1sp1", "c1sp2"},
                {"c2sp1", "c2sp2"}],
        }
        checked = 0
        for _, infer_config, rep_config in replicate_configs(
                self.sim_data, self.out_dir):
            self.assertEqual(
                [nexus_population_labels(p) for p in data_paths(rep_config)],
                orders[os.path.basename(infer_config)])
            checked += 1
        self.assertEqual(checked, NUM_SIMS * len(self.infer_configs))

    def test_all_chains_ran(self):
        n = 0
        for _, _, _, _, chain in chain_paths(self.sim_data):
            self.assertIsNotNone(chain["state_log_path"])
            self.assertTrue(os.path.isfile(
                os.path.join(self.out_dir, chain["state_log_path"])))
            n += 1
        self.assertEqual(n, NUM_SIMS * len(self.infer_configs) * NUM_CHAINS)

    def test_variable_sites_in_json(self):
        expected = self.expected_counts()
        reps = self.sim_data["simulations"][f"../configs/{self.sim_config}"]
        for true_path, rep in reps.items():
            self.assertNotIn("numbers_of_variable_sites", rep)
            vs = rep["variable_sites"]
            self.assertEqual(len(vs), 3)
            for entry in vs:
                self.assertEqual(set(entry),
                    {"population_labels", "number_of_variable_sites"})
            self.assertEqual(
                {frozenset(e["population_labels"]):
                    e["number_of_variable_sites"] for e in vs},
                expected[true_path])

    def test_summary_n_var_sites(self):
        expected = self.expected_counts()
        df = pd.read_csv(self.summary_path, sep = "\t")
        self.assertEqual(len(df), NUM_SIMS * len(self.infer_configs))
        checked = 0
        for true_path, counts in expected.items():
            m = re.search(r"seed-(\d+)-simcoevolity-sim-(\d+)-", true_path)
            sim_id = f"{m.group(1)}-{m.group(2)}"
            for infer_config in self.infer_configs:
                rows = df[(df["simulation_id"] == sim_id) &
                    (df["inference_config"] == infer_config)]
                self.assertEqual(len(rows), 1)
                row = rows.iloc[0]
                for l1, l2 in STUDY_LABELS:
                    self.assertEqual(row[f"n_var_sites_{l1}"],
                        counts[frozenset((l1, l2))],
                        msg = f"{sim_id} {infer_config} {l1}")
                    checked += 1
        self.assertEqual(checked, NUM_SIMS * len(self.infer_configs) * 3)
        # The comparisons of a simulation have different counts, so labeling
        # the counts by position would be caught
        self.assertTrue(any(len(set(c.values())) == 3
            for c in expected.values()))


@requires_ecoevolity
class BurninTooLargeTestCase(StudyTestCase):
    """
    pyco-eco-sum-sims on a study prepped with a burn-in (150) larger than
    the number of samples of each state log (101; see the module docstring).
    """

    def setUp(self):
        self.temp_fs, self.base = self.make_study()
        self.out_dir = os.path.join(self.base, "out")
        self.json_path = os.path.join(self.out_dir, "simulation-data.json")

    def tearDown(self):
        self.remove_study(self.temp_fs)

    def test_sum_sims_error_names_burnin(self):
        run_cli(prep_cli.main, [
            "-e", ECOEVOLITY_DIR,
            "-c", os.path.join(self.base, "configs", SIM_CONFIG),
            "-s", NUM_SIMS,
            "-r", NUM_CHAINS,
            "-p", 2,
            "-b", 150,
            "--seed", SEED,
            "-o", self.out_dir,
            os.path.join(self.base, "configs", "exp.yml"),
        ])
        self.analyze(self.json_path)
        with self.assertRaises(errors.SimulationStudyError) as cm:
            run_cli(sum_cli.main, ["-p", 2, self.json_path])
        msg = str(cm.exception)
        self.assertRegex(msg, r"(?<![\d.])150(?![\d.])")
        self.assertRegex(msg, r"(?<![\d.])" + str(ROWS_PER_LOG) + r"(?![\d.])")
        self.assertIn("--burnin", msg)
        self.assertIn("pyco-eco-prep-sims", msg)
        self.assertFalse(os.path.exists(
            os.path.join(self.out_dir, "results-summary.tsv.gz")))


def is_singleton_pattern(pattern):
    """
    A pattern ([[k1, n1], [k2, n2], ...]) is a singleton if one gene copy
    differs from all the others.
    """
    k = sum(x[0] for x in pattern)
    n = sum(x[1] for x in pattern)
    return k == 1 or k == n - 1


@requires_ecoevolity
class SimcoevolityOptionsTestCase(StudyTestCase):
    """prep-sims runs simcoevolity with the options it is given."""

    def setUp(self):
        self.temp_fs, self.base = self.make_study()
        self.out_dir = os.path.join(self.base, "out")
        self.json_path = os.path.join(self.out_dir, "simulation-data.json")
        self.sim_files_dir = os.path.join(self.out_dir, "simulation-files")

    def tearDown(self):
        self.remove_study(self.temp_fs)

    def read_json(self):
        with open(self.json_path) as f:
            return json.load(f)

    def simulated_data_files(self, sim_data):
        paths = set()
        for _, _, rep_config in replicate_configs(sim_data, self.out_dir):
            paths.update(data_paths(rep_config))
        self.assertEqual(len(paths), NUM_SIMS * 3)
        return sorted(paths)

    def test_singleton_sample_probability(self):
        # nexus.yml's data have singleton patterns; the simulated data are
        # written as YAML allele counts (without --nexus)
        self.prep(self.base,
            extra_args = ("--singleton-sample-probability", "0"),
            infer_configs = ("exp.yml",),
            sim_config = "nexus.yml")
        d = self.read_json()
        self.assertEqual(d["simcoevolity_options"]["singleton_sample_probability"],
            0.0)
        for path in self.simulated_data_files(d):
            self.assertFalse(is_nexus(path))
            data = read_yaml(path)
            patterns = data["allele_count_patterns"]
            self.assertEqual(len(patterns), len(data["pattern_weights"]))
            self.assertGreater(len(patterns), 0)
            for p in patterns:
                self.assertFalse(is_singleton_pattern(p),
                    msg = f"{p} in {path}")

    def test_locus_size(self):
        self.prep(self.base,
            extra_args = ("--locus-size", "100",
                "--max-one-variable-site-per-locus"),
            infer_configs = ("exp.yml",),
            sim_config = "hyper-exp.yml")
        d = self.read_json()
        self.assertEqual(d["simcoevolity_options"]["locus_size"], 100)
        self.assertTrue(
            d["simcoevolity_options"]["max_one_variable_site_per_locus"])
        for path in self.simulated_data_files(d):
            data = read_yaml(path)
            num_sites = sum(data["pattern_weights"])
            self.assertGreater(num_sites, 0)
            self.assertLessEqual(num_sites,
                YAML_NUMBER_OF_SITES[data["population_labels"][0]] // 100)

    def test_missing_column_needs_relax_missing_sites(self):
        # missing.yml's comparison 1 has a column with no data
        with self.assertRaises(errors.PycoevolityError):
            self.prep(self.base,
                infer_configs = ("exp.yml",),
                sim_config = "missing.yml")
        self.assertFalse(os.path.exists(self.json_path))
        if os.path.isdir(self.sim_files_dir):
            self.assertEqual(os.listdir(self.sim_files_dir), [])

        self.prep(self.base,
            extra_args = ("--relax-missing-sites",),
            infer_configs = ("exp.yml",),
            sim_config = "missing.yml")
        d = self.read_json()
        self.assertTrue(d["simcoevolity_options"]["relax_missing_sites"])
        for path in self.simulated_data_files(d):
            data = read_yaml(path)
            # The column with no data is dropped from comparison 1
            expected = NEXUS_NUMBER_OF_SITES[data["population_labels"][0]]
            if data["population_labels"][0] == "c1sp1":
                expected -= 1
            self.assertEqual(sum(data["pattern_weights"]), expected)

    def test_append_reuses_options(self):
        self.prep(self.base,
            extra_args = ("--nexus", "--charsets",
                "--max-one-variable-site-per-locus"),
            infer_configs = ("nexus.yml", "exp.yml"),
            sim_config = "nexus.yml")
        before = self.read_json()
        run_cli(prep_cli.main, [
            "-e", ECOEVOLITY_DIR,
            "-s", 2,
            "-p", 1,
            "--seed", 999,
            "--append-to", self.json_path,
        ])
        after = self.read_json()
        self.assertEqual(after["seeds"], [SEED, 999])
        self.assertEqual(after["simcoevolity_options"],
            before["simcoevolity_options"])
        old = before["simulations"]["../configs/nexus.yml"]
        new = after["simulations"]["../configs/nexus.yml"]
        self.assertEqual(len(new), NUM_SIMS + 2)
        new_only = {"simulations": {"../configs/nexus.yml": {
            k: v for k, v in new.items() if k not in old}}}
        checked = 0
        for _, _, rep_config in replicate_configs(new_only, self.out_dir):
            for path in data_paths(rep_config):
                self.assertTrue(is_nexus(path), msg = path)
                nchar, _ = read_nexus_matrix(path)
                self.assertLessEqual(nchar, NEXUS_NUMBER_OF_LOCI)
                checked += 1
        self.assertEqual(checked, 2 * 2 * 3)


@requires_ecoevolity
class VetPriorRelaxTestCase(StudyTestCase):

    def setUp(self):
        self.temp_fs, self.base = self.make_study()
        self.out_dir = os.path.join(self.base, "vet")

    def tearDown(self):
        self.remove_study(self.temp_fs)

    def vet(self, *extra_args):
        return run_cli(vet_cli.main, [
            "-e", ECOEVOLITY_DIR,
            "-r", 2,
            "-p", 2,
            "--seed", 3,
            "--plot-ext", "png",
            "-o", self.out_dir,
            *extra_args,
            os.path.join(self.base, "configs", "missing.yml"),
        ])

    def test_missing_column_needs_relax_missing_sites(self):
        # ecoevolity reads the data even when ignoring them
        with self.assertRaises(errors.PycoevolityError):
            self.vet()
        self.vet("--relax-missing-sites")
        self.assertTrue(os.path.isfile(os.path.join(self.out_dir,
            "missing-prior-cmf-comparison-nevents.png")))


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

    def prep_argv(self, *args):
        return [*args, "-c", self.config, self.config]

    def test_max_one_variable_site_per_locus_needs_loci(self):
        self.assert_rejected(prep_cli.main,
            self.prep_argv("--max-one-variable-site-per-locus"))
        self.assert_rejected(prep_cli.main,
            self.prep_argv("--max-one-variable-site-per-locus",
                "--locus-size", 1))

    def test_singleton_sample_probability_range(self):
        for p in ("-0.1", "1.5", "2", "x", "nan", "inf"):
            with self.subTest(p = p):
                self.assert_rejected(prep_cli.main,
                    self.prep_argv("--singleton-sample-probability", p))

    def test_locus_size_must_be_positive(self):
        for n in ("0", "-1", "1.5"):
            with self.subTest(n = n):
                self.assert_rejected(prep_cli.main,
                    self.prep_argv("--locus-size", n))

    def test_number_of_prior_draws_is_removed(self):
        self.assert_rejected(prep_cli.main,
            self.prep_argv("--number-of-prior-draws", 10))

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


class PrepSimsOptionsTestCase(unittest.TestCase):
    """
    pyco-eco-prep-sims with `pycoevolity.ecoevolity.prepare_simulations`
    mocked (to record its arguments and return no simulations), so no
    programs are run. A fake (empty, executable) 'ecoevolity' is given with
    -e.
    """

    def setUp(self):
        self.temp_fs = TempFileSystem(
            parent = package_paths.test_path(),
            prefix = "PycoevolityTestTemp-")
        self.base = self.temp_fs.base_dir
        self.eco_dir = os.path.join(self.base, "bin")
        os.mkdir(self.eco_dir)
        exe = os.path.join(self.eco_dir, "ecoevolity")
        with open(exe, "w") as f:
            f.write("#!/bin/sh\nexit 1\n")
        os.chmod(exe, 0o755)
        self.out_dir = os.path.join(self.base, "out")
        self.json_path = os.path.join(self.out_dir, "simulation-data.json")
        self.sim_config = os.path.join(STUDY_DIR, "configs", "nexus.yml")
        self.infer_configs = [
            os.path.join(STUDY_DIR, "configs", c)
                for c in ("nexus.yml", "exp.yml")]

    def tearDown(self):
        StudyTestCase.remove_study(self.temp_fs)

    def run_prep(self, argv):
        with mock.patch("pycoevolity.ecoevolity.prepare_simulations",
                return_value = {}) as prep:
            run_cli(prep_cli.main, argv)
        self.assertEqual(prep.call_count, 1)
        return prep.call_args.kwargs

    def new_study(self, *extra_args):
        return self.run_prep([
            "-e", self.eco_dir,
            "-c", self.sim_config,
            "--seed", 5,
            "-o", self.out_dir,
            *extra_args,
            *self.infer_configs,
        ])

    def read_json(self):
        with open(self.json_path) as f:
            return json.load(f)

    def assert_simco_kwargs(self, kwargs, options):
        for key, kwarg in SIMCO_KWARGS.items():
            self.assertIn(kwarg, kwargs)
            if options[key] is None:
                self.assertIsNone(kwargs[kwarg], msg = kwarg)
            else:
                self.assertEqual(kwargs[kwarg], options[key], msg = kwarg)
                self.assertEqual(type(kwargs[kwarg]), type(options[key]),
                    msg = kwarg)

    def test_defaults(self):
        kwargs = self.new_study()
        self.assert_simco_kwargs(kwargs, DEFAULT_SIMCO_OPTIONS)
        d = self.read_json()
        self.assertEqual(d["simcoevolity_options"], DEFAULT_SIMCO_OPTIONS)
        self.assertNotIn("number_of_prior_draws", d)

    def test_each_option(self):
        cases = (
            (["--singleton-sample-probability", "0.25"],
                {"singleton_sample_probability": 0.25}),
            (["--singleton-sample-probability", "0"],
                {"singleton_sample_probability": 0.0}),
            (["--singleton-sample-probability", "1"],
                {"singleton_sample_probability": 1.0}),
            (["--locus-size", "50"], {"locus_size": 50}),
            (["--locus-size", "1"], {"locus_size": 1}),
            (["--charsets"], {"charsets": True}),
            (["--nexus"], {"nexus": True}),
            (["--relax-constant-sites"], {"relax_constant_sites": True}),
            (["--relax-missing-sites"], {"relax_missing_sites": True}),
            (["--relax-triallelic-sites"], {"relax_triallelic_sites": True}),
            (["--max-one-variable-site-per-locus", "--charsets"],
                {"max_one_variable_site_per_locus": True, "charsets": True}),
            (["--max-one-variable-site-per-locus", "--locus-size", "2"],
                {"max_one_variable_site_per_locus": True, "locus_size": 2}),
        )
        for args, changed in cases:
            with self.subTest(args = args):
                if os.path.exists(self.json_path):
                    os.remove(self.json_path)
                expected = dict(DEFAULT_SIMCO_OPTIONS)
                expected.update(changed)
                kwargs = self.new_study(*args)
                self.assert_simco_kwargs(kwargs, expected)
                d = self.read_json()
                self.assertEqual(d["simcoevolity_options"], expected)
                self.assertNotIn("number_of_prior_draws", d)

    def test_all_options(self):
        expected = {
            "singleton_sample_probability": 0.75,
            "locus_size": 100,
            "max_one_variable_site_per_locus": True,
            "charsets": True,
            "nexus": True,
            "relax_constant_sites": True,
            "relax_missing_sites": True,
            "relax_triallelic_sites": True,
        }
        kwargs = self.new_study(
            "--singleton-sample-probability", "0.75",
            "--locus-size", "100",
            "--max-one-variable-site-per-locus",
            "--charsets",
            "--nexus",
            "--relax-constant-sites",
            "--relax-missing-sites",
            "--relax-triallelic-sites",
        )
        self.assert_simco_kwargs(kwargs, expected)
        d = self.read_json()
        self.assertEqual(d["simcoevolity_options"], expected)
        # The other settings are recorded as before
        self.assertEqual(d["seeds"], [5])
        self.assertEqual(d["number_of_chains"], 2)
        self.assertEqual(d["burnin"], 101)
        self.assertEqual(d["simulations"], {})

    def make_previous_study(self, simco_options = "default",
            simulations = None, **extra):
        """
        Write a hand-made simulation-data file (and empty simulation-files
        directory) as an earlier run would have.
        """
        os.makedirs(os.path.join(self.out_dir, "simulation-files"),
            exist_ok = True)
        d = {
            "seeds": [5],
            "simulation_configs": [
                os.path.relpath(self.sim_config, self.out_dir)],
            "inference_configs": [
                os.path.relpath(p, self.out_dir) for p in self.infer_configs],
            "number_of_chains": 3,
            "burnin": 7,
            "simulation_files_dir": "simulation-files",
            "simulations": simulations if simulations is not None else {},
        }
        if simco_options == "default":
            d["simcoevolity_options"] = dict(DEFAULT_SIMCO_OPTIONS)
        elif simco_options is not None:
            d["simcoevolity_options"] = simco_options
        d.update(extra)
        with open(self.json_path, "w") as f:
            json.dump(d, f, indent = 4)
        return d

    def append(self, *extra_args):
        return self.run_prep([
            "-e", self.eco_dir,
            "--seed", 6,
            *extra_args,
            "--append-to", self.json_path,
        ])

    def test_append_uses_recorded_options(self):
        options = {
            "singleton_sample_probability": 0.5,
            "locus_size": 20,
            "max_one_variable_site_per_locus": True,
            "charsets": False,
            "nexus": True,
            "relax_constant_sites": True,
            "relax_missing_sites": False,
            "relax_triallelic_sites": True,
        }
        sims = new_format_simulations(
            os.path.relpath(self.sim_config, self.out_dir))
        self.make_previous_study(simco_options = options, simulations = sims)
        kwargs = self.append("-s", 3, "-p", 2)
        self.assert_simco_kwargs(kwargs, options)
        self.assertEqual(kwargs["number_of_sims"], 3)
        self.assertEqual(kwargs["number_of_procs"], 2)
        self.assertEqual(kwargs["number_of_chains"], 3)
        d = self.read_json()
        self.assertEqual(d["seeds"], [5, 6])
        self.assertEqual(d["simcoevolity_options"], options)
        self.assertEqual(d["burnin"], 7)
        # The previous simulations are kept as they were
        self.assertEqual(d["simulations"], sims)

    # A file without "simcoevolity_options" (or with only some of the
    # options) was written before the format of the simulation data changed
    # (see OldFormatTestCase); the defaults are no longer filled in.

    def assert_append_rejected(self, args, offending):
        """
        `offending`: for each offending option, the strings any one of which
        names it in the error message.
        """
        self.make_previous_study()
        with open(self.json_path) as f:
            before = f.read()
        sim_files_dir = os.path.join(self.out_dir, "simulation-files")
        files_before = sorted(os.listdir(sim_files_dir))
        out_files_before = sorted(os.listdir(self.out_dir))
        err = io.StringIO()
        with mock.patch("pycoevolity.ecoevolity.prepare_simulations",
                return_value = {}) as prep:
            with contextlib.redirect_stderr(err), \
                    contextlib.redirect_stdout(io.StringIO()):
                with self.assertRaises(SystemExit) as cm:
                    prep_cli.main([str(a) for a in [
                        "-e", self.eco_dir,
                        "--seed", 6,
                        *args,
                        "--append-to", self.json_path,
                    ]])
        self.assertEqual(cm.exception.code, 2)
        self.assertEqual(prep.call_count, 0)
        msg = err.getvalue()
        self.assertIn("--append-to", msg)
        for names in offending:
            self.assertTrue(
                any(re.search(r"(?<![\w-])" + re.escape(n) + r"(?![\w-])", msg)
                    for n in names),
                msg = f"none of {names} in error message:\n{msg}")
        with open(self.json_path) as f:
            self.assertEqual(f.read(), before)
        self.assertEqual(sorted(os.listdir(sim_files_dir)), files_before)
        self.assertEqual(sorted(os.listdir(self.out_dir)), out_files_before)
        return msg

    def test_append_with_inference_configs_is_error(self):
        self.assert_append_rejected(self.infer_configs,
            [("ECOEVOLITY-CONFIG-PATH", "config_paths")])

    def test_append_with_unused_options_is_error(self):
        cases = (
            (["-c", self.sim_config], ("-c", "--sim-config")),
            (["--sim-config", self.sim_config], ("-c", "--sim-config")),
            (["-r", 3], ("-r", "--number-of-chains")),
            # The default value
            (["-r", 2], ("-r", "--number-of-chains")),
            (["--number-of-chains", 2], ("-r", "--number-of-chains")),
            (["-b", 10], ("-b", "--burnin")),
            # The default value
            (["-b", 101], ("-b", "--burnin")),
            (["-o", os.path.join(self.base, "new-out")],
                ("-o", "--output-dir")),
        )
        for args, names in cases:
            with self.subTest(args = args):
                self.assert_append_rejected(args, [names])
                shutil.rmtree(self.out_dir)

    def test_append_with_simcoevolity_options_is_error(self):
        for opt, opt_args in SIMCO_OPTION_ARGS.items():
            with self.subTest(option = opt):
                self.assert_append_rejected([opt, *opt_args], [(opt,)])
                shutil.rmtree(self.out_dir)
        # Values equal to the defaults are rejected too
        for args in (["--singleton-sample-probability", "1"],
                ["--locus-size", "1"]):
            with self.subTest(args = args):
                self.assert_append_rejected(args, [(args[0],)])
                shutil.rmtree(self.out_dir)

    def test_append_with_several_unused_options_names_all(self):
        self.assert_append_rejected(
            [
                "-r", 2,
                "-b", 3,
                "--nexus",
                "--locus-size", 4,
                "-c", self.sim_config,
                *self.infer_configs,
            ],
            [
                ("-r", "--number-of-chains"),
                ("-b", "--burnin"),
                ("--nexus",),
                ("--locus-size",),
                ("-c", "--sim-config"),
                ("ECOEVOLITY-CONFIG-PATH", "config_paths"),
            ])

    def test_append_allowed_options(self):
        self.make_previous_study()
        kwargs = self.append(
            "-s", 7,
            "-p", 3,
            "--number-of-sims", 7,
            "--number-of-procs", 3,
            "--ecoevolity-dir", self.eco_dir,
        )
        self.assertEqual(kwargs["number_of_sims"], 7)
        self.assertEqual(kwargs["number_of_procs"], 3)
        self.assertEqual(kwargs["eco_exe_dir"], self.eco_dir)
        self.assertEqual(self.read_json()["seeds"], [5, 6])

    def test_help_shows_defaults(self):
        out = io.StringIO()
        with contextlib.redirect_stdout(out), \
                contextlib.redirect_stderr(io.StringIO()):
            with self.assertRaises(SystemExit) as cm:
                prep_cli.main(["--help"])
        self.assertEqual(cm.exception.code, 0)
        help_text = out.getvalue()
        # The help of each option, from its line to the next option's
        for opt, default in (("-s", "100"), ("-r", "2"), ("-p", "4"),
                ("-b", "101")):
            with self.subTest(option = opt):
                m = re.search(
                    r"^  " + re.escape(opt) + r"[ ,].*?(?=^  -|^\S|\Z)",
                    help_text, flags = re.MULTILINE | re.DOTALL)
                self.assertIsNotNone(m, msg = help_text)
                block = m.group(0)
                self.assertIn("default", block.lower())
                self.assertRegex(block, r"(?<![\d.])" + default + r"(?!\d)")
                # Not the placeholder of an option whose default is filled
                # in after parsing
                self.assertNotIn("default: None", block)
        self.assertNotIn("--number-of-prior-draws", help_text)
        for opt in SIMCO_OPTION_ARGS:
            self.assertIn(opt, help_text)

    def test_vet_prior_relax_options(self):
        class Stop(Exception):
            pass
        config = os.path.join(STUDY_DIR, "configs", "missing.yml")
        cases = (
            ([], (False, False, False)),
            (["--relax-constant-sites"], (True, False, False)),
            (["--relax-missing-sites"], (False, True, False)),
            (["--relax-triallelic-sites"], (False, False, True)),
            (["--relax-constant-sites", "--relax-missing-sites",
                "--relax-triallelic-sites"], (True, True, True)),
        )
        for args, expected in cases:
            with self.subTest(args = args):
                with mock.patch(
                        "pycoevolity.ecoevolity.collect_prior_samples",
                        side_effect = Stop) as collect:
                    with self.assertRaises(Stop):
                        run_cli(vet_cli.main, [
                            "-e", self.eco_dir,
                            "-o", os.path.join(self.base, "vet"),
                            "--seed", 3,
                            *args,
                            config,
                        ])
                kwargs = collect.call_args.kwargs
                self.assertEqual(
                    (
                        kwargs.get("relax_constant_sites", False),
                        kwargs.get("relax_missing_sites", False),
                        kwargs.get("relax_triallelic_sites", False),
                    ),
                    expected)


class OldFormatTestCase(unittest.TestCase):
    """
    Simulation-data files written before the numbers of variable sites were
    recorded with their population labels (each replicate has
    "numbers_of_variable_sites") are rejected by pyco-eco-analyze-sims,
    pyco-eco-sum-sims, and pyco-eco-prep-sims --append-to before anything is
    run or written. A fake (exits with 1) 'ecoevolity' is given with -e; the
    functions that would run programs are mocked to check they are not
    called.
    """

    def setUp(self):
        self.temp_fs = TempFileSystem(
            parent = package_paths.test_path(),
            prefix = "PycoevolityTestTemp-")
        self.base = self.temp_fs.base_dir
        self.eco_dir = os.path.join(self.base, "bin")
        os.mkdir(self.eco_dir)
        exe = os.path.join(self.eco_dir, "ecoevolity")
        with open(exe, "w") as f:
            f.write("#!/bin/sh\nexit 1\n")
        os.chmod(exe, 0o755)
        self.out_dir = os.path.join(self.base, "out")
        self.sim_files_dir = os.path.join(self.out_dir, "simulation-files")
        os.makedirs(self.sim_files_dir)
        self.json_path = os.path.join(self.out_dir, "simulation-data.json")

    def tearDown(self):
        StudyTestCase.remove_study(self.temp_fs)

    def write_old_study(self, with_simco_options = True):
        sim_config = os.path.relpath(
            os.path.join(STUDY_DIR, "configs", "nexus.yml"), self.out_dir)
        infer_configs = [os.path.relpath(
            os.path.join(STUDY_DIR, "configs", c), self.out_dir)
            for c in ("nexus.yml", "exp.yml")]
        d = {
            "seeds": [5],
            "simulation_configs": [sim_config],
            "inference_configs": infer_configs,
            "number_of_chains": 2,
            "burnin": 7,
            "simulation_files_dir": "simulation-files",
            "simulations": old_format_simulations(sim_config),
        }
        if with_simco_options:
            d["simcoevolity_options"] = dict(DEFAULT_SIMCO_OPTIONS)
        # Not indented as the tools write it, so a rewrite would show
        with open(self.json_path, "w") as f:
            json.dump(d, f)
        with open(self.json_path, "rb") as f:
            self.json_before = f.read()
        self.files_before = {
            d: sorted(os.listdir(d))
                for d in (self.out_dir, self.sim_files_dir)}

    def assert_rejected(self, main, argv):
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            with self.assertRaises(errors.SimulationStudyError) as cm:
                main([str(a) for a in argv])
        msg = str(cm.exception)
        self.assertIn(self.json_path, msg)
        self.assertIn("pyco-eco-prep-sims", msg)
        with open(self.json_path, "rb") as f:
            self.assertEqual(f.read(), self.json_before)
        for d, files in self.files_before.items():
            self.assertEqual(sorted(os.listdir(d)), files)
        return msg

    def test_analyze_sims(self):
        self.write_old_study()
        with mock.patch("pycoevolity.ecoevolity.run_analyses_on_sims",
                    return_value = 0) as run_analyses, \
                mock.patch("pycoevolity.ecoevolity.run_ecoevolity") as run_eco:
            self.assert_rejected(analyze_cli.main,
                ["-e", self.eco_dir, "-p", 1, self.json_path])
        self.assertEqual(run_analyses.call_count, 0)
        self.assertEqual(run_eco.call_count, 0)

    def test_sum_sims(self):
        self.write_old_study()
        with mock.patch("pycoevolity.ecoevolity.parse_sim_rep_results") as parse:
            self.assert_rejected(sum_cli.main, ["-p", 1, self.json_path])
        self.assertEqual(parse.call_count, 0)
        self.assertFalse(os.path.exists(
            os.path.join(self.out_dir, "results-summary.tsv.gz")))

    def test_parse_sim_results(self):
        self.write_old_study()
        with self.assertRaises(errors.SimulationStudyError) as cm:
            pycoevolity.ecoevolity.parse_sim_results(self.json_path)
        self.assertIn(self.json_path, str(cm.exception))
        self.assertIn("pyco-eco-prep-sims", str(cm.exception))

    def test_prep_sims_append_to(self):
        for with_simco_options in (True, False):
            with self.subTest(with_simco_options = with_simco_options):
                self.write_old_study(with_simco_options = with_simco_options)
                with mock.patch("pycoevolity.ecoevolity.prepare_simulations",
                        return_value = {}) as prep:
                    self.assert_rejected(prep_cli.main, [
                        "-e", self.eco_dir,
                        "--seed", 6,
                        "-s", 2,
                        "--append-to", self.json_path,
                    ])
                self.assertEqual(prep.call_count, 0)

    def test_new_format_is_accepted_by_analyze_sims(self):
        # The same file in the new format gets to running the analyses
        self.write_old_study()
        with open(self.json_path) as f:
            d = json.load(f)
        sim_config = d["simulation_configs"][0]
        d["simulations"] = hand_made_simulations(sim_config,
            infer_configs = d["inference_configs"])
        with open(self.json_path, "w") as f:
            json.dump(d, f)
        with mock.patch("pycoevolity.ecoevolity.run_analyses_on_sims",
                return_value = 0) as run_analyses:
            run_cli(analyze_cli.main,
                ["-e", self.eco_dir, "-p", 1, self.json_path])
        self.assertEqual(run_analyses.call_count, 1)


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
