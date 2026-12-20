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
-   a copy of exp.yml with its comparisons in the order 3, 1, 2 and another
    mean of the event-time prior (exp-reordered.yml; another model, so that
    analyses of exp.yml and exp-reordered.yml are not identical).

The tests copy the configs and data into a temporary directory and write a
study file (study.yml) next to them, whose configs are 'configs/<name>.yml'
(see `write_study`).

Some tests of pyco-eco-prep-sims's options mock
`pycoevolity.ecoevolity.prepare_simulations` and run no programs.

Tests that run ecoevolity's programs are skipped if they are not found (see
test/support/ecoevolity_utils.py). Expected values are read directly from
the files the programs write (true values and state logs) and from the
study files the tests write, not computed with pycoevolity.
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
import warnings

import yaml
import pandas as pd
import matplotlib
import matplotlib.collections
import scipy.stats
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

# The simcoevolity options that pyco-eco-prep-sims had before the study
# file, with example arguments; they are no longer options of the tool
REMOVED_SIMCO_OPTION_ARGS = {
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

def run_cli_error(main, argv):
    """
    Run a CLI `main` that should report an error: check that it exits with
    status 1 after writing an "ERROR:" message (and no traceback) to stderr,
    and return the message (stderr).
    """
    handlers = {s: signal.getsignal(s) for s in (signal.SIGINT, signal.SIGTERM)}
    out, err = io.StringIO(), io.StringIO()
    try:
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            main([str(a) for a in argv])
    except SystemExit as e:
        if e.code != 1:
            raise AssertionError(f"exit status {e.code!r}, not 1")
        msg = err.getvalue()
        if "ERROR:" not in msg:
            raise AssertionError(f"no ERROR: message in stderr: {msg!r}")
        if "Traceback" in msg:
            raise AssertionError(f"traceback in stderr: {msg!r}")
        return msg
    finally:
        for s, h in handlers.items():
            signal.signal(s, h)
    raise AssertionError("the tool did not exit with an error")

def read_table(path, skip_rows = 0):
    """Read a (possibly gzipped) tab-delimited file as a list of dicts."""
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as f:
        rows = list(csv.DictReader(f, delimiter = "\t"))
    return rows[skip_rows:]

def chain_paths(sim_data):
    """All (simulation name, true values path, analysis name, seed, chain)."""
    for sim_name, sims in sim_data["simulations"].items():
        for true_path, rep in sims.items():
            for analysis_name, analysis in rep["analyses"].items():
                for seed, chain in analysis["chains"].items():
                    yield sim_name, true_path, analysis_name, seed, chain


# Study files

def sim_entry(name, config, label = None, **options):
    """A simulation of a study file (config: a file in configs/)."""
    entry = {"name": name, "config": f"configs/{config}"}
    if label is not None:
        entry["label"] = label
    if options:
        entry["simcoevolity_options"] = options
    return entry

def analysis_entry(name, config, label = None, data = None):
    """An analysis of a study file (config: a file in configs/)."""
    entry = {"name": name, "config": f"configs/{config}"}
    if label is not None:
        entry["label"] = label
    if data is not None:
        entry["data"] = data
    return entry

def write_study(path, simulations, analyses, number_of_chains = NUM_CHAINS,
        burnin = BURNIN):
    study = {
        "simulations": list(simulations),
        "analyses": list(analyses),
        "number_of_chains": number_of_chains,
        "burnin": burnin,
    }
    with open(path, "w") as f:
        yaml.safe_dump(study, f, sort_keys = False)
    return path

def expected_study(simulations, analyses, number_of_chains = NUM_CHAINS,
        burnin = BURNIN, config_dir = "../configs"):
    """
    The "study" entry of the simulation-data file for a study file written
    by `write_study`: defaults filled in, and configs relative to the JSON
    file's directory (`config_dir`).
    """
    def config(entry):
        return f"{config_dir}/{os.path.basename(entry['config'])}"
    sims = []
    for e in simulations:
        options = dict(DEFAULT_SIMCO_OPTIONS)
        options.update(e.get("simcoevolity_options", {}))
        sims.append({
            "name": e["name"],
            "label": e.get("label", e["name"]),
            "config": config(e),
            "simcoevolity_options": options,
        })
    return {
        "simulations": sims,
        "analyses": [{
                "name": e["name"],
                "label": e.get("label", e["name"]),
                "config": config(e),
                "data": e.get("data", "as_simulated"),
            } for e in analyses],
        "number_of_chains": number_of_chains,
        "burnin": burnin,
    }


SIMULATIONS = (sim_entry("hyper", "hyper-exp.yml", label = "Hyper sim"),)
ANALYSES = (
    analysis_entry("hyper", "hyper-exp.yml", label = "Hyper-exp"),
    analysis_entry("exp", "exp.yml", label = "Exp"),
)
ANALYSIS_LABELS = {"hyper": "Hyper-exp", "exp": "Exp"}


# Hand-made simulation-data files

def hand_made_simulations(sim_name = "sim", analysis_names = ("exp",),
        variable_sites = (None, None)):
    """
    The "simulations" of a hand-made simulation-data file: two replicates of
    simulation `sim_name`, each analyzed (with two chains, not run) by each
    of `analysis_names`. Every analysis of replicate i has "variable_sites"
    set to `variable_sites[i]`.
    """
    reps = {}
    for i, vs in enumerate(variable_sites):
        tv = f"simulation-files/seed-5-simcoevolity-sim-{i}-true-values.txt.gz"
        analyses = {}
        for j, name in enumerate(analysis_names):
            analyses[name] = {
                "replicate_inference_config":
                    f"simulation-files/seed-5-simcoevolity-sim-{i}-config-{name}.yml",
                "variable_sites": vs,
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
        reps[tv] = {"analyses": analyses}
    return {sim_name: reps}

def new_format_simulations(sim_name, analysis_names = ("exp",)):
    return hand_made_simulations(sim_name, analysis_names = analysis_names,
        variable_sites = (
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

def old_format_simulations(sim_config, infer_configs,
        variable_sites_key = "variable_sites",
        variable_sites = (None, None)):
    """
    The "simulations" as written before the study file: keyed by config
    paths, with the variable sites of each data set (`variable_sites_key`:
    "variable_sites", or "numbers_of_variable_sites" as written before the
    counts were recorded with labels).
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
    def study_path(cls, base):
        return os.path.join(base, "study.yml")

    @classmethod
    def prep(cls, base, simulations = SIMULATIONS, analyses = ANALYSES,
            number_of_chains = NUM_CHAINS, burnin = BURNIN, extra_args = ()):
        """Write the study file (base/study.yml) and run prep-sims."""
        study_path = write_study(cls.study_path(base), simulations, analyses,
            number_of_chains = number_of_chains, burnin = burnin)
        return run_cli(prep_cli.main, [
            "-e", ECOEVOLITY_DIR,
            "-s", NUM_SIMS,
            "-p", 2,
            "--seed", SEED,
            "-o", os.path.join(base, "out"),
            *extra_args,
            study_path,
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
        self.assertEqual(d["study"], expected_study(SIMULATIONS, ANALYSES))
        self.assertEqual(d["simulation_files_dir"], "simulation-files")
        for key in ("simulation_configs", "inference_configs",
                "number_of_chains", "burnin", "simcoevolity_options",
                "number_of_prior_draws"):
            self.assertNotIn(key, d)

    def test_json_simulations(self):
        sims = self.sim_data["simulations"]
        self.assertEqual(list(sims), ["hyper"])
        reps = sims["hyper"]
        self.assertEqual(len(reps), NUM_SIMS)
        for true_path, rep in reps.items():
            m = re.match(
                r"^simulation-files/(seed-\d+-simcoevolity-sim-\d+)-true-values\.txt\.gz$",
                true_path)
            self.assertIsNotNone(m, msg = true_path)
            self.assertTrue(os.path.isfile(self.resolve(true_path)))
            self.assertNotIn("variable_sites", rep)
            self.assertNotIn("numbers_of_variable_sites", rep)
            self.assertEqual(sorted(rep["analyses"]), ["exp", "hyper"])
            counts = []
            for name, analysis in rep["analyses"].items():
                # Named '<simcoevolity config prefix>-<analysis name>.yml'
                self.assertEqual(analysis["replicate_inference_config"],
                    f"simulation-files/{m.group(1)}-config-{name}.yml")
                self.assertTrue(os.path.isfile(
                    self.resolve(analysis["replicate_inference_config"])))
                # One entry per comparison, with its population labels (as
                # ecoevolity printed them)
                vs = analysis["variable_sites"]
                self.assertIsInstance(vs, list)
                self.assertEqual(len(vs), 3)
                for entry in vs:
                    self.assertEqual(set(entry),
                        {"population_labels", "number_of_variable_sites"})
                    self.assertIsInstance(entry["number_of_variable_sites"], int)
                self.assertEqual(
                    {frozenset(e["population_labels"]) for e in vs},
                    {frozenset(l) for l in STUDY_LABELS})
                counts.append({frozenset(e["population_labels"]):
                    e["number_of_variable_sites"] for e in vs})
                self.assertEqual(len(analysis["chains"]), NUM_CHAINS)
                for chain in analysis["chains"].values():
                    self.assertTrue(chain["state_log_path"].endswith(".log.gz"))
                    self.assertTrue(os.path.isfile(
                        self.resolve(chain["state_log_path"])))
                    self.assertIsInstance(chain["run_time"], int)
                    self.assertEqual(
                        len(read_table(self.resolve(chain["state_log_path"]))),
                        ROWS_PER_LOG)
            # Both analyses analyze all the sites of the same data
            self.assertEqual(counts[0], counts[1])

    def test_chain_seeds_are_unique(self):
        seeds = [s for _, _, _, s, _ in chain_paths(self.sim_data)]
        self.assertEqual(len(seeds), NUM_SIMS * len(ANALYSES) * NUM_CHAINS)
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
        self.assertEqual(len(df), NUM_SIMS * len(ANALYSES))
        self.assertNotIn("simulation_config", df.columns)
        self.assertNotIn("inference_config", df.columns)
        # The labels of the study file
        self.assertEqual(set(df["simulation"]), {"Hyper sim"})
        self.assertEqual(sorted(df["analysis"]),
            sorted(["Hyper-exp", "Exp"] * NUM_SIMS))
        self.assertEqual(set(df["sample_size"]),
            {NUM_CHAINS * (ROWS_PER_LOG - BURNIN)})

    def test_summary_values_match_output_files(self):
        df = self.summary_rows()
        checked = 0
        for _, true_path, name, _, _ in chain_paths(self.sim_data):
            m = re.search(r"seed-(\d+)-simcoevolity-sim-(\d+)-", true_path)
            sim_id = f"{m.group(1)}-{m.group(2)}"
            rows = df[(df["simulation_id"] == sim_id) &
                (df["analysis"] == ANALYSIS_LABELS[name])]
            self.assertEqual(len(rows), 1)
            row = rows.iloc[0]
            true_values = read_table(self.resolve(true_path))[0]
            self.assertEqual(row["true_model"], ",".join(
                true_values[f"root_height_index_{l}"] for l in COMP_LABELS))
            self.assertEqual(row["true_num_events"],
                int(true_values["number_of_events"]))
            analysis = (self.sim_data["simulations"]["hyper"][true_path]
                ["analyses"][name])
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
            vs = analysis["variable_sites"]
            for l in COMP_LABELS:
                entries = [e for e in vs if l in e["population_labels"]]
                self.assertEqual(len(entries), 1)
                self.assertEqual(row[f"n_var_sites_{l}"],
                    entries[0]["number_of_variable_sites"])
            checked += 1
        self.assertEqual(checked, NUM_SIMS * len(ANALYSES) * NUM_CHAINS)

    EXPECTED_PLOTS = [
        "nevents-heatmap-grid",
        "nevents-error-scatter-grid",
        "true-model-prob-violin-grid",
        "true-model-rank-sum-violin-grid",
        "map-nevents-abs-error-violin-grid",
        "true-nevents-prob-violin-grid",
        "true-nevents-rank-sum-violin-grid",
        "map-model-distance-violin-grid",
    ] + [f"{p}-{s}" for p in ("concentration", "root_height",
            "pop_size_root", "time_prior_parameter_0")
        for s in ("scatter-grid", "error-scatter-grid")]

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
        self.assertGreater(len(violin_grid.call_args_list), 0)
        for call in violin_grid.call_args_list:
            self.assertEqual(call.kwargs["plot_label_template"],
                "Simulation: {col_name}")
            # One plot per simulation, with a violin per analysis, labeled
            # with the study file's labels
            data = call.kwargs["data"]
            self.assertEqual(set(data[call.kwargs["plot_col"]]), {"Hyper sim"})
            self.assertEqual(set(data[call.kwargs["categorical_col"]]),
                {"Hyper-exp", "Exp"})
        self.assertEqual(
            sorted(os.listdir(plot_dir)),
            sorted(f"{e}.png" for e in self.EXPECTED_PLOTS))

    def test_viz_label_options_take_study_labels(self):
        # --order and -c/--comparison take the labels of the study file
        plot_dir = os.path.join(self.base, "plots-labels")
        real_violin_grid = pycoevolity.plotting.plot_violin_grid
        with mock.patch("pycoevolity.plotting.plot_violin_grid",
                wraps = real_violin_grid) as violin_grid:
            _, err = run_cli(viz_cli.main, [
                "--output-dir", plot_dir,
                "--plot-ext", "png",
                "--order", "Exp; Hyper-exp; Hyper sim",
                "-c", "Exp", "Hyper-exp",
                self.summary_path,
            ])
        # Labels that do not match a violin are skipped with a warning
        self.assertNotIn("not present", err)
        self.assertGreater(len(violin_grid.call_args_list), 0)
        for call in violin_grid.call_args_list:
            self.assertEqual(list(call.kwargs["ordered_labels"]),
                ["Exp", "Hyper-exp", "Hyper sim"])
            self.assertEqual([list(c) for c in call.kwargs["comparisons"]],
                [["Exp", "Hyper-exp"]])
        self.assertEqual(
            sorted(os.listdir(plot_dir)),
            sorted(f"{e}.png" for e in self.EXPECTED_PLOTS))

    def test_viz_unknown_order_label_is_an_error(self):
        # A label that is not a simulation or analysis label (here, a
        # misspelled analysis label) is an error that names it and lists the
        # labels; no plots are written
        plot_dir = os.path.join(self.base, "plots-unknown")
        with self.assertRaises(SystemExit) as cm:
            run_cli(viz_cli.main, [
                "-o", plot_dir,
                "--plot-ext", "png",
                "--order", "Exp; Hyper exp; Hyper sim",
                self.summary_path,
            ])
        self.assertEqual(cm.exception.code, 1)
        self.assertFalse(os.path.exists(plot_dir) and os.listdir(plot_dir))

    def test_viz_unknown_order_label_message(self):
        err = io.StringIO()
        with contextlib.redirect_stdout(io.StringIO()), \
                contextlib.redirect_stderr(err):
            with self.assertRaises(SystemExit):
                viz_cli.main([
                    "-o", os.path.join(self.base, "plots-msg"),
                    "--order", "Exp; Hyper exp; Hyper sim",
                    self.summary_path,
                ])
        msg = err.getvalue()
        self.assertIn("ERROR:", msg)
        self.assertIn("--order", msg)
        self.assertNotIn("config-label-order", msg)
        self.assertIn("'Hyper exp'", msg)
        self.assertNotIn("'Exp', 'Hyper exp'", msg)
        self.assertIn("The simulation labels are: 'Hyper sim'", msg)
        self.assertIn("'Exp'", msg.split("The analysis labels are:")[1])
        self.assertIn("'Hyper-exp'", msg.split("The analysis labels are:")[1])

    def test_viz_unknown_comparison_label_is_an_error(self):
        # A label given to -c that is not an analysis label (here, a
        # simulation label and a misspelled analysis label) is an error that
        # names them and lists the analysis labels; no plots are written
        plot_dir = os.path.join(self.base, "plots-unknown-comparison")
        msg = run_cli_error(viz_cli.main, [
            "--output-dir", plot_dir,
            "--plot-ext", "png",
            "-c", "Exp", "Hyper sim",
            "-c", "Exp", "Hyper exp",
            self.summary_path,
        ])
        self.assertIn("-c/--comparison", msg)
        self.assertIn("'Hyper sim', 'Hyper exp'", msg)
        analysis_part = msg.split("The analysis labels are:")[1]
        self.assertIn("'Exp'", analysis_part)
        self.assertIn("'Hyper-exp'", analysis_part)
        self.assertFalse(os.path.exists(plot_dir) and os.listdir(plot_dir))

    def test_viz_order_of_analyses_only(self):
        # Listing only analysis labels orders the columns and keeps the
        # simulations (rows) in their default order
        plot_dir = os.path.join(self.base, "plots-analyses-only")
        real_heatmap_grid = pycoevolity.plotting.plot_nevents_heatmap_grid
        grids = []
        def heatmap_grid(*args, **kwargs):
            grid = real_heatmap_grid(*args, **kwargs)
            grids.append(grid)
            return grid
        with mock.patch("pycoevolity.plotting.plot_nevents_heatmap_grid",
                side_effect = heatmap_grid):
            run_cli(viz_cli.main, [
                "--output-dir", plot_dir,
                "--plot-ext", "png",
                "--order", "Hyper-exp; Exp",
                self.summary_path,
            ])
        self.assertEqual(len(grids), 1)
        self.assertEqual(list(grids[0].row_names), ["Hyper sim"])
        self.assertEqual(list(grids[0].col_names), ["Hyper-exp", "Exp"])
        self.assertEqual(
            sorted(os.listdir(plot_dir)),
            sorted(f"{e}.png" for e in self.EXPECTED_PLOTS))

    def test_viz_has_no_tight_layout_warnings(self):
        plot_dir = os.path.join(self.base, "plots-warnings")
        with warnings.catch_warnings(record = True) as caught:
            warnings.simplefilter("always")
            run_cli(viz_cli.main, [
                "--output-dir", plot_dir,
                "--plot-ext", "png",
                self.summary_path,
            ])
        messages = [str(w.message) for w in caught]
        self.assertFalse([m for m in messages if "tight_layout" in m],
                messages)

    def test_viz_short_output_dir(self):
        # -o/--output-dir is the directory of the plots
        plot_dir = os.path.join(self.base, "plots-short-o")
        run_cli(viz_cli.main, [
            "-o", plot_dir,
            "--plot-ext", "png",
            self.summary_path,
        ])
        self.assertEqual(
            sorted(os.listdir(plot_dir)),
            sorted(f"{e}.png" for e in self.EXPECTED_PLOTS))

    def heatmap_cell_counts(self, extra_args, plot_dir):
        """
        Run viz-sims and return, for each plot of the number-of-events heat
        map, the numbers written in its cells (texts that are only a
        number).
        """
        real_heatmap_grid = pycoevolity.plotting.plot_nevents_heatmap_grid
        grids = []
        def heatmap_grid(*args, **kwargs):
            grid = real_heatmap_grid(*args, **kwargs)
            grids.append(grid)
            return grid
        with mock.patch("pycoevolity.plotting.plot_nevents_heatmap_grid",
                side_effect = heatmap_grid):
            run_cli(viz_cli.main, [
                "-o", plot_dir,
                "--plot-ext", "png",
                *extra_args,
                self.summary_path,
            ])
        self.assertEqual(len(grids), 1)
        counts = []
        for ax in grids[0].axes.flat:
            numbers = []
            for text in ax.texts:
                try:
                    numbers.append(float(text.get_text()))
                except ValueError:
                    pass
            counts.append(numbers)
        return counts

    def test_viz_heatmap_counts_hidden_by_default(self):
        counts = self.heatmap_cell_counts([],
            os.path.join(self.base, "plots-no-counts"))
        self.assertEqual(len(counts), len(ANALYSES))
        for numbers in counts:
            self.assertEqual(numbers, [])

    def test_viz_heatmap_counts_flag(self):
        # With --heatmap-counts, each cell shows its count; each analysis's
        # counts add up to the number of simulated data sets
        counts = self.heatmap_cell_counts(["--heatmap-counts"],
            os.path.join(self.base, "plots-counts"))
        self.assertEqual(len(counts), len(ANALYSES))
        for numbers in counts:
            self.assertGreater(len(numbers), 0)
            self.assertEqual(sum(numbers), NUM_SIMS)
            # Empty cells are left blank
            self.assertNotIn(0.0, numbers)

    def test_viz_help_has_no_config_label_file(self):
        out = io.StringIO()
        with contextlib.redirect_stdout(out), \
                contextlib.redirect_stderr(io.StringIO()):
            with self.assertRaises(SystemExit):
                viz_cli.main(["--help"])
        help_text = re.sub(r"\s+", " ", out.getvalue())
        self.assertNotIn("config-label-file", help_text)
        self.assertNotIn("simulation_config", help_text)
        self.assertNotIn("inference_config", help_text)


@requires_ecoevolity
class ReportedPathsTestCase(StudyTestCase):
    """
    The tools report paths as they were given (relative paths stay
    relative), and the ecoevolity programs as given with -e, or as found on
    the PATH.
    """

    def setUp(self):
        self.temp_fs, self.base = self.make_study()
        self.addCleanup(self.remove_study, self.temp_fs)
        cwd = os.getcwd()
        os.chdir(self.base)
        self.addCleanup(os.chdir, cwd)
        write_study("study.yml", SIMULATIONS, ANALYSES)

    def test_relative_paths(self):
        prep_out, _ = run_cli(prep_cli.main, ["-e", ECOEVOLITY_DIR,
            "-s", NUM_SIMS, "-p", 2, "--seed", SEED, "-o", "out",
            "study.yml"])
        self.assertIn(f"Using ecoevolity programs in '{ECOEVOLITY_DIR}'\n",
            prep_out)
        self.assertIn("Simulation data written to 'out/simulation-data.json'\n",
            prep_out)
        self.assertIn("Simulation files output in 'out/simulation-files'\n",
            prep_out)

        analyze_out, _ = run_cli(analyze_cli.main, ["-e", ECOEVOLITY_DIR,
            "-p", 4, "out/simulation-data.json"])
        self.assertIn("Analysis data written to 'out/simulation-data.json'\n",
            analyze_out)
        self.assertIn("Analysis files output in 'out/simulation-files'\n",
            analyze_out)

        append_out, _ = run_cli(prep_cli.main, ["-e", ECOEVOLITY_DIR,
            "-s", 1, "-p", 1, "--seed", SEED + 1,
            "--append-to", "out/simulation-data.json"])
        self.assertIn("Simulation data written to 'out/simulation-data.json'\n",
            append_out)
        self.assertIn("Simulation files output in 'out/simulation-files'\n",
            append_out)
        self.assertNotIn(self.base, prep_out + analyze_out + append_out)

    def test_default_output_dir(self):
        # Without -o, the study is written to the current directory
        prep_out, _ = run_cli(prep_cli.main, ["-e", ECOEVOLITY_DIR,
            "-s", NUM_SIMS, "-p", 2, "--seed", SEED, "study.yml"])
        self.assertIn("Simulation data written to 'simulation-data.json'\n",
            prep_out)
        self.assertIn("Simulation files output in 'simulation-files'\n",
            prep_out)
        self.assertTrue(os.path.isfile(
            os.path.join(self.base, "simulation-data.json")))

    def test_existing_study_error_names_given_path(self):
        run_cli(prep_cli.main, ["-e", ECOEVOLITY_DIR, "-s", NUM_SIMS,
            "-p", 2, "--seed", SEED, "-o", "out", "study.yml"])
        msg = run_cli_error(prep_cli.main, ["-e", ECOEVOLITY_DIR,
            "-s", NUM_SIMS, "-p", 2, "--seed", SEED, "-o", "out",
            "study.yml"])
        self.assertIn("'out/simulation-data.json'", msg)
        self.assertNotIn(self.base, msg)

    def test_programs_on_path(self):
        path = os.pathsep.join([ECOEVOLITY_DIR, os.environ.get("PATH", "")])
        with mock.patch.dict(os.environ, {"PATH": path}):
            prep_out, _ = run_cli(prep_cli.main, ["-s", NUM_SIMS, "-p", 2,
                "--seed", SEED, "-o", "out", "study.yml"])
        self.assertIn("Using the ecoevolity programs found on your PATH\n",
            prep_out)
        self.assertNotIn(ECOEVOLITY_DIR, prep_out)


@requires_ecoevolity
class ResumeAnalysesTestCase(StudyTestCase):

    def setUp(self):
        self.temp_fs, self.base = self.make_study()
        # Removed even if the rest of setUp fails
        self.addCleanup(self.remove_study, self.temp_fs)
        self.json_path = os.path.join(self.base, "out", "simulation-data.json")
        self.prep(self.base)
        self.analyze(self.json_path)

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
        # Removed even if the rest of setUp fails
        self.addCleanup(self.remove_study, self.temp_fs)
        self.out_dir = os.path.join(self.base, "out")
        self.json_path = os.path.join(self.out_dir, "simulation-data.json")
        self.prep(self.base)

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
        # The settings are recorded in the simulation-data file, so the
        # study file is not needed
        os.remove(self.study_path(self.base))
        self.append(999)
        with open(self.json_path) as f:
            after = json.load(f)
        self.assertEqual(after["seeds"], [SEED, 999])
        self.assertEqual(after["study"], before["study"])
        self.assertEqual(list(after["simulations"]), ["hyper"])
        sims = after["simulations"]["hyper"]
        old = before["simulations"]["hyper"]
        self.assertEqual(len(sims), NUM_SIMS + 2)
        for true_path, rep in old.items():
            self.assertEqual(sims[true_path], rep)
        for true_path in set(sims) - set(old):
            self.assertTrue(os.path.isfile(os.path.join(self.out_dir, true_path)))
            prefix = true_path[:-len("-true-values.txt.gz")]
            self.assertEqual(sorted(sims[true_path]["analyses"]),
                ["exp", "hyper"])
            for name, analysis in sims[true_path]["analyses"].items():
                self.assertEqual(analysis["replicate_inference_config"],
                    f"{prefix}-config-{name}.yml")
                self.assertTrue(os.path.isfile(os.path.join(self.out_dir,
                    analysis["replicate_inference_config"])))
                self.assertIsNone(analysis["variable_sites"])
                self.assertEqual(len(analysis["chains"]), NUM_CHAINS)
                for chain in analysis["chains"].values():
                    self.assertIsNone(chain["state_log_path"])

    def test_append_with_used_seed_is_error(self):
        with open(self.json_path) as f:
            before = f.read()
        files = set(os.listdir(os.path.join(self.out_dir, "simulation-files")))
        msg = run_cli_error(prep_cli.main, ["-e", ECOEVOLITY_DIR, "-s", 2,
            "-p", 1, "--seed", SEED, "--append-to", self.json_path])
        self.assertIn(f"Seed {SEED} was already used", msg)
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

    The study has a fast analysis ('exp': exp.yml, 2000 generations, well
    under a second) and a slow one ('slow': 200000 generations, tens of
    seconds).
    """

    def setUp(self):
        self.temp_fs, self.base = self.make_study()
        # Removed even if the rest of setUp fails
        self.addCleanup(self.remove_study, self.temp_fs)
        slow = os.path.join(self.base, "configs", "slow.yml")
        with open(os.path.join(self.base, "configs", "exp.yml")) as f:
            text = f.read()
        self.assertIn("chain_length: 2000\n", text)
        with open(slow, "w") as f:
            f.write(text.replace("chain_length: 2000\n", "chain_length: 200000\n"))
        self.json_path = os.path.join(self.base, "out", "simulation-data.json")
        self.prep(self.base, analyses = (
            analysis_entry("exp", "exp.yml"),
            analysis_entry("slow", "slow.yml"),
        ))
        self.proc = None

    def tearDown(self):
        if self.proc is not None:
            try:
                os.killpg(self.proc.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            self.proc.wait()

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
        names = set()
        for _, _, name, _, chain in chain_paths(d):
            names.add(name)
            if name == "exp":
                self.assertIsNotNone(chain["state_log_path"])
            else:
                self.assertIsNone(chain["state_log_path"])
        self.assertEqual(names, {"exp", "slow"})


@requires_ecoevolity
class VetPriorTestCase(StudyTestCase):
    """
    The vet config has no equal_population_sizes setting (ecoevolity's default
    is false), so each comparison has a descendant size and a relative root
    size to plot.
    """

    def setUp(self):
        self.temp_fs, self.base = self.make_study()
        # Removed even if the rest of setUp fails
        self.addCleanup(self.remove_study, self.temp_fs)
        self.out_dir = os.path.join(self.base, "vet")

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
    All (true values path, analysis name, absolute path of replicate
    inference config).
    """
    for sim_name, sims in sim_data["simulations"].items():
        for true_path, rep in sims.items():
            for name, analysis in rep["analyses"].items():
                yield (true_path, name, os.path.join(out_dir,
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

def nexus_charsets(path):
    """The charset lines of a NEXUS file (e.g., 'Charset locus1=1-50;')."""
    with open(path) as f:
        return re.findall(r"^\s*charset\s+.*$", f.read(),
            re.IGNORECASE | re.MULTILINE)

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

def summary_sim_id(true_path):
    m = re.search(r"seed-(\d+)-simcoevolity-sim-(\d+)-", true_path)
    return f"{m.group(1)}-{m.group(2)}"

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
    (whose data files are YAML files with different names). No labels are
    given in the study file, so the names are used.
    """

    simulations = (sim_entry("nexus", "nexus.yml", nexus = True,
        charsets = True, max_one_variable_site_per_locus = True),)
    analyses = (
        analysis_entry("nexus", "nexus.yml"),
        analysis_entry("exp", "exp.yml"),
    )

    @classmethod
    def setUpClass(cls):
        cls.temp_fs, cls.base = cls.make_study()
        cls.out_dir = os.path.join(cls.base, "out")
        cls.json_path = os.path.join(cls.out_dir, "simulation-data.json")
        try:
            cls.prep(cls.base,
                simulations = cls.simulations,
                analyses = cls.analyses)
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
        expected = expected_study(self.simulations, self.analyses)
        self.assertEqual(d["study"], expected)
        options = dict(DEFAULT_SIMCO_OPTIONS)
        options.update({
            "nexus": True,
            "charsets": True,
            "max_one_variable_site_per_locus": True,
        })
        self.assertEqual(
            d["study"]["simulations"][0]["simcoevolity_options"], options)
        self.assertNotIn("simcoevolity_options", d)
        self.assertNotIn("number_of_prior_draws", d)
        reps = d["simulations"]["nexus"]
        self.assertEqual(len(reps), NUM_SIMS)
        for rep in reps.values():
            self.assertEqual(sorted(rep["analyses"]), ["exp", "nexus"])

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
        self.assertEqual(checked, NUM_SIMS * len(self.analyses) * 3)

    def test_replicate_configs_match_comparisons_by_labels(self):
        orig = {
            "nexus": read_yaml(os.path.join(self.base, "configs", "nexus.yml")),
            "exp": read_yaml(os.path.join(self.base, "configs", "exp.yml")),
        }
        sim_files = {}
        for true_path, name, rep_config in replicate_configs(
                self.sim_data, self.out_dir):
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
        self.assertEqual(len(df), NUM_SIMS * len(self.analyses))
        # The labels default to the names
        self.assertEqual(set(df["simulation"]), {"nexus"})
        self.assertEqual(sorted(df["analysis"]),
            sorted(["nexus", "exp"] * NUM_SIMS))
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
    prep -> analyze -> sum with two analyses whose configs list the same
    comparisons in different orders: exp.yml (comparisons 1, 2, 3) and
    exp-reordered.yml (3, 1, 2). The data are simulated as NEXUS files
    (under nexus.yml, 200 sites per comparison), so the number of variable
    sites of each simulated comparison can be counted from its file (see
    count_variable_sites).
    """

    simulations = (sim_entry("nexus", "nexus.yml", nexus = True),)
    analyses = (
        analysis_entry("exp", "exp.yml"),
        analysis_entry("exp-reordered", "exp-reordered.yml"),
    )

    @classmethod
    def setUpClass(cls):
        cls.temp_fs, cls.base = cls.make_study()
        cls.out_dir = os.path.join(cls.base, "out")
        cls.json_path = os.path.join(cls.out_dir, "simulation-data.json")
        try:
            cls.prep(cls.base,
                simulations = cls.simulations,
                analyses = cls.analyses)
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
        for true_path, name, rep_config in replicate_configs(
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
            "exp": [{"c1sp1", "c1sp2"}, {"c2sp1", "c2sp2"},
                {"c3sp1", "c3sp2"}],
            "exp-reordered": [{"c3sp1", "c3sp2"}, {"c1sp1", "c1sp2"},
                {"c2sp1", "c2sp2"}],
        }
        checked = 0
        for _, name, rep_config in replicate_configs(
                self.sim_data, self.out_dir):
            self.assertEqual(
                [nexus_population_labels(p) for p in data_paths(rep_config)],
                orders[name])
            checked += 1
        self.assertEqual(checked, NUM_SIMS * len(self.analyses))

    def test_all_chains_ran(self):
        n = 0
        for _, _, _, _, chain in chain_paths(self.sim_data):
            self.assertIsNotNone(chain["state_log_path"])
            self.assertTrue(os.path.isfile(
                os.path.join(self.out_dir, chain["state_log_path"])))
            n += 1
        self.assertEqual(n, NUM_SIMS * len(self.analyses) * NUM_CHAINS)

    def test_variable_sites_in_json(self):
        expected = self.expected_counts()
        reps = self.sim_data["simulations"]["nexus"]
        checked = 0
        for true_path, rep in reps.items():
            self.assertNotIn("variable_sites", rep)
            self.assertNotIn("numbers_of_variable_sites", rep)
            for name, analysis in rep["analyses"].items():
                vs = analysis["variable_sites"]
                self.assertEqual(len(vs), 3)
                for entry in vs:
                    self.assertEqual(set(entry),
                        {"population_labels", "number_of_variable_sites"})
                self.assertEqual(
                    {frozenset(e["population_labels"]):
                        e["number_of_variable_sites"] for e in vs},
                    expected[true_path])
                checked += 1
        self.assertEqual(checked, NUM_SIMS * len(self.analyses))

    def test_summary_n_var_sites(self):
        expected = self.expected_counts()
        df = pd.read_csv(self.summary_path, sep = "\t")
        self.assertEqual(len(df), NUM_SIMS * len(self.analyses))
        checked = 0
        for true_path, counts in expected.items():
            sim_id = summary_sim_id(true_path)
            for label in ("exp", "exp-reordered"):
                rows = df[(df["simulation_id"] == sim_id) &
                    (df["analysis"] == label)]
                self.assertEqual(len(rows), 1)
                row = rows.iloc[0]
                for l1, l2 in STUDY_LABELS:
                    self.assertEqual(row[f"n_var_sites_{l1}"],
                        counts[frozenset((l1, l2))],
                        msg = f"{sim_id} {label} {l1}")
                    checked += 1
        self.assertEqual(checked, NUM_SIMS * len(self.analyses) * 3)
        # The comparisons of a simulation have different counts, so labeling
        # the counts by position would be caught
        self.assertTrue(any(len(set(c.values())) == 3
            for c in expected.values()))


@requires_ecoevolity
class MultipleSimulationsTestCase(StudyTestCase):
    """
    prep -> analyze -> sum on a study with two simulations of the same
    config (nexus.yml) with different simcoevolity options:

    -   'loci' (label 'Linked loci'): NEXUS output with the charsets of the
        data (4 loci of 50 sites, so 200 sites);
    -   'unlinked' (label 'Unlinked'): the defaults (YAML allele counts,
        200 unlinked sites);

    and two analyses of the same config (exp.yml) under different names
    ('exp-a', labeled 'Exp A', and 'exp-b', labeled 'Exp B'). The analyses
    must differ (two analyses of the same config and data are an error), so
    exp-b is variable_sites_only; neither simulation removes constant sites,
    so the analyses differ, but ecoevolity reports the same numbers of
    variable sites for both.
    """

    simulations = (
        sim_entry("loci", "nexus.yml", label = "Linked loci", nexus = True,
            charsets = True),
        sim_entry("unlinked", "nexus.yml", label = "Unlinked"),
    )
    analyses = (
        analysis_entry("exp-a", "exp.yml", label = "Exp A"),
        analysis_entry("exp-b", "exp.yml", label = "Exp B",
            data = "variable_sites_only"),
    )
    sim_labels = {"loci": "Linked loci", "unlinked": "Unlinked"}
    analysis_labels = {"exp-a": "Exp A", "exp-b": "Exp B"}

    @classmethod
    def setUpClass(cls):
        cls.temp_fs, cls.base = cls.make_study()
        cls.out_dir = os.path.join(cls.base, "out")
        cls.json_path = os.path.join(cls.out_dir, "simulation-data.json")
        try:
            cls.prep(cls.base,
                simulations = cls.simulations,
                analyses = cls.analyses)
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

    def resolve(self, rel_path):
        return os.path.join(self.out_dir, rel_path)

    def test_json(self):
        d = self.sim_data
        self.assertEqual(d["study"],
            expected_study(self.simulations, self.analyses))
        self.assertEqual(list(d["simulations"]), ["loci", "unlinked"])
        true_paths = set()
        for sim_name, reps in d["simulations"].items():
            self.assertEqual(len(reps), NUM_SIMS)
            for true_path, rep in reps.items():
                true_paths.add(true_path)
                prefix = true_path[:-len("-true-values.txt.gz")]
                self.assertEqual(sorted(rep["analyses"]), ["exp-a", "exp-b"])
                rep_configs = []
                for name, analysis in rep["analyses"].items():
                    self.assertEqual(analysis["replicate_inference_config"],
                        f"{prefix}-config-{name}.yml")
                    rep_configs.append(self.resolve(
                        analysis["replicate_inference_config"]))
                # Two replicate configs of the same data
                self.assertEqual(data_paths(rep_configs[0]),
                    data_paths(rep_configs[1]))
        self.assertEqual(len(true_paths), 2 * NUM_SIMS)

    def data_files(self, sim_name):
        paths = set()
        reps = {"simulations": {sim_name:
            self.sim_data["simulations"][sim_name]}}
        for _, _, rep_config in replicate_configs(reps, self.out_dir):
            paths.update(data_paths(rep_config))
        self.assertEqual(len(paths), NUM_SIMS * 3)
        return sorted(paths)

    def test_each_simulation_has_its_own_options(self):
        for path in self.data_files("loci"):
            self.assertTrue(is_nexus(path), msg = path)
            nchar, rows = read_nexus_matrix(path)
            self.assertEqual(nchar, 200)
            self.assertEqual(len(rows), 8)
            self.assertEqual(len(nexus_charsets(path)), NEXUS_NUMBER_OF_LOCI)
        for path in self.data_files("unlinked"):
            self.assertFalse(is_nexus(path), msg = path)
            data = read_yaml(path)
            self.assertEqual(sum(data["pattern_weights"]),
                NEXUS_NUMBER_OF_SITES[data["population_labels"][0]])

    def test_variable_sites_of_each_analysis(self):
        checked = 0
        for sim_name, reps in self.sim_data["simulations"].items():
            for true_path, rep in reps.items():
                counts = {}
                for name, analysis in rep["analyses"].items():
                    counts[name] = {frozenset(e["population_labels"]):
                        e["number_of_variable_sites"]
                        for e in analysis["variable_sites"]}
                    self.assertEqual(set(counts[name]),
                        {frozenset(l) for l in STUDY_LABELS})
                    if sim_name == "loci":
                        # Counted from the NEXUS files
                        rep_config = self.resolve(
                            analysis["replicate_inference_config"])
                        self.assertEqual(counts[name], {
                            frozenset(nexus_population_labels(p)):
                                count_variable_sites(p)
                            for p in data_paths(rep_config)})
                    checked += 1
                self.assertEqual(counts["exp-a"], counts["exp-b"])
        self.assertEqual(checked, 2 * NUM_SIMS * 2)

    def test_summary(self):
        df = pd.read_csv(self.summary_path, sep = "\t")
        self.assertEqual(len(df), 2 * NUM_SIMS * 2)
        self.assertEqual(sorted(set(df["simulation"])),
            ["Linked loci", "Unlinked"])
        self.assertEqual(sorted(set(df["analysis"])), ["Exp A", "Exp B"])
        checked = 0
        for sim_name, true_path, name, _, _ in chain_paths(self.sim_data):
            rows = df[(df["simulation"] == self.sim_labels[sim_name]) &
                (df["simulation_id"] == summary_sim_id(true_path)) &
                (df["analysis"] == self.analysis_labels[name])]
            self.assertEqual(len(rows), 1)
            row = rows.iloc[0]
            analysis = self.sim_data["simulations"][sim_name][true_path][
                "analyses"][name]
            # The values of this analysis's chains (each analysis has its
            # own chains, so swapped rows would be caught)
            samples = []
            for chain in analysis["chains"].values():
                samples.extend(read_table(
                    self.resolve(chain["state_log_path"]),
                    skip_rows = BURNIN))
            for l in COMP_LABELS:
                key = f"root_height_{l}"
                self.assertAlmostEqual(row[f"mean_{key}"],
                    statistics.mean(float(s[key]) for s in samples))
                entries = [e for e in analysis["variable_sites"]
                    if l in e["population_labels"]]
                self.assertEqual(len(entries), 1)
                self.assertEqual(row[f"n_var_sites_{l}"],
                    entries[0]["number_of_variable_sites"])
            checked += 1
        self.assertEqual(checked, 2 * NUM_SIMS * 2 * NUM_CHAINS)


def nexus_charset_ranges(path):
    """
    The (start, end) (1-based, inclusive) of the charsets of a NEXUS file
    written by simcoevolity ('Charset locus1=1-50;').
    """
    with open(path) as f:
        return [(int(a), int(b)) for a, b in re.findall(
            r"^\s*charset\s+\S+?\s*=\s*(\d+)\s*-\s*(\d+)\s*;", f.read(),
            re.IGNORECASE | re.MULTILINE)]

def nexus_variable_columns(path):
    """The 0-based indices of the variable columns of a NEXUS file."""
    nchar, rows = read_nexus_matrix(path)
    return [i for i in range(nchar)
        if len({seq[i] for _, seq in rows} - NEXUS_MISSING_CHARACTERS) > 1]

def number_of_loci_with_variable_sites(path):
    variable = set(nexus_variable_columns(path))
    return sum(1 for a, b in nexus_charset_ranges(path)
        if any((i in variable) for i in range(a - 1, b)))


@requires_ecoevolity
class DataTreatmentsStudyTestCase(StudyTestCase):
    """
    prep -> analyze -> sum on a study with one simulation (nexus.yml, NEXUS
    output with the data's charsets: 4 loci of 50 sites per comparison) and
    three analyses of nexus.yml with each data treatment: 'all'
    (as_simulated), 'one-snp' (one_snp_per_locus), and 'vso'
    (variable_sites_only). The expected values are counted from the
    simulated NEXUS files.
    """

    simulations = (sim_entry("linked", "nexus.yml", nexus = True,
        charsets = True),)
    analyses = (
        analysis_entry("all", "nexus.yml", data = "as_simulated"),
        analysis_entry("one-snp", "nexus.yml", data = "one_snp_per_locus"),
        analysis_entry("vso", "nexus.yml", data = "variable_sites_only"),
    )

    @classmethod
    def setUpClass(cls):
        cls.temp_fs, cls.base = cls.make_study()
        cls.out_dir = os.path.join(cls.base, "out")
        cls.json_path = os.path.join(cls.out_dir, "simulation-data.json")
        cls.sim_files_dir = os.path.join(cls.out_dir, "simulation-files")
        try:
            _, cls.prep_err = cls.prep(cls.base,
                simulations = cls.simulations,
                analyses = cls.analyses)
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

    def resolve(self, rel_path):
        return os.path.join(self.out_dir, rel_path)

    def data_sets(self):
        """(true values path, {analysis name: replicate config path})"""
        reps = self.sim_data["simulations"]["linked"]
        self.assertEqual(len(reps), NUM_SIMS)
        for true_path, rep in reps.items():
            yield true_path, {name: self.resolve(a["replicate_inference_config"])
                for name, a in rep["analyses"].items()}

    def test_json(self):
        d = self.sim_data
        self.assertEqual(d["study"],
            expected_study(self.simulations, self.analyses))
        self.assertEqual(
            [a["data"] for a in d["study"]["analyses"]],
            ["as_simulated", "one_snp_per_locus", "variable_sites_only"])
        seeds = []
        for true_path, rep in d["simulations"]["linked"].items():
            self.assertEqual(set(rep), {"one_snp_per_locus_seed", "analyses"})
            seed = rep["one_snp_per_locus_seed"]
            self.assertIsInstance(seed, int)
            seeds.append(seed)
            self.assertEqual(sorted(rep["analyses"]), ["all", "one-snp", "vso"])
        self.assertEqual(len(seeds), NUM_SIMS)

    def test_no_warning(self):
        # The simulation keeps constant sites
        self.assertNotIn("WARNING", self.prep_err)

    def test_copies(self):
        checked = 0
        for true_path, configs in self.data_sets():
            simulated = data_paths(configs["all"])
            copies = data_paths(configs["one-snp"])
            self.assertEqual(len(simulated), 3)
            # variable_sites_only analyzes the simulated files
            self.assertEqual(data_paths(configs["vso"]), simulated)
            for sim_path, copy_path in zip(simulated, copies):
                # Next to the simulated file, named after it
                self.assertEqual(copy_path,
                    sim_path[:-len(".nex")] + "-one-snp-per-locus.nex")
                self.assertEqual(os.path.dirname(copy_path),
                    self.sim_files_dir)
                self.assertTrue(is_nexus(copy_path))
                self.assertEqual(nexus_charsets(copy_path), [])
                with open(copy_path) as f:
                    self.assertNotIn("begin sets", f.read().lower())
                ranges = nexus_charset_ranges(sim_path)
                self.assertEqual(ranges,
                    [(1, 50), (51, 100), (101, 150), (151, 200)])
                nchar, rows = read_nexus_matrix(sim_path)
                copy_nchar, copy_rows = read_nexus_matrix(copy_path)
                self.assertEqual([l for l, _ in copy_rows],
                    [l for l, _ in rows])
                # One column per locus with a variable site, each a variable
                # column of its locus, in locus order
                variable = nexus_variable_columns(sim_path)
                loci = [(a, b) for a, b in ranges
                    if any(a - 1 <= i <= b - 1 for i in variable)]
                self.assertEqual(copy_nchar,
                    number_of_loci_with_variable_sites(sim_path))
                self.assertEqual(copy_nchar, len(loci))
                self.assertGreater(copy_nchar, 0)
                sim_columns = ["".join(s[i] for _, s in rows)
                    for i in range(nchar)]
                for j, (a, b) in enumerate(loci):
                    column = "".join(s[j] for _, s in copy_rows)
                    self.assertIn(column, [sim_columns[i] for i in variable
                        if a - 1 <= i <= b - 1])
                # Same format line
                with open(sim_path) as f:
                    sim_format = re.search(r"^\s*format\s.*$", f.read(),
                        re.IGNORECASE | re.MULTILINE).group(0).strip()
                with open(copy_path) as f:
                    copy_format = re.search(r"^\s*format\s.*$", f.read(),
                        re.IGNORECASE | re.MULTILINE).group(0).strip()
                self.assertEqual(copy_format, sim_format)
                checked += 1
        self.assertEqual(checked, NUM_SIMS * 3)

    def test_replicate_configs(self):
        for true_path, configs in self.data_sets():
            expected_removed = {"all": False, "one-snp": True, "vso": True}
            for name, path in configs.items():
                c = read_yaml(path)
                for comp in c["comparisons"]:
                    self.assertIs(comp["comparison"]["constant_sites_removed"],
                        expected_removed[name], msg = f"{name} {path}")
            all_paths = [comp["comparison"]["path"]
                for comp in read_yaml(configs["all"])["comparisons"]]
            self.assertEqual(
                [comp["comparison"]["path"]
                    for comp in read_yaml(configs["vso"])["comparisons"]],
                all_paths)
            self.assertEqual(
                [comp["comparison"]["path"]
                    for comp in read_yaml(configs["one-snp"])["comparisons"]],
                [p[:-len(".nex")] + "-one-snp-per-locus.nex"
                    for p in all_paths])

    def test_summary_n_var_sites(self):
        df = pd.read_csv(self.summary_path, sep = "\t")
        self.assertEqual(len(df), NUM_SIMS * 3)
        checked = 0
        for true_path, configs in self.data_sets():
            sim_id = summary_sim_id(true_path)
            rows = {}
            for name in ("all", "one-snp", "vso"):
                r = df[(df["simulation_id"] == sim_id) &
                    (df["analysis"] == name)]
                self.assertEqual(len(r), 1)
                rows[name] = r.iloc[0]
            loci = {frozenset(nexus_population_labels(p)):
                    number_of_loci_with_variable_sites(p)
                for p in data_paths(configs["all"])}
            for l1, l2 in STUDY_LABELS:
                col = f"n_var_sites_{l1}"
                self.assertEqual(rows["vso"][col], rows["all"][col])
                self.assertEqual(rows["one-snp"][col],
                    loci[frozenset((l1, l2))])
                checked += 1
        self.assertEqual(checked, NUM_SIMS * 3)


@requires_ecoevolity
class BurninTooLargeTestCase(StudyTestCase):
    """
    pyco-eco-sum-sims on a study prepped with a burn-in (150) larger than
    the number of samples of each state log (101; see the module docstring).
    """

    def setUp(self):
        self.temp_fs, self.base = self.make_study()
        # Removed even if the rest of setUp fails
        self.addCleanup(self.remove_study, self.temp_fs)
        self.out_dir = os.path.join(self.base, "out")
        self.json_path = os.path.join(self.out_dir, "simulation-data.json")

    def test_sum_sims_error_names_burnin(self):
        self.prep(self.base,
            analyses = (analysis_entry("exp", "exp.yml"),),
            burnin = 150)
        self.analyze(self.json_path)
        msg = run_cli_error(sum_cli.main, ["-p", 2, self.json_path])
        self.assertRegex(msg, r"(?<![\d.])150(?![\d.])")
        self.assertRegex(msg, r"(?<![\d.])" + str(ROWS_PER_LOG) + r"(?![\d.])")
        # How to fix it: the burn-in (now set in the study file, so the
        # message may name the setting or the old option)
        self.assertIn("burnin", msg)
        self.assertTrue(any(s in msg for s in
            ("pyco-eco-prep-sims", "study file")), msg = msg)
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
    """prep-sims runs simcoevolity with the options of the study file."""

    def setUp(self):
        self.temp_fs, self.base = self.make_study()
        # Removed even if the rest of setUp fails
        self.addCleanup(self.remove_study, self.temp_fs)
        self.out_dir = os.path.join(self.base, "out")
        self.json_path = os.path.join(self.out_dir, "simulation-data.json")
        self.sim_files_dir = os.path.join(self.out_dir, "simulation-files")

    def read_json(self):
        with open(self.json_path) as f:
            return json.load(f)

    def simulated_data_files(self, sim_data):
        paths = set()
        for _, _, rep_config in replicate_configs(sim_data, self.out_dir):
            paths.update(data_paths(rep_config))
        self.assertEqual(len(paths), NUM_SIMS * 3)
        return sorted(paths)

    def options(self, d):
        return d["study"]["simulations"][0]["simcoevolity_options"]

    def test_singleton_sample_probability(self):
        # nexus.yml's data have singleton patterns; the simulated data are
        # written as YAML allele counts (without nexus)
        self.prep(self.base,
            simulations = (sim_entry("s", "nexus.yml",
                singleton_sample_probability = 0.0),),
            analyses = (analysis_entry("exp", "exp.yml"),))
        d = self.read_json()
        self.assertEqual(self.options(d)["singleton_sample_probability"], 0.0)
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
            simulations = (sim_entry("s", "hyper-exp.yml", locus_size = 100,
                max_one_variable_site_per_locus = True),),
            analyses = (analysis_entry("exp", "exp.yml"),))
        d = self.read_json()
        self.assertEqual(self.options(d)["locus_size"], 100)
        self.assertTrue(self.options(d)["max_one_variable_site_per_locus"])
        for path in self.simulated_data_files(d):
            data = read_yaml(path)
            num_sites = sum(data["pattern_weights"])
            self.assertGreater(num_sites, 0)
            self.assertLessEqual(num_sites,
                YAML_NUMBER_OF_SITES[data["population_labels"][0]] // 100)

    def test_missing_column_needs_relax_missing_sites(self):
        # missing.yml's comparison 1 has a column with no data
        with self.assertRaises(SystemExit) as cm:
            self.prep(self.base,
                simulations = (sim_entry("s", "missing.yml"),),
                analyses = (analysis_entry("exp", "exp.yml"),))
        self.assertEqual(cm.exception.code, 1)
        self.assertFalse(os.path.exists(self.json_path))
        if os.path.isdir(self.sim_files_dir):
            self.assertEqual(os.listdir(self.sim_files_dir), [])

        self.prep(self.base,
            simulations = (sim_entry("s", "missing.yml",
                relax_missing_sites = True),),
            analyses = (analysis_entry("exp", "exp.yml"),))
        d = self.read_json()
        self.assertTrue(self.options(d)["relax_missing_sites"])
        for path in self.simulated_data_files(d):
            data = read_yaml(path)
            # The column with no data is dropped from comparison 1
            expected = NEXUS_NUMBER_OF_SITES[data["population_labels"][0]]
            if data["population_labels"][0] == "c1sp1":
                expected -= 1
            self.assertEqual(sum(data["pattern_weights"]), expected)

    def test_append_reuses_settings_after_study_file_is_changed(self):
        simulations = (sim_entry("nexus", "nexus.yml", nexus = True,
            charsets = True, max_one_variable_site_per_locus = True),)
        analyses = (
            analysis_entry("nexus", "nexus.yml"),
            analysis_entry("exp", "exp.yml"),
        )
        self.prep(self.base, simulations = simulations, analyses = analyses)
        before = self.read_json()
        # Change every setting of the study file; the appended simulations
        # use the settings recorded in the simulation-data file
        write_study(self.study_path(self.base),
            simulations = (sim_entry("other", "hyper-exp.yml"),),
            analyses = (analysis_entry("other", "hyper-exp.yml"),),
            number_of_chains = 1, burnin = 3)
        run_cli(prep_cli.main, [
            "-e", ECOEVOLITY_DIR,
            "-s", 2,
            "-p", 1,
            "--seed", 999,
            "--append-to", self.json_path,
        ])
        after = self.read_json()
        self.assertEqual(after["seeds"], [SEED, 999])
        self.assertEqual(after["study"], before["study"])
        self.assertEqual(after["study"],
            expected_study(simulations, analyses))
        self.assertEqual(list(after["simulations"]), ["nexus"])
        old = before["simulations"]["nexus"]
        new = after["simulations"]["nexus"]
        self.assertEqual(len(new), NUM_SIMS + 2)
        new_only = {"simulations": {"nexus": {
            k: v for k, v in new.items() if k not in old}}}
        checked = 0
        for _, name, rep_config in replicate_configs(new_only, self.out_dir):
            self.assertIn(name, ("nexus", "exp"))
            for path in data_paths(rep_config):
                self.assertTrue(is_nexus(path), msg = path)
                nchar, _ = read_nexus_matrix(path)
                self.assertLessEqual(nchar, NEXUS_NUMBER_OF_LOCI)
                checked += 1
        self.assertEqual(checked, 2 * 2 * 3)
        for rep in new_only["simulations"]["nexus"].values():
            for analysis in rep["analyses"].values():
                self.assertEqual(len(analysis["chains"]), NUM_CHAINS)


@requires_ecoevolity
class VetPriorRelaxTestCase(StudyTestCase):

    def setUp(self):
        self.temp_fs, self.base = self.make_study()
        # Removed even if the rest of setUp fails
        self.addCleanup(self.remove_study, self.temp_fs)
        self.out_dir = os.path.join(self.base, "vet")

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
        with self.assertRaises(SystemExit) as cm:
            self.vet()
        self.assertEqual(cm.exception.code, 1)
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
        # (The study file is never read: the arguments are rejected first)
        for opt in ("-s", "-p"):
            with self.subTest(opt = opt):
                self.assert_rejected(prep_cli.main, [opt, 0, self.config])

    def test_number_of_prior_draws_is_removed(self):
        self.assert_rejected(prep_cli.main,
            ["--number-of-prior-draws", 10, self.config])

    def test_analyze_sims(self):
        for opt in ("-p", "-a"):
            with self.subTest(opt = opt):
                self.assert_rejected(analyze_cli.main, [opt, 0, self.config])

    def test_sum_sims(self):
        self.assert_rejected(sum_cli.main, ["-p", 0, self.config])

    def test_sum_sims_config_label_file_is_removed(self):
        # The labels come from the study file
        for opt in ("-l", "--config-label-file"):
            with self.subTest(opt = opt):
                self.assert_rejected(sum_cli.main,
                    [opt, self.config, self.config])

    def test_vet_prior(self):
        for opt in ("-r", "-p"):
            with self.subTest(opt = opt):
                self.assert_rejected(vet_cli.main, [opt, 0, self.config])


class PrepSimsOptionsTestCase(unittest.TestCase):
    """
    pyco-eco-prep-sims with `pycoevolity.ecoevolity.prepare_simulations`
    mocked (to record its arguments and return no simulations), so no
    programs are run. A fake (empty, executable) 'ecoevolity' is given with
    -e. The study files are written in the temporary directory and refer to
    the configs of test/data/ecoevolity/study.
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
        self.study_path = os.path.join(self.base, "study.yml")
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
        return prep.call_args

    @staticmethod
    def call_arg(call, name, index):
        """The argument `name` (positional `index`) of a mocked call."""
        if name in call.kwargs:
            return call.kwargs[name]
        return call.args[index]

    def passed_study(self, call):
        """
        The study passed to prepare_simulations, with its configs made
        absolute (they may be relative to `working_dir`).
        """
        study = json.loads(json.dumps(self.call_arg(call, "study", 1)))
        working_dir = self.call_arg(call, "working_dir", 3)
        for e in study["simulations"] + study["analyses"]:
            if not os.path.isabs(e["config"]):
                self.assertIsNotNone(working_dir)
                e["config"] = os.path.join(working_dir, e["config"])
            e["config"] = os.path.normpath(os.path.abspath(e["config"]))
        return study

    def write_study_file(self, simco_options = None, number_of_chains = None,
            burnin = None):
        """
        A study file with one simulation ('sim', nexus.yml, with
        `simco_options`) and two analyses ('nexus', 'exp'), with configs
        relative to the study file.
        """
        sim = {
            "name": "sim",
            "config": os.path.relpath(self.sim_config, self.base),
        }
        if simco_options is not None:
            sim["simcoevolity_options"] = simco_options
        study = {
            "simulations": [sim],
            "analyses": [
                {"name": "nexus", "label": "Nexus",
                    "config": os.path.relpath(self.infer_configs[0], self.base)},
                {"name": "exp",
                    "config": os.path.relpath(self.infer_configs[1], self.base)},
            ],
        }
        if number_of_chains is not None:
            study["number_of_chains"] = number_of_chains
        if burnin is not None:
            study["burnin"] = burnin
        with open(self.study_path, "w") as f:
            yaml.safe_dump(study, f, sort_keys = False)

    def expected_study(self, options, number_of_chains = 2, burnin = 101,
            relative_to = None):
        """
        The study of `write_study_file`, with configs relative to the
        directory `relative_to` (absolute if None).
        """
        def path(p):
            if relative_to is None:
                return os.path.normpath(p)
            return os.path.relpath(p, relative_to)
        return {
            "simulations": [{
                "name": "sim",
                "label": "sim",
                "config": path(self.sim_config),
                "simcoevolity_options": options,
            }],
            "analyses": [
                {"name": "nexus", "label": "Nexus",
                    "config": path(self.infer_configs[0]),
                    "data": "as_simulated"},
                {"name": "exp", "label": "exp",
                    "config": path(self.infer_configs[1]),
                    "data": "as_simulated"},
            ],
            "number_of_chains": number_of_chains,
            "burnin": burnin,
        }

    def new_study(self, simco_options = None, extra_args = (), **kwargs):
        self.write_study_file(simco_options, **kwargs)
        return self.run_prep([
            "-e", self.eco_dir,
            "--seed", 5,
            "-o", self.out_dir,
            *extra_args,
            self.study_path,
        ])

    def read_json(self):
        with open(self.json_path) as f:
            return json.load(f)

    def assert_options(self, options, expected):
        self.assertEqual(options, expected)
        for key, value in expected.items():
            if value is not None:
                self.assertEqual(type(options[key]), type(value), msg = key)

    def test_defaults(self):
        call = self.new_study()
        self.assertEqual(self.passed_study(call),
            self.expected_study(DEFAULT_SIMCO_OPTIONS))
        self.assertEqual(self.call_arg(call, "number_of_sims", 5), 100)
        self.assertEqual(self.call_arg(call, "number_of_procs", 6), 4)
        d = self.read_json()
        self.assertEqual(d["study"], self.expected_study(DEFAULT_SIMCO_OPTIONS,
            relative_to = self.out_dir))
        self.assertEqual(d["seeds"], [5])
        self.assertEqual(d["simulation_files_dir"], "simulation-files")
        self.assertEqual(d["simulations"], {})
        for key in ("simulation_configs", "inference_configs",
                "number_of_chains", "burnin", "simcoevolity_options",
                "number_of_prior_draws"):
            self.assertNotIn(key, d)

    def test_each_option(self):
        cases = (
            {"singleton_sample_probability": 0.25},
            {"singleton_sample_probability": 0.0},
            {"singleton_sample_probability": 1.0},
            {"locus_size": 50},
            {"locus_size": 1},
            {"charsets": True},
            {"nexus": True},
            {"relax_constant_sites": True},
            {"relax_missing_sites": True},
            {"relax_triallelic_sites": True},
            {"max_one_variable_site_per_locus": True, "charsets": True},
            {"max_one_variable_site_per_locus": True, "locus_size": 2},
        )
        for changed in cases:
            with self.subTest(options = changed):
                if os.path.exists(self.json_path):
                    os.remove(self.json_path)
                expected = dict(DEFAULT_SIMCO_OPTIONS)
                expected.update(changed)
                call = self.new_study(changed)
                study = self.passed_study(call)
                self.assert_options(
                    study["simulations"][0]["simcoevolity_options"], expected)
                d = self.read_json()
                self.assert_options(
                    d["study"]["simulations"][0]["simcoevolity_options"],
                    expected)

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
        call = self.new_study(expected, number_of_chains = 3, burnin = 7)
        self.assertEqual(self.passed_study(call),
            self.expected_study(expected, number_of_chains = 3, burnin = 7))
        d = self.read_json()
        self.assertEqual(d["study"], self.expected_study(expected,
            number_of_chains = 3, burnin = 7, relative_to = self.out_dir))
        self.assertEqual(d["seeds"], [5])
        self.assertEqual(d["simulations"], {})

    def test_run_options(self):
        call = self.new_study(extra_args = ("-s", 7, "-p", 3))
        self.assertEqual(self.call_arg(call, "number_of_sims", 5), 7)
        self.assertEqual(self.call_arg(call, "number_of_procs", 6), 3)
        self.assertEqual(
            os.path.abspath(self.call_arg(call, "eco_exe_dir", 4)),
            os.path.abspath(self.eco_dir))

    def test_default_output_dir(self):
        # As before the study file: the current directory
        run_dir = os.path.join(self.base, "run")
        os.mkdir(run_dir)
        self.write_study_file()
        cwd = os.getcwd()
        os.chdir(run_dir)
        try:
            self.run_prep(["-e", self.eco_dir, "--seed", 5, self.study_path])
        finally:
            os.chdir(cwd)
        with open(os.path.join(run_dir, "simulation-data.json")) as f:
            d = json.load(f)
        self.assertEqual(d["study"], self.expected_study(DEFAULT_SIMCO_OPTIONS,
            relative_to = run_dir))

    def same_config_study(self, b_data = None):
        """
        Two analyses of exp.yml: 'exp-one' (default data) and 'exp-two'
        (`b_data`), of data simulated under nexus.yml (which keeps constant
        sites).
        """
        b = {"name": "exp-two", "label": "B",
            "config": os.path.relpath(self.infer_configs[1], self.base)}
        if b_data is not None:
            b["data"] = b_data
        study = {
            "simulations": [{"name": "s",
                "config": os.path.relpath(self.sim_config, self.base)}],
            "analyses": [
                {"name": "exp-one", "label": "A",
                    "config": os.path.relpath(self.infer_configs[1], self.base)},
                b,
            ],
        }
        with open(self.study_path, "w") as f:
            yaml.safe_dump(study, f, sort_keys = False)

    def test_same_config_in_two_analyses(self):
        # With different data
        self.same_config_study("variable_sites_only")
        call = self.run_prep(["-e", self.eco_dir, "--seed", 5,
            "-o", self.out_dir, self.study_path])
        passed = self.passed_study(call)
        self.assertEqual(
            [(a["name"], a["config"], a["data"]) for a in passed["analyses"]],
            [("exp-one", os.path.normpath(self.infer_configs[1]),
                "as_simulated"),
             ("exp-two", os.path.normpath(self.infer_configs[1]),
                "variable_sites_only")])
        d = self.read_json()
        self.assertEqual(
            [(a["name"], a["data"]) for a in d["study"]["analyses"]],
            [("exp-one", "as_simulated"), ("exp-two", "variable_sites_only")])

    def test_identical_analyses_are_error_and_nothing_is_written(self):
        # The same config with the same data (allowed in round 1)
        files_before = sorted(
            os.path.join(p, f) for p, _, fs in os.walk(self.base) for f in fs)
        for b_data in (None, "as_simulated"):
            with self.subTest(b_data = b_data):
                self.same_config_study(b_data)
                with mock.patch("pycoevolity.ecoevolity.prepare_simulations",
                        return_value = {}) as prep:
                    msg = run_cli_error(prep_cli.main, ["-e", self.eco_dir,
                        "--seed", 5, "-o", self.out_dir, self.study_path])
                self.assertIn(self.study_path, msg)
                self.assertIn("exp-one", msg)
                self.assertIn("exp-two", msg)
                self.assertEqual(prep.call_count, 0)
                self.assertFalse(os.path.exists(self.json_path))
                files_after = sorted(
                    os.path.join(p, f) for p, _, fs in os.walk(self.base)
                    for f in fs)
                self.assertEqual(files_after,
                    sorted(files_before + [self.study_path]))

    def write_removed_config(self):
        """
        A copy of nexus.yml (in the temporary directory) whose comparisons
        have constant_sites_removed: true (its data paths do not exist,
        which does not matter, since prepare_simulations is mocked).
        """
        with open(self.sim_config) as f:
            text = f.read()
        old = "    constant_sites_removed: false\n"
        self.assertEqual(text.count(old), 1)
        path = os.path.join(self.base, "removed.yml")
        with open(path, "w") as f:
            f.write(text.replace(old, "    constant_sites_removed: true\n"))
        return path

    def warning_study(self, sim_config):
        """
        One simulation ('removed-sim', `sim_config`) and two analyses:
        'plain' (nexus.yml, as_simulated) and 'vso' (exp.yml,
        variable_sites_only), different models.
        """
        study = {
            "simulations": [{"name": "removed-sim",
                "config": os.path.relpath(sim_config, self.base)}],
            "analyses": [
                {"name": "plain",
                    "config": os.path.relpath(self.infer_configs[0], self.base)},
                {"name": "vso", "data": "variable_sites_only",
                    "config": os.path.relpath(self.infer_configs[1], self.base)},
            ],
        }
        with open(self.study_path, "w") as f:
            yaml.safe_dump(study, f, sort_keys = False)

    def run_prep_with_stderr(self, argv):
        """
        Run prep-sims with prepare_simulations mocked; return (stderr, the
        stderr written before prepare_simulations was called).
        """
        before = []
        def fake_prepare(*args, **kwargs):
            before.append(sys.stderr.getvalue())
            return {}
        with mock.patch("pycoevolity.ecoevolity.prepare_simulations",
                side_effect = fake_prepare) as prep:
            _, err = run_cli(prep_cli.main, argv)
        self.assertEqual(prep.call_count, 1)
        return err, before[0]

    def test_variable_sites_only_warning(self):
        # The simulation's config removes the constant sites of every
        # comparison, so 'vso' is the same as an as_simulated analysis
        self.warning_study(self.write_removed_config())
        err, before = self.run_prep_with_stderr(["-e", self.eco_dir,
            "--seed", 5, "-o", self.out_dir, self.study_path])
        warnings = [l for l in err.splitlines() if l.startswith("WARNING: ")]
        self.assertEqual(len(warnings), 1, msg = err)
        for s in ("removed-sim", "vso", "as_simulated"):
            self.assertIn(s, warnings[0])
        self.assertTrue(err.endswith("\n"))
        # Written before simulating
        self.assertIn(warnings[0], before)
        # The study is prepared
        self.assertEqual(
            [a["data"] for a in self.read_json()["study"]["analyses"]],
            ["as_simulated", "variable_sites_only"])

    def test_no_warning_when_constant_sites_are_kept(self):
        self.warning_study(self.sim_config)
        err, _ = self.run_prep_with_stderr(["-e", self.eco_dir,
            "--seed", 5, "-o", self.out_dir, self.study_path])
        self.assertNotIn("WARNING", err)

    def test_no_warning_with_append_to(self):
        removed = self.write_removed_config()
        self.warning_study(removed)
        self.run_prep_with_stderr(["-e", self.eco_dir,
            "--seed", 5, "-o", self.out_dir, self.study_path])
        self.assertEqual(self.read_json()["study"]["simulations"][0]["config"],
            os.path.relpath(removed, self.out_dir))
        err, _ = self.run_prep_with_stderr(["-e", self.eco_dir,
            "--seed", 6, "--append-to", self.json_path])
        self.assertNotIn("WARNING", err)
        self.assertEqual(self.read_json()["seeds"], [5, 6])

    def make_previous_study(self, simco_options = None, simulations = None,
            number_of_chains = 3, burnin = 7):
        """
        Write a hand-made simulation-data file (and empty simulation-files
        directory) as an earlier run would have.
        """
        os.makedirs(os.path.join(self.out_dir, "simulation-files"),
            exist_ok = True)
        if simco_options is None:
            simco_options = dict(DEFAULT_SIMCO_OPTIONS)
        d = {
            "study": self.expected_study(simco_options,
                number_of_chains = number_of_chains, burnin = burnin,
                relative_to = self.out_dir),
            "seeds": [5],
            "simulation_files_dir": "simulation-files",
            "simulations": simulations if simulations is not None else {},
        }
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

    def test_append_uses_recorded_settings(self):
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
        sims = new_format_simulations("sim", analysis_names = ("nexus", "exp"))
        before = self.make_previous_study(simco_options = options,
            simulations = sims)
        # A study file that differs is not used
        self.write_study_file()
        call = self.append("-s", 3, "-p", 2)
        self.assertEqual(self.passed_study(call),
            self.expected_study(options, number_of_chains = 3, burnin = 7))
        self.assertEqual(self.call_arg(call, "number_of_sims", 5), 3)
        self.assertEqual(self.call_arg(call, "number_of_procs", 6), 2)
        d = self.read_json()
        self.assertEqual(d["seeds"], [5, 6])
        self.assertEqual(d["study"], before["study"])
        # The previous simulations are kept as they were
        self.assertEqual(d["simulations"], sims)

    def assert_exit_2(self, argv, before_files = None):
        """
        Run prep-sims with `argv`, checking that it exits with status 2
        without calling prepare_simulations or writing anything. Returns the
        error message.
        """
        files_before = sorted(
            os.path.join(p, f) for p, _, fs in os.walk(self.base) for f in fs)
        contents_before = {}
        for path in files_before:
            with open(path, "rb") as f:
                contents_before[path] = f.read()
        err = io.StringIO()
        with mock.patch("pycoevolity.ecoevolity.prepare_simulations",
                return_value = {}) as prep:
            with contextlib.redirect_stderr(err), \
                    contextlib.redirect_stdout(io.StringIO()):
                with self.assertRaises(SystemExit) as cm:
                    prep_cli.main([str(a) for a in argv])
        self.assertEqual(cm.exception.code, 2)
        self.assertEqual(prep.call_count, 0)
        files_after = sorted(
            os.path.join(p, f) for p, _, fs in os.walk(self.base) for f in fs)
        self.assertEqual(files_after, files_before)
        for path in files_after:
            with open(path, "rb") as f:
                self.assertEqual(f.read(), contents_before[path], msg = path)
        return err.getvalue()

    def test_study_file_or_append_to_is_required(self):
        msg = self.assert_exit_2(["-e", self.eco_dir, "--seed", 5,
            "-o", self.out_dir])
        self.assertIn("--append-to", msg)

    def test_study_file_and_append_to_is_error(self):
        self.make_previous_study()
        self.write_study_file()
        msg = self.assert_exit_2(["-e", self.eco_dir, "--seed", 6,
            self.study_path, "--append-to", self.json_path])
        self.assertIn("--append-to", msg)

    def test_output_dir_with_append_to_is_error(self):
        self.make_previous_study()
        for opt in ("-o", "--output-dir"):
            with self.subTest(opt = opt):
                msg = self.assert_exit_2(["-e", self.eco_dir, "--seed", 6,
                    opt, os.path.join(self.base, "new-out"),
                    "--append-to", self.json_path])
                self.assertIn("--append-to", msg)

    def test_removed_options_are_errors(self):
        self.write_study_file()
        cases = [
            ["-c", self.sim_config],
            ["--sim-config", self.sim_config],
            ["-r", 3],
            ["--number-of-chains", 3],
            ["-b", 10],
            ["--burnin", 10],
        ] + [[opt, *args] for opt, args in REMOVED_SIMCO_OPTION_ARGS.items()]
        for args in cases:
            with self.subTest(args = args):
                self.assert_exit_2(["-e", self.eco_dir, "--seed", 5,
                    "-o", self.out_dir, *args, self.study_path])
        # Inference configs are no longer positional arguments
        with self.subTest(args = "inference configs"):
            self.assert_exit_2(["-e", self.eco_dir, "--seed", 5,
                "-o", self.out_dir, self.study_path, *self.infer_configs])

    def test_removed_options_with_append_to_are_errors(self):
        self.make_previous_study()
        for args in (["-r", 2], ["-b", 101], ["--nexus"],
                ["-c", self.sim_config]):
            with self.subTest(args = args):
                self.assert_exit_2(["-e", self.eco_dir, "--seed", 6, *args,
                    "--append-to", self.json_path])

    def test_bad_study_file_is_error_and_nothing_is_written(self):
        files_before = sorted(
            os.path.join(p, f) for p, _, fs in os.walk(self.base) for f in fs)
        bad_studies = (
            # Unknown key
            {"simulations": [{"name": "s", "config":
                os.path.relpath(self.sim_config, self.base), "nexsu": True}],
             "analyses": [{"name": "a", "config":
                os.path.relpath(self.infer_configs[1], self.base)}]},
            # Missing config file
            {"simulations": [{"name": "s", "config": "no-such-config.yml"}],
             "analyses": [{"name": "a", "config":
                os.path.relpath(self.infer_configs[1], self.base)}]},
        )
        for study in bad_studies:
            with self.subTest(study = study):
                with open(self.study_path, "w") as f:
                    yaml.safe_dump(study, f, sort_keys = False)
                with mock.patch("pycoevolity.ecoevolity.prepare_simulations",
                        return_value = {}) as prep:
                    msg = run_cli_error(prep_cli.main, ["-e", self.eco_dir,
                        "--seed", 5, "-o", self.out_dir, self.study_path])
                self.assertIn(self.study_path, msg)
                self.assertEqual(prep.call_count, 0)
                self.assertFalse(os.path.exists(self.json_path))
                files_after = sorted(
                    os.path.join(p, f) for p, _, fs in os.walk(self.base)
                    for f in fs)
                self.assertEqual(files_after,
                    sorted(files_before + [self.study_path]))

    def test_append_allowed_options(self):
        self.make_previous_study()
        call = self.append(
            "-s", 7,
            "-p", 3,
            "--number-of-sims", 7,
            "--number-of-procs", 3,
            "--ecoevolity-dir", self.eco_dir,
        )
        self.assertEqual(self.call_arg(call, "number_of_sims", 5), 7)
        self.assertEqual(self.call_arg(call, "number_of_procs", 6), 3)
        self.assertEqual(
            os.path.abspath(self.call_arg(call, "eco_exe_dir", 4)),
            os.path.abspath(self.eco_dir))
        self.assertEqual(self.read_json()["seeds"], [5, 6])

    def test_help(self):
        out = io.StringIO()
        with contextlib.redirect_stdout(out), \
                contextlib.redirect_stderr(io.StringIO()):
            with self.assertRaises(SystemExit) as cm:
                prep_cli.main(["--help"])
        self.assertEqual(cm.exception.code, 0)
        help_text = out.getvalue()
        # The help of each option, from its line to the next option's
        for opt, default in (("-s", "100"), ("-p", "4")):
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
        for opt in [*REMOVED_SIMCO_OPTION_ARGS, "--sim-config",
                "--number-of-chains", "--burnin"]:
            self.assertNotIn(opt, help_text)
        # The study file is explained, with a pointer to its documentation
        # page (docs/study-file.qmd); the text may be wrapped anywhere
        flat = re.sub(r"\s+", " ", help_text).lower()
        self.assertIn("study file", flat)
        self.assertIn("study-file", re.sub(r"\s+", "", help_text).lower())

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
    Simulation-data files written before the study file (without "study")
    are rejected by pyco-eco-analyze-sims, pyco-eco-sum-sims, and
    pyco-eco-prep-sims --append-to before anything is run or written. A fake
    (exits with 1) 'ecoevolity' is given with -e; the functions that would
    run programs are mocked to check they are not called.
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

    def rel_config(self, name):
        return os.path.relpath(os.path.join(STUDY_DIR, "configs", name),
            self.out_dir)

    def write_json(self, d):
        # Not indented as the tools write it, so a rewrite would show
        with open(self.json_path, "w") as f:
            json.dump(d, f)
        with open(self.json_path, "rb") as f:
            self.json_before = f.read()
        self.files_before = {
            d: sorted(os.listdir(d))
                for d in (self.out_dir, self.sim_files_dir)}

    def write_old_study(self, version = "labels"):
        """
        version "labels": as written before the study file (with the
        variable sites of each data set recorded with labels); "counts": as
        written before that (numbers of variable sites, no simcoevolity
        options).
        """
        sim_config = self.rel_config("nexus.yml")
        infer_configs = [self.rel_config(c) for c in ("nexus.yml", "exp.yml")]
        d = {
            "seeds": [5],
            "simulation_configs": [sim_config],
            "inference_configs": infer_configs,
            "number_of_chains": 2,
            "burnin": 7,
            "simulation_files_dir": "simulation-files",
        }
        if version == "labels":
            d["simcoevolity_options"] = dict(DEFAULT_SIMCO_OPTIONS)
            d["simulations"] = old_format_simulations(sim_config,
                infer_configs, variable_sites = (
                    [{"population_labels": ["c1sp1", "c1sp2"],
                      "number_of_variable_sites": 76},
                     {"population_labels": ["c2sp1", "c2sp2"],
                      "number_of_variable_sites": 77},
                     {"population_labels": ["c3sp1", "c3sp2"],
                      "number_of_variable_sites": 82}],
                    None))
        else:
            d["simulations"] = old_format_simulations(sim_config,
                infer_configs,
                variable_sites_key = "numbers_of_variable_sites",
                variable_sites = ([76, 77, 82], None))
        self.write_json(d)

    def write_new_study(self):
        d = {
            "study": {
                "simulations": [{
                    "name": "sim",
                    "label": "sim",
                    "config": self.rel_config("nexus.yml"),
                    "simcoevolity_options": dict(DEFAULT_SIMCO_OPTIONS),
                }],
                "analyses": [
                    {"name": n, "label": n, "config": self.rel_config(c),
                        "data": "as_simulated"}
                    for n, c in (("nexus", "nexus.yml"), ("exp", "exp.yml"))],
                "number_of_chains": 2,
                "burnin": 7,
            },
            "seeds": [5],
            "simulation_files_dir": "simulation-files",
            "simulations": hand_made_simulations("sim",
                analysis_names = ("nexus", "exp")),
        }
        self.write_json(d)

    def assert_rejected(self, main, argv):
        msg = run_cli_error(main, argv)
        self.assertIn(self.json_path, msg)
        self.assertIn("pyco-eco-prep-sims", msg)
        with open(self.json_path, "rb") as f:
            self.assertEqual(f.read(), self.json_before)
        for d, files in self.files_before.items():
            self.assertEqual(sorted(os.listdir(d)), files)
        return msg

    def test_analyze_sims(self):
        for version in ("labels", "counts"):
            with self.subTest(version = version):
                self.write_old_study(version)
                with mock.patch("pycoevolity.ecoevolity.run_analyses_on_sims",
                            return_value = 0) as run_analyses, \
                        mock.patch("pycoevolity.ecoevolity.run_ecoevolity") as run_eco:
                    self.assert_rejected(analyze_cli.main,
                        ["-e", self.eco_dir, "-p", 1, self.json_path])
                self.assertEqual(run_analyses.call_count, 0)
                self.assertEqual(run_eco.call_count, 0)

    def test_sum_sims(self):
        for version in ("labels", "counts"):
            with self.subTest(version = version):
                self.write_old_study(version)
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
        for version in ("labels", "counts"):
            with self.subTest(version = version):
                self.write_old_study(version)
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
        # A file in the new format gets to running the analyses
        self.write_new_study()
        with mock.patch("pycoevolity.ecoevolity.run_analyses_on_sims",
                return_value = 0) as run_analyses:
            run_cli(analyze_cli.main,
                ["-e", self.eco_dir, "-p", 1, self.json_path])
        self.assertEqual(run_analyses.call_count, 1)

    def test_analyze_sims_passes_data_treatments(self):
        # The data treatments of the study's analyses (an entry without
        # "data" is as_simulated)
        self.write_new_study()
        d = json.loads(self.json_before)
        d["study"]["analyses"] = [
            {"name": "nexus", "label": "nexus",
                "config": self.rel_config("nexus.yml"),
                "data": "variable_sites_only"},
            {"name": "exp", "label": "exp",
                "config": self.rel_config("exp.yml")},
            {"name": "one", "label": "one",
                "config": self.rel_config("exp.yml"),
                "data": "one_snp_per_locus"},
        ]
        self.write_json(d)
        with mock.patch("pycoevolity.ecoevolity.run_analyses_on_sims",
                return_value = 0) as run_analyses:
            run_cli(analyze_cli.main,
                ["-e", self.eco_dir, "-p", 1, self.json_path])
        self.assertEqual(run_analyses.call_count, 1)
        kwargs = run_analyses.call_args.kwargs
        self.assertEqual(kwargs["data_treatments"], {
            "nexus": "variable_sites_only",
            "exp": "as_simulated",
            "one": "one_snp_per_locus",
        })
        # The relax option for the other chains is unchanged
        self.assertFalse(kwargs.get("relax_constant_sites", False))


class EcoOptionNamesTestCase(unittest.TestCase):
    """
    The short options of the pyco-eco-* tools mean the same thing in every
    tool (-e ecoevolity dir, -p processes, -o output dir, -s number of sims,
    -b burn-in); options that used other meanings of these letters have only
    long forms.
    """

    def setUp(self):
        # Any existing file will do for the tools' path arguments
        self.path = os.path.join(STUDY_DIR, "configs", "exp.yml")

    def parse_ok(self, parse, argv):
        with contextlib.redirect_stdout(io.StringIO()), \
                contextlib.redirect_stderr(io.StringIO()):
            return parse([str(a) for a in argv])

    def assert_rejected(self, parse, argv):
        with contextlib.redirect_stdout(io.StringIO()), \
                contextlib.redirect_stderr(io.StringIO()):
            with self.assertRaises(SystemExit) as cm:
                parse([str(a) for a in argv])
        self.assertEqual(cm.exception.code, 2)

    def test_viz_output_dir(self):
        args = self.parse_ok(viz_cli.parse_cli_args,
            ["-o", "plots", self.path])
        self.assertEqual(args.output_dir, "plots")
        args = self.parse_ok(viz_cli.parse_cli_args,
            ["--output-dir", "plots", self.path])
        self.assertEqual(args.output_dir, "plots")

    def test_viz_order(self):
        args = self.parse_ok(viz_cli.parse_cli_args,
            ["--order", "b; a", self.path])
        self.assertEqual(args.order, "b; a")
        self.assert_rejected(viz_cli.parse_cli_args,
            ["--config-label-order", "b; a", self.path])

    def test_viz_long_only_options(self):
        args = self.parse_ok(viz_cli.parse_cli_args, [
            "--label-sep", ",",
            "--plot-height", 3.5,
            "--violin-plot-height", 6.5,
            self.path])
        self.assertEqual(args.label_sep, ",")
        self.assertEqual(args.plot_height, 3.5)
        self.assertEqual(args.violin_plot_height, 6.5)
        for flag, value in (("-s", ","), ("-p", 3.5), ("-v", 6.5)):
            with self.subTest(flag = flag):
                self.assert_rejected(viz_cli.parse_cli_args,
                    [flag, value, self.path])

    def test_viz_kept_short_options(self):
        args = self.parse_ok(viz_cli.parse_cli_args, [
            "-c", "a", "b",
            "-f", self.path,
            self.path])
        self.assertEqual([list(c) for c in args.comparison], [["a", "b"]])
        self.assertEqual(args.parameter_file, self.path)

    def test_viz_heatmap_counts(self):
        args = self.parse_ok(viz_cli.parse_cli_args, [self.path])
        self.assertFalse(args.heatmap_counts)
        args = self.parse_ok(viz_cli.parse_cli_args,
            ["--heatmap-counts", self.path])
        self.assertTrue(args.heatmap_counts)

    def test_sum_cred_interval(self):
        args = self.parse_ok(sum_cli.parse_cli_args, [self.path])
        self.assertEqual(args.cred_interval, 95)
        args = self.parse_ok(sum_cli.parse_cli_args,
            ["--cred-interval", 90, self.path])
        self.assertEqual(args.cred_interval, 90)
        self.assert_rejected(sum_cli.parse_cli_args,
            ["-c", 90, self.path])
        self.assert_rejected(sum_cli.parse_cli_args,
            ["--cred-interval-percent", 90, self.path])

    def test_sum_passes_cred_interval(self):
        # --cred-interval sets the percent of the credible intervals in the
        # summary
        with mock.patch("pycoevolity.ecoevolity.parse_sim_results",
                return_value = pd.DataFrame({"a": [1]})) as parse, \
                mock.patch("pandas.DataFrame.to_csv"):
            run_cli(sum_cli.main, ["-p", 1, "--cred-interval", 90,
                self.path])
        self.assertEqual(parse.call_count, 1)
        self.assertEqual(parse.call_args.kwargs["interval_percent"], 90)

    def test_vet_step(self):
        args = self.parse_ok(vet_cli.parse_cli_args, [self.path])
        self.assertEqual(args.step, 1)
        args = self.parse_ok(vet_cli.parse_cli_args,
            ["--step", 3, self.path])
        self.assertEqual(args.step, 3)
        self.assert_rejected(vet_cli.parse_cli_args,
            ["-s", 3, self.path])

    def test_short_options_mean_the_same_thing(self):
        # The help of each tool pairs each family short option with its one
        # long option (or does not have the short option)
        family = {
            "-e": "--ecoevolity-dir",
            "-p": "--number-of-procs",
            "-o": "--output-dir",
            "-s": "--number-of-sims",
            "-b": "--burnin",
        }
        tools = {
            "pyco-eco-prep-sims": prep_cli,
            "pyco-eco-analyze-sims": analyze_cli,
            "pyco-eco-sum-sims": sum_cli,
            "pyco-eco-viz-sims": viz_cli,
            "pyco-eco-vet-prior": vet_cli,
        }
        for name, module in tools.items():
            out = io.StringIO()
            with contextlib.redirect_stdout(out), \
                    contextlib.redirect_stderr(io.StringIO()):
                with self.assertRaises(SystemExit):
                    module.parse_cli_args(["--help"])
            pairs = dict(re.findall(r"^\s+(-[a-zA-Z]),\s+(--[a-z0-9-]+)",
                out.getvalue(), flags = re.MULTILINE))
            for short, long in family.items():
                if short in pairs:
                    with self.subTest(tool = name, option = short):
                        self.assertEqual(pairs[short], long)


class PriorPlotLabelsTestCase(unittest.TestCase):

    def tearDown(self):
        matplotlib.pyplot.close("all")

    def test_cdf_y_label(self):
        fig, ax = matplotlib.pyplot.subplots()
        pycoevolity.plotting.ax_compare_samples_to_cdf(ax,
            [0.1, 0.5, 0.2, 0.9, 0.4], scipy.stats.expon(scale = 0.5))
        self.assertEqual(ax.get_ylabel(), "Cumulative probability")

    def test_nevents_ticks_are_whole_numbers(self):
        fig, ax = matplotlib.pyplot.subplots()
        pycoevolity.plotting.ax_compare_nevents_samples_to_cdf(ax,
            [1, 2, 2, 3, 1, 2], [1, 1, 2, 2, 3, 3, 2], 3)
        fig.canvas.draw()
        lower, upper = ax.get_xlim()
        ticks = [t for t in ax.get_xticks() if lower <= t <= upper]
        self.assertEqual(ticks, [1.0, 2.0, 3.0])


class ViolinGridCutTestCase(unittest.TestCase):

    def test_violins_stay_within_the_data(self):
        # The violins' densities stop at the smallest and largest values,
        # so probabilities do not appear to go below 0 or above 1
        df = pd.DataFrame({
            "value": [0.05, 0.9, 0.95, 0.99, 0.1, 0.4, 0.5, 0.6],
            "sim": ["s1"] * 8,
            "infer": ["i1", "i2"] * 4,
            "id": ["a", "a", "b", "b", "c", "c", "d", "d"],
        })
        grid = pycoevolity.plotting.plot_violin_grid(
            data = df,
            value_col = "value",
            plot_col = "sim",
            categorical_col = "infer",
            spaghettify_col = "id",
        )
        try:
            ys = []
            for ax in grid.axes.flat:
                for collection in ax.collections:
                    if isinstance(collection,
                            matplotlib.collections.PolyCollection):
                        for path in collection.get_paths():
                            ys.extend(path.vertices[:, 1])
            self.assertGreater(len(ys), 0)
            self.assertGreaterEqual(min(ys), 0.05 - 1e-9)
            self.assertLessEqual(max(ys), 0.99 + 1e-9)
        finally:
            matplotlib.pyplot.close(grid.figure)

    def test_comparison_labels_inside_axes(self):
        # The labels of the comparison brackets (drawn above the violins)
        # are inside the plot, not over its title
        df = pd.DataFrame({
            "value": [0.05, 0.9, 0.95, 0.99, 0.1, 0.4, 0.5, 0.6,
                      0.2, 0.3, 0.7, 0.8],
            "sim": ["s1"] * 12,
            "infer": ["i1", "i2", "i3"] * 4,
            "id": ["a"] * 3 + ["b"] * 3 + ["c"] * 3 + ["d"] * 3,
        })
        grid = pycoevolity.plotting.plot_violin_grid(
            data = df,
            value_col = "value",
            plot_col = "sim",
            categorical_col = "infer",
            spaghettify_col = "id",
            comparisons = [("i1", "i2"), ("i1", "i3")],
        )
        try:
            fig = grid.figure
            fig.canvas.draw()
            renderer = fig.canvas.get_renderer()
            ax = grid.axes.flat[0]
            labels = [t for t in ax.texts if "p =" in t.get_text()]
            self.assertEqual(len(labels), 2)
            axes_top = ax.get_window_extent(renderer).y1
            for label in labels:
                self.assertLessEqual(label.get_window_extent(renderer).y1,
                    axes_top)
        finally:
            matplotlib.pyplot.close(grid.figure)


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
