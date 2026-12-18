#! /usr/bin/env python

"""
Tests of the parsing and summarizing functions in pycoevolity.ecoevolity that
do not run ecoevolity's programs.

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
import shutil
import contextlib
import unittest
import logging

from pycoevolity import ecoevolity
from pycoevolity import ecoevolity_config as eco_config
from pycoevolity import errors
from pycoevolity.test.support import package_paths
from pycoevolity.test.support.pycoevolity_test_case import PycoevolityTestCase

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


def comps(*paths):
    return [{"comparison": {"path": p}} for p in paths]

class GetComparisonMapTestCase(unittest.TestCase):
    """
    simcoevolity names a simulated data file by prefixing the name of the
    original file (e.g., 'a.yml' -> 'seed-1-simcoevolity-sim-0-a.yml'). The
    map goes from inference-config comparison index to simulation-config
    comparison index.
    """

    sim_prefix = "seed-1-simcoevolity-sim-0-"

    def sim_comps(self, *names):
        return comps(*(self.sim_prefix + n for n in names))

    def test_same_order(self):
        m = ecoevolity.get_comparison_map(
            self.sim_comps("a.yml", "b.yml"),
            comps("../data/a.yml", "../data/b.yml"))
        self.assertEqual(m, {0: 0, 1: 1})

    def test_different_order(self):
        m = ecoevolity.get_comparison_map(
            self.sim_comps("a.yml", "b.yml", "c.yml"),
            comps("c.yml", "a.yml", "b.yml"))
        self.assertEqual(m, {0: 2, 1: 0, 2: 1})

    def test_one_name_ends_with_another(self):
        # 'b.yml' must not match the simulated file for 'ab.yml'
        m = ecoevolity.get_comparison_map(
            self.sim_comps("ab.yml", "b.yml"),
            comps("b.yml", "ab.yml"))
        self.assertEqual(m, {0: 1, 1: 0})

    def test_unmatched_comparison_is_error(self):
        with self.assertRaises(errors.PycoevolityError):
            ecoevolity.get_comparison_map(
                self.sim_comps("a.yml", "b.yml"),
                comps("a.yml", "c.yml"))

    def test_different_number_of_comparisons_is_error(self):
        with self.assertRaises(errors.PycoevolityError):
            ecoevolity.get_comparison_map(
                self.sim_comps("a.yml", "b.yml"),
                comps("a.yml"))

    def test_two_inference_comparisons_matching_one_is_error(self):
        # Two data files with the same name in different directories
        with self.assertRaises(errors.PycoevolityError):
            ecoevolity.get_comparison_map(
                self.sim_comps("a.yml", "b.yml"),
                comps("x/a.yml", "y/a.yml"))


class CreateSimConfigsTestCase(PycoevolityTestCase):
    """
    create_sim_configs writes a copy of each inference config next to the
    simulation config, named '<sim config name>-<inference config name>.yml',
    with each comparison's data path and data-format settings taken from the
    matching comparison of the simulation config.
    """

    data_keys = (
        "genotypes_are_diploid",
        "markers_are_dominant",
        "population_name_delimiter",
        "population_name_is_prefix",
        "constant_sites_removed",
    )

    def setUp(self):
        self.set_up()
        self.sim_dir = self.get_test_subdir(prefix = "sims-")
        self.infer_dir = self.get_test_subdir(prefix = "configs-")
        self.sim_path = os.path.join(self.sim_dir,
            "seed-1-simcoevolity-sim-0-config.yml")
        self.infer_path = os.path.join(self.infer_dir, "infer.yml")
        sim_comp = lambda name, flag: {"comparison": {
            "path": f"seed-1-simcoevolity-sim-0-{name}",
            "ploidy": 2,
            "genotypes_are_diploid": flag,
            "markers_are_dominant": False,
            "population_name_delimiter": "-",
            "population_name_is_prefix": True,
            "constant_sites_removed": flag,
            "equal_population_sizes": True,
        }}
        eco_config.write_yaml_config(
            {"comparisons": [sim_comp("a.yml", True), sim_comp("b.yml", False)]},
            self.sim_path)
        infer_comp = lambda name: {"comparison": {
            "path": f"../data/{name}",
            "ploidy": 1,
            "genotypes_are_diploid": None,
            "markers_are_dominant": None,
            "population_name_delimiter": " ",
            "population_name_is_prefix": False,
            "constant_sites_removed": None,
            "equal_population_sizes": False,
            "parameters": {"freq_1": {"value": 0.5, "estimate": False}},
        }}
        self.infer_config = {
            "event_time_prior": {"exponential_distribution": {"mean": 0.1}},
            # inference order differs from the simulation order
            "comparisons": [infer_comp("b.yml"), infer_comp("a.yml")],
        }
        eco_config.write_yaml_config(self.infer_config, self.infer_path)
        for p in (self.sim_path, self.infer_path):
            self.register_file(p)

    def tearDown(self):
        for path, dirs, files in os.walk(self.temp_fs.base_dir):
            for f in files:
                self.register_file(os.path.join(path, f))
        self.tear_down()

    def test_create_sim_configs(self):
        ret = ecoevolity.create_sim_configs(self.sim_path, [self.infer_path])
        expected_path = os.path.join(self.sim_dir,
            "seed-1-simcoevolity-sim-0-config-infer.yml")
        self.assertEqual(ret, [(expected_path, self.infer_path)])
        c = eco_config.get_yaml_config(expected_path)
        self.assertEqual(c["event_time_prior"],
            self.infer_config["event_time_prior"])
        self.assertEqual(len(c["comparisons"]), 2)
        # (inference comparison, simulated file, settings of simulated file)
        for comp, name, flag in (
                (c["comparisons"][0]["comparison"], "b.yml", False),
                (c["comparisons"][1]["comparison"], "a.yml", True)):
            self.assertEqual(comp["path"], f"seed-1-simcoevolity-sim-0-{name}")
            self.assertEqual(comp["genotypes_are_diploid"], flag)
            self.assertEqual(comp["markers_are_dominant"], False)
            self.assertEqual(comp["population_name_delimiter"], "-")
            self.assertEqual(comp["population_name_is_prefix"], True)
            self.assertEqual(comp["constant_sites_removed"], flag)
            # Modeling settings come from the inference config
            self.assertEqual(comp["ploidy"], 1)
            self.assertEqual(comp["equal_population_sizes"], False)
            self.assertEqual(comp["parameters"],
                {"freq_1": {"value": 0.5, "estimate": False}})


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
            sim_config_name = "sim.yml",
            inference_config_name = "infer.yml",
            true_values = ecoevolity.parse_true_values(HAND_TRUE_VALUES),
            state_log_paths = HAND_LOGS,
            run_times = [10, 20],
            parameter_names = HAND_FREE_PARAMETERS,
            numbers_of_variable_sites = [100, 200],
            include_time_in_coal_units = False,
            burnin = 1,
        )
        args.update(kwargs)
        return ecoevolity.parse_sim_rep_results(**args)

    def test_run_info(self):
        r = self.parse()
        self.assertEqual(r["simulation_id"], "1-0")
        self.assertEqual(r["simulation_config"], "sim.yml")
        self.assertEqual(r["inference_config"], "infer.yml")
        self.assertEqual(r["mean_run_time"], 15)
        self.assertEqual(r["median_run_time"], 15)
        self.assertEqual(r["min_run_time"], 10)
        self.assertEqual(r["sample_size"], 8)
        self.assertEqual(r["n_var_sites_a1"], 100)
        self.assertEqual(r["n_var_sites_b1"], 200)

    def test_config_labels(self):
        r = self.parse(config_labels = {"sim.yml": "Sim", "infer.yml": "Infer"})
        self.assertEqual(r["simulation_config"], "Sim")
        self.assertEqual(r["inference_config"], "Infer")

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


class AppendResultsTestCase(unittest.TestCase):

    def test_append_to_existing_config(self):
        prev = {"simulations": {"sim.yml": {"a.txt.gz": {"x": 1}}}}
        ecoevolity.append_results(prev, {"sim.yml": {"b.txt.gz": {"x": 2}}})
        self.assertEqual(prev, {"simulations": {"sim.yml": {
            "a.txt.gz": {"x": 1}, "b.txt.gz": {"x": 2}}}})

    def test_append_new_config(self):
        prev = {"simulations": {"sim.yml": {"a.txt.gz": {"x": 1}}}}
        ecoevolity.append_results(prev, {"sim2.yml": {"b.txt.gz": {"x": 2}}})
        self.assertEqual(prev, {"simulations": {
            "sim.yml": {"a.txt.gz": {"x": 1}},
            "sim2.yml": {"b.txt.gz": {"x": 2}}}})

    def test_duplicate_simulation_is_error(self):
        prev = {"simulations": {"sim.yml": {"a.txt.gz": {"x": 1}}}}
        with self.assertRaises(errors.PycoevolityError):
            ecoevolity.append_results(prev, {"sim.yml": {"a.txt.gz": {"x": 2}}})


if __name__ == '__main__':
    unittest.main()
