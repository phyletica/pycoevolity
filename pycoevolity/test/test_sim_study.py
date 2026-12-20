#! /usr/bin/env python

"""
Tests of `pycoevolity.sim_study.parse_study_file`, which reads and validates
the YAML study file of a simulation study (the input of pyco-eco-prep-sims).

Each test writes a study file and small ecoevolity configs into a temporary
directory:

    <tmp>/study.yml
    <tmp>/configs/<name>.yml

The parser reads only the YAML of the configs (for the constant-sites rule
and the identical-analyses rule), so the configs have only
`global_comparison_settings` (when a test needs it), `comparisons` with data
paths ('../data/<x>.nex') that do not exist, and, when a test needs configs
that differ in a model setting, an `event_time_prior`.

Note that the configs written by `write_config` with the same settings are
the same model (they differ at most in the keys that replicate configs take
from the simulation config), so two analyses of them with the same `data`
are identical (an error).

The expected values are written out by hand from the study files.
"""

import os
import math
import unittest
import logging

import yaml

from pycoevolity import errors
from pycoevolity.test.support.pycoevolity_test_case import PycoevolityTestCase

_LOG = logging.getLogger(__name__)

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

# The data paths of the comparisons of the configs written by `write_config`
COMP_PATHS = ("../data/alpha-comp.nex", "../data/beta-comp.nex",
    "../data/gamma-comp.nex")


def parse_study_file(path):
    # Imported here, so that the other tests of the suite run (and these
    # fail one by one) when the module is missing
    from pycoevolity import sim_study
    return sim_study.parse_study_file(path)

def study_warnings(study):
    from pycoevolity import sim_study
    return sim_study.study_warnings(study)

def event_time_prior(mean):
    """A model setting, to make configs that are different models."""
    return {"event_time_prior": {"exponential_distribution": {
        "mean": {"value": mean, "estimate": False}}}}


class StudyFileTestCase(PycoevolityTestCase):

    def setUp(self):
        self.set_up()
        self.base = self.temp_fs.base_dir
        self.config_dir = os.path.join(self.base, "configs")
        os.mkdir(self.config_dir)
        self.study_path = os.path.join(self.base, "study.yml")
        # A config with no constant-sites setting
        self.write_config("sim.yml")
        self.write_config("infer.yml")

    def tearDown(self):
        for path, dirs, files in os.walk(self.base):
            for d in dirs:
                self.register_dir(os.path.join(path, d))
            for f in files:
                self.register_file(os.path.join(path, f))
        self.tear_down()

    def write_config(self, name, global_setting = "absent",
            comparison_settings = ("absent", "absent", "absent"),
            extra = None):
        """
        Write configs/<name> with three comparisons (COMP_PATHS). Each
        setting is True, False, or "absent" (the key is left out); the
        comparison settings are per comparison. `extra` (a dict) is added
        to the top level of the config (e.g., a model setting).
        """
        config = {}
        if extra:
            config.update(extra)
        if global_setting != "absent":
            config["global_comparison_settings"] = {
                "ploidy": 2,
                "constant_sites_removed": global_setting,
            }
        comps = []
        for path, setting in zip(COMP_PATHS, comparison_settings):
            comp = {"path": path}
            if setting != "absent":
                comp["constant_sites_removed"] = setting
            comps.append({"comparison": comp})
        config["comparisons"] = comps
        path = os.path.join(self.config_dir, name)
        with open(path, "w") as f:
            yaml.safe_dump(config, f, sort_keys = False)
        return path

    def write_yaml_config(self, name, config):
        """Write the dict `config` to configs/<name>."""
        path = os.path.join(self.config_dir, name)
        with open(path, "w") as f:
            yaml.safe_dump(config, f, sort_keys = False)
        return path

    def write_study(self, study, path = None):
        if path is None:
            path = self.study_path
        with open(path, "w") as f:
            if isinstance(study, str):
                f.write(study)
            else:
                yaml.safe_dump(study, f, sort_keys = False)
        return path

    def abs_config(self, name):
        return os.path.abspath(os.path.join(self.config_dir, name))

    def minimal_study(self, **sim_options):
        sim = {"name": "sim", "config": "configs/sim.yml"}
        if sim_options:
            sim["simcoevolity_options"] = dict(sim_options)
        return {
            "simulations": [sim],
            "analyses": [{"name": "infer", "config": "configs/infer.yml"}],
        }

    def parse(self, study):
        self.write_study(study)
        return parse_study_file(self.study_path)

    def assert_error(self, study, *expected_in_message, alternatives = ()):
        """
        Parse `study` and check that it raises StudyFileError whose message
        names the study file and contains each of `expected_in_message` and
        at least one string of each tuple in `alternatives`.
        """
        self.write_study(study)
        with self.assertRaises(errors.StudyFileError) as cm:
            parse_study_file(self.study_path)
        msg = str(cm.exception)
        self.assertIn(self.study_path, msg)
        for s in expected_in_message:
            self.assertIn(s, msg)
        for alts in alternatives:
            self.assertTrue(any(a in msg for a in alts),
                msg = f"none of {alts} in error message:\n{msg}")
        return msg


class StudyFileErrorTestCase(unittest.TestCase):

    def test_is_pycoevolity_error(self):
        self.assertTrue(issubclass(errors.StudyFileError,
            errors.PycoevolityError))


class ParseStudyFileTestCase(StudyFileTestCase):

    def test_full_example(self):
        # Two simulations (not in alphabetical order, to check the order is
        # kept) of the same config, two analyses of the same config (with
        # different data, so they are not identical), and an analysis of
        # another config (another model) given by an absolute path
        self.write_config("other.yml",
            extra = {"event_time_prior": {"exponential_distribution":
                {"mean": {"value": 0.5, "estimate": False}}}})
        study = {
            "simulations": [
                {
                    "name": "zeta",
                    "label": "Linked loci",
                    "config": "configs/sim.yml",
                    "simcoevolity_options": {
                        "singleton_sample_probability": 0.5,
                        "locus_size": 1,
                        "max_one_variable_site_per_locus": False,
                        "charsets": True,
                        "nexus": True,
                        "relax_constant_sites": True,
                        "relax_missing_sites": True,
                        "relax_triallelic_sites": True,
                    },
                },
                {
                    "name": "alpha",
                    "config": "configs/sim.yml",
                    "simcoevolity_options": {
                        "locus_size": 100,
                        "max_one_variable_site_per_locus": True,
                    },
                },
                {
                    "name": "Mid.dle_2-x",
                    "label": "Middle",
                    "config": "configs/../configs/sim.yml",
                    "simcoevolity_options": {},
                },
            ],
            "analyses": [
                {
                    "name": "as-simulated",
                    "label": "As simulated",
                    "config": "configs/infer.yml",
                    "data": "as_simulated",
                },
                {
                    "name": "again",
                    "config": "configs/infer.yml",
                    "data": "variable_sites_only",
                },
                {
                    "name": "1st",
                    "label": "Other",
                    "config": self.abs_config("other.yml"),
                },
            ],
            "number_of_chains": 3,
            "burnin": 0,
        }
        expected = {
            "simulations": [
                {
                    "name": "zeta",
                    "label": "Linked loci",
                    "config": self.abs_config("sim.yml"),
                    "simcoevolity_options": {
                        "singleton_sample_probability": 0.5,
                        "locus_size": 1,
                        "max_one_variable_site_per_locus": False,
                        "charsets": True,
                        "nexus": True,
                        "relax_constant_sites": True,
                        "relax_missing_sites": True,
                        "relax_triallelic_sites": True,
                    },
                },
                {
                    "name": "alpha",
                    "label": "alpha",
                    "config": self.abs_config("sim.yml"),
                    "simcoevolity_options": {
                        "singleton_sample_probability": None,
                        "locus_size": 100,
                        "max_one_variable_site_per_locus": True,
                        "charsets": False,
                        "nexus": False,
                        "relax_constant_sites": False,
                        "relax_missing_sites": False,
                        "relax_triallelic_sites": False,
                    },
                },
                {
                    "name": "Mid.dle_2-x",
                    "label": "Middle",
                    "config": self.abs_config("sim.yml"),
                    "simcoevolity_options": DEFAULT_SIMCO_OPTIONS,
                },
            ],
            "analyses": [
                {
                    "name": "as-simulated",
                    "label": "As simulated",
                    "config": self.abs_config("infer.yml"),
                    "data": "as_simulated",
                },
                {
                    "name": "again",
                    "label": "again",
                    "config": self.abs_config("infer.yml"),
                    "data": "variable_sites_only",
                },
                {
                    "name": "1st",
                    "label": "Other",
                    "config": self.abs_config("other.yml"),
                    "data": "as_simulated",
                },
            ],
            "number_of_chains": 3,
            "burnin": 0,
        }
        self.assertEqual(self.parse(study), expected)

    def test_minimal_study_gets_defaults(self):
        expected = {
            "simulations": [{
                "name": "sim",
                "label": "sim",
                "config": self.abs_config("sim.yml"),
                "simcoevolity_options": DEFAULT_SIMCO_OPTIONS,
            }],
            "analyses": [{
                "name": "infer",
                "label": "infer",
                "config": self.abs_config("infer.yml"),
                "data": "as_simulated",
            }],
            "number_of_chains": 2,
            "burnin": 101,
        }
        self.assertEqual(self.parse(self.minimal_study()), expected)

    def test_minimal_study_as_text(self):
        # The same, written by hand
        expected = {
            "simulations": [{
                "name": "sim",
                "label": "sim",
                "config": self.abs_config("sim.yml"),
                "simcoevolity_options": DEFAULT_SIMCO_OPTIONS,
            }],
            "analyses": [{
                "name": "infer",
                "label": "infer",
                "config": self.abs_config("infer.yml"),
                "data": "as_simulated",
            }],
            "number_of_chains": 2,
            "burnin": 101,
        }
        self.assertEqual(self.parse(
            "simulations:\n"
            "  - name: sim\n"
            "    config: configs/sim.yml\n"
            "analyses:\n"
            "  - name: infer\n"
            "    config: configs/infer.yml\n"),
            expected)

    def test_config_paths_are_relative_to_study_file(self):
        # The study file is in a subdirectory; its configs are in
        # ../configs. A 'configs/sim.yml' relative to the current directory
        # is not used.
        sub = os.path.join(self.base, "sub")
        os.mkdir(sub)
        study_path = os.path.join(sub, "study.yml")
        self.write_study({
            "simulations": [{"name": "s", "config": "../configs/sim.yml"}],
            "analyses": [{"name": "a", "config": "../configs/infer.yml"}],
        }, path = study_path)
        cwd = os.getcwd()
        os.chdir(sub)
        try:
            d = parse_study_file(study_path)
        finally:
            os.chdir(cwd)
        self.assertEqual(d["simulations"][0]["config"],
            self.abs_config("sim.yml"))
        self.assertEqual(d["analyses"][0]["config"],
            self.abs_config("infer.yml"))

        # 'configs/sim.yml' exists relative to the current directory (the
        # temporary directory), but not relative to the study file
        self.write_study({
            "simulations": [{"name": "s", "config": "configs/sim.yml"}],
            "analyses": [{"name": "a", "config": "../configs/infer.yml"}],
        }, path = study_path)
        os.chdir(self.base)
        try:
            with self.assertRaises(errors.StudyFileError) as cm:
                parse_study_file(study_path)
        finally:
            os.chdir(cwd)
        self.assertIn(study_path, str(cm.exception))

    def test_singleton_sample_probability_values(self):
        for p in (0, 1, 0.0, 1.0, 0.25):
            with self.subTest(p = p):
                d = self.parse(self.minimal_study(
                    singleton_sample_probability = p))
                v = d["simulations"][0]["simcoevolity_options"][
                    "singleton_sample_probability"]
                self.assertEqual(v, p)
                self.assertNotIsInstance(v, bool)

    def test_locus_size_values(self):
        for n in (1, 2, 1000):
            with self.subTest(n = n):
                d = self.parse(self.minimal_study(locus_size = n))
                self.assertEqual(
                    d["simulations"][0]["simcoevolity_options"]["locus_size"],
                    n)

    def test_max_one_variable_site_per_locus_with_loci(self):
        for loci in ({"charsets": True}, {"locus_size": 2}):
            with self.subTest(loci = loci):
                d = self.parse(self.minimal_study(
                    max_one_variable_site_per_locus = True, **loci))
                options = d["simulations"][0]["simcoevolity_options"]
                self.assertIs(options["max_one_variable_site_per_locus"], True)

    def test_names(self):
        for name in ("a", "Z", "0", "1st", "A.b_c-1", "x.yml", "a--b"):
            with self.subTest(name = name):
                study = self.minimal_study()
                study["simulations"][0]["name"] = name
                study["analyses"][0]["name"] = name
                d = self.parse(study)
                self.assertEqual(d["simulations"][0]["name"], name)
                self.assertEqual(d["analyses"][0]["name"], name)
                # The label defaults to the name
                self.assertEqual(d["simulations"][0]["label"], name)
                self.assertEqual(d["analyses"][0]["label"], name)

    def test_simulation_and_analysis_can_share_name_and_label(self):
        study = self.minimal_study()
        study["simulations"][0].update({"name": "x", "label": "X"})
        study["analyses"][0].update({"name": "x", "label": "X"})
        d = self.parse(study)
        self.assertEqual(d["simulations"][0]["name"], "x")
        self.assertEqual(d["analyses"][0]["name"], "x")

    def test_same_config_in_several_entries(self):
        study = {
            "simulations": [
                {"name": "s1", "config": "configs/sim.yml"},
                {"name": "s2", "config": "configs/sim.yml"},
            ],
            "analyses": [
                {"name": "a1", "config": "configs/sim.yml"},
                {"name": "a2", "config": "configs/sim.yml",
                    "data": "variable_sites_only"},
            ],
        }
        d = self.parse(study)
        self.assertEqual(
            [e["config"] for e in d["simulations"] + d["analyses"]],
            [self.abs_config("sim.yml")] * 4)

    def test_number_of_chains_and_burnin(self):
        for chains, burnin in ((1, 0), (5, 1000)):
            with self.subTest(chains = chains, burnin = burnin):
                study = self.minimal_study()
                study.update(number_of_chains = chains, burnin = burnin)
                d = self.parse(study)
                self.assertEqual(d["number_of_chains"], chains)
                self.assertEqual(d["burnin"], burnin)


class StudyFileErrorsTestCase(StudyFileTestCase):

    def test_not_a_mapping(self):
        for text in ("- a\n- b\n", "just a string\n", "", "42\n"):
            with self.subTest(text = text):
                self.assert_error(text)

    def test_not_yaml(self):
        self.assert_error("simulations: [\n  {name: x\n")

    def test_missing_lists(self):
        for key in ("simulations", "analyses"):
            with self.subTest(key = key):
                study = self.minimal_study()
                del study[key]
                self.assert_error(study, key)

    def test_empty_lists(self):
        for key in ("simulations", "analyses"):
            with self.subTest(key = key):
                study = self.minimal_study()
                study[key] = []
                self.assert_error(study, key)

    def test_missing_name(self):
        # The second entry of each list has no name
        study = self.minimal_study()
        study["simulations"].append({"config": "configs/sim.yml"})
        self.assert_error(study, "name",
            alternatives = [("simulation", "Simulation")])
        study = self.minimal_study()
        study["analyses"].append({"config": "configs/infer.yml"})
        self.assert_error(study, "name",
            alternatives = [("analys", "Analys")])

    def test_missing_config(self):
        study = self.minimal_study()
        study["simulations"].append({"name": "noconfig"})
        self.assert_error(study, "noconfig", "config")
        study = self.minimal_study()
        study["analyses"].append({"name": "noconfig"})
        self.assert_error(study, "noconfig", "config")

    def test_unknown_keys(self):
        # Top level
        study = self.minimal_study()
        study["number_of_chain"] = 2
        self.assert_error(study, "number_of_chain")
        # In a simulation
        study = self.minimal_study()
        study["simulations"][0]["lable"] = "x"
        self.assert_error(study, "lable", "sim")
        # In an analysis; simcoevolity options belong to simulations
        study = self.minimal_study()
        study["analyses"][0]["simcoevolity_options"] = {}
        self.assert_error(study, "simcoevolity_options", "infer")
        study = self.minimal_study()
        study["analyses"][0]["burnin"] = 3
        self.assert_error(study, "burnin", "infer")
        # In the simcoevolity options
        self.assert_error(self.minimal_study(nexsu = True), "nexsu", "sim")
        # A key of the old command line
        self.assert_error(
            self.minimal_study(singleton_sample_prob = 0.5),
            "singleton_sample_prob")

    def test_wrong_types_of_lists_and_entries(self):
        study = self.minimal_study()
        study["simulations"] = {"name": "sim", "config": "configs/sim.yml"}
        self.assert_error(study, "simulations")
        study = self.minimal_study()
        study["analyses"] = "configs/infer.yml"
        self.assert_error(study, "analyses")
        study = self.minimal_study()
        study["simulations"].append("configs/sim.yml")
        self.assert_error(study)
        study = self.minimal_study()
        study["analyses"].append(["configs/infer.yml"])
        self.assert_error(study)
        study = self.minimal_study()
        study["simulations"][0]["simcoevolity_options"] = ["nexus"]
        self.assert_error(study, "sim")

    def test_wrong_types_of_entry_values(self):
        for key, value in (("name", 12), ("name", None), ("label", 5),
                ("label", ["x"]), ("config", 3), ("config", None)):
            for list_name in ("simulations", "analyses"):
                with self.subTest(list_name = list_name, key = key,
                        value = value):
                    study = self.minimal_study()
                    study[list_name][0][key] = value
                    self.assert_error(study)
        study = self.minimal_study()
        study["analyses"][0]["data"] = 1
        self.assert_error(study, "infer")

    def test_booleans_must_be_yaml_booleans(self):
        for key in ("max_one_variable_site_per_locus", "charsets", "nexus",
                "relax_constant_sites", "relax_missing_sites",
                "relax_triallelic_sites"):
            for value in ("true", 1, 0, "yes", "false"):
                with self.subTest(key = key, value = value):
                    options = {key: value}
                    if key == "max_one_variable_site_per_locus":
                        options["locus_size"] = 2
                    self.assert_error(self.minimal_study(**options), "sim",
                        key)

    def test_ints_must_be_ints(self):
        for value in (2.0, 2.5, True, "2"):
            with self.subTest(key = "locus_size", value = value):
                self.assert_error(self.minimal_study(locus_size = value),
                    "sim", "locus_size")
            for key in ("number_of_chains", "burnin"):
                with self.subTest(key = key, value = value):
                    study = self.minimal_study()
                    study[key] = value
                    self.assert_error(study, key)

    def test_singleton_sample_probability_type(self):
        for value in ("0.5", True, False, [0.5]):
            with self.subTest(value = value):
                self.assert_error(
                    self.minimal_study(singleton_sample_probability = value),
                    "sim", "singleton_sample_probability")

    def test_invalid_names(self):
        for name in ("-x", ".x", "_x", "a b", "a/b", "", "a:b", "é",
                "a\nb", "x*"):
            for list_name in ("simulations", "analyses"):
                with self.subTest(list_name = list_name, name = name):
                    study = self.minimal_study()
                    study[list_name][0]["name"] = name
                    self.assert_error(study)

    def test_duplicate_names(self):
        study = self.minimal_study()
        study["simulations"].append({"name": "sim", "label": "Other",
            "config": "configs/sim.yml"})
        self.assert_error(study, "sim")
        study = self.minimal_study()
        study["analyses"].append({"name": "infer", "label": "Other",
            "config": "configs/infer.yml"})
        self.assert_error(study, "infer")

    def test_duplicate_labels(self):
        study = self.minimal_study()
        study["simulations"][0]["label"] = "Same"
        study["simulations"].append({"name": "sim2", "label": "Same",
            "config": "configs/sim.yml"})
        self.assert_error(study, "Same")
        study = self.minimal_study()
        study["analyses"][0]["label"] = "Same"
        study["analyses"].append({"name": "infer2", "label": "Same",
            "config": "configs/infer.yml", "data": "variable_sites_only"})
        self.assert_error(study, "Same")
        # A label equal to another entry's default label (its name)
        study = self.minimal_study()
        study["analyses"].append({"name": "infer2", "label": "infer",
            "config": "configs/infer.yml", "data": "variable_sites_only"})
        self.assert_error(study, "infer")

    def test_config_does_not_exist(self):
        study = self.minimal_study()
        study["simulations"][0]["config"] = "configs/missing-sim.yml"
        self.assert_error(study, "missing-sim.yml", "sim")
        study = self.minimal_study()
        study["analyses"][0]["config"] = "configs/missing-infer.yml"
        self.assert_error(study, "missing-infer.yml", "infer")
        # A directory is not a config file
        study = self.minimal_study()
        study["analyses"][0]["config"] = "configs"
        self.assert_error(study, "infer")

    def test_singleton_sample_probability_out_of_range(self):
        for p in (-0.1, 1.5, 2, -1, math.nan, math.inf):
            with self.subTest(p = p):
                self.assert_error(
                    self.minimal_study(singleton_sample_probability = p),
                    "sim", "singleton_sample_probability")

    def test_locus_size_out_of_range(self):
        for n in (0, -1):
            with self.subTest(n = n):
                self.assert_error(self.minimal_study(locus_size = n),
                    "sim", "locus_size")

    def test_number_of_chains_and_burnin_out_of_range(self):
        for key, value in (("number_of_chains", 0),
                ("number_of_chains", -2), ("burnin", -1)):
            with self.subTest(key = key, value = value):
                study = self.minimal_study()
                study[key] = value
                self.assert_error(study, key)

    def test_max_one_variable_site_per_locus_needs_loci(self):
        for loci in ({}, {"locus_size": 1}, {"charsets": False},
                {"charsets": False, "locus_size": 1}):
            with self.subTest(loci = loci):
                self.assert_error(self.minimal_study(
                    max_one_variable_site_per_locus = True, **loci),
                    "sim", "max_one_variable_site_per_locus")


class ConstantSitesRuleTestCase(StudyFileTestCase):
    """
    A simulation with linked loci (charsets: true, locus_size > 1, or
    max_one_variable_site_per_locus: true) is an error if its config has
    constant sites removed in any comparison: a comparison's own
    constant_sites_removed overrides global_comparison_settings, and the
    default is false.

    max_one_variable_site_per_locus needs charsets or locus_size > 1 (see
    StudyFileErrorsTestCase), so it is tested with each of them.
    """

    LINKED_OPTIONS = (
        {"charsets": True},
        {"locus_size": 2},
        {"locus_size": 500},
        {"charsets": True, "max_one_variable_site_per_locus": True},
        {"locus_size": 10, "max_one_variable_site_per_locus": True},
        {"charsets": True, "nexus": True, "locus_size": 1},
    )

    UNLINKED_OPTIONS = (
        {},
        {"locus_size": 1},
        {"charsets": False, "locus_size": 1},
        {"nexus": True, "relax_constant_sites": True},
        {"singleton_sample_probability": 0.5},
    )

    # (global setting, comparison settings) -> the data paths of the
    # comparisons with constant sites removed (by hand)
    SETTINGS = (
        ("absent", ("absent", "absent", "absent"), ()),
        (False, ("absent", "absent", "absent"), ()),
        (True, ("absent", "absent", "absent"), COMP_PATHS),
        # Set per comparison, with no global setting
        ("absent", ("absent", True, "absent"), (COMP_PATHS[1],)),
        ("absent", (False, False, False), ()),
        # Overridden per comparison: global true -> false
        (True, (False, False, False), ()),
        (True, (False, "absent", False), (COMP_PATHS[1],)),
        # Overridden per comparison: global false -> true
        (False, ("absent", "absent", True), (COMP_PATHS[2],)),
        (False, (True, False, "absent"), (COMP_PATHS[0],)),
    )

    def study(self, options):
        return {
            "simulations": [{
                "name": "linked-sim",
                "config": "configs/cs.yml",
                "simcoevolity_options": options,
            }],
            "analyses": [{"name": "infer", "config": "configs/infer.yml"}],
        }

    def test_linked_loci(self):
        for global_setting, comp_settings, removed in self.SETTINGS:
            self.write_config("cs.yml", global_setting, comp_settings)
            for options in self.LINKED_OPTIONS:
                with self.subTest(global_setting = global_setting,
                        comp_settings = comp_settings, options = options):
                    if not removed:
                        d = self.parse(self.study(options))
                        self.assertEqual(d["simulations"][0]["config"],
                            self.abs_config("cs.yml"))
                        continue
                    # Names the simulation, its config, and the data path
                    # of a comparison with constant sites removed
                    self.assert_error(self.study(options),
                        "linked-sim", "cs.yml",
                        alternatives = [tuple(os.path.basename(p)
                            for p in removed)])

    def test_unlinked_sites(self):
        for global_setting, comp_settings, removed in self.SETTINGS:
            self.write_config("cs.yml", global_setting, comp_settings)
            for options in self.UNLINKED_OPTIONS:
                with self.subTest(global_setting = global_setting,
                        comp_settings = comp_settings, options = options):
                    d = self.parse(self.study(options))
                    self.assertEqual(d["simulations"][0]["config"],
                        self.abs_config("cs.yml"))

    def test_only_simulation_configs_are_checked(self):
        # An inference config with constant sites removed does not matter
        self.write_config("cs.yml", True)
        study = {
            "simulations": [{
                "name": "linked-sim",
                "config": "configs/sim.yml",
                "simcoevolity_options": {"charsets": True},
            }],
            "analyses": [{"name": "infer", "config": "configs/cs.yml"}],
        }
        d = self.parse(study)
        self.assertEqual(d["analyses"][0]["config"],
            self.abs_config("cs.yml"))

    def test_each_simulation_is_checked(self):
        # The second simulation's config has constant sites removed; the
        # first has linked loci but a config without
        self.write_config("cs.yml", True)
        study = {
            "simulations": [
                {
                    "name": "fine",
                    "config": "configs/sim.yml",
                    "simcoevolity_options": {"charsets": True},
                },
                {
                    "name": "bad-sim",
                    "config": "configs/cs.yml",
                    "simcoevolity_options": {"locus_size": 3},
                },
            ],
            "analyses": [{"name": "infer", "config": "configs/infer.yml"}],
        }
        self.assert_error(study, "bad-sim", "cs.yml",
            alternatives = [tuple(os.path.basename(p) for p in COMP_PATHS)])


class DataTreatmentTestCase(StudyFileTestCase):
    """The `data` of an analysis (round 2)."""

    LINKED_NEXUS = {"nexus": True, "charsets": True}

    def test_values(self):
        for data, sim_options in (
                ("as_simulated", {}),
                ("variable_sites_only", {}),
                ("one_snp_per_locus", self.LINKED_NEXUS)):
            with self.subTest(data = data):
                study = self.minimal_study(**sim_options)
                study["analyses"][0]["data"] = data
                d = self.parse(study)
                self.assertEqual(d["analyses"][0]["data"], data)

    def test_default_is_as_simulated(self):
        d = self.parse(self.minimal_study())
        self.assertEqual(d["analyses"][0]["data"], "as_simulated")

    def test_all_sites_is_error(self):
        # Renamed as_simulated in round 2
        study = self.minimal_study()
        study["analyses"][0]["data"] = "all_sites"
        self.assert_error(study, "infer", "data", "all_sites")

    def test_other_values_are_errors(self):
        for value in ("one_snp", "variable_sites", "As_Simulated",
                "as-simulated", "", None, ["as_simulated"]):
            with self.subTest(value = value):
                study = self.minimal_study(**self.LINKED_NEXUS)
                study["analyses"][0]["data"] = value
                self.assert_error(study, "infer", "data")


class OneSnpPerLocusRuleTestCase(StudyFileTestCase):
    """
    If any analysis has `data: one_snp_per_locus`, every simulation needs
    `nexus: true`, `charsets: true` or `locus_size` > 1, and not
    `max_one_variable_site_per_locus: true`.
    """

    VALID_OPTIONS = (
        {"nexus": True, "charsets": True},
        {"nexus": True, "locus_size": 2},
        {"nexus": True, "locus_size": 1000},
        {"nexus": True, "charsets": True, "locus_size": 1},
        {"nexus": True, "charsets": True,
            "max_one_variable_site_per_locus": False},
        {"nexus": True, "charsets": False, "locus_size": 3,
            "singleton_sample_probability": 0.5},
    )

    # (options, the option at fault: each string of the tuple is a name the
    # message may use)
    INVALID_OPTIONS = (
        ({}, ("nexus",)),
        ({"charsets": True}, ("nexus",)),
        ({"nexus": False, "charsets": True}, ("nexus",)),
        ({"locus_size": 5}, ("nexus",)),
        ({"nexus": True}, ("charsets", "locus_size")),
        ({"nexus": True, "locus_size": 1}, ("charsets", "locus_size")),
        ({"nexus": True, "charsets": False, "locus_size": 1},
            ("charsets", "locus_size")),
        ({"nexus": True, "charsets": True,
            "max_one_variable_site_per_locus": True},
            ("max_one_variable_site_per_locus",)),
        ({"nexus": True, "locus_size": 10,
            "max_one_variable_site_per_locus": True},
            ("max_one_variable_site_per_locus",)),
    )

    def setUp(self):
        super().setUp()
        self.write_config("model-b.yml", extra = event_time_prior(0.5))

    def study(self, *sim_options, data = "one_snp_per_locus"):
        """
        One simulation per item of `sim_options` ('good-sim' for the first,
        'bad-sim' for the second), and two analyses: 'plain' (model-b.yml,
        as_simulated) and 'one-snp' (infer.yml, `data`).
        """
        names = ("good-sim", "bad-sim")
        return {
            "simulations": [{
                "name": name,
                "config": "configs/sim.yml",
                "simcoevolity_options": dict(options),
            } for name, options in zip(names, sim_options)],
            "analyses": [
                {"name": "plain", "config": "configs/model-b.yml"},
                {"name": "one-snp", "config": "configs/infer.yml",
                    "data": data},
            ],
        }

    def test_valid(self):
        for options in self.VALID_OPTIONS:
            with self.subTest(options = options):
                d = self.parse(self.study(self.VALID_OPTIONS[0], options))
                self.assertEqual(
                    [a["data"] for a in d["analyses"]],
                    ["as_simulated", "one_snp_per_locus"])

    def test_invalid(self):
        # Only the second simulation breaks the rule
        for options, fault in self.INVALID_OPTIONS:
            with self.subTest(options = options):
                self.assert_error(
                    self.study(self.VALID_OPTIONS[0], options),
                    "one-snp", "bad-sim",
                    alternatives = [fault])

    def test_invalid_first_simulation(self):
        for options, fault in self.INVALID_OPTIONS:
            with self.subTest(options = options):
                study = self.study(options, self.VALID_OPTIONS[1])
                study["simulations"][0]["name"] = "bad-sim"
                study["simulations"][1]["name"] = "good-sim"
                self.assert_error(study, "one-snp", "bad-sim",
                    alternatives = [fault])

    def test_no_rule_without_one_snp_per_locus(self):
        for data in ("as_simulated", "variable_sites_only"):
            for options, _ in self.INVALID_OPTIONS:
                with self.subTest(data = data, options = options):
                    d = self.parse(self.study(options, data = data))
                    self.assertEqual(d["analyses"][1]["data"], data)

    def test_entry_errors_come_first(self):
        # An unknown key in an entry is reported, rather than the rule
        study = self.study(self.VALID_OPTIONS[0], {})
        study["analyses"][0]["lable"] = "x"
        self.assert_error(study, "lable")
        study = self.study(self.VALID_OPTIONS[0], {"nexsu": True})
        self.assert_error(study, "nexsu")


class IdenticalAnalysesTestCase(StudyFileTestCase):
    """
    Two analyses that are the same (same model and same effective data
    treatment) for every simulation are an error.
    """

    LINKED_NEXUS = {"nexus": True, "charsets": True}

    def setUp(self):
        super().setUp()
        # Simulation configs: sim.yml keeps constant sites (no setting);
        # removed.yml removes them from every comparison (global setting);
        # removed-per-comp.yml from every comparison (per comparison);
        # partial.yml from two of the three comparisons
        self.write_config("removed.yml", True)
        self.write_config("removed-per-comp.yml", "absent",
            (True, True, True))
        self.write_config("partial.yml", True, (False, "absent", "absent"))
        # Models: infer.yml (see StudyFileTestCase), and these two, which
        # differ from it and each other in a model setting
        self.write_config("model-b.yml", extra = event_time_prior(0.5))
        self.write_config("model-c.yml", extra = event_time_prior(0.25))

    def write_m1_m2(self):
        """
        Two configs that are the same model: they differ only in the keys
        that replicate configs take from the simulation config (in
        global_comparison_settings and in the comparisons).
        """
        model = {
            "event_model_prior": {"dirichlet_process": {"parameters": {
                "concentration": {"value": 1.5, "estimate": False}}}},
        }
        model.update(event_time_prior(0.1))
        m1 = dict(model)
        m1["global_comparison_settings"] = {
            "ploidy": 2,
            "genotypes_are_diploid": True,
            "markers_are_dominant": False,
            "population_name_delimiter": "-",
            "population_name_is_prefix": True,
            "constant_sites_removed": False,
            "equal_population_sizes": True,
        }
        m1["comparisons"] = [
            {"comparison": {"path": "../data/a.nex",
                "constant_sites_removed": False,
                "population_name_delimiter": "_"}},
            {"comparison": {"path": "../data/b.nex",
                "parameters": {"freq_1": {"value": 0.5,
                    "estimate": False}}}},
        ]
        m2 = dict(model)
        m2["global_comparison_settings"] = {
            "ploidy": 2,
            "genotypes_are_diploid": False,
            "markers_are_dominant": True,
            "population_name_delimiter": " ",
            "population_name_is_prefix": False,
            "constant_sites_removed": True,
            "equal_population_sizes": True,
        }
        m2["comparisons"] = [
            {"comparison": {"path": "other/x.yml",
                "constant_sites_removed": True,
                "genotypes_are_diploid": False,
                "population_name_is_prefix": True}},
            {"comparison": {"path": "other/y.yml",
                "markers_are_dominant": False,
                "parameters": {"freq_1": {"value": 0.5,
                    "estimate": False}}}},
        ]
        self.write_yaml_config("m1.yml", m1)
        self.write_yaml_config("m2.yml", m2)
        return m1, m2

    def study(self, simulations, analyses):
        """
        `simulations`: (name, config, options); `analyses`: (name, config,
        data or None for the default).
        """
        study = {"simulations": [], "analyses": []}
        for name, config, options in simulations:
            study["simulations"].append({"name": name,
                "config": f"configs/{config}",
                "simcoevolity_options": dict(options)})
        for name, config, data in analyses:
            a = {"name": name, "config": f"configs/{config}"}
            if data is not None:
                a["data"] = data
            study["analyses"].append(a)
        return study

    def assert_identical(self, study, first = "alpha-analysis",
            second = "omega-analysis"):
        return self.assert_error(study, first, second)

    def test_same_config_and_data(self):
        # An error whatever the simulations
        for data, sim_options in (
                (None, {}),
                ("as_simulated", {}),
                ("as_simulated", self.LINKED_NEXUS),
                ("variable_sites_only", {}),
                ("one_snp_per_locus", self.LINKED_NEXUS),
                ("one_snp_per_locus",
                    {"nexus": True, "locus_size": 5})):
            for sim_config in ("sim.yml", "removed.yml", "partial.yml"):
                if sim_options and sim_config != "sim.yml":
                    # Linked loci cannot be simulated without constant sites
                    continue
                with self.subTest(data = data, sim_config = sim_config,
                        sim_options = sim_options):
                    self.assert_identical(self.study(
                        [("sim", sim_config, sim_options)],
                        [("alpha-analysis", "infer.yml", data),
                         ("omega-analysis", "infer.yml", data)]))

    def test_default_and_explicit_as_simulated(self):
        self.assert_identical(self.study(
            [("sim", "sim.yml", {})],
            [("alpha-analysis", "infer.yml", None),
             ("omega-analysis", "infer.yml", "as_simulated")]))

    def test_identical_analyses_need_not_be_adjacent(self):
        self.assert_identical(self.study(
            [("sim", "sim.yml", {})],
            [("alpha-analysis", "infer.yml", "variable_sites_only"),
             ("middle", "model-b.yml", "variable_sites_only"),
             ("other", "infer.yml", "as_simulated"),
             ("omega-analysis", "infer.yml", "variable_sites_only")]))

    def test_same_file_by_different_paths(self):
        study = self.study(
            [("sim", "sim.yml", {})],
            [("alpha-analysis", "infer.yml", None),
             ("omega-analysis", "infer.yml", None)])
        study["analyses"][1]["config"] = "configs/../configs/infer.yml"
        self.assert_identical(study)
        study["analyses"][1]["config"] = self.abs_config("infer.yml")
        self.assert_identical(study)

    def test_configs_equal_apart_from_copied_keys(self):
        # Different files (and data paths, and constant_sites_removed, and
        # the other copied settings), but the same model
        self.write_m1_m2()
        for data in ("as_simulated", "variable_sites_only"):
            with self.subTest(data = data):
                self.assert_identical(self.study(
                    [("sim", "sim.yml", {})],
                    [("alpha-analysis", "m1.yml", data),
                     ("omega-analysis", "m2.yml", data)]))
        # The configs written by write_config differ only in the files'
        # names
        self.assert_identical(self.study(
            [("sim", "sim.yml", {})],
            [("alpha-analysis", "infer.yml", None),
             ("omega-analysis", "sim.yml", None)]))

    def test_configs_that_differ_in_a_model_setting(self):
        m1, _ = self.write_m1_m2()
        # A model setting at the top level
        m3 = dict(m1)
        m3.update(event_time_prior(0.2))
        self.write_yaml_config("m3.yml", m3)
        # A model setting in global_comparison_settings
        m4 = dict(m1)
        m4["global_comparison_settings"] = dict(
            m1["global_comparison_settings"], ploidy = 1)
        self.write_yaml_config("m4.yml", m4)
        # A model setting of a comparison
        m5 = dict(m1)
        m5["comparisons"] = [m1["comparisons"][0],
            {"comparison": {"path": "../data/b.nex",
                "parameters": {"freq_1": {"value": 0.4,
                    "estimate": False}}}}]
        self.write_yaml_config("m5.yml", m5)
        for other in ("m3.yml", "m4.yml", "m5.yml"):
            for data in ("as_simulated", "variable_sites_only"):
                with self.subTest(other = other, data = data):
                    d = self.parse(self.study(
                        [("sim", "removed.yml", {})],
                        [("alpha-analysis", "m1.yml", data),
                         ("omega-analysis", other, data)]))
                    self.assertEqual(len(d["analyses"]), 2)
        d = self.parse(self.study(
            [("sim", "sim.yml", {})],
            [("alpha-analysis", "infer.yml", None),
             ("omega-analysis", "model-b.yml", None)]))
        self.assertEqual(len(d["analyses"]), 2)

    def test_as_simulated_and_variable_sites_only_all_removed(self):
        # Every simulation removes the constant sites of every comparison
        # (by the global setting or per comparison), so variable_sites_only
        # is the same as as_simulated for every simulation
        for sims in (
                [("sim", "removed.yml", {})],
                [("sim", "removed-per-comp.yml", {})],
                [("s1", "removed.yml", {}),
                 ("s2", "removed-per-comp.yml", {})]):
            for first, second in (
                    ("as_simulated", "variable_sites_only"),
                    ("variable_sites_only", "as_simulated"),
                    (None, "variable_sites_only")):
                with self.subTest(sims = sims, first = first,
                        second = second):
                    self.assert_identical(self.study(sims,
                        [("alpha-analysis", "infer.yml", first),
                         ("omega-analysis", "infer.yml", second)]))
        # The same, with configs that are the same model
        self.write_m1_m2()
        self.assert_identical(self.study(
            [("sim", "removed.yml", {})],
            [("alpha-analysis", "m1.yml", "as_simulated"),
             ("omega-analysis", "m2.yml", "variable_sites_only")]))

    def test_as_simulated_and_variable_sites_only_one_removed(self):
        # Only one of the two simulations removes the constant sites; the
        # analyses differ for the other, so this is not an error, but a
        # warning
        for sims in (
                [("s-removed", "removed.yml", {}), ("s-kept", "sim.yml", {})],
                [("s-kept", "sim.yml", {}), ("s-removed", "removed.yml", {})],
                [("s-removed", "removed.yml", {}),
                 ("s-kept", "partial.yml", {})]):
            with self.subTest(sims = sims):
                d = self.parse(self.study(sims,
                    [("plain", "infer.yml", "as_simulated"),
                     ("vso", "infer.yml", "variable_sites_only")]))
                warnings = study_warnings(d)
                self.assertEqual(len(warnings), 1)
                w = warnings[0]
                for s in ("s-removed", "vso", "as_simulated", "plain"):
                    self.assertIn(s, w)
                self.assertNotIn("s-kept", w)

    def test_as_simulated_and_variable_sites_only_none_removed(self):
        for sim_config in ("sim.yml", "partial.yml"):
            with self.subTest(sim_config = sim_config):
                d = self.parse(self.study(
                    [("s1", sim_config, {}), ("s2", "sim.yml", {})],
                    [("plain", "infer.yml", "as_simulated"),
                     ("vso", "infer.yml", "variable_sites_only")]))
                self.assertEqual(study_warnings(d), [])

    def test_one_snp_per_locus_and_others(self):
        # one_snp_per_locus is never a no-op, so it is never identical to
        # an analysis with another treatment of the same config
        for other in (None, "as_simulated", "variable_sites_only"):
            with self.subTest(other = other):
                d = self.parse(self.study(
                    [("sim", "sim.yml", self.LINKED_NEXUS)],
                    [("plain", "infer.yml", other),
                     ("one-snp", "infer.yml", "one_snp_per_locus")]))
                self.assertEqual([a["name"] for a in d["analyses"]],
                    ["plain", "one-snp"])

    def test_checked_after_other_errors(self):
        study = self.study(
            [("sim", "sim.yml", {})],
            [("alpha-analysis", "infer.yml", None),
             ("omega-analysis", "infer.yml", None)])
        study["simulations"][0]["simcoevolity_options"] = {"nexsu": True}
        self.assert_error(study, "nexsu")


class StudyWarningsTestCase(StudyFileTestCase):
    """
    study_warnings: one warning per (simulation whose config removes the
    constant sites of every comparison, variable_sites_only analysis).
    """

    def setUp(self):
        super().setUp()
        self.write_config("removed.yml", True)
        self.write_config("removed-per-comp.yml", False, (True, True, True))
        self.write_config("model-b.yml", extra = event_time_prior(0.5))
        self.write_config("model-c.yml", extra = event_time_prior(0.25))

    def warnings(self, simulations, analyses):
        """
        `simulations`: (name, config); `analyses`: (name, config, data).
        """
        study = {
            "simulations": [{"name": n, "config": f"configs/{c}"}
                for n, c in simulations],
            "analyses": [{"name": n, "config": f"configs/{c}", "data": d}
                for n, c, d in analyses],
        }
        return study_warnings(self.parse(study))

    def test_no_variable_sites_only_analysis(self):
        self.assertEqual(self.warnings(
            [("s-glob", "removed.yml"), ("s-comp", "removed-per-comp.yml")],
            [("plain", "infer.yml", "as_simulated"),
             ("other", "model-b.yml", "as_simulated")]),
            [])

    def test_one_per_simulation_and_analysis(self):
        warnings = self.warnings(
            [("s-glob", "removed.yml"), ("s-kept", "sim.yml"),
             ("s-comp", "removed-per-comp.yml")],
            [("vso-one", "infer.yml", "variable_sites_only"),
             ("plain", "model-b.yml", "as_simulated"),
             ("vso-two", "model-c.yml", "variable_sites_only")])
        self.assertIsInstance(warnings, list)
        expected = (("s-glob", "vso-one"), ("s-glob", "vso-two"),
            ("s-comp", "vso-one"), ("s-comp", "vso-two"))
        self.assertEqual(len(warnings), len(expected))
        for w, (sim, analysis) in zip(warnings, expected):
            self.assertIsInstance(w, str)
            self.assertIn(sim, w)
            self.assertIn(analysis, w)
            self.assertIn("as_simulated", w)
            self.assertNotIn("s-kept", w)
            other_sim = "s-comp" if sim == "s-glob" else "s-glob"
            self.assertNotIn(other_sim, w)

    def test_settings_of_every_comparison(self):
        # (global setting, comparison settings) -> whether every comparison
        # removes constant sites (a comparison's setting overrides the
        # global one; the default is false), by hand
        settings = (
            ("absent", ("absent", "absent", "absent"), False),
            (False, ("absent", "absent", "absent"), False),
            (True, ("absent", "absent", "absent"), True),
            ("absent", (True, True, True), True),
            (False, (True, True, True), True),
            (True, (True, "absent", True), True),
            ("absent", (True, True, "absent"), False),
            ("absent", (True, True, False), False),
            (True, (False, "absent", "absent"), False),
            (True, ("absent", "absent", False), False),
            (False, (True, "absent", True), False),
        )
        for global_setting, comp_settings, all_removed in settings:
            self.write_config("cs.yml", global_setting, comp_settings)
            with self.subTest(global_setting = global_setting,
                    comp_settings = comp_settings):
                warnings = self.warnings(
                    [("the-sim", "cs.yml")],
                    [("plain", "model-b.yml", "as_simulated"),
                     ("vso", "infer.yml", "variable_sites_only")])
                if all_removed:
                    self.assertEqual(len(warnings), 1)
                    for s in ("the-sim", "vso", "as_simulated"):
                        self.assertIn(s, warnings[0])
                else:
                    self.assertEqual(warnings, [])

    def test_names_the_identical_analysis(self):
        warnings = self.warnings(
            [("s-removed", "removed.yml"), ("s-kept", "sim.yml")],
            [("first", "model-b.yml", "as_simulated"),
             ("plain", "infer.yml", "as_simulated"),
             ("vso", "infer.yml", "variable_sites_only")])
        self.assertEqual(len(warnings), 1)
        for s in ("s-removed", "vso", "as_simulated", "plain"):
            self.assertIn(s, warnings[0])
        # Not identical to the as_simulated analysis of another model
        self.assertNotIn("first", warnings[0])
        self.assertNotIn("s-kept", warnings[0])


if __name__ == '__main__':
    unittest.main()
