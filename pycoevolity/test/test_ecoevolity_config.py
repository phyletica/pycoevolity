#! /usr/bin/env python

"""
Tests of pycoevolity.ecoevolity_config: building scipy distributions from
ecoevolity prior settings, sampling hierarchical priors, sampling the
Dirichlet and Pitman-Yor processes, and merging global and per-comparison
settings.

Expected values are derived by hand from the definitions of the
distributions; the derivations are in the comments.
"""

import os
import copy
import collections
import unittest
import logging

from pycoevolity import ecoevolity_config as eco_config
from pycoevolity import errors
from pycoevolity import rng_utils
from pycoevolity.test.support import package_paths

_LOG = logging.getLogger(__name__)

STUDY_CONFIG_DIR = package_paths.data_path(
    os.path.join("ecoevolity", "study", "configs"))


class GetFixedDistributionTestCase(unittest.TestCase):
    """
    Gamma(shape k, scale s): mean k s, variance k s^2.
    Exponential(rate r): mean 1/r, variance 1/r^2.
    Beta(a, b): mean a/(a+b), variance ab/((a+b)^2 (a+b+1)).
    Uniform(a, b): mean (a+b)/2, variance (b-a)^2/12.
    """

    def assert_mean_var(self, dist, mean, variance):
        self.assertAlmostEqual(dist.mean(), mean, places = 12)
        self.assertAlmostEqual(dist.var(), variance, places = 12)

    def test_gamma_shape_scale(self):
        d = eco_config.get_fixed_distribution(
            {"gamma_distribution": {"shape": 2.0, "scale": 3.0}})
        self.assert_mean_var(d, 6.0, 18.0)

    def test_gamma_shape_mean(self):
        # scale = mean / shape = 0.5
        d = eco_config.get_fixed_distribution(
            {"gamma_distribution": {"shape": 4.0, "mean": 2.0}})
        self.assert_mean_var(d, 2.0, 1.0)

    def test_gamma_zero_offset(self):
        d = eco_config.get_fixed_distribution(
            {"gamma_distribution": {"shape": 2.0, "scale": 3.0, "offset": 0.0}})
        self.assert_mean_var(d, 6.0, 18.0)

    def test_gamma_nonzero_offset_is_error(self):
        with self.assertRaises(errors.PycoevolityError):
            eco_config.get_fixed_distribution(
                {"gamma_distribution": {"shape": 2.0, "scale": 3.0, "offset": 1.0}})

    def test_gamma_prior_mean_number_of_events_is_error(self):
        # ecoevolity allows the gamma prior on the concentration parameter to
        # be given as shape and the prior mean number of events; pycoevolity
        # does not support this, and should say so (pyco-eco-vet-prior skips
        # the plots that need it with a warning).
        with self.assertRaises(errors.PycoevolityError):
            eco_config.get_fixed_distribution(
                {"gamma_distribution": {
                    "shape": 10.0,
                    "prior_mean_number_of_events": 2.0}})

    def test_gamma_invalid_parameters_is_error(self):
        with self.assertRaises(errors.PycoevolityError):
            eco_config.get_fixed_distribution(
                {"gamma_distribution": {"shape": 2.0, "rate": 3.0}})

    def test_exponential_rate(self):
        d = eco_config.get_fixed_distribution(
            {"exponential_distribution": {"rate": 4.0}})
        self.assert_mean_var(d, 0.25, 0.0625)

    def test_exponential_rate_as_fixed_parameter(self):
        d = eco_config.get_fixed_distribution(
            {"exponential_distribution": {
                "rate": {"value": 4.0, "estimate": False}}})
        self.assert_mean_var(d, 0.25, 0.0625)

    def test_exponential_mean(self):
        d = eco_config.get_fixed_distribution(
            {"exponential_distribution": {"mean": 0.5}})
        self.assert_mean_var(d, 0.5, 0.25)

    def test_exponential_nonzero_offset_is_error(self):
        with self.assertRaises(errors.PycoevolityError):
            eco_config.get_fixed_distribution(
                {"exponential_distribution": {"mean": 0.5, "offset": 1.0}})

    def test_beta(self):
        # mean 2/8; variance 12 / (64 * 9)
        d = eco_config.get_fixed_distribution(
            {"beta_distribution": {"alpha": 2.0, "beta": 6.0}})
        self.assert_mean_var(d, 0.25, 12.0 / 576.0)

    def test_uniform(self):
        d = eco_config.get_fixed_distribution(
            {"uniform_distribution": {"min": 1.0, "max": 3.0}})
        self.assert_mean_var(d, 2.0, 4.0 / 12.0)

    def test_unknown_distribution_is_error(self):
        with self.assertRaises(errors.PycoevolityError):
            eco_config.get_fixed_distribution(
                {"lognormal_distribution": {"mean": 1.0}})


class DistributionIsFixedTestCase(unittest.TestCase):

    def test_plain_values_are_fixed(self):
        self.assertTrue(eco_config.distribution_is_fixed(
            {"gamma_distribution": {"shape": 2.0, "scale": 3.0}}))

    def test_unestimated_parameter_is_fixed(self):
        self.assertTrue(eco_config.distribution_is_fixed(
            {"exponential_distribution": {
                "mean": {"value": 0.2, "estimate": False}}}))

    def test_estimated_parameter_is_not_fixed(self):
        self.assertFalse(eco_config.distribution_is_fixed(
            {"exponential_distribution": {
                "mean": {
                    "value": 0.2,
                    "estimate": True,
                    "prior": {"exponential_distribution": {"mean": 0.2}}}}}))


class SampleDistributionTestCase(unittest.TestCase):
    """
    Hierarchical priors are checked by comparing the sample mean of seeded
    draws with the exact mean of the marginal distribution, allowing about
    five standard errors (computed from the exact marginal variance).
    """

    n = 4000

    def sample(self, prior_settings, seed):
        return eco_config.sample_distribution(
            numpy_rng = rng_utils.get_numpy_rng(seed),
            prior_settings = prior_settings,
            n = self.n,
        )

    def assert_mean(self, samples, mean, sd):
        self.assertEqual(len(samples), self.n)
        se = sd / (self.n ** 0.5)
        m = sum(samples) / len(samples)
        self.assertAlmostEqual(m, mean, delta = 5.0 * se)

    def test_fixed_gamma(self):
        # Gamma(2, scale 3): mean 6, sd sqrt(18)
        samples = self.sample(
            {"gamma_distribution": {"shape": 2.0, "scale": 3.0}}, 1)
        self.assert_mean(samples, 6.0, 18.0 ** 0.5)

    def test_exponential_with_estimated_rate(self):
        # X | r ~ Exp(rate r), r ~ Gamma(k = 10, scale t = 0.5):
        # E[X] = E[1/r] = 1 / (t (k - 1)) = 1/4.5
        # E[X^2] = E[2 / r^2] = 2 / (t^2 (k - 1)(k - 2)) = 2/18
        mean = 1.0 / 4.5
        sd = (2.0 / 18.0 - mean ** 2) ** 0.5
        samples = self.sample(
            {"exponential_distribution": {
                "rate": {
                    "value": 5.0,
                    "estimate": True,
                    "prior": {"gamma_distribution": {
                        "shape": 10.0, "scale": 0.5}}}}},
            2)
        self.assert_mean(samples, mean, sd)

    def test_exponential_with_estimated_mean(self):
        # X | m ~ Exp(mean m), m ~ Exp(mean 0.2):
        # E[X] = E[m] = 0.2; E[X^2] = E[2 m^2] = 2 * 2 * 0.2^2 = 0.16
        samples = self.sample(
            {"exponential_distribution": {
                "mean": {
                    "value": 0.2,
                    "estimate": True,
                    "prior": {"exponential_distribution": {"mean": 0.2}}}}},
            3)
        self.assert_mean(samples, 0.2, (0.16 - 0.04) ** 0.5)

    def test_uniform_with_estimated_max(self):
        # X | b ~ Unif(0, b), b ~ Unif(1, 3):
        # E[X] = E[b]/2 = 1; E[X^2] = E[b^2]/3 = (1/3 + 4)/3 = 13/9
        samples = self.sample(
            {"uniform_distribution": {
                "min": {"value": 0.0, "estimate": False},
                "max": {
                    "value": 2.0,
                    "estimate": True,
                    "prior": {"uniform_distribution": {
                        "min": 1.0, "max": 3.0}}}}},
            4)
        self.assert_mean(samples, 1.0, (13.0 / 9.0 - 1.0) ** 0.5)

    def test_gamma_with_estimated_scale(self):
        # X | s ~ Gamma(2, scale s), s ~ Gamma(4, scale 0.25) (mean 1,
        # variance 0.25):
        # E[X] = 2 E[s] = 2
        # Var[X] = E[2 s^2] + Var[2 s] = 2 (0.25 + 1) + 4 (0.25) = 3.5
        samples = self.sample(
            {"gamma_distribution": {
                "shape": {"value": 2.0, "estimate": False},
                "scale": {
                    "value": 1.0,
                    "estimate": True,
                    "prior": {"gamma_distribution": {
                        "shape": 4.0, "scale": 0.25}}}}},
            5)
        self.assert_mean(samples, 2.0, 3.5 ** 0.5)


class ProcessSamplerTestCase(unittest.TestCase):
    """
    Exact probabilities for 3 elements.

    Pitman-Yor process with concentration c and discount d (the Dirichlet
    process when d = 0), with D = (c + 1)(c + 2):
        P(1 subset)  = (1 - d)(2 - d) / D
        P(3 subsets) = (c + d)(c + 2d) / D
        P(2 subsets) = 1 - P(1) - P(3), split equally among the three
                       partitions with two subsets.

    Dirichlet process, c = 1.5, D = 8.75:
        P(1) = 2/8.75, P(2) = 4.5/8.75, P(3) = 2.25/8.75
    Pitman-Yor process, c = 1, d = 0.5, D = 6:
        P(1) = 0.75/6 = 0.125, P(3) = 3/6 = 0.5, P(2) = 0.375
    """

    n = 20000

    def check_draw(self, elements, num_subsets, number_of_elements):
        # Elements are labeled by subset in order of first appearance
        # (0, then 0 or 1, ...), and the labels match the number of subsets.
        self.assertEqual(len(elements), number_of_elements)
        self.assertEqual(elements[0], 0)
        max_label = 0
        for e in elements[1:]:
            self.assertLessEqual(e, max_label + 1)
            max_label = max(max_label, e)
        self.assertEqual(max_label + 1, num_subsets)

    def draw(self, sampler, **kwargs):
        rng = rng_utils.get_numpy_rng(11)
        partition_counts = collections.Counter()
        subset_counts = collections.Counter()
        for _ in range(self.n):
            elements, num_subsets = sampler(
                rng = rng, number_of_elements = 3, **kwargs)
            self.check_draw(elements, num_subsets, 3)
            partition_counts[tuple(elements)] += 1
            subset_counts[num_subsets] += 1
        return partition_counts, subset_counts

    def assert_probs(self, counts, expected_probs):
        for key, p in expected_probs.items():
            # binomial standard error is at most 0.0036 for n = 20000
            self.assertAlmostEqual(counts[key] / self.n, p, delta = 0.015)

    def test_dirichlet_process(self):
        partitions, subsets = self.draw(
            eco_config.sample_dirichlet_process, concentration = 1.5)
        self.assert_probs(subsets,
            {1: 2.0 / 8.75, 2: 4.5 / 8.75, 3: 2.25 / 8.75})
        p2 = (4.5 / 8.75) / 3.0
        self.assert_probs(partitions,
            {(0, 0, 0): 2.0 / 8.75,
             (0, 0, 1): p2, (0, 1, 0): p2, (0, 1, 1): p2,
             (0, 1, 2): 2.25 / 8.75})

    def test_pitman_yor_process(self):
        partitions, subsets = self.draw(
            eco_config.sample_pitman_yor_process,
            concentration = 1.0, discount = 0.5)
        self.assert_probs(subsets, {1: 0.125, 2: 0.375, 3: 0.5})
        p2 = 0.375 / 3.0
        self.assert_probs(partitions,
            {(0, 0, 0): 0.125,
             (0, 0, 1): p2, (0, 1, 0): p2, (0, 1, 1): p2,
             (0, 1, 2): 0.5})

    def test_one_element(self):
        rng = rng_utils.get_numpy_rng(1)
        self.assertEqual(
            eco_config.sample_dirichlet_process(rng, 1.5, 1),
            ([0], 1))

    def test_hyper_dirichlet_with_fixed_concentration(self):
        samples = eco_config.sample_hyper_dirichlet_distribution(
            numpy_rng = rng_utils.get_numpy_rng(12),
            prior_parameters = {
                "concentration": {"value": 1.5, "estimate": False}},
            number_of_elements = 3,
            n = self.n,
        )
        self.assertEqual(len(samples), self.n)
        self.assert_probs(collections.Counter(samples),
            {1: 2.0 / 8.75, 2: 4.5 / 8.75, 3: 2.25 / 8.75})


class GetComparisonSettingsTestCase(unittest.TestCase):
    """
    ecoevolity starts each comparison's settings from a copy of
    global_comparison_settings; settings given for a comparison replace the
    global ones, and each parameter given under a comparison's `parameters`
    replaces the global settings for that parameter (other parameters keep
    the global settings).
    """

    def setUp(self):
        self.config = eco_config.get_yaml_config(
            os.path.join(STUDY_CONFIG_DIR, "vet.yml"))
        self.original = copy.deepcopy(self.config)
        g = self.original["global_comparison_settings"]
        self.global_pop_size = g["parameters"]["population_size"]
        self.global_root_size = g["parameters"]["root_relative_population_size"]

    def test_inherits_global_settings(self):
        s = eco_config.get_comparison_settings(self.config, 0)
        self.assertEqual(s["path"], "../data/comp1.yml")
        self.assertEqual(s["ploidy"], 2)
        self.assertEqual(s["population_name_delimiter"], "-")
        self.assertEqual(s["parameters"]["population_size"],
            self.global_pop_size)
        self.assertEqual(s["parameters"]["root_relative_population_size"],
            self.global_root_size)

    def test_comparison_parameter_replaces_global(self):
        s = eco_config.get_comparison_settings(self.config, 2)
        self.assertEqual(s["path"], "../data/comp3.yml")
        self.assertEqual(s["parameters"]["population_size"], {
            "value": 0.01,
            "estimate": True,
            "prior": {"gamma_distribution": {"shape": 5.0, "mean": 0.01}},
        })
        # Parameters not given for the comparison keep the global settings
        self.assertEqual(s["parameters"]["root_relative_population_size"],
            self.global_root_size)
        self.assertEqual(s["parameters"]["mutation_rate"],
            {"value": 1.0, "estimate": False})

    def test_settings_do_not_leak_between_comparisons(self):
        eco_config.get_comparison_settings(self.config, 2)
        s = eco_config.get_comparison_settings(self.config, 1)
        self.assertEqual(s["path"], "../data/comp2.yml")
        self.assertEqual(s["parameters"]["population_size"],
            self.global_pop_size)

    def test_config_is_not_modified(self):
        for i in range(3):
            s = eco_config.get_comparison_settings(self.config, i)
            s["parameters"]["population_size"]["value"] = -1.0
        self.assertEqual(self.config, self.original)


if __name__ == '__main__':
    unittest.main()
