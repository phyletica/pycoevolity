#!/usr/bin/env python

import os
import sys
import copy
import logging

import yaml
import numpy as np
import scipy.stats as st

import pycoevolity
from pycoevolity import errors

_LOG = logging.getLogger(__name__)


def get_yaml_config(path):
    return pycoevolity.fileio.load_yaml(path)

def write_yaml_config(data, path):
    pycoevolity.fileio.write_yaml(data, path)

def get_population_labels(yaml_config_path):
    config = get_yaml_config(yaml_config_path)
    labels = []
    for comp in config["comparisons"]:
        rel_data_path = comp["comparison"]["path"]
        data_path = os.path.abspath(os.path.join(
            os.path.dirname(yaml_config_path),
            rel_data_path,
        ))
        unsupported_msg = (
            f"Data file '{data_path}' (of config '{yaml_config_path}') "
            "could not be read as a YAML-formatted ecoevolity allele-count "
            "file{0}; only YAML-formatted data files are supported when "
            "checking that configs share the same comparisons"
        )
        try:
            data = pycoevolity.fileio.load_yaml(data_path)
        except yaml.YAMLError as e:
            raise errors.EcoevolityConfigError(
                unsupported_msg.format(f" ({e})")) from e
        except OSError as e:
            raise errors.EcoevolityConfigError(
                unsupported_msg.format(f" ({e})")) from e
        if (not isinstance(data, dict)) or (not "population_labels" in data):
            raise errors.EcoevolityConfigError(
                unsupported_msg.format(" (no 'population_labels')"))
        labels.append(tuple(data["population_labels"]))
    return tuple(labels)

def get_sorted_population_labels(yaml_config_path):
    labels = get_population_labels(yaml_config_path)
    sorted_labels = [sorted(labs) for labs in labels]
    return tuple(sorted(sorted_labels))
        
def configs_share_comparisons(yaml_config_paths):
    config_paths = list(yaml_config_paths)
    pop_labels = get_sorted_population_labels(config_paths[0])
    for i in range(1, len(config_paths)):
        labels = get_sorted_population_labels(config_paths[i])
        if labels != pop_labels:
            return False
    return True

def get_value(setting):
    try:
        return setting["value"]
    except Exception as e:
        return setting

def get_comparison_settings(config, comparison_index):
    """
    Return the settings of a comparison, as ecoevolity uses them.

    The settings start from a copy of `global_comparison_settings`, and are
    updated with the comparison's own settings. Parameters are merged by
    parameter name: a parameter given for the comparison replaces the global
    settings of that parameter, and the other global parameters are kept.

    The returned dict is a new (deep) copy; `config` is not modified.
    """
    settings = copy.deepcopy(config.get("global_comparison_settings", None))
    if settings is None:
        settings = {}
    try:
        comp_settings = config["comparisons"][comparison_index]["comparison"]
    except (KeyError, IndexError, TypeError) as e:
        raise errors.EcoevolityConfigError(
            f"Config has no comparison with index {comparison_index}"
        ) from e
    comp_settings = copy.deepcopy(comp_settings)
    comp_params = comp_settings.pop("parameters", None)
    settings.update(comp_settings)
    if comp_params:
        params = settings.get("parameters", None)
        if params is None:
            params = {}
        params.update(comp_params)
        settings["parameters"] = params
    return settings

def get_gamma_shape_scale(mean, sd):
    variance = sd**2
    shape = (mean**2) / variance
    scale = variance / mean
    return shape, scale

def get_param_set(prior_parameters):
    params = list(prior_parameters.keys())
    param_set = set(params)
    if len(param_set) != len(params):
        raise errors.EcoevolityConfigError(
            "Duplicate parameters in distribution: {0}".format(
                ", ".join(params),
            )
        )
    return param_set

def vet_uniform_dist_params(prior_parameters):
    valid_param_sets = (
        {"min", "max"},
    )
    param_set = get_param_set(prior_parameters)
    if not param_set in valid_param_sets:
        raise errors.EcoevolityConfigError(
            "Invalid parameters for uniform distribution: {0}".format(
                ", ".join(prior_parameters.keys()),
            )
        )
    return

def vet_beta_dist_params(prior_parameters):
    valid_param_sets = (
        {"alpha", "beta"},
    )
    param_set = get_param_set(prior_parameters)
    if not param_set in valid_param_sets:
        raise errors.EcoevolityConfigError(
            "Invalid parameters for beta distribution: {0}".format(
                ", ".join(prior_parameters.keys()),
            )
        )
    return

def vet_exponential_dist_params(prior_parameters):
    valid_param_sets = (
        {"rate", "offset"},
        {"mean", "offset"},
        {"rate"},
        {"mean"},
    )
    param_set = get_param_set(prior_parameters)
    if not param_set in valid_param_sets:
        raise errors.EcoevolityConfigError(
            "Invalid parameters for exponential distribution: {0}".format(
                ", ".join(prior_parameters.keys()),
            )
        )
    return

def _check_gamma_prior_mean_number_of_events(prior_parameters):
    if "prior_mean_number_of_events" in prior_parameters:
        raise errors.EcoevolityConfigError(
            "pycoevolity does not support specifying a gamma distribution "
            "with 'prior_mean_number_of_events'"
        )

def vet_gamma_dist_params(prior_parameters):
    _check_gamma_prior_mean_number_of_events(prior_parameters)
    valid_param_sets = (
        {"shape", "scale"},
        {"shape", "mean"},
        {"shape", "scale", "offset"},
        {"shape", "mean", "offset"},
    )
    param_set = get_param_set(prior_parameters)
    if not param_set in valid_param_sets:
        raise errors.EcoevolityConfigError(
            "Invalid parameters for gamma distribution: {0}".format(
                ", ".join(prior_parameters.keys()),
            )
        )
    return

def vet_hyper_gamma_dist_params(prior_parameters):
    _check_gamma_prior_mean_number_of_events(prior_parameters)
    valid_param_sets = (
        {"shape", "scale"},
        {"mean", "standard_deviation"},
    )
    param_set = get_param_set(prior_parameters)
    if not param_set in valid_param_sets:
        raise errors.EcoevolityConfigError(
            "Invalid parameters for 2-level gamma distribution: {0}".format(
                ", ".join(prior_parameters.keys()),
            )
        )
    return

def _check_not_estimated(prior_parameters, parameter_name, distribution_name):
    if parameter_is_estimated(prior_parameters[parameter_name]):
        raise errors.EcoevolityConfigError(
            f"The '{parameter_name}' parameter of the {distribution_name} "
            "distribution is estimated; expecting a fixed distribution"
        )

def _check_zero_offset(prior_parameters, distribution_name):
    if "offset" in prior_parameters:
        _check_not_estimated(prior_parameters, "offset", distribution_name)
        offset = float(get_value(prior_parameters["offset"]))
        if offset != 0.0:
            raise errors.EcoevolityConfigError(
                "pycoevolity does not support a non-zero offset for the "
                f"{distribution_name} distribution"
            )

def get_fixed_gamma_distribution(prior_parameters):
    vet_gamma_dist_params(prior_parameters)
    _check_not_estimated(prior_parameters, "shape", "gamma")
    shape = float(get_value(prior_parameters["shape"]))
    if "scale" in prior_parameters:
        _check_not_estimated(prior_parameters, "scale", "gamma")
        scale = float(get_value(prior_parameters["scale"]))
    elif "mean" in prior_parameters:
        _check_not_estimated(prior_parameters, "mean", "gamma")
        scale = float(get_value(prior_parameters["mean"])) / shape
    _check_zero_offset(prior_parameters, "gamma")
    dist = st.gamma(shape, scale = scale)
    return dist

def get_fixed_beta_distribution(prior_parameters):
    vet_beta_dist_params(prior_parameters)
    _check_not_estimated(prior_parameters, "alpha", "beta")
    _check_not_estimated(prior_parameters, "beta", "beta")
    a = float(get_value(prior_parameters["alpha"]))
    b = float(get_value(prior_parameters["beta"]))
    dist = st.beta(a = a, b = b)
    return dist

def get_fixed_exponential_distribution(prior_parameters):
    vet_exponential_dist_params(prior_parameters)
    scale = None
    if "rate" in prior_parameters:
        _check_not_estimated(prior_parameters, "rate", "exponential")
        scale = 1.0 / float(get_value(prior_parameters["rate"]))
    elif "mean" in prior_parameters:
        _check_not_estimated(prior_parameters, "mean", "exponential")
        scale = float(get_value(prior_parameters["mean"]))
    _check_zero_offset(prior_parameters, "exponential")
    dist = st.gamma(1.0, scale = scale)
    return dist

def get_fixed_uniform_distribution(prior_parameters):
    vet_uniform_dist_params(prior_parameters)
    _check_not_estimated(prior_parameters, "min", "uniform")
    _check_not_estimated(prior_parameters, "max", "uniform")
    mn = float(get_value(prior_parameters["min"]))
    mx = float(get_value(prior_parameters["max"]))
    dist = st.uniform(mn, mx - mn)
    return dist

def _get_prior_name_and_parameters(prior_settings):
    try:
        n = len(prior_settings)
    except TypeError:
        n = 0
    if n != 1:
        raise errors.EcoevolityConfigError(
            f"Expecting exactly one distribution in prior settings: "
            f"{prior_settings}"
        )
    prior_name = list(prior_settings.keys())[0]
    return prior_name, prior_settings[prior_name]

def get_fixed_distribution(prior_settings):
    prior_name, prior_parameters = _get_prior_name_and_parameters(
        prior_settings)
    if prior_name == "gamma_distribution":
        return get_fixed_gamma_distribution(prior_parameters)
    if prior_name == "exponential_distribution":
        return get_fixed_exponential_distribution(prior_parameters)
    if prior_name == "beta_distribution":
        return get_fixed_beta_distribution(prior_parameters)
    if prior_name == "uniform_distribution":
        return get_fixed_uniform_distribution(prior_parameters)
    raise errors.EcoevolityConfigError(
        "Unexpected prior distribution: {0}".format(prior_name))

def parameter_is_estimated(parameter_settings):
    try:
        return parameter_settings.get("estimate", False)
    except AttributeError as e:
        return False

def fixed_param_values_are_valid(parameter_settings, posterior_samples):
    """
    Check that all posterior samples of a fixed parameter equal its value.

    Returns a tuple: (valid, fixed value, value checked last). The value
    checked last is the first invalid value if one is found, and None if
    there are no samples.
    """
    if parameter_is_estimated(parameter_settings):
        raise errors.EcoevolityConfigError(
            "Expecting a parameter that is not estimated"
        )
    fixed_value = get_value(parameter_settings)
    valid = True
    value = None
    for value in posterior_samples:
        if not pycoevolity.math_utils.diff_almost_zero(fixed_value, value):
            valid = False
            break
    return valid, fixed_value, value

def _sample_parameter(numpy_rng, parameter_settings, n):
    """
    Return a numpy array of `n` values of a distribution's parameter: draws
    from its prior if it is estimated, otherwise copies of its value.
    """
    if parameter_is_estimated(parameter_settings):
        dist = get_fixed_distribution(parameter_settings["prior"])
        return np.asarray(dist.rvs(size = n, random_state = numpy_rng),
            dtype = float)
    return np.full(n, float(get_value(parameter_settings)))

def sample_uniform_distribution(numpy_rng, prior_parameters, n = 100000):
    vet_uniform_dist_params(prior_parameters)
    a = _sample_parameter(numpy_rng, prior_parameters["min"], n)
    b = _sample_parameter(numpy_rng, prior_parameters["max"], n)
    samples = st.uniform.rvs(a, b - a, size = n, random_state = numpy_rng)
    return samples.tolist()

def sample_exponential_distribution(numpy_rng, prior_parameters, n = 100000):
    vet_exponential_dist_params(prior_parameters)
    _check_zero_offset(prior_parameters, "exponential")
    if "rate" in prior_parameters:
        rate = _sample_parameter(numpy_rng, prior_parameters["rate"], n)
        scale = 1.0 / rate
    else:
        scale = _sample_parameter(numpy_rng, prior_parameters["mean"], n)
    samples = st.gamma.rvs(1.0, scale = scale, size = n,
        random_state = numpy_rng)
    return samples.tolist()

def sample_gamma_distribution(numpy_rng, prior_parameters, n = 100000):
    vet_hyper_gamma_dist_params(prior_parameters)
    if "mean" in prior_parameters:
        mean = _sample_parameter(numpy_rng, prior_parameters["mean"], n)
        sd = _sample_parameter(numpy_rng,
            prior_parameters["standard_deviation"], n)
        shape, scale = get_gamma_shape_scale(mean, sd)
    else:
        shape = _sample_parameter(numpy_rng, prior_parameters["shape"], n)
        scale = _sample_parameter(numpy_rng, prior_parameters["scale"], n)
    samples = st.gamma.rvs(shape, scale = scale, size = n,
        random_state = numpy_rng)
    return samples.tolist()

def distribution_is_fixed(prior_settings):
    fixed = True
    prior_name, prior_parameters = _get_prior_name_and_parameters(
        prior_settings)
    for param in prior_parameters.keys():
        if parameter_is_estimated(prior_parameters[param]):
            fixed = False
            break
    return fixed

def sample_distribution(numpy_rng, prior_settings, n = 100000):
    prior_name, prior_parameters = _get_prior_name_and_parameters(
        prior_settings)
    samples = None
    if distribution_is_fixed(prior_settings):
        dist = get_fixed_distribution(prior_settings)
        samples = np.asarray(
            dist.rvs(size = n, random_state = numpy_rng)).tolist()
    elif prior_name == "uniform_distribution":
        samples = sample_uniform_distribution(numpy_rng, prior_parameters, n)
    elif prior_name == "exponential_distribution":
        samples = sample_exponential_distribution(numpy_rng, prior_parameters, n)
    elif prior_name == "gamma_distribution":
        samples = sample_gamma_distribution(numpy_rng, prior_parameters, n)
    else:
        raise errors.EcoevolityConfigError(
            f"pycoevolity does not support sampling distribution: "
            f"{prior_name}"
        )
    return samples

def sample_pitman_yor_process(rng, concentration, discount, number_of_elements):
    if not ((discount >= 0.0) and (discount < 1.0)):
        raise errors.EcoevolityConfigError(
            f"Pitman-Yor discount must be in [0, 1): {discount}")
    if not (concentration > -discount):
        raise errors.EcoevolityConfigError(
            "Pitman-Yor concentration must be greater than -discount: "
            f"{concentration}")
    if number_of_elements < 1:
        raise errors.EcoevolityConfigError(
            f"Number of elements must be positive: {number_of_elements}")
    subset_counts = [1]
    elements = [0 for _ in range(number_of_elements)]
    num_subsets = 1
    for i in range(1, number_of_elements):
        new_subset_prob = (
            (concentration + (discount * num_subsets)) /
            (concentration + i)
        )
        u = rng.random()
        u -= new_subset_prob
        if u < 0.0:
            elements[i] = num_subsets
            subset_counts.append(1)
            num_subsets += 1
            continue
        for j in range(0, num_subsets):
            subset_prob = (
                (subset_counts[j] - discount) /
                (concentration + i)
            )
            u -= subset_prob
            if u < 0.0:
                elements[i] = j
                subset_counts[j] += 1
                break
        else:
            # Only reached due to rounding error (or u == 0.0)
            elements[i] = num_subsets - 1
            subset_counts[num_subsets - 1] += 1
    return elements, num_subsets

def sample_dirichlet_process(rng, concentration, number_of_elements):
    return sample_pitman_yor_process(
        rng = rng,
        concentration = concentration,
        discount = 0.0,
        number_of_elements = number_of_elements,
    )

def sample_hyper_pitman_yor_distribution(
    numpy_rng,
    prior_parameters,
    number_of_elements,
    n = 100000
):
    if not "concentration" in prior_parameters:
        raise errors.EcoevolityConfigError(
            "pitman_yor_process doesn't specify concentration"
        )
    if not "discount" in prior_parameters:
        raise errors.EcoevolityConfigError(
            "pitman_yor_process doesn't specify discount"
        )
    concs = _sample_parameter(numpy_rng, prior_parameters["concentration"], n)
    discounts = _sample_parameter(numpy_rng, prior_parameters["discount"], n)
    samples = []
    for conc, discount in zip(concs.tolist(), discounts.tolist()):
        elements, num_subsets = sample_pitman_yor_process(
            rng = numpy_rng,
            concentration = conc,
            discount = discount,
            number_of_elements = number_of_elements,
        )
        samples.append(num_subsets)
    return samples

def sample_hyper_dirichlet_distribution(
    numpy_rng,
    prior_parameters,
    number_of_elements,
    n = 100000,
):
    if not "concentration" in prior_parameters:
        raise errors.EcoevolityConfigError(
            "dirichlet_process doesn't specify concentration"
        )
    concs = _sample_parameter(numpy_rng, prior_parameters["concentration"], n)
    samples = []
    for conc in concs.tolist():
        elements, num_subsets = sample_dirichlet_process(
            rng = numpy_rng,
            concentration = conc,
            number_of_elements = number_of_elements,
        )
        samples.append(num_subsets)
    return samples
