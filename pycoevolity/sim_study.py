#!/usr/bin/env python

"""
Parsing and validating the YAML study files of simulation studies (see
`pyco-eco-prep-sims`).
"""

import os
import re
import copy
import math
import logging

import yaml

import pycoevolity
from pycoevolity import errors

_LOG = logging.getLogger(__name__)


# The simcoevolity options of a simulation, with their defaults
SIMCOEVOLITY_OPTION_DEFAULTS = {
    "singleton_sample_probability" : None,
    "locus_size" : None,
    "max_one_variable_site_per_locus" : False,
    "charsets" : False,
    "nexus" : False,
    "relax_constant_sites" : False,
    "relax_missing_sites" : False,
    "relax_triallelic_sites" : False,
}

# The data treatments of an analysis
DATA_TREATMENTS = ("as_simulated", "one_snp_per_locus", "variable_sites_only")
DEFAULT_DATA_TREATMENT = "as_simulated"

# The comparison settings of a replicate inference config that are taken
# from the simulation config (see `pycoevolity.ecoevolity.create_sim_configs`)
REPLICATE_CONFIG_DATA_KEYS = (
    "path",
    "genotypes_are_diploid",
    "markers_are_dominant",
    "population_name_delimiter",
    "population_name_is_prefix",
    "constant_sites_removed",
)

DEFAULT_NUMBER_OF_CHAINS = 2
DEFAULT_BURNIN = 101

_TOP_LEVEL_KEYS = ("simulations", "analyses", "number_of_chains", "burnin")
_SIMULATION_KEYS = ("name", "label", "config", "simcoevolity_options")
_ANALYSIS_KEYS = ("name", "label", "config", "data")

NAME_PATTERN = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")


def _is_int(value):
    return isinstance(value, int) and not isinstance(value, bool)

def _is_number(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool)

def _check_keys(mapping, allowed_keys, error):
    unknown = [k for k in mapping if k not in allowed_keys]
    if unknown:
        error(
            f"unknown key(s): {', '.join(repr(k) for k in unknown)} "
            f"(allowed keys: {', '.join(allowed_keys)})"
        )

def _read_config(config_path):
    config = pycoevolity.ecoevolity_config.get_yaml_config(config_path)
    if not isinstance(config, dict):
        raise errors.EcoevolityConfigError(
            f"Config '{config_path}' is not a YAML mapping"
        )
    return config

def _constant_sites_removed_settings(config_path):
    """
    Return a list of `(data path, constant sites removed)` pairs, one per
    comparison of the ecoevolity config at `config_path` (a comparison's own
    `constant_sites_removed` setting overrides `global_comparison_settings`;
    the default is false).
    """
    config = _read_config(config_path)
    global_settings = config.get("global_comparison_settings") or {}
    if not isinstance(global_settings, dict):
        global_settings = {}
    comparisons = config.get("comparisons") or []
    settings = []
    for comp in comparisons:
        comp_settings = {}
        if isinstance(comp, dict):
            comp_settings = comp.get("comparison") or {}
        if not isinstance(comp_settings, dict):
            comp_settings = {}
        if "constant_sites_removed" in comp_settings:
            removed = comp_settings["constant_sites_removed"]
        else:
            removed = global_settings.get("constant_sites_removed", False)
        settings.append((comp_settings.get("path"), removed is True))
    return settings

def _constant_sites_removed_paths(config_path):
    """
    Return the data paths of the comparisons of the ecoevolity config at
    `config_path` that have `constant_sites_removed: true` (a comparison's
    own setting overrides `global_comparison_settings`; the default is
    false).
    """
    return [path for path, removed in
        _constant_sites_removed_settings(config_path) if removed]

def _all_constant_sites_removed(config_path):
    """
    Return True if every comparison (and at least one) of the ecoevolity
    config at `config_path` has `constant_sites_removed: true`, so data
    simulated under it have only variable sites.
    """
    settings = _constant_sites_removed_settings(config_path)
    return bool(settings) and all(removed for path, removed in settings)

def _model_settings(config_path):
    """
    Return the parsed ecoevolity config at `config_path` without the
    comparison settings that replicate inference configs take from the
    simulation config (`REPLICATE_CONFIG_DATA_KEYS`), or None if the config
    cannot be read.
    """
    try:
        config = copy.deepcopy(_read_config(config_path))
    except (yaml.YAMLError, errors.EcoevolityConfigError, OSError):
        return None
    global_settings = config.get("global_comparison_settings")
    if isinstance(global_settings, dict):
        for key in REPLICATE_CONFIG_DATA_KEYS:
            global_settings.pop(key, None)
    comparisons = config.get("comparisons")
    if isinstance(comparisons, list):
        for comp in comparisons:
            if isinstance(comp, dict):
                comp_settings = comp.get("comparison")
                if isinstance(comp_settings, dict):
                    for key in REPLICATE_CONFIG_DATA_KEYS:
                        comp_settings.pop(key, None)
    return config

def _same_model(config_path1, config_path2, model_cache):
    """
    Return True if the ecoevolity configs at the two (absolute) paths are the
    same file, or are equal apart from the settings that replicate inference
    configs take from the simulation config.
    """
    if config_path1 == config_path2:
        return True
    for p in (config_path1, config_path2):
        if not p in model_cache:
            model_cache[p] = _model_settings(p)
    m1 = model_cache[config_path1]
    m2 = model_cache[config_path2]
    if (m1 is None) or (m2 is None):
        return False
    return m1 == m2

def _effective_treatment(treatment, sim_has_only_variable_sites):
    """
    Return the data treatment of an analysis with the data treatment
    `treatment`, for a simulation whose data have only variable sites (if
    `sim_has_only_variable_sites`) or not: `as_simulated` if the treatment
    does nothing to the simulation's data, and `treatment` otherwise.
    """
    if (treatment == "variable_sites_only") and sim_has_only_variable_sites:
        return "as_simulated"
    return treatment

def _parse_simcoevolity_options(options, error):
    if not isinstance(options, dict):
        error("'simcoevolity_options' must be a mapping")
    _check_keys(options, tuple(SIMCOEVOLITY_OPTION_DEFAULTS),
        lambda msg: error(f"simcoevolity_options: {msg}"))
    ret = dict(SIMCOEVOLITY_OPTION_DEFAULTS)
    for key, value in options.items():
        if key == "singleton_sample_probability":
            if value is None:
                continue
            if not _is_number(value):
                error(
                    f"simcoevolity_options: 'singleton_sample_probability' "
                    f"must be a number between 0 and 1, not {value!r}"
                )
            if math.isnan(value) or (value < 0.0) or (value > 1.0):
                error(
                    f"simcoevolity_options: 'singleton_sample_probability' "
                    f"must be between 0 and 1, not {value!r}"
                )
            ret[key] = value
        elif key == "locus_size":
            if value is None:
                continue
            if not _is_int(value):
                error(
                    f"simcoevolity_options: 'locus_size' must be a positive "
                    f"integer, not {value!r}"
                )
            if value < 1:
                error(
                    f"simcoevolity_options: 'locus_size' must be a positive "
                    f"integer, not {value!r}"
                )
            ret[key] = value
        else:
            if not isinstance(value, bool):
                error(
                    f"simcoevolity_options: '{key}' must be true or false, "
                    f"not {value!r}"
                )
            ret[key] = value
    locus_size = ret["locus_size"]
    multi_site_loci = (locus_size is not None) and (locus_size > 1)
    if ret["max_one_variable_site_per_locus"] and not (
            ret["charsets"] or multi_site_loci):
        error(
            "simcoevolity_options: 'max_one_variable_site_per_locus: true' "
            "requires 'charsets: true' or a 'locus_size' greater than 1"
        )
    return ret

def _parse_entry(entry, list_name, index, allowed_keys, study_dir, error):
    """
    Parse the keys shared by simulations and analyses (name, label, config).
    `error` takes a message and an entry description.
    """
    desc = f"{list_name}[{index}]"
    def entry_error(msg):
        error(f"{desc}: {msg}")
    if not isinstance(entry, dict):
        entry_error("each entry must be a mapping")
    if "name" in entry and isinstance(entry["name"], str):
        desc = f"{list_name}[{index}] ('{entry['name']}')"
    _check_keys(entry, allowed_keys, entry_error)
    for key in ("name", "config"):
        if not key in entry:
            entry_error(f"the required key '{key}' is missing")
    name = entry["name"]
    if not isinstance(name, str):
        entry_error(f"'name' must be a string, not {name!r}")
    if not NAME_PATTERN.match(name):
        entry_error(
            f"'name' {name!r} is not valid: names must start with a letter "
            f"or digit and contain only letters, digits, '.', '_', and '-' "
            f"(they are used in file names)"
        )
    label = entry.get("label", name)
    if not isinstance(label, str):
        entry_error(f"'label' must be a string, not {label!r}")
    if not label:
        entry_error("'label' must not be empty")
    config = entry["config"]
    if not isinstance(config, str):
        entry_error(f"'config' must be a path, not {config!r}")
    config_path = os.path.abspath(os.path.join(study_dir, config))
    if not os.path.isfile(config_path):
        entry_error(f"the config file '{config}' does not exist "
            f"(looked for '{config_path}')")
    return {
        "name" : name,
        "label" : label,
        "config" : config_path,
    }, entry_error

def _check_unique(entries, key, list_name, error):
    seen = {}
    for i, e in enumerate(entries):
        value = e[key]
        if value in seen:
            error(
                f"{list_name}[{seen[value]}] and {list_name}[{i}] have the same "
                f"{key} {value!r}; {key}s must be unique within "
                f"'{list_name}'"
            )
        seen[value] = i

def parse_study_file(path):
    """
    Read and validate the YAML study file at `path`, and return its settings
    as a dict with the keys "simulations", "analyses", "number_of_chains",
    and "burnin", with every default filled in and config paths made
    absolute (relative paths in the file are relative to its directory).

    Raises StudyFileError if the file is not valid.
    """
    def error(msg):
        raise errors.StudyFileError(f"Study file '{path}': {msg}")

    if not os.path.isfile(path):
        error("the file does not exist")
    study_dir = os.path.dirname(os.path.abspath(path))
    try:
        data = pycoevolity.fileio.load_yaml(path)
    except yaml.YAMLError as e:
        error(f"the file is not valid YAML:\n{e}")
    if not isinstance(data, dict):
        error("the file must be a YAML mapping (with the keys 'simulations' "
            "and 'analyses')")
    _check_keys(data, _TOP_LEVEL_KEYS, error)
    for key in ("simulations", "analyses"):
        if not key in data:
            error(f"the required key '{key}' is missing")
        if not isinstance(data[key], list):
            error(f"'{key}' must be a list")
        if not data[key]:
            error(f"'{key}' is empty; at least one entry is required")

    number_of_chains = data.get("number_of_chains", DEFAULT_NUMBER_OF_CHAINS)
    if (not _is_int(number_of_chains)) or (number_of_chains < 1):
        error(f"'number_of_chains' must be a positive integer, not "
            f"{number_of_chains!r}")
    burnin = data.get("burnin", DEFAULT_BURNIN)
    if (not _is_int(burnin)) or (burnin < 0):
        error(f"'burnin' must be a non-negative integer, not {burnin!r}")

    simulations = []
    for i, entry in enumerate(data["simulations"]):
        sim, entry_error = _parse_entry(entry, "simulations", i,
            _SIMULATION_KEYS, study_dir, error)
        options = entry.get("simcoevolity_options", {})
        sim["simcoevolity_options"] = _parse_simcoevolity_options(
            options, entry_error)
        simulations.append(sim)

    analyses = []
    for i, entry in enumerate(data["analyses"]):
        analysis, entry_error = _parse_entry(entry, "analyses", i,
            _ANALYSIS_KEYS, study_dir, error)
        treatment = entry.get("data", DEFAULT_DATA_TREATMENT)
        if not treatment in DATA_TREATMENTS:
            entry_error(
                f"'data' must be one of {', '.join(DATA_TREATMENTS)}, not "
                f"{treatment!r}"
            )
        analysis["data"] = treatment
        analyses.append(analysis)

    for entries, list_name in (
            (simulations, "simulations"),
            (analyses, "analyses")):
        _check_unique(entries, "name", list_name, error)
        _check_unique(entries, "label", list_name, error)

    # simcoevolity cannot simulate linked sites from a comparison whose
    # constant sites were removed
    for i, sim in enumerate(simulations):
        opts = sim["simcoevolity_options"]
        linked = (opts["charsets"] or
            ((opts["locus_size"] is not None) and (opts["locus_size"] > 1)) or
            opts["max_one_variable_site_per_locus"])
        if not linked:
            continue
        try:
            removed_paths = _constant_sites_removed_paths(sim["config"])
        except (yaml.YAMLError, errors.EcoevolityConfigError) as e:
            error(f"simulations[{i}] ('{sim['name']}'): could not read the "
                f"config '{sim['config']}': {e}")
        if removed_paths:
            linked_opts = []
            if opts["charsets"]:
                linked_opts.append("'charsets: true'")
            if (opts["locus_size"] is not None) and (opts["locus_size"] > 1):
                linked_opts.append(f"'locus_size: {opts['locus_size']}'")
            if opts["max_one_variable_site_per_locus"]:
                linked_opts.append("'max_one_variable_site_per_locus: true'")
            error(
                f"simulation '{sim['name']}' (simulations[{i}]) uses "
                f"{' and '.join(linked_opts)}, but its config "
                f"'{sim['config']}' has 'constant_sites_removed: true' for "
                f"the comparison with data path '{removed_paths[0]}'; "
                f"simcoevolity cannot simulate linked sites (loci) when "
                f"constant sites were removed, so use a config whose "
                f"comparisons keep their constant sites "
                f"('constant_sites_removed: false'), or simulate unlinked "
                f"sites"
            )

    # one_snp_per_locus analyses need loci in NEXUS files from every
    # simulation (every analysis is run on the data of every simulation)
    for analysis in analyses:
        if analysis["data"] != "one_snp_per_locus":
            continue
        for i, sim in enumerate(simulations):
            opts = sim["simcoevolity_options"]
            problem = None
            if not opts["nexus"]:
                problem = (
                    "does not have 'nexus: true' (the one-SNP-per-locus "
                    "copies are made from simulated NEXUS files)"
                )
            elif not (opts["charsets"] or ((opts["locus_size"] is not None)
                    and (opts["locus_size"] > 1))):
                problem = (
                    "has neither 'charsets: true' nor a 'locus_size' "
                    "greater than 1 (so its data have no loci)"
                )
            elif opts["max_one_variable_site_per_locus"]:
                problem = (
                    "has 'max_one_variable_site_per_locus: true' (so its "
                    "data already have at most one variable site per locus)"
                )
            if problem:
                error(
                    f"analysis '{analysis['name']}' has 'data: "
                    f"one_snp_per_locus', which requires every simulation to "
                    f"have 'nexus: true', 'charsets: true' or a 'locus_size' "
                    f"greater than 1, and 'max_one_variable_site_per_locus: "
                    f"false' (every analysis is run on the data of every "
                    f"simulation), but simulation '{sim['name']}' "
                    f"(simulations[{i}]) {problem}"
                )

    # Two analyses that are the same for every simulation are redundant
    only_variable_sites = _simulations_with_only_variable_sites(
        simulations, analyses, error)
    model_cache = {}
    for i, analysis1 in enumerate(analyses):
        for analysis2 in analyses[i + 1:]:
            if all(_identical_for_simulation(analysis1, analysis2,
                    only_variable_sites[sim["name"]], model_cache)
                    for sim in simulations):
                same_data = (analysis1["data"] == analysis2["data"])
                if analysis1["config"] == analysis2["config"]:
                    model_str = f"the same config ('{analysis1['config']}')"
                else:
                    model_str = (
                        f"configs ('{analysis1['config']}' and "
                        f"'{analysis2['config']}') that differ only in "
                        f"the settings taken from the simulations' configs "
                        f"(data paths and data-format settings)"
                    )
                if same_data:
                    data_str = f"the same data ('{analysis1['data']}')"
                else:
                    data_str = (
                        f"data ('{analysis1['data']}' and "
                        f"'{analysis2['data']}') that are the same for every "
                        f"simulation, because every simulation's config has "
                        f"'constant_sites_removed: true' for every "
                        f"comparison (so the simulated data have only "
                        f"variable sites, and 'variable_sites_only' is the "
                        f"same as 'as_simulated')"
                    )
                error(
                    f"analyses '{analysis1['name']}' and "
                    f"'{analysis2['name']}' are identical for every "
                    f"simulation: they have {model_str} and {data_str}; "
                    f"remove one of them"
                )

    return {
        "simulations" : simulations,
        "analyses" : analyses,
        "number_of_chains" : number_of_chains,
        "burnin" : burnin,
    }

def _simulations_with_only_variable_sites(simulations, analyses,
        error = None):
    """
    Return a dict mapping the name of each simulation to True if its config
    has `constant_sites_removed: true` for every comparison (so its simulated
    data have only variable sites). The configs are only read if an analysis
    is `variable_sites_only` (otherwise every value is False, which makes no
    difference). If a config cannot be read, `error` is called with a
    message, or the exception propagates if `error` is None.
    """
    ret = {sim["name"] : False for sim in simulations}
    if not any(a.get("data", DEFAULT_DATA_TREATMENT) == "variable_sites_only"
            for a in analyses):
        return ret
    for i, sim in enumerate(simulations):
        try:
            ret[sim["name"]] = _all_constant_sites_removed(sim["config"])
        except (yaml.YAMLError, errors.EcoevolityConfigError) as e:
            if error is None:
                raise
            error(f"simulations[{i}] ('{sim['name']}'): could not read the "
                f"config '{sim['config']}': {e}")
    return ret

def _identical_for_simulation(analysis1, analysis2,
        sim_has_only_variable_sites, model_cache):
    """
    Return True if the two analyses (entries of the "analyses" of a study)
    are the same for a simulation whose data have only variable sites (if
    `sim_has_only_variable_sites`) or not: they have the same model and the
    same effective data treatment.
    """
    t1 = _effective_treatment(analysis1.get("data", DEFAULT_DATA_TREATMENT),
        sim_has_only_variable_sites)
    t2 = _effective_treatment(analysis2.get("data", DEFAULT_DATA_TREATMENT),
        sim_has_only_variable_sites)
    if t1 != t2:
        return False
    return _same_model(analysis1["config"], analysis2["config"], model_cache)

def study_warnings(study):
    """
    Return a list of warnings (strings; empty if there are none) about the
    study `study` (as returned by `parse_study_file`, with absolute config
    paths): one for each simulation whose config has
    `constant_sites_removed: true` for every comparison and each
    `variable_sites_only` analysis, because for that simulation the
    analysis is the same as an `as_simulated` analysis.
    """
    simulations = study["simulations"]
    analyses = study["analyses"]
    only_variable_sites = _simulations_with_only_variable_sites(
        simulations, analyses)
    model_cache = {}
    warnings = []
    for sim in simulations:
        if not only_variable_sites[sim["name"]]:
            continue
        for analysis in analyses:
            if analysis.get("data", DEFAULT_DATA_TREATMENT) != (
                    "variable_sites_only"):
                continue
            identical = [other["name"] for other in analyses
                if (other is not analysis) and _identical_for_simulation(
                    analysis, other, True, model_cache)]
            msg = (
                f"The config of simulation '{sim['name']}' "
                f"('{sim['config']}') has 'constant_sites_removed: true' for "
                f"every comparison, so its simulated data have only variable "
                f"sites, and for this simulation analysis "
                f"'{analysis['name']}' ('data: variable_sites_only') is the "
                f"same as an 'as_simulated' analysis"
            )
            if identical:
                names = " and ".join(f"'{n}'" for n in identical)
                plural = "analyses" if len(identical) > 1 else "analysis"
                msg += (f" (for this simulation, it is identical to {plural} "
                    f"{names})")
            warnings.append(msg)
    return warnings
