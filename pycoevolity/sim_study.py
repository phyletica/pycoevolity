#!/usr/bin/env python

"""
Parsing and validating the YAML study files of simulation studies (see
`pyco-eco-prep-sims`).
"""

import os
import re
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
DATA_TREATMENTS = ("all_sites",)
DEFAULT_DATA_TREATMENT = "all_sites"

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

def _constant_sites_removed_paths(config_path):
    """
    Return the data paths of the comparisons of the ecoevolity config at
    `config_path` that have `constant_sites_removed: true` (a comparison's
    own setting overrides `global_comparison_settings`; the default is
    false).
    """
    config = pycoevolity.ecoevolity_config.get_yaml_config(config_path)
    if not isinstance(config, dict):
        raise errors.EcoevolityConfigError(
            f"Config '{config_path}' is not a YAML mapping"
        )
    global_settings = config.get("global_comparison_settings") or {}
    if not isinstance(global_settings, dict):
        global_settings = {}
    comparisons = config.get("comparisons") or []
    paths = []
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
        if removed is True:
            paths.append(comp_settings.get("path"))
    return paths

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

    return {
        "simulations" : simulations,
        "analyses" : analyses,
        "number_of_chains" : number_of_chains,
        "burnin" : burnin,
    }
