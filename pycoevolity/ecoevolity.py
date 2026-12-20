#!/usr/bin/env python

import os
import sys
import math
import re
import signal
import contextlib
import concurrent.futures
import subprocess
import multiprocessing
import operator
import glob
import logging
import pandas as pd

import pycoevolity
import pycoevolity.ecoevolity_config as eco_config
import pycoevolity.sim_nexus as sim_nexus
from pycoevolity import errors

_LOG = logging.getLogger(__name__)


def get_ecoevolity_dir(dir_to_check = None):
    return pycoevolity.interop.get_exe_dir(
        exe_name = "ecoevolity",
        dir_to_check = dir_to_check,
    )

def ecoevolity_dir_message(ecoevolity_dir = None):
    """
    Return the message the command-line tools write to say which ecoevolity
    programs they use: the directory as given (e.g., with
    `-e/--ecoevolity-dir`), or, if none was given, the programs found on the
    PATH.

    >>> print(ecoevolity_dir_message("../bin"), end = "")
    Using ecoevolity programs in '../bin'
    >>> print(ecoevolity_dir_message(None), end = "")
    Using the ecoevolity programs found on your PATH
    """
    if ecoevolity_dir:
        return f"Using ecoevolity programs in '{ecoevolity_dir}'\n"
    return "Using the ecoevolity programs found on your PATH\n"

def _ignore_signal(signum, frame):
    pass

def _terminate_pool_worker(signum, frame):
    pycoevolity.interop.kill_running_processes()
    os._exit(128 + signum)

def _init_pool_worker():
    """
    Initialize the signal handling of a worker of a multiprocessing pool
    (used for CPU-bound tasks; tasks that run ecoevolity's programs use
    `run_in_threads`):

    -   SIGINT (e.g., Ctrl-C sent to the process group) is ignored by the
        worker, so it cannot die (from KeyboardInterrupt) while holding a
        lock of the pool's queues, which would hang the parent's
        `Pool.terminate`; the parent handles Ctrl-C and terminates the pool.
    -   SIGTERM (which `Pool.terminate` sends to its workers) exits the
        worker immediately (after killing any processes it started with
        `pycoevolity.interop.run_cmd`).
    """
    signal.signal(signal.SIGINT, _ignore_signal)
    signal.signal(signal.SIGTERM, _terminate_pool_worker)

@contextlib.contextmanager
def _get_pool(number_of_procs):
    """
    Context manager for a multiprocessing pool whose workers are initialized
    with `_init_pool_worker`. If the block finishes, the workers are allowed
    to exit normally (close and join); if it raises (including
    KeyboardInterrupt and SystemExit), the pool is terminated.
    """
    pool = multiprocessing.Pool(
        number_of_procs,
        initializer = _init_pool_worker,
    )
    try:
        yield pool
    except BaseException:
        pool.terminate()
        raise
    else:
        pool.close()
        pool.join()

def _stop_threads(executor, futures):
    """
    Cancel the tasks that have not started, and kill the processes started
    (with `pycoevolity.interop.run_cmd`) by the running ones, until all the
    tasks are done.
    """
    for f in futures:
        f.cancel()
    while True:
        pycoevolity.interop.kill_running_processes()
        done, not_done = concurrent.futures.wait(futures, timeout = 0.1)
        if not not_done:
            break
    executor.shutdown(wait = True)

def run_in_threads(
    func,
    task_kwargs,
    number_of_threads,
    label = "",
    process_result = None,
):
    """
    Call `func(**kwargs)` for each dict in `task_kwargs` using a pool of
    `number_of_threads` threads; this is for tasks that spend their time
    running other programs (e.g., ecoevolity) with
    `pycoevolity.interop.run_cmd`.

    `process_result` (if given) is called (in the calling thread) with the
    return value of each task as it finishes. Returns the return values of
    the tasks in the order of `task_kwargs`.

    If a task raises, or this is interrupted (e.g., KeyboardInterrupt, or
    SystemExit raised by a SIGTERM handler), the tasks that have not started
    are cancelled, the programs that running tasks started are killed, and
    `process_result` is called for the other tasks that finished before the
    exception is re-raised.
    """
    task_kwargs = list(task_kwargs)
    num_tasks = len(task_kwargs)
    results = [None for _ in range(num_tasks)]
    if num_tasks < 1:
        return results
    number_of_threads = max(min(number_of_threads, num_tasks), 1)
    executor = concurrent.futures.ThreadPoolExecutor(
        max_workers = number_of_threads)
    futures = {}
    processed = set()

    def process(f):
        processed.add(f)
        ret = f.result()
        results[futures[f]] = ret
        if process_result:
            process_result(ret)

    try:
        for i, kwargs in enumerate(task_kwargs):
            futures[executor.submit(func, **kwargs)] = i
        sys.stdout.write(
            f"Loaded {num_tasks} {label} workers for {number_of_threads} processors\n"
        )
        reporting_freq = max(num_tasks // 10, 1)
        count = 0
        for f in concurrent.futures.as_completed(futures):
            process(f)
            count += 1
            if (count < num_tasks) and (count % reporting_freq == 0):
                sys.stdout.write(
                    f"{count} of {num_tasks} {label} workers finished\n"
                )
        sys.stdout.write(
            f"{count} of {num_tasks} {label} workers finished\n"
        )
    except BaseException:
        _stop_threads(executor, list(futures))
        for f in futures:
            if ((not f in processed) and (not f.cancelled()) and
                    (f.exception() is None)):
                process(f)
        raise
    executor.shutdown(wait = True)
    return results

def parse_info_from_output(output_str):
    run_time_pattern = re.compile(
        r'^\s*runtime:\s+(?P<run_time>\d+)\s+seconds\.\s*$',
        re.IGNORECASE,
    )
    summary_pattern = re.compile(
        r'^\s*Summary\s+of\s+data\s+from\s+(?P<num_comparisons>\d+)\s+comparisons:\s*$',
        re.IGNORECASE,
    )
    num_var_sites_pattern = re.compile(
        r'^\s*Number\s+of\s+variable\s+sites:\s+(?P<num_var_sites>\d+)\s*$',
        re.IGNORECASE,
    )
    run_time = None
    num_comparisons = None
    num_var_sites = []
    for l in output_str.splitlines():
        line = l.strip()
        m = summary_pattern.match(line)
        if m:
            num_comparisons = int(m.group("num_comparisons"))
            continue
        m = num_var_sites_pattern.match(line)
        if m:
            num_var_sites.append(int(m.group("num_var_sites")))
            continue
        m = run_time_pattern.match(line)
        if m:
            run_time = int(m.group("run_time"))
    if num_comparisons is None:
        raise errors.EcoevolityRunError(
            f"Could not find number of comparisons in this output:\n{output_str}\n"
        )
    if not num_var_sites:
        raise errors.EcoevolityRunError(
            f"Could not find number of variable sites in this output:\n{output_str}\n"
        )
    if run_time is None:
        raise errors.EcoevolityRunError(
            f"Could not find runtime in this output:\n{output_str}\n"
        )
    if num_comparisons != len(num_var_sites):
        raise errors.EcoevolityRunError(
            f"Expected number of variable sites for {num_comparisons} pairs, "
            f"but found {len(num_var_sites)} in this output:\n{output_str}\n"
        )
    return run_time, num_var_sites

_STATE_LOG_SUFFIX_PATTERN = re.compile(r"state-run-(?P<run>\d+)\.log$")

def clean_up_ecoevolity_output(state_log_path):
    state_dir, state_file_name = os.path.split(state_log_path)
    operator_file_name, n = _STATE_LOG_SUFFIX_PATTERN.subn(
        r"operator-run-\g<run>.log",
        state_file_name,
    )
    if n != 1:
        raise errors.EcoevolityRunError(
            f"Unexpected ecoevolity state log path: {state_log_path}"
        )
    operator_log_path = os.path.join(state_dir, operator_file_name)
    if os.path.exists(state_log_path):
        os.remove(state_log_path)
    if os.path.exists(operator_log_path):
        os.remove(operator_log_path)
    return

def run_ecoevolity(
    config_path,
    seed,
    output_dir,
    working_dir = None,
    eco_exe_dir = None,
    ignore_data = False,
    relax_constant_sites = False,
    relax_missing_sites = False,
    relax_triallelic_sites = False,
    timeout = None,
    max_num_attempts = 1,
    compress_log_path = True,
    extra_returns = [],
):
    out_dir = output_dir
    if working_dir:
        out_dir = os.path.abspath(
            os.path.join(
                working_dir,
                output_dir,
            )
        )
    if (not os.path.exists(out_dir)) or (not os.path.isdir(out_dir)):
        raise errors.PycoevolityError(
            f"Output directory is not an existing directory: {out_dir}"
        )
    eco_exe = "ecoevolity"
    if eco_exe_dir:
        eco_exe = os.path.join(eco_exe_dir, eco_exe)

    config_file_name = os.path.basename(config_path)
    config_name = os.path.splitext(config_file_name)[0]

    prefix = os.path.join(
        out_dir,
        f"run-{seed}-",
    )

    state_log_path = f"{prefix}{config_name}-state-run-1.log"

    cmd = [
        eco_exe,
        f"--seed={seed}",
        f"--prefix={prefix}",
    ]
    if ignore_data:
        cmd.append("--ignore-data")
    if relax_constant_sites:
        cmd.append("--relax-constant-sites")
    if relax_missing_sites:
        cmd.append("--relax-missing-sites")
    if relax_triallelic_sites:
        cmd.append("--relax-triallelic-sites")
    cmd.append(config_path)

    gz_state_log_path = state_log_path
    if compress_log_path:
        gz_state_log_path = f"{state_log_path}.gz"

    if os.path.exists(gz_state_log_path):
        raise errors.EcoevolityRunError(
            f"Output log path already exists: '{gz_state_log_path}'\n"
        )
    
    if compress_log_path:
        # We do not have the gzipped log path, so any logs from a previous
        # run with this seed are from a run that didn't finish (or wasn't
        # recorded) and needs to be re-run; ecoevolity will not overwrite
        # them
        clean_up_ecoevolity_output(state_log_path)

    result = None
    for attempt_idx in range(max_num_attempts):
        try:
            result = pycoevolity.interop.run_cmd(
                cmd,
                timeout = timeout,
                cwd = working_dir,
            )
            # `check_returncode` will raise CalledProcessError if return code
            # is non-zero This is likely redundant given we use `check = True`
            # in `run_cmd`, but it doesn't hurt to double check
            result.check_returncode()
            break
        # KeyboardInterrupt and SystemExit are not Exceptions, so they
        # propagate (and subprocess.run kills the ecoevolity process).
        except Exception as e:
            # Do not retry if ecoevolity was killed by a signal (e.g., it was
            # interrupted), except SIGABRT, which ecoevolity raises itself
            # when it hits an error
            killed_by_signal = (
                isinstance(e, subprocess.CalledProcessError) and
                (e.returncode < 0) and
                (e.returncode != -signal.SIGABRT)
            )
            if (not killed_by_signal) and ((attempt_idx + 1) < max_num_attempts):
                sys.stderr.write(
                    f"Attempt {attempt_idx + 2} for command:\n\t{cmd}\n"
                )
                clean_up_ecoevolity_output(state_log_path)
                continue
            stdout = getattr(e, "stdout", None)
            stderr = getattr(e, "stderr", None)
            raise errors.EcoevolityRunError(
                f"ecoevolity run failed ({e}); command:\n\t{cmd}\n"
                f"stdout:\n{stdout}\n"
                f"stderr:\n{stderr}\n"
            ) from e

    run_time = None
    try:
        run_time, num_var_sites = parse_info_from_output(result.stdout)
        variable_sites = parse_variable_sites(result.stdout)
    except errors.EcoevolityRunError as e:
        raise errors.EcoevolityRunError(
            f"ERROR: could not parse stdout from ecoevolity run; "
            f"here is the run's stdout and stderr:\n"
            f"stdout:\n{result.stdout}\n"
            f"stderr:\n{result.stderr}\n"
        ) from e

    if compress_log_path:
        try:
            pycoevolity.fileio.compress_file(state_log_path, gz_state_log_path)
        except BaseException:
            # Do not leave a partial compressed log, which would look like a
            # finished run
            if os.path.exists(gz_state_log_path):
                os.remove(gz_state_log_path)
            raise
        os.remove(state_log_path)
        state_log_path = gz_state_log_path

    if working_dir:
        state_log_path = os.path.relpath(state_log_path, working_dir)

    return run_time, variable_sites, state_log_path, *extra_returns

_DATA_SUMMARY_PATTERN = re.compile(
    r'^Summary\s+of\s+data\s+from\s+(?P<num_comparisons>\d+)\s+comparisons?:$',
    re.IGNORECASE,
)
_COMPARISON_SUMMARY_PATTERN = re.compile(
    r"^Summary\s+of\s+data\s+from\s+'(?P<path>.*)':$",
    re.IGNORECASE,
)
_NUM_POPS_PATTERN = re.compile(
    r'^Number\s+of\s+populations:\s+(?P<num_pops>\d+)$',
    re.IGNORECASE,
)
_POP_LABEL_HEADER_PATTERN = re.compile(
    r'^Population\s+label\s+\(max\s+#\s+of\s+alleles\s+sampled\):$',
    re.IGNORECASE,
)
_POP_LABEL_PATTERN = re.compile(
    r'^(?P<label>.+) \((?P<num_alleles>\d+)\)$',
)

def parse_population_labels(output_str):
    """
    Parse the summary of the data that ecoevolity writes to stdout (with
    `--dry-run` or during a normal run).

    Returns a tuple with one `(data_path, labels)` pair per comparison, in the
    order of the summaries, where `data_path` is the path of the comparison's
    data file as printed by ecoevolity, and `labels` is a tuple of the
    population labels of the comparison, in the order printed.
    """
    num_comparisons = None
    blocks = []
    in_labels = False
    for l in output_str.splitlines():
        line = l.strip()
        if in_labels:
            m = _POP_LABEL_PATTERN.match(line)
            if m:
                blocks[-1]["labels"].append(m.group("label").strip())
                continue
            in_labels = False
        if num_comparisons is None:
            m = _DATA_SUMMARY_PATTERN.match(line)
            if m:
                num_comparisons = int(m.group("num_comparisons"))
            continue
        m = _COMPARISON_SUMMARY_PATTERN.match(line)
        if m:
            blocks.append({
                "path" : m.group("path"),
                "num_pops" : None,
                "labels" : [],
            })
            continue
        if not blocks:
            continue
        m = _NUM_POPS_PATTERN.match(line)
        if m:
            blocks[-1]["num_pops"] = int(m.group("num_pops"))
            continue
        if _POP_LABEL_HEADER_PATTERN.match(line):
            in_labels = True
    if num_comparisons is None:
        raise errors.EcoevolityRunError(
            f"Could not find the summary of the data in this ecoevolity "
            f"output:\n{output_str}\n"
        )
    if len(blocks) != num_comparisons:
        raise errors.EcoevolityRunError(
            f"Expected the summaries of {num_comparisons} comparisons, but "
            f"found {len(blocks)} in this ecoevolity output:\n{output_str}\n"
        )
    ret = []
    for b in blocks:
        if not b["labels"]:
            raise errors.EcoevolityRunError(
                f"Could not find the population labels of comparison "
                f"'{b['path']}' in this ecoevolity output:\n{output_str}\n"
            )
        if b["num_pops"] != len(b["labels"]):
            raise errors.EcoevolityRunError(
                f"Found {len(b['labels'])} population labels for comparison "
                f"'{b['path']}', but its number of populations is "
                f"{b['num_pops']}, in this ecoevolity output:\n{output_str}\n"
            )
        ret.append((b["path"], tuple(b["labels"])))
    return tuple(ret)

def parse_variable_sites(output_str):
    """
    Parse the numbers of variable sites from the summary of the data that
    ecoevolity writes to stdout (with `--dry-run` or during a normal run).

    Returns a tuple with one `(labels, number_of_variable_sites)` pair per
    comparison, in the order printed, where `labels` is the tuple of the
    population labels of the comparison (from `parse_population_labels`), and
    `number_of_variable_sites` is an int (from `parse_info_from_output`).

    Raises EcoevolityRunError if the output cannot be parsed.
    """
    path_labels = parse_population_labels(output_str)
    run_time, num_var_sites = parse_info_from_output(output_str)
    if len(path_labels) != len(num_var_sites):
        raise errors.EcoevolityRunError(
            f"Found the population labels of {len(path_labels)} comparisons, "
            f"but the numbers of variable sites of {len(num_var_sites)}, in "
            f"this ecoevolity output:\n{output_str}\n"
        )
    return tuple((labels, n) for (path, labels), n in zip(
        path_labels, num_var_sites))

def get_population_labels(
    config_path,
    eco_exe_dir = None,
    working_dir = None,
    relax_constant_sites = False,
    relax_missing_sites = False,
    relax_triallelic_sites = False,
):
    """
    Return a tuple with one tuple of population labels per comparison of an
    ecoevolity config, in the config's comparison order, as reported by
    `ecoevolity --dry-run`.

    `config_path` is relative to `working_dir` when one is given.
    """
    eco_exe = "ecoevolity"
    if eco_exe_dir:
        eco_exe = os.path.join(eco_exe_dir, eco_exe)
    cmd = [eco_exe, "--dry-run"]
    if relax_constant_sites:
        cmd.append("--relax-constant-sites")
    if relax_missing_sites:
        cmd.append("--relax-missing-sites")
    if relax_triallelic_sites:
        cmd.append("--relax-triallelic-sites")
    cmd.append(config_path)

    try:
        result = pycoevolity.interop.run_cmd(cmd, cwd = working_dir)
        returncode = result.returncode
        stderr = result.stderr
    except subprocess.CalledProcessError as e:
        result = None
        returncode = e.returncode
        stderr = e.stderr
    if returncode != 0:
        raise errors.EcoevolityConfigError(
            f"ecoevolity could not read config '{config_path}' and its data "
            f"(exit code {returncode}); command:\n\t{cmd}\n"
            f"Here is ecoevolity's stderr:\n{stderr}\n"
        )
    path_labels = parse_population_labels(result.stdout)

    abs_config_path = config_path
    if working_dir:
        abs_config_path = os.path.join(working_dir, config_path)
    config = eco_config.get_yaml_config(abs_config_path)
    config_data_paths = [c["comparison"]["path"] for c in config["comparisons"]]
    printed_data_paths = [p for p, labels in path_labels]
    # ecoevolity prints each (relative) data path joined to the directory of
    # the config path it was given (e.g., 'configs/../data/comp1.yml' for
    # config 'configs/c.yml' with data path '../data/comp1.yml')
    config_dir = os.path.dirname(config_path)
    def paths_match(printed_path, config_data_path):
        if printed_path == config_data_path:
            return True
        return (os.path.normpath(printed_path) ==
            os.path.normpath(os.path.join(config_dir, config_data_path)))
    if (len(printed_data_paths) != len(config_data_paths)) or (not all(
            paths_match(p, c) for p, c in zip(
                printed_data_paths, config_data_paths))):
        raise errors.EcoevolityRunError(
            f"The data paths reported by ecoevolity for config "
            f"'{config_path}' ({printed_data_paths}) do not match the paths "
            f"of the config's comparisons ({config_data_paths})"
        )
    return tuple(labels for p, labels in path_labels)

def get_comparison_map(
    simulation_labels,
    inference_labels,
    simulation_config = None,
    inference_config = None,
):
    """
    Return a dict mapping the index of each comparison of an inference config
    to the index of the comparison of a simulation config with the same set
    of population labels.

    `simulation_labels` and `inference_labels` have one sequence of
    population labels per comparison (as returned by
    `get_population_labels`); the order of the labels within a comparison is
    ignored. `simulation_config` and `inference_config` are only used in
    error messages.
    """
    sim_name = "simulation config"
    if simulation_config is not None:
        sim_name = f"simulation config '{simulation_config}'"
    inf_name = "inference config"
    if inference_config is not None:
        inf_name = f"inference config '{inference_config}'"
    if len(simulation_labels) != len(inference_labels):
        raise errors.EcoevolityConfigError(
            f"The {sim_name} ({len(simulation_labels)}) and the {inf_name} "
            f"({len(inference_labels)}) have different numbers of "
            f"comparisons"
        )
    sim_label_sets = [frozenset(labels) for labels in simulation_labels]
    to_sim_map = {}
    to_infer_map = {}
    for i, i_labels in enumerate(inference_labels):
        i_label_set = frozenset(i_labels)
        matches = [j for j, s_label_set in enumerate(sim_label_sets)
            if s_label_set == i_label_set]
        if not matches:
            raise errors.EcoevolityConfigError(
                f"Comparison {i} of the {inf_name} (population labels "
                f"{list(i_labels)}) does not match any comparison of the "
                f"{sim_name}, whose population labels are "
                f"{[list(l) for l in simulation_labels]}"
            )
        if len(matches) > 1:
            raise errors.EcoevolityConfigError(
                f"Comparison {i} of the {inf_name} (population labels "
                f"{list(i_labels)}) matches more than one comparison "
                f"({matches}) of the {sim_name}"
            )
        j = matches[0]
        if j in to_infer_map:
            raise errors.EcoevolityConfigError(
                f"Comparisons {to_infer_map[j]} (population labels "
                f"{list(inference_labels[to_infer_map[j]])}) and {i} "
                f"(population labels {list(i_labels)}) of the {inf_name} "
                f"both match comparison {j} (population labels "
                f"{list(simulation_labels[j])}) of the {sim_name}"
            )
        to_infer_map[j] = i
        to_sim_map[i] = j
    return to_sim_map

def create_sim_configs(sim_config_path, analyses, comparison_maps):
    """
    Write a copy of the inference config of each analysis that analyzes the
    data simulated under the config at `sim_config_path` (written by
    simcoevolity).

    `analyses` is a sequence of `(analysis name, inference config path, data
    treatment)` triples. `comparison_maps` is parallel to `analyses`; each
    is a dict mapping the index of each comparison of the inference config
    to the index of the matching comparison of the simulation config (as
    returned by `get_comparison_map`). The data path and data-format
    settings of each comparison are copied from the simulation config; all
    other settings come from the inference config. Then, for the data
    treatment `variable_sites_only`, every comparison gets
    `constant_sites_removed: true`, and for `one_snp_per_locus`, every
    comparison also gets the path of the one-SNP-per-locus copy of its data
    (see `pycoevolity.sim_nexus.one_snp_per_locus_path`); `as_simulated`
    changes nothing.

    The copy for an analysis is written to `<sim_config_path without
    .yml>-<analysis name>.yml`. Returns a list of `(replicate config path,
    analysis name)` pairs, in the order of `analyses`.
    """
    analyses = list(analyses)
    comparison_maps = list(comparison_maps)
    if len(comparison_maps) != len(analyses):
        raise errors.PycoevolityError(
            f"Expected {len(analyses)} comparison maps (one per analysis), "
            f"but got {len(comparison_maps)}"
        )
    s_conf = eco_config.get_yaml_config(sim_config_path)
    s_conf_path_prefix = os.path.splitext(sim_config_path)[0]
    sim_infer_config_paths = []
    for (analysis_name, infer_conf_path, data_treatment), \
            inf_to_sim_indices in zip(analyses, comparison_maps):
        if not data_treatment in pycoevolity.sim_study.DATA_TREATMENTS:
            raise errors.PycoevolityError(
                f"Unknown data treatment {data_treatment!r} of analysis "
                f"'{analysis_name}'"
            )
        i_conf = eco_config.get_yaml_config(infer_conf_path)
        i_out_path = f"{s_conf_path_prefix}-{analysis_name}.yml"
        for i_idx, s_idx in inf_to_sim_indices.items():
            i_comp = i_conf["comparisons"][i_idx]["comparison"]
            s_comp = s_conf["comparisons"][s_idx]["comparison"]
            # Ploidy is really a modeling choice, so it is not copied
            for key in pycoevolity.sim_study.REPLICATE_CONFIG_DATA_KEYS:
                i_comp[key] = s_comp[key]
            if data_treatment == "variable_sites_only":
                i_comp["constant_sites_removed"] = True
            elif data_treatment == "one_snp_per_locus":
                i_comp["constant_sites_removed"] = True
                i_comp["path"] = sim_nexus.one_snp_per_locus_path(
                    s_comp["path"])
        eco_config.write_yaml_config(i_conf, i_out_path)
        sim_infer_config_paths.append((i_out_path, analysis_name))
    return sim_infer_config_paths

def run_simcoevolity(
    sim_config_path,
    analyses,
    seed,
    output_dir,
    number_of_replicates,
    comparison_maps,
    working_dir = None,
    eco_exe_dir = None,
    singleton_sample_prob = None,
    locus_size = None,
    max_one_variable_site_per_locus = False,
    charsets = False,
    relax_constant_sites = False,
    relax_missing_sites = False,
    relax_triallelic_sites = False,
    output_nexus = False,
    compress_true_values_paths = True,
    one_snp_per_locus_seeds = None,
    extra_returns = [],
):
    """
    Simulate `number_of_replicates` data sets under the config at
    `sim_config_path` with simcoevolity, and write the replicate inference
    config of each analysis for each data set (see `create_sim_configs`).

    `analyses` is a sequence of `(analysis name, inference config path, data
    treatment)` triples, and `comparison_maps` is parallel to it. Paths are
    relative to `working_dir` when one is given.

    If `one_snp_per_locus_seeds` (a sequence of `number_of_replicates`
    seeds) is given, a one-SNP-per-locus copy of each simulated (NEXUS) data
    file of each data set is written (see
    `pycoevolity.sim_nexus.write_one_snp_per_locus_copy`), using the `i`-th
    seed for the `i`-th data set (in the order of increasing simulation
    number).

    Returns `(run_time, replicates, *extra_returns)`, where `replicates` has
    one `(true-values path, ((replicate config path, analysis name), ...),
    one-SNP-per-locus seed or None)` triple per simulated data set, in the
    order of increasing simulation number.
    """
    if one_snp_per_locus_seeds is not None:
        one_snp_per_locus_seeds = tuple(one_snp_per_locus_seeds)
        if len(one_snp_per_locus_seeds) != number_of_replicates:
            raise errors.PycoevolityError(
                f"Expected {number_of_replicates} one-SNP-per-locus seeds "
                f"(one per replicate), but got "
                f"{len(one_snp_per_locus_seeds)}"
            )
    out_dir = output_dir
    if working_dir:
        out_dir = os.path.abspath(
            os.path.join(
                working_dir,
                output_dir,
            )
        )
    if (not os.path.exists(out_dir)) or (not os.path.isdir(out_dir)):
        raise errors.PycoevolityError(
            f"Output directory is not an existing directory: {out_dir}"
        )

    eco_exe = "simcoevolity"
    if eco_exe_dir:
        eco_exe = os.path.join(eco_exe_dir, eco_exe)

    prefix = f"seed-{seed}-"

    cmd = [
        eco_exe,
        f"--seed={seed}",
        f"--number-of-replicates={number_of_replicates}",
        f"--output-directory={output_dir}",
        f"--prefix={prefix}",
    ]
    if not singleton_sample_prob is None:
        cmd.append(f"--singleton-sample-probability={singleton_sample_prob}")
    if not locus_size is None:
        cmd.append(f"--locus-size={locus_size}")
    if max_one_variable_site_per_locus:
        cmd.append("--max-one-variable-site-per-locus")
    if charsets:
        cmd.append("--charsets")
    if relax_constant_sites:
        cmd.append("--relax-constant-sites")
    if relax_missing_sites:
        cmd.append("--relax-missing-sites")
    if relax_triallelic_sites:
        cmd.append("--relax-triallelic-sites")
    if output_nexus:
        cmd.append("--nexus")
    cmd.append(sim_config_path)

    full_prefix = os.path.join(
        out_dir,
        prefix,
    )
    sim_model_out_path = f"{full_prefix}simcoevolity-model-used-for-sims.yml"

    if os.path.exists(sim_model_out_path):
        raise errors.EcoevolityRunError(
            f"Output path already exists: '{sim_model_out_path}'\n"
        )

    result = pycoevolity.interop.run_cmd(cmd, cwd = working_dir)
    if result.returncode != 0:
        raise errors.EcoevolityRunError(
            f"ERROR: simcoevolity run returned non-zero exit code "
            f"'{result.returncode}'; here is the stderr:\n"
            f"{result.stderr}\n"
        )
    run_time, num_var_sites = parse_info_from_output(result.stderr)

    true_val_paths = glob.glob(
        f"{full_prefix}simcoevolity-sim-[0-9]*-true-values.txt"
    )
    if len(true_val_paths) != number_of_replicates:
        raise errors.EcoevolityRunError(
            f"Expected {number_of_replicates} true-values files from "
            f"simcoevolity, but found {len(true_val_paths)}"
        )
    sim_numbers = sorted([p.split("-")[-3] for p in true_val_paths],
        key = int)

    # (analysis name, inference config path, data treatment) triples
    analyses = [(name, path, data) for name, path, data in analyses]
    if working_dir:
        analyses = [
            (
                name,
                os.path.abspath(
                    os.path.join(
                        working_dir,
                        p,
                    )
                ),
                data,
            ) for name, p, data in analyses
        ]
    config_paths = []
    true_conf_paths = []
    for rep_idx, sim_num in enumerate(sim_numbers):
        true_val_path = f"{full_prefix}simcoevolity-sim-{sim_num}-true-values.txt"
        if not os.path.isfile(true_val_path):
            raise errors.EcoevolityRunError(
                f"Missing simcoevolity output file: {true_val_path}")
        if compress_true_values_paths:
            gz_path = f"{true_val_path}.gz"
            pycoevolity.fileio.compress_file(true_val_path, gz_path)
            os.remove(true_val_path)
            true_val_path = gz_path
        conf_path = f"{full_prefix}simcoevolity-sim-{sim_num}-config.yml"
        if not os.path.isfile(conf_path):
            raise errors.EcoevolityRunError(
                f"Missing simcoevolity output file: {conf_path}")
        config_paths.append(conf_path)
        one_snp_seed = None
        if one_snp_per_locus_seeds is not None:
            one_snp_seed = one_snp_per_locus_seeds[rep_idx]
            conf_dir = os.path.dirname(conf_path)
            s_conf = eco_config.get_yaml_config(conf_path)
            for comp in s_conf["comparisons"]:
                data_path = os.path.join(conf_dir,
                    comp["comparison"]["path"])
                sim_nexus.write_one_snp_per_locus_copy(data_path,
                    one_snp_seed)
        sim_infer_config_paths = create_sim_configs(
            sim_config_path = conf_path,
            analyses = analyses,
            comparison_maps = comparison_maps,
        )
        if working_dir:
            true_val_path = os.path.relpath(true_val_path, working_dir)
            sim_infer_config_paths = [
                (
                    os.path.relpath(c, working_dir),
                    analysis_name,
                ) for c, analysis_name in sim_infer_config_paths
            ]
        true_conf_paths.append(
            (true_val_path, tuple(sim_infer_config_paths), one_snp_seed)
        )

    assert len(config_paths) == number_of_replicates
    assert len(true_conf_paths) == number_of_replicates

    for path in config_paths:
        os.remove(path)

    return run_time, tuple(true_conf_paths), *extra_returns

def collect_prior_samples(
    seeds,
    config_path,
    output_dir,
    number_of_procs = 4,
    working_dir = None,
    eco_exe_dir = None,
    timeout = 300,
    max_num_attempts = 2,
    relax_constant_sites = False,
    relax_missing_sites = False,
    relax_triallelic_sites = False,
):
    seeds = tuple(seeds)
    task_kwargs = [
        dict(
            config_path = config_path,
            seed = seed,
            output_dir = output_dir,
            working_dir = working_dir,
            eco_exe_dir = eco_exe_dir,
            ignore_data = True,
            relax_constant_sites = relax_constant_sites,
            relax_missing_sites = relax_missing_sites,
            relax_triallelic_sites = relax_triallelic_sites,
            timeout = timeout,
            max_num_attempts = max_num_attempts,
            compress_log_path = False,
        ) for seed in seeds
    ]
    results = run_in_threads(
        func = run_ecoevolity,
        task_kwargs = task_kwargs,
        number_of_threads = number_of_procs,
        label = "ecoevolity",
    )
    log_paths = [state_log_path
        for run_time, variable_sites, state_log_path in results]
    return log_paths

def run_sumcoevolity(
    config_path,
    input_state_log_paths,
    seed,
    output_dir,
    num_prior_draws = 1000000,
    working_dir = None,
    eco_exe_dir = None,
    burnin = 0,
    compress_results = True,
    extra_returns = [],
):
    abs_out_dir = output_dir
    if working_dir:
        abs_out_dir = os.path.abspath(
            os.path.join(
                working_dir,
                output_dir,
            )
        )
    if (not os.path.exists(abs_out_dir)) or (not os.path.isdir(abs_out_dir)):
        raise errors.PycoevolityError(
            f"Output directory is not an existing directory: {abs_out_dir}"
        )

    eco_exe = "sumcoevolity"
    if eco_exe_dir:
        eco_exe = os.path.join(eco_exe_dir, eco_exe)

    config_file_name = os.path.basename(config_path)
    config_name = os.path.splitext(config_file_name)[0]

    prefix = os.path.join(
        abs_out_dir,
        f"{config_name}-seed-{seed}-n-{num_prior_draws}-",
    )

    nevents_results_path = f"{prefix}sumcoevolity-results-nevents.txt"
    model_results_path = f"{prefix}sumcoevolity-results-model.txt"

    if os.path.exists(nevents_results_path):
        raise errors.EcoevolityRunError(
            f"Output results path already exists: '{nevents_results_path}'\n"
        )
    if os.path.exists(model_results_path):
        raise errors.EcoevolityRunError(
            f"Output results path already exists: '{model_results_path}'\n"
        )

    input_log_paths = []
    decompressed_paths = []
    try:
        for log_path in input_state_log_paths:
            abs_log_path = log_path
            if working_dir:
                abs_log_path = os.path.abspath(
                    os.path.join(
                        working_dir,
                        log_path,
                    )
                )
            if abs_log_path.endswith(".gz"):
                decomp_path = abs_log_path[:-3]
                decompressed_paths.append(decomp_path)
                pycoevolity.fileio.decompress_file(abs_log_path, decomp_path)
                input_log_paths.append(decomp_path)
            else:
                input_log_paths.append(abs_log_path)

        cmd = [
            eco_exe,
            f"--seed={seed}",
            f"--prefix={prefix}",
            f"--config={config_path}",
            f"--number-of-samples={num_prior_draws}",
            f"--burnin={burnin}",
            *input_log_paths,
        ]

        result = pycoevolity.interop.run_cmd(cmd, cwd = working_dir)
    finally:
        # Remove the decompressed copies of the logs
        for p in decompressed_paths:
            if os.path.exists(p):
                os.remove(p)

    if compress_results:
        gz_nevents_results_path = f"{nevents_results_path}.gz"
        pycoevolity.fileio.compress_file(nevents_results_path, gz_nevents_results_path)
        os.remove(nevents_results_path)
        nevents_results_path = gz_nevents_results_path

        gz_model_results_path = f"{model_results_path}.gz"
        pycoevolity.fileio.compress_file(model_results_path, gz_model_results_path)
        os.remove(model_results_path)
        model_results_path = gz_model_results_path

    if working_dir:
        nevents_results_path = os.path.relpath(nevents_results_path, working_dir)
        model_results_path = os.path.relpath(model_results_path, working_dir)

    return result, nevents_results_path, model_results_path, *extra_returns

def prepare_simulations(
    rng,
    study,
    output_dir,
    working_dir = None,
    eco_exe_dir = None,
    number_of_sims = 100,
    number_of_procs = 4,
):
    """
    Simulate `number_of_sims` data sets under each simulation of `study`
    with simcoevolity, write the replicate inference config of each analysis
    of each simulated data set, and draw the seeds of the analyses' chains.

    `study` is a dict of study settings in the format returned by
    `pycoevolity.sim_study.parse_study_file` (as recorded under "study" in a
    simulation-data file); its config paths are relative to `working_dir`
    (or absolute). `output_dir` (relative to `working_dir`) is where
    simcoevolity writes its files.

    If any analysis has the data treatment `one_snp_per_locus`, a seed is
    drawn for each simulated data set (right after the simcoevolity seed of
    its batch), and a one-SNP-per-locus copy of each of its data files is
    written with it (see `run_simcoevolity`).

    Returns a dict: simulation name -> true-values path ->
    {"one_snp_per_locus_seed": seed or None, "analyses": analysis name ->
    {"replicate_inference_config", "variable_sites", "chains",
    "sumcoevolity"}}.
    """
    simulations = list(study["simulations"])
    analyses = list(study["analyses"])
    number_of_chains = study["number_of_chains"]
    relax_keys = (
        "relax_constant_sites",
        "relax_missing_sites",
        "relax_triallelic_sites",
    )
    # Only the labels of the inference configs are needed (their data are
    # never analyzed), so they are read with every relax option
    infer_relax = (True, True, True)

    # Match the comparisons of every inference config to those of every
    # simulation config by their population labels (as reported by
    # ecoevolity), before running simcoevolity, so problems with the configs
    # or data are found before any simulating. Each config is read once per
    # set of relax options. This does not draw from `rng`.
    labels = {}
    def get_labels(config_path, relax):
        key = (config_path, relax)
        if not key in labels:
            labels[key] = get_population_labels(
                config_path = config_path,
                eco_exe_dir = eco_exe_dir,
                working_dir = working_dir,
                relax_constant_sites = relax[0],
                relax_missing_sites = relax[1],
                relax_triallelic_sites = relax[2],
            )
        return labels[key]
    sim_relax = {}
    for sim in simulations:
        opts = sim["simcoevolity_options"]
        sim_relax[sim["name"]] = tuple(bool(opts[k]) for k in relax_keys)
        get_labels(sim["config"], sim_relax[sim["name"]])
    for analysis in analyses:
        get_labels(analysis["config"], infer_relax)
    comparison_maps = {}
    for sim in simulations:
        comparison_maps[sim["name"]] = tuple(
            get_comparison_map(
                simulation_labels = get_labels(sim["config"],
                    sim_relax[sim["name"]]),
                inference_labels = get_labels(analysis["config"],
                    infer_relax),
                simulation_config = sim["config"],
                inference_config = analysis["config"],
            ) for analysis in analyses
        )
    analysis_configs = tuple(
        (
            analysis["name"],
            analysis["config"],
            analysis.get("data", pycoevolity.sim_study.DEFAULT_DATA_TREATMENT),
        ) for analysis in analyses
    )
    # Every data set analyzed with one SNP per locus gets its own seed for
    # choosing the SNPs (shared by every such analysis of the data set)
    need_one_snp_seeds = any(data == "one_snp_per_locus"
        for name, config, data in analysis_configs)

    if number_of_procs > number_of_sims:
        number_of_procs = number_of_sims
    num_sims_per_proc = math.floor(number_of_sims / number_of_procs)
    remainder_sims = number_of_sims - (num_sims_per_proc * number_of_procs)

    num_sims_args = [num_sims_per_proc for _ in range(number_of_procs)]
    num_sims_args[-1] += remainder_sims

    sim_out_dir = output_dir
    if working_dir:
        sim_out_dir = os.path.join(working_dir, output_dir)

    def sim_seed_is_used(seed, used_seeds):
        if seed in used_seeds:
            return True
        # Output of simcoevolity with this seed from a previous run
        return os.path.exists(os.path.join(sim_out_dir,
            f"seed-{seed}-simcoevolity-model-used-for-sims.yml"))

    task_kwargs = []
    results = {}
    used_sim_seeds = set()
    for sim in simulations:
        sim_name = sim["name"]
        opts = sim["simcoevolity_options"]
        results[sim_name] = {}
        for num_reps in num_sims_args:
            # simcoevolity's output files are named by seed, so each seed
            # must be new; draw again in the (unlikely) event of a collision
            seed = pycoevolity.rng_utils.get_safe_seed(rng)
            while sim_seed_is_used(seed, used_sim_seeds):
                seed = pycoevolity.rng_utils.get_safe_seed(rng)
            used_sim_seeds.add(seed)
            one_snp_seeds = None
            if need_one_snp_seeds:
                one_snp_seeds = tuple(
                    pycoevolity.rng_utils.get_safe_seed(rng)
                    for _ in range(num_reps))
            results[sim_name][seed] = []
            task_kwargs.append(dict(
                sim_config_path = sim["config"],
                analyses = analysis_configs,
                seed = seed,
                output_dir = output_dir,
                number_of_replicates = num_reps,
                comparison_maps = comparison_maps[sim_name],
                working_dir = working_dir,
                eco_exe_dir = eco_exe_dir,
                singleton_sample_prob = opts["singleton_sample_probability"],
                locus_size = opts["locus_size"],
                max_one_variable_site_per_locus = opts["max_one_variable_site_per_locus"],
                charsets = opts["charsets"],
                relax_constant_sites = opts["relax_constant_sites"],
                relax_missing_sites = opts["relax_missing_sites"],
                relax_triallelic_sites = opts["relax_triallelic_sites"],
                output_nexus = opts["nexus"],
                compress_true_values_paths = True,
                one_snp_per_locus_seeds = one_snp_seeds,
                extra_returns = (sim_name, seed),
            ))

    def record(ret):
        run_time, true_val_config_paths, sim_name, seed = ret
        results[sim_name][seed].extend(true_val_config_paths)

    run_in_threads(
        func = run_simcoevolity,
        task_kwargs = task_kwargs,
        number_of_threads = number_of_procs,
        label = "simcoevolity",
        process_result = record,
    )

    ret = {}
    for sim in simulations:
        sim_name = sim["name"]
        ret[sim_name] = {}
        for seed in results[sim_name]:
            true_val_config_paths = results[sim_name][seed]
            for (true_val_path, rep_config_paths,
                    one_snp_seed) in true_val_config_paths:
                ret[sim_name][true_val_path] = {}
                ret[sim_name][true_val_path]["one_snp_per_locus_seed"] = (
                    one_snp_seed)
                ret[sim_name][true_val_path]["analyses"] = {}
                rep_analyses = ret[sim_name][true_val_path]["analyses"]
                for rep_inf_conf, analysis_name in rep_config_paths:
                    assert not analysis_name in rep_analyses
                    analysis = {}
                    rep_analyses[analysis_name] = analysis
                    analysis["replicate_inference_config"] = rep_inf_conf
                    analysis["variable_sites"] = None
                    analysis["chains"] = {}
                    for chain_idx in range(number_of_chains):
                        # The chains' output files are named by seed, so
                        # draw again in the (unlikely) event of a collision
                        chain_seed = pycoevolity.rng_utils.get_safe_seed(rng)
                        while chain_seed in analysis["chains"]:
                            chain_seed = pycoevolity.rng_utils.get_safe_seed(rng)
                        analysis["chains"][chain_seed] = {
                            "run_time" : None,
                            "state_log_path" : None,
                        }
                    # Not used (analyze-sims no longer runs sumcoevolity), but
                    # kept (and the same seed yields the same simulations and
                    # chain seeds)
                    analysis["sumcoevolity"] = {
                        "seed" : pycoevolity.rng_utils.get_safe_seed(rng),
                        "nevents_summary_path" : None,
                        "model_summary_path" : None,
                    }
    return ret

def _variable_sites_by_labels(variable_sites):
    """
    Return a dict mapping the frozenset of population labels of each
    comparison to its number of variable sites, from a list in the format of
    the "variable_sites" of an analysis of a simulated data set (dicts with
    "population_labels" and "number_of_variable_sites").
    """
    return {
        frozenset(v["population_labels"]) : v["number_of_variable_sites"]
        for v in variable_sites
    }

def _format_variable_sites(variable_sites):
    return ", ".join(
        f"{'/'.join(v['population_labels'])}: {v['number_of_variable_sites']}"
        for v in variable_sites
    )

def check_simulation_data_format(results, path = None):
    """
    Raise SimulationStudyError if the simulation data `results` (as loaded
    from the JSON file written by `pyco-eco-prep-sims`) is in a format
    written by development versions of pycoevolity before simulation studies
    were defined by study files (i.e., if it lacks the key "study").
    """
    if isinstance(results, dict) and ("study" in results):
        return
    file_str = "The simulation-data file"
    if path:
        file_str = f"The simulation-data file '{path}'"
    raise errors.SimulationStudyError(
        f"{file_str} was written by a development version of "
        "pycoevolity whose simulation-data format is no longer "
        "supported (it has no \"study\" entry); the study needs to be "
        "prepared again (from a study file) with pyco-eco-prep-sims"
    )

def run_analyses_on_sims(
    sim_data,
    working_dir = None,
    eco_exe_dir = None,
    number_of_procs = 4,
    relax_constant_sites = False,
    relax_missing_sites = False,
    relax_triallelic_sites = False,
    timeout = None,
    max_num_attempts = 3,
    output_dir = None,
    data_treatments = None,
):
    """
    Run the ecoevolity chains of `sim_data` (the "simulations" of a
    simulation-data file: simulation name -> true-values path ->
    {"analyses": analysis name -> analysis}) that do not have a state log
    yet, and record the run time and state log path of each finished chain,
    and the numbers of variable sites of each analysis, in `sim_data`.

    `data_treatments` maps analysis names to data treatments (None means
    every analysis is `as_simulated`). The chains of `variable_sites_only`
    analyses are run with `relax_constant_sites = True` (so ecoevolity
    removes the constant sites); the other chains with
    `relax_constant_sites`.

    The numbers of variable sites of an analysis are recorded by its first
    chain to finish; those of its other chains must match them (compared by
    the population labels of the comparisons).

    The chains are run in `number_of_procs` threads (each runs an ecoevolity
    process), and are recorded as they finish (in any order). If this is
    interrupted (e.g., by KeyboardInterrupt, or SystemExit raised by a
    SIGTERM handler) or a chain fails, the running ecoevolity processes are
    killed, and the chains that finished are recorded in `sim_data` before
    the exception propagates, so the caller can save them.

    Returns the number of chains run.
    """
    total_num_runs = 0
    out_dir = None
    for sim_name, rep_data in sim_data.items():
        for true_val_path, results_info in rep_data.items():
            if out_dir is None:
                if working_dir:
                    out_dir = os.path.abspath(
                        os.path.join(
                            working_dir,
                            os.path.dirname(true_val_path),
                        )
                    )
                else:
                    out_dir = os.path.abspath(
                        os.path.dirname(true_val_path),
                    )
            for analysis_name, analysis in results_info["analyses"].items():
                for seed, chain_info in analysis["chains"].items():
                    if not chain_info["state_log_path"]:
                        total_num_runs += 1

    if number_of_procs > total_num_runs:
        number_of_procs = total_num_runs

    if not output_dir:
        output_dir = out_dir

    def record(ret):
        (run_time, variable_sites, state_log_path,
            sim_name, true_path, analysis_name, seed) = ret
        analysis = sim_data[sim_name][true_path]["analyses"][analysis_name]
        new_var_sites = [
            {
                "population_labels" : list(labels),
                "number_of_variable_sites" : n,
            } for labels, n in variable_sites
        ]
        if analysis.get("variable_sites") is None:
            analysis["variable_sites"] = new_var_sites
        else:
            # Compare the counts by population labels
            if (_variable_sites_by_labels(analysis["variable_sites"]) !=
                    _variable_sites_by_labels(new_var_sites)):
                raise errors.EcoevolityRunError(
                    f"Numbers of variable sites "
                    f"({_format_variable_sites(new_var_sites)}) from "
                    f"the chain with seed {seed} of analysis "
                    f"'{analysis_name}' of '{true_path}' do not match those "
                    f"of the analysis's other chains "
                    f"({_format_variable_sites(analysis['variable_sites'])})"
                )
        chain = analysis["chains"][seed]
        assert not chain["state_log_path"]
        chain["run_time"] = run_time
        chain["state_log_path"] = state_log_path

    task_kwargs = []
    for sim_name, rep_data in sim_data.items():
        for true_vals_path, results_info in rep_data.items():
            for analysis_name, analysis in results_info["analyses"].items():
                rep_inf_config = analysis["replicate_inference_config"]
                relax_constant = relax_constant_sites
                if data_treatments and (data_treatments.get(analysis_name) ==
                        "variable_sites_only"):
                    relax_constant = True
                for seed, chain_info in analysis["chains"].items():
                    if not chain_info["state_log_path"]:
                        task_kwargs.append(dict(
                            config_path = rep_inf_config,
                            seed = seed,
                            output_dir = output_dir,
                            working_dir = working_dir,
                            eco_exe_dir = eco_exe_dir,
                            ignore_data = False,
                            relax_constant_sites = relax_constant,
                            relax_missing_sites = relax_missing_sites,
                            relax_triallelic_sites = relax_triallelic_sites,
                            timeout = timeout,
                            max_num_attempts = max_num_attempts,
                            compress_log_path = True,
                            extra_returns = (sim_name, true_vals_path,
                                analysis_name, seed),
                        ))
    assert len(task_kwargs) == total_num_runs
    if total_num_runs < 1:
        return 0
    run_in_threads(
        func = run_ecoevolity,
        task_kwargs = task_kwargs,
        number_of_threads = number_of_procs,
        label = "ecoevolity",
        process_result = record,
    )
    return total_num_runs

def add_sumcoevolity_to_results(
    sim_data,
    working_dir = None,
    eco_exe_dir = None,
    output_dir = None,
    num_prior_draws = 1000000,
    burnin = 0,
    number_of_procs = 4,
):
    """
    Run sumcoevolity on the chains of each analysis of `sim_data` (the
    "simulations" of a simulation-data file) that does not have sumcoevolity
    results yet, with the analysis's replicate inference config, and record
    the paths of the results in the analysis's "sumcoevolity" entry.
    """
    total_num_runs = 0
    out_dir = None
    for sim_name, rep_data in sim_data.items():
        for true_val_path, results_info in rep_data.items():
            if out_dir is None:
                out_dir = os.path.dirname(true_val_path)
            for analysis_name, analysis in results_info["analyses"].items():
                if not analysis["sumcoevolity"]["nevents_summary_path"]:
                    total_num_runs += 1

    if number_of_procs > total_num_runs:
        number_of_procs = total_num_runs

    if not output_dir:
        output_dir = out_dir

    nchains = None
    task_kwargs = []
    for sim_name, rep_data in sim_data.items():
        for true_vals_path, infer_info in rep_data.items():
            for analysis_name, results_info in infer_info["analyses"].items():
                if not results_info["sumcoevolity"]["nevents_summary_path"]:
                    state_log_paths = [results_info["chains"][seed]["state_log_path"] for seed in results_info["chains"]]
                    if nchains is None:
                        nchains = len(state_log_paths)
                    else:
                        assert nchains == len(state_log_paths)
                    task_kwargs.append(dict(
                        config_path = results_info["replicate_inference_config"],
                        input_state_log_paths = state_log_paths,
                        seed = results_info["sumcoevolity"]["seed"],
                        output_dir = output_dir,
                        num_prior_draws = num_prior_draws,
                        working_dir = working_dir,
                        eco_exe_dir = eco_exe_dir,
                        burnin = burnin,
                        compress_results = True,
                        extra_returns = (sim_name, true_vals_path, analysis_name),
                    ))
    assert len(task_kwargs) == total_num_runs

    def record(ret):
        (res, nevents_results_path, model_results_path,
            sim_name, true_vals_path, analysis_name) = ret
        sumco = sim_data[sim_name][true_vals_path]["analyses"][analysis_name]["sumcoevolity"]
        sumco["nevents_summary_path"] = nevents_results_path
        sumco["model_summary_path"] = model_results_path

    if total_num_runs < 1:
        return 0
    run_in_threads(
        func = run_sumcoevolity,
        task_kwargs = task_kwargs,
        number_of_threads = number_of_procs,
        label = "sumcoevolity",
        process_result = record,
    )
    return total_num_runs

def get_result_path(rel_path, results_dir):
    return os.path.abspath(os.path.join(results_dir, rel_path))

def parse_true_values(true_values_path):
    true_values = pycoevolity.parsing.get_dict_from_spreadsheets(
        [true_values_path],
        sep = "\t",
        header = None,
    )
    for k, v in true_values.items():
        if len(v) != 1:
            raise errors.SimulationStudyError(
                f"Expected one value of '{k}' in true values file "
                f"'{true_values_path}', but found {len(v)}"
            )
    return true_values

def parse_sim_rep_results(
    sim_id,
    simulation_label,
    analysis_label,
    true_values,
    state_log_paths,
    run_times,
    parameter_names,
    variable_sites = None,
    include_time_in_coal_units = True,
    burnin = 0,
    interval_percent = 95,
    model_distance_stat = 'edit',
):
    """
    Summarize the chains (`state_log_paths`) of one analysis of one
    simulated data set, and return a dict with one summary row of the
    results-summary table. The row's "simulation" and "analysis" are
    `simulation_label` and `analysis_label`.
    """
    assert len(run_times) == len(state_log_paths)
    nchains = len(state_log_paths)
    # The summary statistics (e.g., the ESS) need at least 2 samples per chain
    min_samples = 2
    for log_path in state_log_paths:
        nsamples = pycoevolity.parsing.data_line_count(log_path)
        if (nsamples - burnin) < min_samples:
            raise errors.SimulationStudyError(
                f"The state log '{log_path}' has {nsamples} samples, so the "
                f"burn-in of {burnin} samples leaves fewer than the "
                f"{min_samples} samples per chain needed to summarize it; "
                f"the burn-in was set with 'burnin' in the study file and "
                f"is recorded in the simulation-data file"
            )
    post_sample = pycoevolity.posterior.PosteriorSample(
        state_log_paths,
        burnin = burnin,
        include_time_in_coal_units = include_time_in_coal_units,
    )
    results = {
        'simulation_id': sim_id,
        'simulation' : simulation_label,
        'analysis' : analysis_label,
        'mean_run_time' : sum(run_times) / len(run_times),
        'median_run_time' : pycoevolity.stats.median(run_times),
        'min_run_time' : min(run_times),
        'sample_size' : post_sample.number_of_samples,
    }

    interval_percent = int(interval_percent)
    p_str = str(interval_percent)

    if post_sample.number_of_samples % nchains != 0:
        raise errors.SimulationStudyError(
            f"The state logs ({', '.join(state_log_paths)}) do not have the "
            "same number of samples"
        )
    nsamples_per_chain = post_sample.number_of_samples // nchains

    if include_time_in_coal_units:
        for comp_idx in range(post_sample.number_of_comparisons):
            comp_label = post_sample.height_labels[comp_idx]
            ht_key = f"root_height_{comp_label}"
            sz_keys = [f"pop_size_{l}" for l in post_sample.tip_labels[comp_idx]]
            t = float(true_values[ht_key][0])
            pop_sizes = [float(true_values[k][0]) for k in sz_keys]
            n = sum(pop_sizes) / len(pop_sizes)
            t_coal = t / (2.0 * n)
            coal_key = "coal_root_height_{0}".format(comp_label)
            true_values[coal_key] = [t_coal]

    if variable_sites:
        if len(variable_sites) != post_sample.number_of_comparisons:
            raise errors.SimulationStudyError(
                f"Expected numbers of variable sites for "
                f"{post_sample.number_of_comparisons} comparisons, but found "
                f"{len(variable_sites)}"
            )
        # Match the counts to the comparisons of the posterior by their
        # population labels (their orders can differ)
        var_sites_by_labels = _variable_sites_by_labels(variable_sites)
        for i in range(post_sample.number_of_comparisons):
            labels = post_sample.tip_labels[i]
            key = frozenset(labels)
            if not key in var_sites_by_labels:
                raise errors.SimulationStudyError(
                    f"No number of variable sites for the comparison with "
                    f"population labels {', '.join(labels)} (of state logs "
                    f"{', '.join(state_log_paths)}); found numbers of "
                    f"variable sites for "
                    f"{_format_variable_sites(variable_sites)}"
                )
            results[f"n_var_sites_{post_sample.height_labels[i]}"] = (
                var_sites_by_labels[key])
    
    true_model = tuple(int(true_values[h][0]) for h in post_sample.height_index_keys)
    true_model_p = post_sample.get_model_probability(true_model)
    true_model_cred = post_sample.get_model_credibility_level(true_model)
    map_models = post_sample.get_map_models()
    map_model = map_models[0]
    if len(map_models) > 1:
        if true_model in map_models:
            map_model = true_model
    map_model_p = post_sample.get_model_probability(map_model)
    results["true_model"] = ",".join((str(i) for i in true_model))
    results["map_model"] = ",".join((str(i) for i in map_model))
    results["number_of_map_models"] = len(map_models)
    results["true_model_cred_level"] = true_model_cred
    results["map_model_p"] = map_model_p
    results["true_model_p"] = true_model_p
    if model_distance_stat == 'edit':
        model_dist_summary = pycoevolity.stats.get_summary(
            post_sample.distances_from(true_model),
            interval_percent = interval_percent,
        )
        map_model_distances = post_sample.get_map_model_distances_from(true_model)
    elif model_distance_stat == 'vi':
        model_dist_summary = pycoevolity.stats.get_summary(
            post_sample.vi_distances_from(true_model),
            interval_percent = interval_percent,
        )
        map_model_distances = post_sample.get_map_model_vi_distances_from(true_model)
    elif model_distance_stat == 'ari':
        model_dist_summary = pycoevolity.stats.get_summary(
            post_sample.ari_measures_from(true_model),
            interval_percent = interval_percent,
        )
        map_model_distances = post_sample.get_map_model_ari_measures_from(true_model)
    else:
        raise errors.PycoevolityError(
            f"Invalid model_distance_stat arg: {model_distance_stat}"
        )
    results["mean_model_distance"] = model_dist_summary["mean"]
    results["median_model_distance"] = model_dist_summary["median"]
    results["std_dev_model_distance"] = math.sqrt(model_dist_summary["variance"])
    results[f"hpdi_{p_str}_lower_model_distance"] = model_dist_summary[f"hpdi_{p_str}"][0]
    results[f"hpdi_{p_str}_upper_model_distance"] = model_dist_summary[f"hpdi_{p_str}"][1]
    results[f"eti_{p_str}_lower_model_distance"] = model_dist_summary[f"qi_{p_str}"][0]
    results[f"eti_{p_str}_upper_model_distance"] = model_dist_summary[f"qi_{p_str}"][1]
    if len(map_model_distances) > 1:
        map_model_dist_summary = pycoevolity.stats.get_summary(
            map_model_distances,
            interval_percent = interval_percent,
        )
        results["mean_map_model_distance"] = map_model_dist_summary["mean"]
        results["median_map_model_distance"] = map_model_dist_summary["median"]
    else:
        results["mean_map_model_distance"] = map_model_distances[0]
        results["median_map_model_distance"] = map_model_distances[0]
    
    true_nevents = int(true_values["number_of_events"][0])
    true_nevents_p = post_sample.get_number_of_events_probability(true_nevents)
    true_nevents_cred = post_sample.get_number_of_events_credibility_level(true_nevents)
    map_numbers_of_events = post_sample.get_map_numbers_of_events()
    map_nevents = map_numbers_of_events[0]
    if len(map_numbers_of_events) > 1:
        if true_nevents in map_numbers_of_events:
            map_nevents = true_nevents
    map_nevents_p = post_sample.get_number_of_events_probability(map_nevents)
    results["true_num_events"] = true_nevents
    results["map_num_events"] = map_nevents
    results["number_of_map_num_events"] = len(map_numbers_of_events)
    results["true_num_events_cred_level"] = true_nevents_cred
    results["map_num_events_p"] = map_nevents_p
    results["true_num_events_p"] = true_nevents_p
    # Credible set of the number of events: the most probable numbers of
    # events whose cumulative probability reaches interval_percent
    nevents_cred_set = []
    cum_prob = 0.0
    cred_prob = interval_percent / 100.0
    for n, p in post_sample.get_numbers_of_events():
        nevents_cred_set.append(n)
        cum_prob += p
        if cum_prob >= (cred_prob - 1e-9):
            break
    hpdi_lower_nevents = min(nevents_cred_set)
    hpdi_upper_nevents = max(nevents_cred_set)
    results[f"hpdi_{p_str}_lower_num_events"] = hpdi_lower_nevents
    results[f"hpdi_{p_str}_upper_num_events"] = hpdi_upper_nevents
    
    sum_of_abs_mean_error_root_height = 0.0
    sum_of_abs_mean_error_pop_size_root = 0.0
    for parameter in parameter_names:
        true_val = None
        true_val_rank = None
        post_mean = None
        post_median = None
        post_stdev = None
        hpdi_lower = None
        hpdi_upper = None
        eti_lower = None
        eti_upper = None
        ess = None
        ess_sum = None
        psrf = None
        have_true_val = bool(parameter in true_values)
        have_post = bool(parameter in post_sample.parameter_samples)
        if have_true_val:
            true_val = float(true_values[parameter][0])
        if have_post:
            if have_true_val:
                true_val_rank = post_sample.get_rank(parameter, true_val)
            ss = pycoevolity.stats.get_summary(
                post_sample.parameter_samples[parameter],
                interval_percent = interval_percent,
            )
            if parameter in post_sample.get_height_keys():
                sum_of_abs_mean_error_root_height += math.fabs(
                    true_val - ss["mean"])
            elif parameter in post_sample.get_ancestral_pop_size_keys():
                sum_of_abs_mean_error_pop_size_root += math.fabs(
                    true_val - ss["mean"])
            ess = pycoevolity.stats.effective_sample_size(
                    post_sample.parameter_samples[parameter])
            ess_sum = 0.0
            samples_by_chain = []
            for i in range(nchains):
                chain_samples = post_sample.parameter_samples[parameter][
                        i * nsamples_per_chain : (i + 1) * nsamples_per_chain]
                assert(len(chain_samples) == nsamples_per_chain)
                ess_sum += pycoevolity.stats.effective_sample_size(chain_samples)
                if nchains > 1:
                    samples_by_chain.append(chain_samples)
            if nchains > 1:
                psrf = pycoevolity.stats.potential_scale_reduction_factor(samples_by_chain)
            post_mean = ss["mean"]
            post_median = ss["median"]
            post_stdev = math.sqrt(ss["variance"])
            hpdi_lower = ss[f"hpdi_{p_str}"][0]
            hpdi_upper = ss[f"hpdi_{p_str}"][1]
            eti_lower = ss[f"qi_{p_str}"][0]
            eti_upper = ss[f"qi_{p_str}"][1]
        if nchains > 1:
            results["psrf_{0}".format(parameter)] = psrf
        results["true_{0}".format(parameter)] = true_val
        results["true_{0}_rank".format(parameter)] = true_val_rank
        results["mean_{0}".format(parameter)] = post_mean
        results["median_{0}".format(parameter)] = post_median
        results["stddev_{0}".format(parameter)] = post_stdev
        results[f"hpdi_{p_str}_lower_{parameter}"] = hpdi_lower
        results[f"hpdi_{p_str}_upper_{parameter}"] = hpdi_upper
        results[f"eti_{p_str}_lower_{parameter}"] = eti_lower
        results[f"eti_{p_str}_upper_{parameter}"] = eti_upper
        results["ess_{0}".format(parameter)] = ess
        results["ess_sum_{0}".format(parameter)] = ess_sum
    results["sum_of_abs_mean_error_root_height"] = sum_of_abs_mean_error_root_height
    results["sum_of_abs_mean_error_pop_size_root"] = sum_of_abs_mean_error_pop_size_root
    return results

def _samples_vary(samples, abs_tol = 1e-10):
    first = samples[0]
    return any(
        not math.isclose(x, first, rel_tol = 0.0, abs_tol = abs_tol)
            for x in samples)

def _samples_are_equal(samples1, samples2, abs_tol = 1e-10):
    return all(
        math.isclose(x, y, rel_tol = 0.0, abs_tol = abs_tol)
            for x, y in zip(samples1, samples2))

def get_free_parameter_labels(
    analyses_dict,
    results_dir,
    include_time_in_coal_units = True,
):
    """
    Return the set of labels of the parameters that vary in the state logs
    of the analyses: event times, population sizes that are neither fixed nor
    constrained to equal the ancestral size, other parameters that vary,
    and the total log-likelihood (as a diagnostic). Per-comparison
    log-likelihoods, models, and numbers of events are excluded.
    """
    parameters = set()
    time_parameters = None
    for analysis_config, analysis_results in analyses_dict.items():
        chains = analysis_results["chains"]
        log_paths = [chains[seed]["state_log_path"] for seed in chains]
        log_paths = [get_result_path(p, results_dir) for p in log_paths]
        post_sample = pycoevolity.posterior.PosteriorSample(
            log_paths,
            burnin = 1,
            include_time_in_coal_units = include_time_in_coal_units,
        )
        time_params = sorted(post_sample.get_height_keys())
        if not time_parameters:
            time_parameters = time_params
            parameters.update(time_params)
        else:
            if time_params != time_parameters:
                raise errors.SimulationStudyError(
                    "Time (root_height) parameters do not match among analysis "
                    "outputs from different configs."
                )
        for comp_idx in range(post_sample.number_of_comparisons):
            tip_labels = post_sample.tip_labels[comp_idx]
            comp_label = post_sample.height_labels[comp_idx]
            tip_pop_size_keys = [f"pop_size_{l}" for l in tip_labels]
            anc_pop_size_key = f"pop_size_root_{comp_label}"
            anc_sizes = post_sample.parameter_samples[anc_pop_size_key]
            # Descendant sizes constrained to equal the ancestral size (e.g.,
            # equal_population_sizes) are not free parameters
            pop_sizes_constrained = all(
                _samples_are_equal(
                    post_sample.parameter_samples[k], anc_sizes)
                    for k in tip_pop_size_keys)
            if _samples_vary(anc_sizes):
                parameters.add(anc_pop_size_key)
            if not pop_sizes_constrained:
                for k in tip_pop_size_keys:
                    if _samples_vary(post_sample.parameter_samples[k]):
                        parameters.add(k)

        for param in post_sample.parameter_samples.keys():
            if (
                param.startswith("root_height_")
                or param.startswith("pop_size_")
                or param.startswith("ln_likelihood_")
                # Models (model, div_model, demog_model) and numbers of
                # events are summarized separately
                or (param == "model")
                or param.endswith("_model")
                or param.startswith("number_of_")
            ):
                continue
            if not param in parameters:
                if _samples_vary(post_sample.parameter_samples[param]):
                    parameters.add(param)
    return parameters

def parse_sim_id(true_values_path):
    true_values_file_pattern_str = (
        r"^.*seed-(?P<seed>\d+)-simcoevolity-sim-(?P<sim_num>\d+)-true-values\.txt.*$"
    )
    true_values_file_pattern = re.compile(true_values_file_pattern_str)
    m = true_values_file_pattern.match(true_values_path)
    if not m:
        raise errors.SimulationStudyError(
            f"Unexpected true values file name: {true_values_path}"
        )
    seed = m.group("seed")
    sim_num = m.group("sim_num")
    return f"{seed}-{sim_num}"

def parse_sim_results(
    results_path,
    include_time_in_coal_units = True,
    number_of_procs = 1,
    interval_percent = 95,
    model_distance_stat = 'edit',
):
    """
    Summarize the analyses of the simulation-data file at `results_path`
    (written by `pyco-eco-prep-sims` and `pyco-eco-analyze-sims`), and
    return a pandas DataFrame with one row per (simulated data set,
    analysis). The "simulation" and "analysis" columns hold the labels of
    the simulation and analysis from the study settings recorded in the
    file. Rows are sorted by simulation label, simulation id, and analysis
    label.
    """
    results_dir = os.path.dirname(results_path)
    results = pycoevolity.fileio.load_json(results_path)
    check_simulation_data_format(results, path = results_path)
    study = results["study"]
    sim_labels = {sim["name"] : sim["label"] for sim in study["simulations"]}
    analysis_labels = {a["name"] : a["label"] for a in study["analyses"]}
    nchains = study["number_of_chains"]
    burnin = study["burnin"]
    parameter_names = None

    workers = []
    with _get_pool(number_of_procs) as pool:
        for sim_name, sims in results["simulations"].items():
            if not sim_name in sim_labels:
                raise errors.SimulationStudyError(
                    f"Simulation '{sim_name}' is not one of the simulations "
                    f"of the study recorded in '{results_path}'"
                )
            for true_vals_path, rep_data in sims.items():
                true_vals_path = get_result_path(true_vals_path, results_dir)
                true_values = parse_true_values(true_vals_path)
                sim_id = parse_sim_id(os.path.basename(true_vals_path))
                if not parameter_names:
                    parameter_names = get_free_parameter_labels(
                        rep_data["analyses"],
                        results_dir,
                        include_time_in_coal_units = include_time_in_coal_units,
                    )
                for analysis_name, analysis_results in rep_data["analyses"].items():
                    if not analysis_name in analysis_labels:
                        raise errors.SimulationStudyError(
                            f"Analysis '{analysis_name}' is not one of the "
                            f"analyses of the study recorded in "
                            f"'{results_path}'"
                        )
                    chains = analysis_results["chains"]
                    if len(chains) != nchains:
                        raise errors.SimulationStudyError(
                            f"Expected {nchains} chains for analysis "
                            f"'{analysis_name}' of '{true_vals_path}', but "
                            f"found {len(chains)}"
                        )
                    for seed in chains:
                        if not chains[seed]["state_log_path"]:
                            raise errors.SimulationStudyError(
                                f"Chain with seed {seed} of analysis "
                                f"'{analysis_name}' of '{true_vals_path}' "
                                "has not been run"
                            )
                    run_times = [chains[seed]["run_time"] for seed in chains]
                    log_paths = [chains[seed]["state_log_path"] for seed in chains]
                    log_paths = [get_result_path(p, results_dir) for p in log_paths]
                    workers.append(
                        pool.apply_async(
                            parse_sim_rep_results,
                            args = (
                                sim_id,
                                sim_labels[sim_name],
                                analysis_labels[analysis_name],
                                true_values,
                                log_paths,
                                run_times,
                                parameter_names,
                                analysis_results.get("variable_sites"),
                                include_time_in_coal_units,
                                burnin,
                                interval_percent,
                                model_distance_stat,
                            )
                        )
                    )
        num_workers = len(workers)
        sys.stdout.write(
            f"Loaded {num_workers} result parsing workers for {number_of_procs} processors\n"
        )
        reporting_freq = 100
        if num_workers < 500:
            reporting_freq = 10
        results = []
        for i, result_dict in enumerate(w.get() for w in workers):
            results.append(result_dict)
            if ((i + 1) < num_workers) and ((i + 1) % reporting_freq == 0):
                sys.stdout.write(
                    f"{i + 1} of {num_workers} result parsing workers finished\n"
                )
        sys.stdout.write(
            f"{len(results)} of {num_workers} result parsing workers finished\n"
        )
    results.sort(key=operator.itemgetter(
        'simulation',
        'simulation_id',
        'analysis',
    ))
    df = pd.DataFrame(results)
    return df

def append_results(previous_results, new_results):
    """
    Add the simulations in `new_results` (simulation name -> true values
    path -> simulation data) to `previous_results["simulations"]`.

    Raises SimulationStudyError, without modifying `previous_results`, if a
    simulation is already in `previous_results`.
    """
    prev_sims = previous_results["simulations"]
    for sim_name, sim_reps in new_results.items():
        for true_vals_path in sim_reps:
            if true_vals_path in prev_sims.get(sim_name, {}):
                raise errors.SimulationStudyError(
                    f"Simulated data set '{true_vals_path}' of simulation "
                    f"'{sim_name}' is already in the results"
                )
    for sim_name, sim_reps in new_results.items():
        if not sim_name in prev_sims:
            prev_sims[sim_name] = {}
        for true_vals_path, infer_info in sim_reps.items():
            prev_sims[sim_name][true_vals_path] = infer_info
