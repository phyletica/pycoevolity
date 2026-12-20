#!/usr/bin/env python

import os
import sys
import copy
import random
import argparse

import pycoevolity
import pycoevolity.cli
from pycoevolity import errors


DOCS_URL = "https://phyletica.org/pycoevolity/study-file.html"

def parse_cli_args(argv = None):
    parser = argparse.ArgumentParser(
            description = (
                'Simulate data sets with simcoevolity for a simulation study, '
                'and write a JSON simulation-data file that records the '
                'simulations and the ecoevolity analyses to run on each of '
                'them. Run the analyses with pyco-eco-analyze-sims. '
                'The study is defined by a YAML study file, which lists the '
                'simulations (each with a name, an ecoevolity config to '
                'simulate data under, and simcoevolity options) and the '
                'analyses (each with a name, an ecoevolity config to '
                'analyze every simulated data set with, and the data to '
                'analyze: the simulated data as they are, one variable site '
                'per locus, or only the variable sites), and sets the number '
                'of chains per analysis and the burn-in. Every analysis is '
                'run on the data sets of every simulation. '
                'The configs\' data files can be in any format ecoevolity '
                'reads (YAML allele counts or NEXUS alignments); the '
                'comparisons of the analyses\' configs are matched to those '
                'of the simulations\' configs by their population labels (as '
                'reported by ecoevolity), so all configs must have '
                'comparisons with the same sets of population labels. '
                'Use --append-to to add simulations to a study. '
                f'The study-file format is described at {DOCS_URL}'
            ),
            formatter_class=argparse.ArgumentDefaultsHelpFormatter)

    parser.add_argument(
        'study_path',
        metavar = 'STUDY-FILE',
        type = pycoevolity.argparse_utils.arg_is_file,
        nargs = "?",
        help = (
            'Path to the YAML study file that defines the simulation study '
            f'(see {DOCS_URL}). Required unless --append-to is used.'
        ),
    )
    parser.add_argument(
        '-e', '--ecoevolity-dir',
        action = 'store',
        type = pycoevolity.argparse_utils.arg_is_dir,
        help = (
            'The directory in which ecoevolity\'s programs are '
            'installed. By default, ecoevolity\'s programs will be ' 
            'called without a path (i.e., the directory in which '
            'they are installed needs to be in your environment\'s '
            'PATH variable).'
        ),
    )
    parser.add_argument(
        '-s', '--number-of-sims',
        action = 'store',
        type = pycoevolity.argparse_utils.arg_is_positive_int,
        default = 100,
        help = (
            'The number of data sets to simulate with simcoevolity under '
            'each simulation of the study.'
        ),
    )
    parser.add_argument(
        '-p', '--number-of-procs',
        action = 'store',
        type = pycoevolity.argparse_utils.arg_is_positive_int,
        default = 4,
        help = (
            'The number of parallel processes to use to simulate data sets '
            'with simcoevolity. '
            'NOTE: changing the number of processes will change the results '
            'for a given random seed. '
            'Thus to reproduce identical results you need to specify the '
            'same seed AND the same number of processes using the '
            '\'-p\'/\'--number-of-procs\' argument.'
        ),
    )
    parser.add_argument(
        '-o', '--output-dir',
        action = 'store',
        type = pycoevolity.argparse_utils.arg_is_dir_or_new_dir,
        help = (
            'The directory in which to put all output files (the '
            'simulation-data.json file and the simulation-files directory); '
            'the current directory if not given. Cannot be used with '
            '--append-to.'
        ),
    )
    parser.add_argument(
        '--seed',
        action = 'store',
        type = pycoevolity.argparse_utils.arg_is_positive_int,
        help = (
            'Seed for random number generator. '
            'NOTE: To reproduce identical results, you need to specify the '
            'same seed AND the same number of processes using the '
            '\'-p\'/\'--number-of-procs\' argument.'
        ),
    )
    parser.add_argument(
        '--append-to',
        metavar = 'SIM-DATA-JSON',
        action = 'store',
        type = pycoevolity.argparse_utils.arg_is_file,
        help = (
            'Path to a simulation-data (JSON) file created by this tool, '
            'to which to append more simulations. '
            'The appended simulations reuse the study settings recorded in '
            'the file (so the study file is not needed), and are written '
            'next to the file\'s other simulations. '
            'Cannot be used with STUDY-FILE or -o/--output-dir.'
        ),
    )

    args = parser.parse_args(argv)

    if args.append_to:
        if args.study_path:
            parser.error(
                "STUDY-FILE cannot be used with --append-to, because "
                "appended simulations reuse the study settings recorded in "
                "the simulation-data file"
            )
        if args.output_dir:
            parser.error(
                "-o/--output-dir cannot be used with --append-to, because "
                "appended simulations are written next to the "
                "simulation-data file's other simulations"
            )
    elif not args.study_path:
        parser.error(
            "a STUDY-FILE (to prepare a new study) or --append-to (to add "
            "simulations to a study) is required"
        )
    return args

def _study_with_relative_configs(study, start):
    """
    Return a copy of `study` (as returned by `parse_study_file`) with each
    config path made relative to the directory `start`.
    """
    ret = copy.deepcopy(study)
    for key in ("simulations", "analyses"):
        for entry in ret[key]:
            entry["config"] = os.path.relpath(entry["config"], start)
    return ret

def remove_new_files(directory, files_before):
    """
    Remove the files in `directory` whose names are not in `files_before`.
    """
    for name in sorted(set(os.listdir(directory)) - set(files_before)):
        path = os.path.join(directory, name)
        if os.path.isfile(path) or os.path.islink(path):
            os.remove(path)

@pycoevolity.cli.reports_errors
def main(argv = None):
    args = parse_cli_args(argv)

    study = None
    if not args.append_to:
        # Raises StudyFileError if the study file is not valid (before
        # anything is written)
        study = pycoevolity.sim_study.parse_study_file(args.study_path)
        for warning in pycoevolity.sim_study.study_warnings(study):
            sys.stderr.write(f"WARNING: {warning}\n")

    eco_exe_dir = os.path.abspath(
        pycoevolity.ecoevolity.get_ecoevolity_dir(
            dir_to_check = args.ecoevolity_dir,
        )
    )

    sys.stdout.write(
        pycoevolity.ecoevolity.ecoevolity_dir_message(args.ecoevolity_dir)
    )

    rng = random.Random()
    seed = args.seed
    if not seed:
        seed = pycoevolity.rng_utils.get_safe_seed()
    rng.seed(seed)

    results = None
    json_path = None
    json_dir = None
    sim_files_dir = None
    # The paths reported to the user, as given (relative paths stay
    # relative)
    given_json_path = None
    given_sim_files_dir = None
    if args.append_to:
        json_path = args.append_to
        given_json_path = json_path
        json_dir = os.path.abspath(os.path.dirname(json_path))
        results = pycoevolity.fileio.load_json(json_path)
        pycoevolity.ecoevolity.check_simulation_data_format(
            results, path = json_path)
        if seed in results["seeds"]:
            raise errors.SimulationStudyError(
                f"Seed {seed} was already used; please use a different seed."
            )
        results["seeds"].append(seed)
        sim_files_dir = os.path.abspath(
            os.path.join(
                json_dir,
                results["simulation_files_dir"],
            )
        )
        given_sim_files_dir = os.path.normpath(
            os.path.join(
                os.path.dirname(json_path),
                results["simulation_files_dir"],
            )
        )
        if not os.path.isdir(sim_files_dir):
            raise errors.SimulationStudyError(
                f"Unexpected results directory determined from json results "
                f"file: {given_sim_files_dir}\n"
                "Please don't move a 'simulation-data.json' file before appending "
                "simulations to it."
            )
    else:
        output_dir = os.path.abspath(args.output_dir or os.curdir)
        json_path = os.path.join(output_dir, "simulation-data.json")
        given_output_dir = args.output_dir or os.curdir
        given_json_path = os.path.normpath(
            os.path.join(given_output_dir, "simulation-data.json"))
        given_sim_files_dir = os.path.normpath(
            os.path.join(given_output_dir, "simulation-files"))
        if os.path.exists(json_path):
            raise errors.SimulationStudyError(
f"""
Simulation data file already exists: \'{given_json_path}\'
If you want to append more simulations, please use the \'--append-to\' argument.
To learn more about the \'--append-to\' argument you can use the \'-h\' or
\'--help\' flags to see the help menu.
"""
            )
        output_dir = os.path.abspath(
            pycoevolity.argparse_utils.process_output_dir_arg(output_dir))
        sim_files_dir = pycoevolity.argparse_utils.process_output_dir_arg(
            os.path.join(output_dir, "simulation-files")
        )
        json_dir = output_dir
        results = { "seeds" : [seed] }
        results["study"] = _study_with_relative_configs(study, json_dir)
        results["simulation_files_dir"] = os.path.relpath(sim_files_dir, json_dir)

    rel_sim_files_dir = os.path.relpath(sim_files_dir, json_dir)

    sys.stdout.write(
        f"Generating simulated datasets...\n"
    )
    files_before = set(os.listdir(sim_files_dir))
    try:
        sim_results = pycoevolity.ecoevolity.prepare_simulations(
            rng = rng,
            study = results["study"],
            output_dir = rel_sim_files_dir,
            working_dir = json_dir,
            eco_exe_dir = eco_exe_dir,
            number_of_sims = args.number_of_sims,
            number_of_procs = args.number_of_procs,
        )
        if args.append_to:
            pycoevolity.ecoevolity.append_results(results, sim_results)
        else:
            results["simulations"] = sim_results
    except BaseException:
        # Remove the files this run wrote, leaving the simulation files (and
        # JSON file) as they were
        remove_new_files(sim_files_dir, files_before)
        raise
    pycoevolity.fileio.write_json(results, json_path, indent = 4)
    sys.stdout.write(
        f"Simulation data written to '{given_json_path}'\n"
        f"Simulation files output in '{given_sim_files_dir}'\n"
    )

if __name__ == "__main__":
    main()
