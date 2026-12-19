#!/usr/bin/env python

import os
import sys
import random
import argparse

import pycoevolity
from pycoevolity import errors


class _Default(int):
    """
    An int used as the default of an option, so that an option given on the
    command line (even with its default value) can be told apart from one
    that was not given.
    """
    pass

# The simcoevolity options recorded in the simulation-data file (under
# "simcoevolity_options"), with their defaults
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

# The options that are not used with '--append-to' (because the settings
# recorded in the simulation-data file are reused), as (dest, option name)
_NOT_APPENDABLE_OPTIONS = (
    ("config_paths", "ECOEVOLITY-CONFIG-PATH (inference configs)"),
    ("sim_configs", "-c/--sim-config"),
    ("number_of_chains", "-r/--number-of-chains"),
    ("burnin", "-b/--burnin"),
    ("output_dir", "-o/--output-dir"),
    ("singleton_sample_probability", "--singleton-sample-probability"),
    ("locus_size", "--locus-size"),
    ("max_one_variable_site_per_locus", "--max-one-variable-site-per-locus"),
    ("charsets", "--charsets"),
    ("nexus", "--nexus"),
    ("relax_constant_sites", "--relax-constant-sites"),
    ("relax_missing_sites", "--relax-missing-sites"),
    ("relax_triallelic_sites", "--relax-triallelic-sites"),
)

def _option_was_given(args, dest):
    value = getattr(args, dest)
    if isinstance(value, _Default):
        return False
    if dest == "config_paths":
        return bool(value)
    if isinstance(value, bool):
        return value
    return value is not None

def parse_cli_args(argv = None):
    parser = argparse.ArgumentParser(
            description = (
                'Simulate data sets with simcoevolity under one or more '
                'ecoevolity configs (-c/--sim-config), and write a JSON '
                'simulation-data file that records the simulations and the '
                'ecoevolity analyses to run on each of them under the '
                'inference configs (ECOEVOLITY-CONFIG-PATH). Run the '
                'analyses with pyco-eco-analyze-sims. '
                'The configs\' data files can be in any format ecoevolity '
                'reads (YAML allele counts or NEXUS alignments); the '
                'comparisons of the inference configs are matched to those '
                'of the simulation configs by their population labels (as '
                'reported by ecoevolity), so all configs must have '
                'comparisons with the same sets of population labels. '
                'Use --append-to to add simulations to a study.'
            ),
            formatter_class=argparse.ArgumentDefaultsHelpFormatter)

    parser.add_argument(
        'config_paths',
        metavar = 'ECOEVOLITY-CONFIG-PATH',
        type = pycoevolity.argparse_utils.arg_is_file,
        nargs = "*",
        help = (
            'Paths to ecoevolity configuration files to use to analyze each '
            'simulated data set.'
        ),
    )
    parser.add_argument(
        '-c', '--sim-config',
        metavar = 'ECOEVOLITY-CONFIG-PATH',
        dest = 'sim_configs',
        action = 'append',
        required = False,
        type = pycoevolity.argparse_utils.arg_is_file,
        help = (
            'Path to the ecoevolity configuration file to use to simulate '
            'data sets from the prior. This option can be used multiple times '
            'if you want to generate simulations under multiple configs.'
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
            'The number of data sets to simulate with simcoevolity.'
        ),
    )
    parser.add_argument(
        '-r', '--number-of-chains',
        action = 'store',
        type = pycoevolity.argparse_utils.arg_is_positive_int,
        default = _Default(2),
        help = (
            'The number of independent ecoevolity MCMC chains '
            'to run on each simulated data set.'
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
        '-b', '--burnin',
        action = 'store',
        type = pycoevolity.argparse_utils.arg_is_nonnegative_int,
        default = _Default(101),
        help = (
            'The number of MCMC samples to remove from the beginning of '
            'each ecoevolity log file as burn in when the results are '
            'summarized with pyco-eco-sum-sims.'
        ),
    )
    parser.add_argument(
        '-o', '--output-dir',
        action = 'store',
        type = pycoevolity.argparse_utils.arg_is_dir_or_new_dir,
        help = (
            'The directory in which to put all output files.'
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
        action = 'store',
        type = pycoevolity.argparse_utils.arg_is_file,
        help = (
            'Path to a simulation-data (JSON) file created by this tool, '
            'to which to append more simulations. '
            'The appended simulations reuse the settings recorded in the '
            'file (the simulation and inference configs, number of chains, '
            'burn-in, output directory, and simcoevolity options). '
            'When this option is used, the only other options allowed are: '
            '--seed, '
            '-e/--ecoevolity-dir, '
            '-s/--number-of-sims, '
            'and '
            '-p/--number-of-procs; '
            'giving any other option or argument is an error.'
        ),
    )

    simco_group = parser.add_argument_group(
        title = 'simcoevolity options',
        description = (
            'Options passed to simcoevolity when simulating data sets. '
            'They are recorded in the simulation-data file and reused when '
            'simulations are appended (with --append-to). The --relax-* '
            'options are also passed to ecoevolity when it checks the '
            'configs and their data before simulating.'
        ),
    )
    simco_group.add_argument(
        '--singleton-sample-probability',
        metavar = 'P',
        action = 'store',
        type = pycoevolity.argparse_utils.arg_is_proportion,
        help = (
            'The probability of sampling singleton site patterns. This is '
            'used to simulate data acquisition biases against character '
            'patterns where only one gene copy has an allele that is '
            'different from all the others. Passed to simcoevolity (whose '
            'default is 1.0; i.e., no acquisition bias) only when given.'
        ),
    )
    simco_group.add_argument(
        '--locus-size',
        metavar = 'N',
        action = 'store',
        type = pycoevolity.argparse_utils.arg_is_positive_int,
        help = (
            'Number of sites simulated on each gene tree. When the locus '
            'size is greater than 1, \'complete\' data sets are simulated '
            '(i.e., no missing data). When the locus size is 1, the pattern '
            'of missing data in every simulated alignment matches the '
            'corresponding empirical alignment. Passed to simcoevolity '
            '(whose default is 1; i.e., every site is unlinked) only when '
            'given.'
        ),
    )
    simco_group.add_argument(
        '--max-one-variable-site-per-locus',
        action = 'store_true',
        help = (
            'Retain only one variable site per simulated locus. This is '
            'for simulating data sets that mimic retaining only one SNP per '
            'RADseq or sequence-capture locus, for example. Requires '
            '--charsets or a --locus-size greater than 1, and each '
            'comparison in the simulation configs must not have had '
            'constant sites removed (i.e., \'constant_sites_removed: '
            'false\'). Passed to simcoevolity.'
        ),
    )
    simco_group.add_argument(
        '--charsets',
        action = 'store_true',
        help = (
            'Use the charsets defined in the NEXUS-formatted alignment '
            'files of the simulation configs. When every comparison\'s '
            'NEXUS alignment has a \'sets\' block with \'charsets\' that '
            'delineate all the locus boundaries, multi-locus data sets are '
            'simulated that match the empirical data (i.e., the same '
            'number and length of loci, and the same patterns of missing '
            'data for each locus). Overrides --locus-size, but can be used '
            'with --max-one-variable-site-per-locus. Passed to '
            'simcoevolity.'
        ),
    )
    simco_group.add_argument(
        '--nexus',
        action = 'store_true',
        help = (
            'Write the simulated data sets in NEXUS format, rather than '
            'the default YAML (allele-count) format. Passed to '
            'simcoevolity.'
        ),
    )
    simco_group.add_argument(
        '--relax-constant-sites',
        action = 'store_true',
        help = (
            'By default, if a comparison has \'constant_sites_removed: '
            'true\' and constant sites are found, simcoevolity (and '
            'ecoevolity) throw an error. With this option, the constant '
            'sites are ignored with only a warning, and simulated data sets '
            'will have fewer sites than the original alignment. Passed to '
            'simcoevolity.'
        ),
    )
    simco_group.add_argument(
        '--relax-missing-sites',
        action = 'store_true',
        help = (
            'By default, if a column is found for which there is no data '
            'across all populations, simcoevolity (and ecoevolity) throw an '
            'error. With this option, such sites are ignored with only a '
            'warning, and simulated data sets will have fewer sites than '
            'the original alignment. Passed to simcoevolity.'
        ),
    )
    simco_group.add_argument(
        '--relax-triallelic-sites',
        action = 'store_true',
        help = (
            'By default, if a DNA site is found with more than two '
            'nucleotide states, simcoevolity (and ecoevolity) throw an '
            'error. With this option, simcoevolity only issues a warning; '
            'the number of such sites is retained, but all simulated sites '
            'have at most two character states. Passed to simcoevolity.'
        ),
    )

    args = parser.parse_args(argv)

    if args.append_to:
        given = [name for dest, name in _NOT_APPENDABLE_OPTIONS
            if _option_was_given(args, dest)]
        if given:
            parser.error(
                "the following options cannot be used with --append-to, "
                "because appended simulations reuse the settings recorded in "
                "the simulation-data file: " + ", ".join(given) + ". "
                "With --append-to, only --seed, -e/--ecoevolity-dir, "
                "-s/--number-of-sims, and -p/--number-of-procs can be used."
            )
    elif args.max_one_variable_site_per_locus and not (
            args.charsets or
            ((args.locus_size is not None) and (args.locus_size > 1))):
        parser.error(
            "--max-one-variable-site-per-locus requires --charsets or "
            "--locus-size greater than 1"
        )

    # Replace the marked defaults with plain ints
    args.number_of_chains = int(args.number_of_chains)
    args.burnin = int(args.burnin)
    return args

def remove_new_files(directory, files_before):
    """
    Remove the files in `directory` whose names are not in `files_before`.
    """
    for name in sorted(set(os.listdir(directory)) - set(files_before)):
        path = os.path.join(directory, name)
        if os.path.isfile(path) or os.path.islink(path):
            os.remove(path)

def main(argv = None):
    args = parse_cli_args(argv)

    eco_exe_dir = os.path.abspath(
        pycoevolity.ecoevolity.get_ecoevolity_dir(
            dir_to_check = args.ecoevolity_dir,
        )
    )

    sys.stdout.write(
        f"Using ecoevolity programs found in '{eco_exe_dir}'\n"
    )

    rng = random.Random()
    seed = args.seed
    if not seed:
        seed = pycoevolity.rng_utils.get_safe_seed()
    rng.seed(seed)

    results = None
    json_path = None
    json_dir = None
    output_dir = None
    sim_files_dir = None
    if args.append_to:
        json_path = args.append_to
        json_dir = os.path.abspath(os.path.dirname(json_path))
        results = pycoevolity.fileio.load_json(json_path)
        pycoevolity.ecoevolity.check_simulation_data_format(
            results, path = json_path)
        if seed in results["seeds"]:
            raise errors.SimulationStudyError(
                f"Seed {seed} was already used; please use a different seed."
            )
        results["seeds"].append(seed)
        args.sim_configs = [
            os.path.abspath(
                os.path.join(json_dir, p)
            ) for p in results["simulation_configs"]
        ]
        args.config_paths = [
            os.path.abspath(
                os.path.join(json_dir, p)
            ) for p in results["inference_configs"]
        ]
        args.number_of_chains = results["number_of_chains"]
        args.burnin = results["burnin"]
        simco_options = results["simcoevolity_options"]
        sim_files_dir = os.path.abspath(
            os.path.join(
                json_dir,
                results["simulation_files_dir"],
            )
        )
        output_dir = json_dir
        if not os.path.isdir(sim_files_dir):
            raise errors.SimulationStudyError(
                f"Unexpected results directory determined from json results "
                f"file: {sim_files_dir}\n"
                "Please don't move a 'simulation-data.json' file before appending "
                "simulations to it."
            )
    else:
        if (not args.sim_configs) or (not args.config_paths):
            raise errors.ArgumentError(
                "Simulation and inference configs are required when not "
                "appending to previous results."
            )
        args.sim_configs = [os.path.abspath(p) for p in args.sim_configs]
        args.config_paths = [os.path.abspath(p) for p in args.config_paths]
        output_dir = os.path.abspath(
            pycoevolity.argparse_utils.process_output_dir_arg(args.output_dir))
        sim_files_dir = pycoevolity.argparse_utils.process_output_dir_arg(
            os.path.join(output_dir, "simulation-files")
        )
        json_path = os.path.join(output_dir, "simulation-data.json")
        if os.path.exists(json_path):
            raise errors.SimulationStudyError(
f"""
Simulation data file already exists: \'{json_path}\'
If you want to append more simulations, please use the \'--append-to\' argument.
To learn more about the \'--append-to\' argument you can use the \'-h\' or
\'--help\' flags to see the help menu.
"""
            )
        json_dir = output_dir
        results = { "seeds" : [seed] }
        results["simulation_configs"] = [
            os.path.relpath(p, json_dir) for p in args.sim_configs
        ]
        results["inference_configs"] = [
            os.path.relpath(p, json_dir) for p in args.config_paths
        ]
        results["number_of_chains"] = args.number_of_chains
        results["burnin"] = args.burnin
        simco_options = {
            key : getattr(args, key) for key in SIMCOEVOLITY_OPTION_DEFAULTS
        }
        results["simcoevolity_options"] = simco_options
        results["simulation_files_dir"] = os.path.relpath(sim_files_dir, json_dir)

    if not pycoevolity.fileio.file_names_are_unique(args.sim_configs):
        raise errors.SimulationStudyError(
            "Simulation config file names are not unique"
        )
    if not pycoevolity.fileio.file_names_are_unique(args.config_paths):
        raise errors.SimulationStudyError(
            "Inference config file names are not unique"
        )

    sim_configs = results["simulation_configs"]
    infer_configs = results["inference_configs"]
    rel_sim_files_dir = os.path.relpath(sim_files_dir, json_dir)

    sys.stdout.write(
        f"Generating simulated datasets...\n"
    )
    files_before = set(os.listdir(sim_files_dir))
    try:
        sim_results = pycoevolity.ecoevolity.prepare_simulations(
            rng = rng,
            sim_configs = sim_configs,
            infer_configs = infer_configs,
            output_dir = rel_sim_files_dir,
            working_dir = json_dir,
            eco_exe_dir = eco_exe_dir,
            number_of_sims = args.number_of_sims,
            number_of_procs = args.number_of_procs,
            number_of_chains = args.number_of_chains,
            singleton_sample_prob = simco_options["singleton_sample_probability"],
            locus_size = simco_options["locus_size"],
            max_one_variable_site_per_locus = simco_options["max_one_variable_site_per_locus"],
            charsets = simco_options["charsets"],
            relax_constant_sites = simco_options["relax_constant_sites"],
            relax_missing_sites = simco_options["relax_missing_sites"],
            relax_triallelic_sites = simco_options["relax_triallelic_sites"],
            output_nexus = simco_options["nexus"],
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
        f"Simulation data written to '{json_path}'\n"
        f"Simulation files output in '{sim_files_dir}'\n"
    )

if __name__ == "__main__":
    main()
