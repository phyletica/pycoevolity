#!/usr/bin/env python

import os
import sys
import argparse
import signal

import pycoevolity
import pycoevolity.cli


def parse_cli_args(argv = None):
    parser = argparse.ArgumentParser(
            description = (
                'Run the ecoevolity analyses recorded in a simulation-data '
                'file created by pyco-eco-prep-sims. Finished analyses are '
                'recorded in the file, so if the run is stopped, running '
                'the same command again runs only the analyses that are '
                'left. Summarize the results with pyco-eco-sum-sims.'
            ),
            formatter_class=argparse.ArgumentDefaultsHelpFormatter)

    parser.add_argument(
        'json_path',
        metavar = 'SIM-DATA-JSON-FILE',
        type = pycoevolity.argparse_utils.arg_is_file,
        help = (
            'Path to JSON-formatted simulation data file.'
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
        '-p', '--number-of-procs',
        action = 'store',
        type = pycoevolity.argparse_utils.arg_is_positive_int,
        default = 4,
        help = (
            'The number of parallel processes to use to analyze '
            'simulations with ecoevolity.'
        ),
    )
    parser.add_argument(
        '-t', '--chain-timeout',
        action = 'store',
        type = pycoevolity.argparse_utils.arg_is_nonnegative_int,
        default = 86400,
        help = (
            'The timeout (in seconds) for each ecoevolity MCMC chain. '
            'If a chain runs longer than this the subprocess will stop the '
            'chain and raise an error. A value of 0 means no timeout.'
        ),
    )
    parser.add_argument(
        '-a', '--chain-attempts',
        action = 'store',
        type = pycoevolity.argparse_utils.arg_is_positive_int,
        default = 3,
        help = (
            'The max number of times to try running each ecoevolity MCMC '
            'chain.'
        ),
    )

    args = parser.parse_args(argv)
    return args

def _raise_system_exit(signum, frame):
    raise SystemExit(128 + signum)

@pycoevolity.cli.reports_errors
def main(argv = None):
    args = parse_cli_args(argv)

    eco_exe_dir = os.path.abspath(
        pycoevolity.ecoevolity.get_ecoevolity_dir(
            dir_to_check = args.ecoevolity_dir,
        )
    )

    sys.stdout.write(
        pycoevolity.ecoevolity.ecoevolity_dir_message(args.ecoevolity_dir)
    )

    json_path = os.path.abspath(args.json_path)
    json_dir = os.path.dirname(json_path)
    results = pycoevolity.fileio.load_json(json_path)
    pycoevolity.ecoevolity.check_simulation_data_format(
        results, path = json_path)
    rel_sim_files_dir = results["simulation_files_dir"]
    abs_sim_files_dir = os.path.abspath(
        os.path.join(json_dir, rel_sim_files_dir))
    # The paths reported to the user, relative to the JSON path as given
    given_sim_files_dir = os.path.normpath(
        os.path.join(os.path.dirname(args.json_path), rel_sim_files_dir))

    # The chains of variable_sites_only analyses are run with
    # --relax-constant-sites
    data_treatments = {
        analysis["name"] : analysis.get("data",
            pycoevolity.sim_study.DEFAULT_DATA_TREATMENT)
        for analysis in results["study"]["analyses"]
    }

    sys.stdout.write(
        f"Starting ecoevolity analyses of simulated datasets...\n"
    )
    num_analyses = 0
    # Treat SIGTERM like Ctrl-C (SIGINT): stop the analyses, and record the
    # ones that finished (see below) before exiting
    previous_sigterm_handler = signal.signal(signal.SIGTERM, _raise_system_exit)
    try:
        num_analyses = pycoevolity.ecoevolity.run_analyses_on_sims(
            sim_data = results["simulations"],
            working_dir = json_dir,
            eco_exe_dir = eco_exe_dir,
            number_of_procs = args.number_of_procs,
            relax_constant_sites = False,
            relax_missing_sites = False,
            relax_triallelic_sites = False,
            # 0 means no timeout
            timeout = args.chain_timeout if args.chain_timeout > 0 else None,
            max_num_attempts = args.chain_attempts,
            output_dir = rel_sim_files_dir,
            data_treatments = data_treatments,
        )
    except BaseException as e:
        # Write results so any completed analyses won't need to be re-run
        pycoevolity.fileio.write_json(results, json_path, indent = 4)
        if isinstance(e, (KeyboardInterrupt, SystemExit)):
            sys.stderr.write(
                "\nAnalyses interrupted; the analyses that finished were "
                f"recorded in '{json_path}'\n"
            )
            if isinstance(e, KeyboardInterrupt):
                sys.exit(130)
        raise
    finally:
        signal.signal(signal.SIGTERM, previous_sigterm_handler)

    if num_analyses == 0:
        sys.stdout.write(
            "All ecoevolity analyses of simulated data sets were already "
            "complete.\n"
        )
    else:
        pycoevolity.fileio.write_json(results, json_path, indent = 4)
        sys.stdout.write(
            "All ecoevolity analyses are complete.\n"
            f"Analysis data written to '{args.json_path}'\n"
            f"Analysis files output in '{given_sim_files_dir}'\n"
        )

if __name__ == "__main__":
    main()
