#!/usr/bin/env python

import os
import sys
import argparse
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

import pycoevolity
import pycoevolity.cli


def parse_order_arg(arg, sep):
    labels = [x.strip() for x in arg.split(sep)]
    return tuple(labels)

def get_unknown_labels(labels, simulation_labels, analysis_labels):
    """
    Return the labels in `labels` that are neither a simulation label nor an
    analysis label, in the order given.

    >>> get_unknown_labels(("Exp", "plots/", "Sim", "Ex"), ["Sim"], ["Exp"])
    ['plots/', 'Ex']
    """
    known = set(simulation_labels) | set(analysis_labels)
    return [l for l in labels if l not in known]

def parse_cli_args(
    argv = None,
    col_title_template_default = "{col_name}",
    row_title_template_default = "{row_name}",
):
    parser = argparse.ArgumentParser(
        description = (
            'Plot the results of a simulation study from the '
            'results-summary.tsv.gz table created by pyco-eco-sum-sims. '
            'In grids of plots, each row is a simulation and each column is '
            'an analysis, titled with their labels from the study file.'
        ),
        formatter_class = pycoevolity.argparse_utils.SmartDefaultsHelpFormatter,
    )

    parser.add_argument(
        'results_summary_path',
        metavar = 'RESULTS-SUMMARY-TSV-FILE',
        type = pycoevolity.argparse_utils.arg_is_file,
        help = (
            'Path to results-summary.tsv.gz file created by pyco-eco-sum-sims.'
        ),
    )
    parser.add_argument(
        '--order',
        action = 'store',
        type = str,
        dest = 'order',
        metavar = "\'LABEL-1;LABEL-2;...\'",
        help = (
            'An optional list of the labels of the simulations and analyses '
            '(the labels given in the study file, which default to their '
            'names) that determines the order of the rows (simulations) and '
            'columns (analyses) of grids of plots. By default, the labels '
            'should be separated by semi-colons (\';\'). '
            'If your labels contain semi-colons, you can specify a '
            'different separator using the '
            '\'--label-sep\' argument. '
            'If you are not sure, you can check the values in the '
            '\'simulation\' and \'analysis\' columns of the '
            'results-summary.tsv.gz file; your labels should match the labels '
            'in these columns. '
            'Simulations and analyses whose labels are not listed are left '
            'out of the grids, unless no simulation (or no analysis) is '
            'listed, in which case all of them are plotted in their default '
            'order. Every label must be the label of a simulation or '
            'analysis. '
            'If your labels, or separations between them, include spaces, you '
            'will need to quote the argument; e.g., '
            '--order \'Independent model; Shared model; Uniform model; DPP model\'.'
        ),
    )
    parser.add_argument(
        '-c', '--comparison',
        action = 'append',
        type = str,
        nargs = 2,
        metavar = ("ANALYSIS-LABEL-1", "ANALYSIS-LABEL-2"),
        help = (
            'This option takes two arguments: '
            'the labels of two analyses (as given in the study file, or '
            'their names if they have no labels; these are the values of '
            'the \'analysis\' column of the results-summary.tsv.gz file). '
            'If provided, statistical tests comparing the results of these '
            'two analyses will be performed, and the results will be '
            'annotated on some of the plots. '
            'Note, you need to quote labels that have spaces. '
            'This option can be used multiple times to specify multiple '
            'statistical comparisons.'
        ),
    )
    parser.add_argument(
        '--label-sep',
        action = 'store',
        type = str,
        default = ';',
        help = (
            'The character used to separate labels in the '
            '\'--order\' argument.'
        ),
    )
    parser.add_argument(
        '--use-median',
        action = 'store_true',
        help = (
            'Use the posterior median when plotting. Default: Use posterior '
            'mean.'
        ),
    )
    parser.add_argument(
        '--use-eti',
        action = 'store_true',
        help = (
            'Use the equal-tailed credible intervals. Default: Use highest '
            'posterior density intervals.'
        ),
    )
    parser.add_argument(
        '--nevents-cred-level',
        type = pycoevolity.argparse_utils.arg_is_proportion,
        default = 0.95,
        help = (
            'Credibility level to use when plotting the number of events.'
        ),
    )
    parser.add_argument(
        '--psrf-max',
        type = pycoevolity.argparse_utils.arg_is_positive_float,
        default = 1.2,
        help = (
            'The maximum value for the potential scale reduction factor. '
            'Any parameters with a value greater than this for a simulation '
            'replicate will be highlighted to indicate poor MCMC mixing. '
            'Note, this argument is only used if multiple MCMC chains were '
            'run on each simulated data set.'
        ),
    )
    parser.add_argument(
        '--ess-min',
        type = pycoevolity.argparse_utils.arg_is_positive_float,
        default = 200,
        help = (
            'The minimum value for the effective sample size. '
            'Any parameters with a value less than this for a simulation '
            'replicate will be highlighted to indicate poor MCMC mixing.'
        ),
    )
    parser.add_argument(
        '--plot-height',
        type = pycoevolity.argparse_utils.arg_is_positive_float,
        default = 4.5,
        help = (
            'The height of each plot. Adjusting this is useful for changing '
            'the relative size of text on the plots (e.g., increase the plot '
            'height to decrease the size of the text).'
        ),
    )
    parser.add_argument(
        '--violin-plot-height',
        type = pycoevolity.argparse_utils.arg_is_positive_float,
        default = 5.0,
        help = (
            'The height of each violin plot. Adjusting this is useful for '
            'changing the relative size of text on violin plots (e.g., '
            'increase the plot height to decrease the size of the text).'
        ),
    )
    parser.add_argument(
        '--violin-label-size',
        type = pycoevolity.argparse_utils.arg_is_positive_float,
        help = (
            'Font size for analysis labels on violin plots.'
        ),
    )
    parser.add_argument(
        '--context',
        type = str,
        default = 'notebook',
        help = (
            'Value of \'context\' argument passed to seaborn.set_theme. '
            'See '
            'https://seaborn.pydata.org/generated/seaborn.set_theme.html '
            'for more info.'
        ),
    )
    parser.add_argument(
        '--style',
        type = str,
        default = 'ticks',
        help = (
            'Value of \'style\' argument passed to seaborn.set_theme. '
            'See '
            'https://seaborn.pydata.org/generated/seaborn.set_theme.html '
            'for more info.'
        ),
    )
    parser.add_argument(
        '--palette',
        type = str,
        default = 'colorblind',
        help = (
            'Value of \'palette\' argument passed to seaborn.set_theme. '
            'See '
            'https://seaborn.pydata.org/generated/seaborn.set_theme.html '
            'for more info.'
        ),
    )
    parser.add_argument(
        '--font',
        type = str,
        default = 'sans-serif',
        help = (
            'Value of \'font\' argument passed to seaborn.set_theme. '
            'See '
            'https://seaborn.pydata.org/generated/seaborn.set_theme.html '
            'for more info.'
        ),
    )
    parser.add_argument(
        '--font-scale',
        type = pycoevolity.argparse_utils.arg_is_positive_float,
        default = 1.0,
        help = (
            'Value of \'font-scale\' argument passed to seaborn.set_theme. '
            'See '
            'https://seaborn.pydata.org/generated/seaborn.set_theme.html '
            'for more info.'
        ),
    )
    parser.add_argument(
        '-o', '--output-dir',
        type = pycoevolity.argparse_utils.arg_is_dir_or_new_dir,
        help = (
            'The directory to which to write output files. By default, the '
            'directory of the results summary input file will be used.'
        ),
    )
    parser.add_argument(
        '--heatmap-counts',
        action = 'store_true',
        help = (
            'Show the number of simulated data sets in each cell of the '
            'number-of-events heat maps. By default the cells are only '
            'shaded, because with many comparisons the numbers crowd the '
            'plots.'
        ),
    )
    parser.add_argument(
        '--prefix',
        type = str,
        help = (
            'Prefix to add to the file name of every output file.'
        ),
    )
    parser.add_argument(
        '--plot-ext',
        type = str,
        default = 'svg',
        help = (
            'The file extension (and format) to use for output plotting files. '
            'Examples: '
            '\'--plot-ext svg\' (default), '
            '\'--plot-ext pdf\', '
            '\'--plot-ext png\', '
            '\'--plot-ext jpg\', etc. '
            'Any file formats supported by matplotlib should work.'
        ),
    )
    parser.add_argument(
        '--force',
        action = 'store_true',
        help = (
            'Overwrite output files if they already exist.'
        ),
    )
    parser.add_argument(
        '-f', '--parameter-file',
        action = 'store',
        type = pycoevolity.argparse_utils.arg_is_file,
        help = (
            'RAW|'
            'Path to a YAML-formatted file that contains information about '
            'parameters to plot.\n'
            'The general format should be:\n'
            '    ---\n'
            '    parameter_name:\n'
            '        symbol: \'x\'\n'
            '        label: \"text to use for axis labels\"\n'
            'A specific example:\n'
            '    ---\n'
            '    time_prior_parameter_0:\n'
            '        symbol: \'\\mu\'\n'
            '        label: \"time prior mean\"\n'
        ),
    )
    parser.add_argument(
        '--exclude-column-titles',
        action = 'store_true',
        help = (
            'Exclude column titles from grid plots.'
        ),
    )
    parser.add_argument(
        '--exclude-row-titles',
        action = 'store_true',
        help = (
            'Exclude row titles from grid plots.'
        ),
    )
    parser.add_argument(
        '--column-title-template',
        type = str,
        default = col_title_template_default,
        help = (
            'Template string used to format column titles. '
            'This string is passed to '
            'seaborn.FacetGrid.set_titles method.'
        ),
    )
    parser.add_argument(
        '--row-title-template',
        type = str,
        default = row_title_template_default,
        help = (
            'Template string used to format row titles. '
            'This string is passed to '
            'seaborn.FacetGrid.set_titles method.'
        ),
    )
    args = parser.parse_args(argv)
    return args

def save_grid(grid, plot_path):
    grid.savefig(plot_path)
    plt.close(grid.figure)

def write_existing_path_warning(path, out_stream = sys.stderr):
    out_stream.write(
        f"\n"
        f"WARNING: Skipping plotting of '{path}' because it "
        f"already exists. If you wish to overwrite this file, please "
        f"use the '--force' option.\n\n"
    )

def parse_parameter_yaml(path):
    d = pycoevolity.fileio.load_yaml(path)
    ret = {k : {} for k in d}
    for key in d:
        for sub_key in ('label', 'symbol'):
            ret[key][sub_key] = d[key].get(sub_key, None)
    return ret

@pycoevolity.cli.reports_errors
def main(argv = None):
    col_title_template_default = "{col_name}"
    row_title_template_default = "{row_name}"
    args = parse_cli_args(
        argv = argv,
        col_title_template_default = col_title_template_default,
        row_title_template_default = row_title_template_default,
    )

    sns.set_theme(
        context = args.context,
        style = args.style,
        palette = args.palette,
        font = args.font,
        font_scale = args.font_scale,
    )

    parameters_to_plot = {}
    if args.parameter_file:
        parameters_to_plot = parse_parameter_yaml(args.parameter_file)

    df = pd.read_csv(
        args.results_summary_path,
        sep = "\t",
    )

    # This copy is needed to avoid Panda's "PerformanceWarning: DataFrame is
    # highly fragmented"
    df = df.copy()
    df['abs_num_events_error'] = (df['true_num_events'] - df['map_num_events']).abs()

    cred_interval_percent = pycoevolity.plotting.get_cred_interval_percent(
        df.columns,
    )
    ci_str = str(cred_interval_percent)
    ci_prefix = f"hpdi_{ci_str}"
    if args.use_eti:
        ci_prefix = f"eti_{ci_str}"
    cred_level = cred_interval_percent / 100.0

    ordered_labels = None
    if args.order:
        ordered_labels = parse_order_arg(
            args.order,
            args.label_sep,
        )
        simulation_labels = list(df["simulation"].unique())
        analysis_labels = list(df["analysis"].unique())
        unknown_labels = get_unknown_labels(
            ordered_labels,
            simulation_labels,
            analysis_labels,
        )
        if unknown_labels:
            sys.stderr.write(
                "ERROR: These labels given to --order are "
                "not the label of a simulation or analysis in the results "
                "summary: {0}\n"
                "The simulation labels are: {1}\n"
                "The analysis labels are: {2}\n".format(
                    ", ".join(repr(l) for l in unknown_labels),
                    ", ".join(repr(l) for l in simulation_labels),
                    ", ".join(repr(l) for l in analysis_labels),
                )
            )
            sys.exit(1)
    if args.comparison:
        analysis_labels = list(df["analysis"].unique())
        unknown_labels = []
        for label in (l for pair in args.comparison for l in pair):
            if (label not in analysis_labels) and (
                    label not in unknown_labels):
                unknown_labels.append(label)
        if unknown_labels:
            sys.stderr.write(
                "ERROR: These labels given to -c/--comparison are not the "
                "label of an analysis in the results summary: {0}\n"
                "The analysis labels are: {1}\n".format(
                    ", ".join(repr(l) for l in unknown_labels),
                    ", ".join(repr(l) for l in analysis_labels),
                )
            )
            sys.exit(1)
    plot_dir = os.path.dirname(args.results_summary_path)
    if args.output_dir:
        plot_dir = pycoevolity.argparse_utils.process_output_dir_arg(args.output_dir)

    prefix = ''
    if args.prefix:
        prefix = args.prefix
    plot_prefix = os.path.join(
        plot_dir,
        prefix,
    )

    col_title_template = args.column_title_template
    row_title_template = args.row_title_template

    if args.exclude_column_titles:
        col_title_template = ""
    if args.exclude_row_titles:
        row_title_template = ""

    ##################################################################
    # Plot number of events heat maps
    ##################################################################
    plot_path = f"{plot_prefix}nevents-heatmap-grid.{args.plot_ext}"

    if (not args.force) and os.path.exists(plot_path):
        write_existing_path_warning(plot_path, sys.stderr)
    else:
        grid = pycoevolity.plotting.plot_nevents_heatmap_grid(
            df,
            row_col = "simulation",
            column_col = "analysis",
            ordered_labels = ordered_labels,
            height = args.plot_height,
            annotate_counts = args.heatmap_counts,
            include_cbar = True,
            outline_identity = True,
            annotate_stats = True,
            cred_level = args.nevents_cred_level,
            col_title_template = col_title_template,
            row_title_template = row_title_template,
        )
        save_grid(grid, plot_path)

    ##################################################################
    # Plot number of events error scatter
    ##################################################################
    plot_path = f"{plot_prefix}nevents-error-scatter-grid.{args.plot_ext}"

    if (not args.force) and os.path.exists(plot_path):
        write_existing_path_warning(plot_path, sys.stderr)
    else:
        grid = pycoevolity.plotting.plot_error_scatter_grid(
            df,
            true_val_col = "true_num_events",
            est_col = "map_num_events",
            row_col = "simulation",
            column_col = "analysis",
            id_col = "simulation_id",
            est_lower_col = f"hpdi_{ci_str}_lower_num_events",
            est_upper_col = f"hpdi_{ci_str}_upper_num_events",
            ess_col = None,
            psrf_max = None,
            bad_sampling_color = "C1",
            ordered_labels = ordered_labels,
            annotate_true_values = True,
            annotate_stats = False,
            cred_level = cred_level,
            height = args.plot_height,
            scatter_kwargs = {},
            annot_true_vals_kwargs = {},
            col_title_template = col_title_template,
            row_title_template = row_title_template,
        )
        grid.set_axis_labels(
            "True number of events",
            "Number of events error",
        )
        save_grid(grid, plot_path)

    ##################################################################
    # Violin plots of model performance
    ##################################################################
    violin_plot_stats = {
        "true_model_p" :
        {
            "label" : "True model posterior probability",
            "plot_path" : f"{plot_prefix}true-model-prob-violin-grid.{args.plot_ext}",
        },
        "true_model_cred_level" :
        {
            "label" : "True model posterior rank sum",
            "plot_path" : f"{plot_prefix}true-model-rank-sum-violin-grid.{args.plot_ext}",
        },
        "abs_num_events_error" :
        {
            "label" : "MAP $k$ absolute error",
            "plot_path" : f"{plot_prefix}map-nevents-abs-error-violin-grid.{args.plot_ext}",
        },
        "true_num_events_p" :
        {
            "label" : "True $k$ posterior probability",
            "plot_path" : f"{plot_prefix}true-nevents-prob-violin-grid.{args.plot_ext}",
        },
        "true_num_events_cred_level" :
        {
            "label" : "True $k$ posterior rank sum",
            "plot_path" : f"{plot_prefix}true-nevents-rank-sum-violin-grid.{args.plot_ext}",
        },
    }
    if args.use_median:
        violin_plot_stats["median_map_model_distance"] = {
            "label" : "MAP model distance",
            "plot_path" : f"{plot_prefix}map-model-distance-violin-grid.{args.plot_ext}",
        }
    else:
        violin_plot_stats["mean_map_model_distance"] = {
            "label" : "MAP model distance",
            "plot_path" : f"{plot_prefix}map-model-distance-violin-grid.{args.plot_ext}",
        }

    plot_label_template = row_title_template.replace("row_name", "col_name")
    if row_title_template == row_title_template_default:
        plot_label_template = "Simulation: {col_name}"
    for stat_key, plotting_args in violin_plot_stats.items():
        plot_path = plotting_args['plot_path']
        stat_label = plotting_args['label']

        if (not args.force) and os.path.exists(plot_path):
            write_existing_path_warning(plot_path, sys.stderr)
        else:
            grid = pycoevolity.plotting.plot_violin_grid(
                data = df,
                value_col = stat_key,
                plot_col = "simulation",
                categorical_col = "analysis",
                spaghettify_col = "simulation_id",
                spaghettify = True,
                value_label = stat_label,
                categorical_label = "Inference model",
                plot_label_template = plot_label_template,
                ordered_labels = ordered_labels,
                comparisons = args.comparison,
                height = args.violin_plot_height,
                categorical_label_size = args.violin_label_size,
                violin_kwargs = {},
                spaghetti_kwargs = {},
            )
            save_grid(grid, plot_path)

    ##################################################################
    # Parameter scatter plots
    ##################################################################

    scatter_params = {
        "concentration" : {
            "symbol" : r"\alpha",
            "label" : "concentration",
        },
        "root_height" : {
            "symbol" : r"\tau",
            "label" : "divergence time",
        },
        "pop_size_root" : {
            "symbol" : r"N_e",
            "label" : "ancestral $N_e$",
        },
        "time_prior_parameter_0" : {
            "symbol" : None,
            "label" : "time prior parameter 0",
        },
        "time_prior_parameter_1" : {
            "symbol" : None,
            "label" : "time prior parameter 1",
        },
    }
    scatter_params.update(parameters_to_plot)

    for param_key, param_info in scatter_params.items():
        parameter_root = param_key
        parameters = pycoevolity.plotting.get_all_comparison_parameters(
            parameter_prefix = param_key,
            column_headers = df.columns,
        )
        if not parameters:
            # param_key was not a prefix for comparison parameters, so check to
            # see if it's a global parameter
            if f"mean_{param_key}" in df.columns:
                parameters = [param_key]
                parameter_root = None
            else:
                # This parameter is not in the data frame; we don't throw an
                # error, because some parameters don't end up in the summary
                # table if they were constrained/fixed
                continue
        xlabel = None
        ylabel = None
        stat_label = None
        if param_info['label']:
            xlabel = f"True {param_info['label']}"
            ylabel = f"Mean {param_info['label']}"
        if param_info['symbol']:
            stat_label = param_info['symbol']
        plot_path = f"{plot_prefix}{param_key}-scatter-grid.{args.plot_ext}"
        if (not args.force) and os.path.exists(plot_path):
            write_existing_path_warning(plot_path, sys.stderr)
        else:
            grid = pycoevolity.plotting.process_scatter_grid(
                df,
                parameters = parameters,
                row_col = "simulation",
                column_col = "analysis",
                parameter_root = parameter_root,
                use_mean = (not args.use_median),
                use_hpdi = (not args.use_eti),
                xlabel = xlabel,
                ylabel = ylabel,
                ess_min = args.ess_min,
                psrf_max = args.psrf_max,
                bad_sampling_color = "C1",
                ordered_labels = ordered_labels,
                height = args.plot_height,
                annotate_stats = True,
                stat_label = stat_label,
                annot_position = (0.02, 0.98),
                cred_percent = cred_interval_percent,
                scatter_kwargs = {},
                annotate_kwargs = {},
                col_title_template = col_title_template,
                row_title_template = row_title_template,
            )
            if grid:
                save_grid(grid, plot_path)

        plot_path = f"{plot_prefix}{param_key}-error-scatter-grid.{args.plot_ext}"
        if (not args.force) and os.path.exists(plot_path):
            write_existing_path_warning(plot_path, sys.stderr)
        else:
            grid = pycoevolity.plotting.process_error_scatter_grid(
                df,
                parameters = parameters,
                row_col = "simulation",
                column_col = "analysis",
                id_col = "simulation_id",
                parameter_root = parameter_root,
                use_mean = (not args.use_median),
                use_hpdi = (not args.use_eti),
                ess_min = args.ess_min,
                psrf_max = args.psrf_max,
                bad_sampling_color = "C1",
                ordered_labels = ordered_labels,
                annotate_true_values = False,
                annotate_stats = True,
                stat_label = stat_label,
                annot_stats_position = (0.02, 0.98),
                cred_percent = cred_interval_percent,
                height = args.plot_height,
                scatter_kwargs = {},
                annot_true_vals_kwargs = {},
                annot_stats_kwargs = {},
                col_title_template = col_title_template,
                row_title_template = row_title_template,
            )
            if grid:
                if param_info['label']:
                    label_list = param_info['label'].split()
                    label_list[0] = label_list[0].capitalize()
                    label_list.append("error")
                    ylabel = " ".join(label_list)
                    grid.set_ylabels(ylabel)
                save_grid(grid, plot_path)


if __name__ == "__main__":
    main()
