#! /usr/bin/env python

"""
CLI program for summarizing population sizes from ecoevolity state log files.
"""

import os
import sys
import argparse
import logging

import pycoevolity

def main(argv = sys.argv):
    pycoevolity.write_splash(sys.stderr)
    parser = argparse.ArgumentParser(
            description = (
                'Plot the posterior distributions of effective population sizes '
                'from ecoevolity state log files.'
            ))

    parser.add_argument('log_paths',
            metavar = 'ECOEVOLITY-STATE-LOG-PATH',
            nargs = '+',
            type = pycoevolity.argparse_utils.arg_is_file,
            help = ('Paths to ecoevolity state log files.'))
    parser.add_argument('-b', '--burnin',
            action = 'store',
            type = pycoevolity.argparse_utils.arg_is_nonnegative_int,
            default = 0,
            help = ('The number of samples to remove from the beginning of '
                    'each log file as burn in.'))
    parser.add_argument('-p', '--prefix',
            action = 'store',
            type = str,
            default = "",
            help = ('A prefix to prepend to all output files.'))
    parser.add_argument('-f', '--force',
            action = 'store_true',
            help = ('Overwrite any existing output files. By default, an error '
                    'is thrown if an output path exists.'))
    parser.add_argument('-l', '--label',
            action = 'append',
            type = str,
            nargs = 2,
            metavar = ("COMPARISON-LABEL", "REPLACEMENT-LABEL"),
            help = ('This option takes two arguments: (1) The original label '
                    'used to identify a population (i.e., the prefix or suffix '
                    'in the original alignment analyzed by Ecoevolity), and '
                    '(2) A label to use in the plots in place of the '
                    'original population label. '
                    'Note, you need to quote labels with spaces. '
                    'This option can be used multiple times to specify label '
                    'replacements for multiple taxa.'))
    parser.add_argument('-i', '--ignore',
            action = 'append',
            type = str,
            metavar = ("COMPARISON-LABEL"),
            help = ('Ignore (i.e., do not plot) the specified comparison. '
                    'This option takes one argument: The original label '
                    'used to identify a population (i.e., the prefix or suffix '
                    'in the original alignment analyzed by Ecoevolity) '
                    'Note, you need to quote labels with spaces. '
                    'This option can be used multiple times to ignore '
                    'multiple comparisons.'))
    plot_type = parser.add_mutually_exclusive_group()
    plot_type.add_argument('--violin',
            action = 'store_true',
            help = ('Produce a violin plot, rather than a ridge plot.'))
    plot_type.add_argument('--use-r',
            action = 'store_true',
            help = ('Write an R script that makes the ridge plot with ggplot2 '
                    'and ggridges, instead of plotting with matplotlib. The '
                    'script is not run; run it with Rscript to make the plot '
                    '(in the \'--plot-ext\' format).'))
    parser.add_argument('--relative',
            action = 'store_true',
            help = ('Only plot the relative sizes of ancestral populations.'))
    parser.add_argument('--x-limits',
            action = 'store',
            nargs = 2,
            type = float,
            metavar = ("LOWER-LIMIT", "UPPER-LIMIT"),
            help = ('Lower and upper limits for the X-axis. By default, '
                    'the limits span the samples. Samples outside the limits '
                    'are still used to estimate the densities.'))
    parser.add_argument('-x', '--x-label',
            action = 'store',
            type = str,
            help = ('Label for the X-axis. Default: \'Size\'.'))
    parser.add_argument('-y', '--y-label',
            action = 'store',
            type = str,
            default = "Population",
            help = ('Label for the Y-axis. Default: \'Population\'.'))
    parser.add_argument('-w', '--width',
            action = 'store',
            type = pycoevolity.argparse_utils.arg_is_positive_float,
            default = 7.0,
            help = ('The width of the plot. Default: 7.0.'))
    parser.add_argument('--base-font-size',
            action = 'store',
            type = pycoevolity.argparse_utils.arg_is_positive_float,
            default = 14.0,
            help = ('The base font size of the ridge plot. Default: 14.0.'))
    parser.add_argument('--no-plot',
            action = 'store_true',
            help = ('Skip plotting; only report summary table.'))
    parser.add_argument(
        '--plot-ext',
        type = str,
        default = 'pdf',
        help = (
            'The file extension (and format) to use for output plotting files. '
            'Examples: '
            '\'--plot-ext pdf\' (default), '
            '\'--plot-ext svg\', '
            '\'--plot-ext png\', '
            '\'--plot-ext jpg\', etc. '
            'Any file formats supported by matplotlib (or, with '
            '\'--use-r\', by ggsave) should work.'
        ),
    )

    if argv == sys.argv:
        args = parser.parse_args()
    else:
        args = parser.parse_args(argv)

    prefix = args.prefix
    if len(prefix.split(os.path.sep)) < 2:
        prefix = os.path.join(os.curdir, prefix)

    plot_path = prefix + f"pycoevolity-sizes.{args.plot_ext}"
    r_path = prefix + "pycoevolity-plot-sizes.R"
    output_path = plot_path
    if args.use_r:
        output_path = r_path
    if (not args.no_plot) and (not args.force) and os.path.exists(output_path):
        raise pycoevolity.errors.OutputExistsError(
                "\nERROR: File {0!r} already exists.\n"
                "Use \'-p/--prefix\' option to specify a different prefix,\n"
                "or the \'-f/--force\' option to overwrite existing "
                "files.".format(output_path))
    label_map = {}
    if args.label:
        for label, replacement in args.label:
            label_map[label] = replacement

    if args.x_label is None:
        args.x_label = "Size"
        if args.relative:
            args.x_label = "Relative size of ancestral population"

    sys.stderr.write("Parsing log files...\n")
    posterior = pycoevolity.posterior.PosteriorSample(paths = args.log_paths,
            burnin = args.burnin)
    sys.stderr.write("Parsed {0} samples from {1} files.\n".format(
            posterior.number_of_samples,
            len(posterior.paths)))
    sys.stderr.write("Summary of sizes:\n")
    posterior.write_size_summary(out = sys.stdout)

    if args.no_plot:
        return

    populations_to_ignore = []
    if args.ignore:
        populations_to_ignore = args.ignore

    plot_width = args.width
    plot_height = plot_width / 1.618034

    if args.relative:
        labels, sizes = posterior.get_labels_and_relative_sizes(
                label_map = label_map,
                populations_to_ignore = populations_to_ignore)
    else:
        labels, sizes = posterior.get_labels_and_sizes(
                label_map = label_map,
                populations_to_ignore = populations_to_ignore)

    if args.use_r:
        rscript = pycoevolity.rscripts.get_ridge_plot_script(
                labels = labels,
                samples = sizes,
                plot_path = os.path.basename(plot_path),
                x_label = args.x_label,
                y_label = args.y_label,
                width = plot_width,
                height = plot_height,
                base_font_size = args.base_font_size,
                x_limits = args.x_limits)
        pycoevolity.rscripts.write_r_script(r_path, rscript)
        sys.stderr.write("Here are the outputs:\n")
        sys.stderr.write("    R script: {0!r}\n".format(r_path))
        sys.stderr.write(pycoevolity.rscripts.get_run_instructions(r_path,
                packages = ["ggplot2", "ggridges"]))
        return

    import matplotlib.pyplot as plt

    # Use TrueType (42) fonts rather than Type 3 fonts
    rc = {"pdf.fonttype": 42, "ps.fonttype": 42}
    if not args.violin:
        rc["font.size"] = args.base_font_size
    with plt.rc_context(rc):
        fig, ax = plt.subplots(figsize = (plot_width, plot_height))
        if args.violin:
            pycoevolity.plotting.plot_population_sizes(
                ax = ax,
                posterior_sample = posterior,
                label_map = label_map,
                x_label = args.x_label,
                y_label = args.y_label,
                populations_to_ignore = populations_to_ignore,
                relative = args.relative,
                x_limits = args.x_limits,
            )
        else:
            pycoevolity.plotting.plot_ridges(
                ax = ax,
                labels = labels,
                samples = sizes,
                x_limits = args.x_limits,
                x_label = args.x_label,
                y_label = args.y_label,
            )
        fig.tight_layout()
        fig.savefig(plot_path)
    plt.close(fig)
    sys.stderr.write("Here are the outputs:\n")
    sys.stderr.write("    Plot: {0!r}\n".format(plot_path))


if __name__ == "__main__":
    main()
