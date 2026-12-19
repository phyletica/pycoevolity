#! /usr/bin/env python

"""
CLI program for summarizing the number of events from sumcoevolity output.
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
                'Plot the prior and posterior probabilities of the number of '
                'divergence events from sumcoevolity output.'
            ))

    parser.add_argument('nevents_path',
            metavar = 'SUMCOEVOLITY-NEVENTS-FILE-PATH',
            type = pycoevolity.argparse_utils.arg_is_file,
            help = ('Path to the \'sumcoevolity-results-nevents.txt\' file '
                    'output by sumcoevolity.'))
    parser.add_argument('-p', '--prefix',
            action = 'store',
            type = str,
            default = "",
            help = ('A prefix to prepend to all output files.'))
    parser.add_argument('-f', '--force',
            action = 'store_true',
            help = ('Overwrite any existing output files. By default, an error '
                    'is thrown if an output path exists.'))
    parser.add_argument('-x', '--x-label',
            action = 'store',
            type = str,
            default = "Number of events",
            help = ('Label for the X-axis. Default: \'Number of events\'.'))
    parser.add_argument('-y', '--y-label',
            action = 'store',
            type = str,
            default = None,
            help = ('Label for the Y-axis. Default: \'Probability\' '
                    'if there are posterior and prior probabilities to plot; '
                    '\'Posterior probability\' if there are only posterior '
                    'probabilities to plot.'))
    parser.add_argument('--bf-font-size',
            action = 'store',
            type = pycoevolity.argparse_utils.arg_is_nonnegative_float,
            default = 8.0,
            help = ('Font size for the Bayes factor labels. Default: 8.0.'))
    parser.add_argument('-w', '--width',
            action = 'store',
            type = pycoevolity.argparse_utils.arg_is_positive_float,
            default = 7.0,
            help = ('The width of the plot. Default: 7.0.'))
    parser.add_argument('--full-prob-axis',
            action = 'store_true',
            help = ('Force probability (Y) axis to range from 0-1.'))
    parser.add_argument('--no-legend',
            action = 'store_true',
            help = ('Do not include legend in the plot.'))
    parser.add_argument('--legend-in-plot',
            action = 'store_true',
            help = ('Place legend within plot (rather than above).'))
    parser.add_argument('--use-r',
            action = 'store_true',
            help = ('Write an R script that plots with ggplot2, instead of '
                    'plotting with matplotlib. The script is not run; '
                    'run it with Rscript to make the plot (in the '
                    '\'--plot-ext\' format).'))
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

    plot_path = prefix + f"pycoevolity-nevents.{args.plot_ext}"
    r_path = prefix + "pycoevolity-plot-nevents.R"
    output_path = plot_path
    if args.use_r:
        output_path = r_path
    if (not args.force) and os.path.exists(output_path):
        raise pycoevolity.errors.OutputExistsError(
                "\nERROR: File {0!r} already exists.\n"
                "Use \'-p/--prefix\' option to specify a different prefix,\n"
                "or the \'-f/--force\' option to overwrite existing "
                "files.".format(output_path))

    sys.stderr.write("Parsing nevents file...\n")
    nevents = pycoevolity.posterior.SumcoevolityNeventsTable(args.nevents_path)

    if args.y_label is None:
        args.y_label = "Probability"
        if nevents.no_prior:
            args.y_label = "Posterior probability"

    plot_width = args.width
    plot_height = plot_width / 1.618034
    add_legend = (not nevents.no_prior) and (not args.no_legend)

    if args.use_r:
        prior_probs = None
        if not nevents.no_prior:
            prior_probs = nevents.prior_probs
        rscript = pycoevolity.rscripts.get_nevents_plot_script(
                posterior_probs = nevents.posterior_probs,
                prior_probs = prior_probs,
                bayes_factor_labels = pycoevolity.plotting.get_bayes_factor_labels(
                        nevents),
                plot_path = os.path.basename(plot_path),
                x_label = args.x_label,
                y_label = args.y_label,
                width = plot_width,
                height = plot_height,
                bf_font_size = args.bf_font_size,
                no_legend = args.no_legend)
        pycoevolity.rscripts.write_r_script(r_path, rscript)
        sys.stderr.write("Here are the outputs:\n")
        sys.stderr.write("    R script: {0!r}\n".format(r_path))
        sys.stderr.write(pycoevolity.rscripts.get_run_instructions(r_path,
                packages = ["ggplot2"]))
        return

    import matplotlib as mpl
    import matplotlib.pyplot as plt
    from matplotlib import gridspec

    # Use TrueType (42) fonts rather than Type 3 fonts
    mpl.rcParams["pdf.fonttype"] = 42
    mpl.rcParams["ps.fonttype"] = 42

    fig = plt.figure(figsize = (plot_width, plot_height))
    gs = gridspec.GridSpec(1, 1,
            wspace = 0.0,
            hspace = 0.0)
    ax = plt.subplot(gs[0, 0])

    pycoevolity.plotting.plot_num_events(
        ax = ax,
        nevents_table = nevents,
        x_label = args.x_label,
        y_label = args.y_label,
        posterior_color = "0.3",
        prior_color = "0.85",
        bar_width = 0.45,
        bayes_factor_font_size = args.bf_font_size,
        full_prob_axis = args.full_prob_axis,
        add_legend = add_legend,
        legend_in_plot = args.legend_in_plot,
    )

    fig.tight_layout()
    plt.savefig(plot_path)
    plt.close(fig)
    sys.stderr.write("Here are the outputs:\n")
    sys.stderr.write("    Plot: {0!r}\n".format(plot_path))


if __name__ == "__main__":
    main()
