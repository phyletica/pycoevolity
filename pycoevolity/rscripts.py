#! /usr/bin/env python

"""
Functions for writing R scripts that plot pycoevolity results with ggplot2 (and
ggridges). The scripts are written for users to run; pycoevolity does not
run them.
"""

import os
import stat
import logging

_LOG = logging.getLogger(__name__)


def r_string(s):
    """Return `s` as a double-quoted R string literal."""
    s = str(s).replace("\\", "\\\\").replace('"', '\\"')
    return '"{0}"'.format(s)

def r_vector(values, strings = False):
    """Return `values` as an R vector, c(...)."""
    if strings:
        items = [r_string(v) for v in values]
    else:
        items = [repr(float(v)) for v in values]
    return "c({0})".format(", ".join(items))

def write_r_script(path, script):
    """Write `script` to `path` and make it executable."""
    with open(path, "w") as out:
        out.write(script)
    file_stat = os.stat(path)
    os.chmod(path, file_stat.st_mode | stat.S_IXUSR | stat.S_IXGRP |
            stat.S_IXOTH)

def get_run_instructions(r_script_path, packages):
    """Return a message telling the user how to run an R script."""
    r_dir = os.path.dirname(r_script_path)
    if not r_dir:
        r_dir = os.curdir
    return (
            "To make the plot, run the R script from its directory "
            "(this requires the R package(s) {packages}):\n"
            "    cd {r_dir} && Rscript {r_name}\n".format(
                    packages = ", ".join(packages),
                    r_dir = r_dir,
                    r_name = os.path.basename(r_script_path)))

def get_ridge_plot_script(
    labels,
    samples,
    plot_path,
    x_label,
    y_label,
    width,
    height,
    base_font_size = 14.0,
    colors = None,
    x_limits = None,
    include_zero = False,
    scale = 8,
    rel_min_height = 0.001,
):
    """
    Return an R script that makes a ridge plot of `samples` (one sequence of
    values per label in `labels`) with ggridges, and saves it to
    `plot_path` (relative to the directory where the script is run). The
    first label is in the top row.
    """
    assert len(labels) == len(samples)
    values = []
    value_labels = []
    for label, sample in zip(labels, samples):
        sample = list(sample)
        values.extend(sample)
        value_labels.extend([label] * len(sample))

    fill_arg = ""
    color_lines = ""
    fill_line = ""
    if colors:
        assert len(colors) == len(labels)
        fill_arg = ", fill = label"
        color_lines = "ridge_colors <- {0}\n".format(
                r_vector(colors, strings = True))
        fill_line = "    scale_fill_manual(values = rev(ridge_colors), guide = \"none\") +\n"

    scale_x_args = ["expand = c(0.05, 0)"]
    if x_limits:
        scale_x_args.append("limits = c({0!r}, {1!r})".format(
                *sorted(float(x) for x in x_limits)))
    elif include_zero:
        scale_x_args.append("limits = c(0, NA)")

    return """#! /usr/bin/env Rscript

library(ggplot2)
library(ggridges)

value <- {values}
label <- {labels}

data <- data.frame(value = value, label = label)
data$label <- factor(data$label, levels = rev(unique(as.character(data$label))))
{color_lines}
p <- ggplot(data, aes(x = value, y = label, height = after_stat(density){fill_arg})) +
    geom_density_ridges(stat = "density", scale = {scale}, rel_min_height = {rel_min_height}) +
    theme_minimal(base_size = {base_font_size}) +
    theme(axis.text.y = element_text(vjust = 0)) +
    scale_x_continuous({scale_x_args}) +
    scale_y_discrete(expand = c(0.01, 0)) +
{fill_line}    labs(x = {x_label}, y = {y_label})

ggsave({plot_path}, plot = p, width = {width}, height = {height}, units = "in")
""".format(
            values = r_vector(values),
            labels = r_vector(value_labels, strings = True),
            color_lines = color_lines,
            fill_arg = fill_arg,
            scale = scale,
            rel_min_height = rel_min_height,
            base_font_size = base_font_size,
            scale_x_args = ", ".join(scale_x_args),
            fill_line = fill_line,
            x_label = r_string(x_label),
            y_label = r_string(y_label),
            plot_path = r_string(plot_path),
            width = width,
            height = height)

def get_nevents_plot_script(
    posterior_probs,
    prior_probs,
    bayes_factor_labels,
    plot_path,
    x_label,
    y_label,
    width,
    height,
    bf_font_size = 8.0,
    base_font_size = 14.0,
    no_legend = False,
):
    """
    Return an R script that makes a bar plot of the posterior (and prior, if
    `prior_probs` is not None) probabilities of the number of events with
    ggplot2, and saves it to `plot_path` (relative to the directory where
    the script is run). `bayes_factor_labels` are written above the bars when
    there are prior probabilities.
    """
    n = len(posterior_probs)
    plot_prior = prior_probs is not None
    if not plot_prior:
        prior_probs = [0.0] * n
        bayes_factor_labels = [""] * n
    max_prob = max(list(posterior_probs) + list(prior_probs))

    legend_arg = "legend.title = element_blank()"
    if no_legend:
        legend_arg = "legend.position = \"none\""

    return """#! /usr/bin/env Rscript

library(ggplot2)

plot_prior <- {plot_prior}
nevents <- {nevents}
posterior_probs <- {posterior_probs}
prior_probs <- {prior_probs}
bf_labels <- {bf_labels}
max_prob <- {max_prob!r}
bf_position_bottom <- max_prob + (max_prob * 0.04)
bf_position_top <- bf_position_bottom + 0.04
bf_positions <- ifelse(seq_along(nevents) %% 2 == 0, bf_position_bottom, bf_position_top)

posterior_df <- data.frame(nevents = nevents, probability = posterior_probs, label = "posterior")
prior_df <- data.frame(nevents = nevents, probability = prior_probs, label = "prior")
if (plot_prior) {{
    data <- rbind(posterior_df, prior_df)
    bar_colors <- c("posterior" = "gray30", "prior" = "gray85")
}} else {{
    data <- posterior_df
    bar_colors <- c("posterior" = "gray30")
}}

p <- ggplot(data, aes(x = nevents, y = probability, fill = label)) +
    geom_col(position = "dodge") +
    scale_x_discrete(limits = nevents) +
    theme_minimal(base_size = {base_font_size}) +
    theme({legend_arg}) +
    scale_fill_manual(values = bar_colors) +
    labs(x = {x_label}, y = {y_label})
if (plot_prior) {{
    p <- p + annotate("text", x = nevents, y = bf_positions, label = bf_labels, size = {bf_font_size} / .pt)
}}

ggsave({plot_path}, plot = p, width = {width}, height = {height}, units = "in")
""".format(
            plot_prior = "TRUE" if plot_prior else "FALSE",
            nevents = r_vector([str(i + 1) for i in range(n)], strings = True),
            posterior_probs = r_vector(posterior_probs),
            prior_probs = r_vector(prior_probs),
            bf_labels = r_vector(bayes_factor_labels, strings = True),
            max_prob = float(max_prob),
            base_font_size = base_font_size,
            legend_arg = legend_arg,
            x_label = r_string(x_label),
            y_label = r_string(y_label),
            bf_font_size = bf_font_size,
            plot_path = r_string(plot_path),
            width = width,
            height = height)
