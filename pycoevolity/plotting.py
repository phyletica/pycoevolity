#!/usr/bin/env python

import os
import sys
import math
import warnings
import numpy as np
import scipy.stats as st
import matplotlib.pyplot as plt
import matplotlib
import matplotlib.ticker
import seaborn as sns
import pandas as pd

import pycoevolity


def get_errors(values, lowers = None, uppers = None):
    values = tuple(values)
    if lowers is None:
        lowers = tuple(values)
    else:
        lowers = tuple(lowers)
    if uppers is None:
        uppers = tuple(values)
    else:
        uppers = tuple(uppers)
    n = len(values)
    assert(n == len(lowers))
    assert(n == len(uppers))
    return [[values[i] - lowers[i] for i in range(n)],
            [uppers[i] - values[i] for i in range(n)]]

def get_nonneg_errors(values, lowers = None, uppers = None):
    values = tuple(values)
    if lowers is None:
        lowers = tuple(values)
    else:
        lowers = tuple(lowers)
    if uppers is None:
        uppers = tuple(values)
    else:
        uppers = tuple(uppers)
    n = len(values)
    assert(n == len(lowers))
    assert(n == len(uppers))
    return [[max(0.0, values[i] - lowers[i]) for i in range(n)],
            [max(0.0, uppers[i] - values[i]) for i in range(n)]]

def get_true_v_map_nevents_data_frame(
    data_frame,
    row_col,
    column_col,
):
    num_comparisons = len(data_frame["map_model"][0].split(","))
    nevent_labels = tuple(range(1, num_comparisons + 1))
    row_labels = data_frame[row_col].unique()
    col_labels = data_frame[column_col].unique()
    rows = []
    for row_label in row_labels:
        for col_label in col_labels:
            counts = [ [0 for i in range(num_comparisons)] for j in range(num_comparisons) ]
            sub_df = data_frame.loc[
                (data_frame[row_col] == row_label)
                & (data_frame[column_col] == col_label)
            ]
            for true_n, map_n in zip(
                sub_df["true_num_events"],
                sub_df["map_num_events"],
            ):
                counts[true_n - 1][map_n - 1] += 1
            for true_idx in range(num_comparisons):
                for map_idx in range(num_comparisons):
                    count = counts[true_idx][map_idx]
                    rows.append({
                        row_col : row_label,
                        column_col : col_label,
                        'true_num_events' : true_idx + 1,
                        'map_num_events' : map_idx + 1,
                        'count' : count,
                    })
    return pd.DataFrame(rows)

def get_cred_interval_percent(column_headers):
    perc = None
    for col in column_headers:
        if (col.startswith("hpdi_")) or (col.startswith("eti_")):
            return int(col.split("_")[1])

def get_all_population_labels(column_headers):
    pop_labels = set()
    for col in column_headers:
        if col.startswith("mean_root_height_"):
            pop_lab = col[len("mean_root_height_"):]
            pop_labels.add(pop_lab)
        elif col.startswith("mean_pop_size_root_"):
            pop_lab = col[len("mean_pop_size_root_"):]
            pop_labels.add(pop_lab)
        elif col.startswith("mean_pop_size_"):
            pop_lab = col[len("mean_pop_size_"):]
            pop_labels.add(pop_lab)
    return tuple(sorted(pop_labels))

def get_comparison_labels(column_headers):
    comp_labels = []
    for col in column_headers:
        if col.startswith("mean_root_height_"):
            comp_lab = col[len("mean_root_height_"):]
            comp_labels.append(comp_lab)
    assert len(comp_labels) == len(set(comp_labels))
    return tuple(comp_labels)

def get_all_comparison_parameters(parameter_prefix, column_headers):
    pop_labels = get_all_population_labels(column_headers)
    prefix = parameter_prefix.rstrip("_")
    possible_params = [f"{prefix}_{l}" for l in pop_labels]
    params = [p for p in possible_params if f"mean_{p}" in column_headers]
    return tuple(params)

def get_stacked_parameter_data_frame(
    data_frame,
    parameters,
    parameter_root,
    extra_cols_to_keep = [],
):
    ci = get_cred_interval_percent(data_frame.columns)
    param_root = parameter_root.rstrip("_")
    param_keys = [
        f"psrf_{param_root}",
        f"true_{param_root}",
        f"true_{param_root}_rank",
        f"mean_{param_root}",
        f"median_{param_root}",
        f"stddev_{param_root}",
        f"hpdi_{ci}_lower_{param_root}",
        f"hpdi_{ci}_upper_{param_root}",
        f"eti_{ci}_lower_{param_root}",
        f"eti_{ci}_upper_{param_root}",
        f"ess_{param_root}",
        f"ess_sum_{param_root}",
    ]
    columns = {k : [] for k in param_keys + extra_cols_to_keep}
    for param in parameters:
        for k in param_keys:
            param_label = k.replace(param_root, param)
            columns[k].extend(data_frame[param_label])
        for col_key in extra_cols_to_keep:
            columns[col_key].extend(data_frame[col_key])
    n = None
    for k, vals in columns.items():
        if n is None:
            n = len(vals)
        else:
            assert len(vals) == n
    return pd.DataFrame(columns)

def process_scatter_grid(
    data_frame,
    parameters,
    row_col,
    column_col,
    parameter_root = None,
    use_mean = True,
    use_hpdi = True,
    xlabel = None,
    ylabel = None,
    ess_min = 200,
    psrf_max = 1.2,
    bad_sampling_color = "C1",
    ordered_labels = None,
    height = 4.5,
    annotate_stats = True,
    stat_label = None,
    annot_position = (0.02, 0.98),
    cred_percent = 95,
    scatter_kwargs = {},
    annotate_kwargs = {},
    col_title_template = "{col_name}",
    row_title_template = "{row_name}",
):
    if not parameters:
        raise Exception(
            "parameters are empty"
        )
    elif len(parameters) > 1:
        if not parameter_root:
            raise Exception(
                "parameter_root is required when processing multiple parameters"
            )
        df = get_stacked_parameter_data_frame(
            data_frame,
            parameters,
            parameter_root,
            extra_cols_to_keep = [row_col, column_col],
        )
        parameter = parameter_root
    else:
        df = data_frame
        parameter = parameters[0]

    cred_percent = int(cred_percent)
    cred_level = cred_percent / 100.0
    ci_prefix = f"eti_{cred_percent}"
    if use_hpdi:
        ci_prefix = f"hpdi_{cred_percent}"

    # Remove rows for which the parameter was not estimated (standard deviation
    # is zero)
    std_dev_col = f"stddev_{parameter}"
    if std_dev_col in df.columns:
        df = df[df[std_dev_col] > 0.0]
    true_col = f"true_{parameter}"
    true_val_rank_col = f"true_{parameter}_rank"
    est_col = f"median_{parameter}"
    if use_mean:
        est_col = f"mean_{parameter}"
    est_lower_col = None
    est_upper_col = None
    if f"{ci_prefix}_lower_{parameter}" in df.columns:
        est_lower_col = f"{ci_prefix}_lower_{parameter}"
    if f"{ci_prefix}_upper_{parameter}" in df.columns:
        est_upper_col = f"{ci_prefix}_upper_{parameter}"
    ess_col = None
    if f"ess_{parameter}" in df.columns:
        ess_col = f"ess_{parameter}"
    psrf_col = None
    if f"psrf_{parameter}" in df.columns:
        psrf_col = f"psrf_{parameter}"
    grid = None
    if len(df) > 0:
        grid = plot_scatter_grid(
            data_frame = df,
            true_col = true_col,
            est_col = est_col,
            row_col = row_col,
            column_col = column_col,
            est_lower_col = est_lower_col,
            est_upper_col = est_upper_col,
            true_val_rank_col = true_val_rank_col,
            xlabel = xlabel,
            ylabel = ylabel,
            ess_col = ess_col,
            psrf_col = psrf_col,
            ess_min = ess_min,
            psrf_max = psrf_max,
            bad_sampling_color = bad_sampling_color,
            ordered_labels = ordered_labels,
            height = height,
            annotate_stats = annotate_stats,
            stat_label = stat_label,
            annot_position = annot_position,
            cred_level = cred_level,
            scatter_kwargs = scatter_kwargs,
            annotate_kwargs = annotate_kwargs,
            col_title_template = col_title_template,
            row_title_template = row_title_template,
        )
    return grid

def annotate_scatter(
    data,
    x,
    y,
    y_error_lower = None,
    y_error_upper = None,
    position = (0.02, 0.98),
    cred_level = 0.95,
    stat_label = None,
    **kwargs,
):
    ax = plt.gca()
    prop_est_under = (
        sum(data[x] > data[y])
        / len(data[x])
    )
    sum_sq_err = ((data[x].values - data[y].values) ** 2).sum()
    mean_sq_err = sum_sq_err / len(data)
    root_mean_sq_err = math.sqrt(mean_sq_err)
    if not stat_label:
        stat_label = "x"
    wtest = st.wilcoxon(data[x].values - data[y].values)
    annot_str = (
        r"$p(\hat{{{stat_label}}} < {stat_label}) = {prop_under:.2g}$; $p = {pval:.2g}$"
        "\n"
        r"$\text{{RMSE}} = {rmse:.2g}$".format(
            stat_label = stat_label,
            prop_under = prop_est_under,
            pval = wtest.pvalue,
            rmse = root_mean_sq_err,
        )
    )
    if y_error_lower and y_error_upper:
        num_within_ci = (
            (data[x] >= data[y_error_lower])
            & (data[x] <= data[y_error_upper])
        ).sum()
        prop_within_ci = num_within_ci / len(data[x])
        annot_str = (
            r"$p(\hat{{{stat_label}}} < {stat_label}) = {prop_under:.2g}$; $p = {pval:.2g}$"
            "\n"
            r"$p({stat_label} \in {cred_level:.2f}\,\text{{CI}}) = {coverage:.2g}$"
            "\n"
            r"$\text{{RMSE}} = {rmse:.2g}$".format(
                stat_label = stat_label,
                prop_under = prop_est_under,
                pval = wtest.pvalue,
                cred_level = cred_level,
                coverage = prop_within_ci,
                rmse = root_mean_sq_err,
            )
        )
    default_args = {
        'horizontalalignment' : "left",
        'verticalalignment' : "top",
        'transform' : ax.transAxes,
        'zorder' : 200,
        'fontsize' : 'small',
        'bbox' : {
            'facecolor': 'white',
            # 'edgecolor': 'white',
            'pad': 2,
            'alpha': 0.5,
        },
    }
    default_args.update(kwargs)
    # seaborn passes in color keyword arg set to the same color used for
    # plotting points; overriding that here
    default_args["color"] = "black"
    ax.text(
        position[0], position[1],
        annot_str,
        **default_args,
    )

def plot_scatter_grid(
    data_frame,
    true_col,
    est_col,
    row_col,
    column_col,
    est_lower_col = None,
    est_upper_col = None,
    true_val_rank_col = None,
    xlabel = None,
    ylabel = None,
    ess_col = None,
    psrf_col = None,
    ess_min = 200,
    psrf_max = 1.2,
    bad_sampling_color = "C1",
    ordered_labels = None,
    height = 4.5,
    annotate_stats = True,
    annotate_func = annotate_scatter,
    stat_label = None,
    annot_position = (0.02, 0.98),
    cred_level = 0.95,
    scatter_kwargs = {},
    annotate_kwargs = {},
    col_title_template = "{col_name}",
    row_title_template = "{row_name}",
    sharey = True,
    sharex = True,
):
    row_order, col_order = get_grid_orders(
        data_frame,
        row_col,
        column_col,
        ordered_labels,
    )
    grid = sns.FacetGrid(
        data_frame,
        row = row_col,
        col = column_col,
        margin_titles = True,
        height = height,
        row_order = row_order,
        col_order = col_order,
        sharey = sharey,
        sharex = sharex,
    )
    grid.map_dataframe(
        plot_scatter,
        x = true_col,
        y = est_col,
        y_error_lower = est_lower_col,
        y_error_upper = est_upper_col,
        ess_col = ess_col,
        psrf_col = psrf_col,
        ess_min = ess_min,
        psrf_max = psrf_max,
        **scatter_kwargs,
    )
    # mn = min(min(data_frame[true_col]), min(data_frame[est_col]))
    # mx = max(max(data_frame[true_col]), max(data_frame[est_col]))
    for ax in grid.axes_dict.values():
        y_limits = ax.get_ylim()
        x_limits = ax.get_xlim()
        mn = min(min(y_limits), min(x_limits))
        mx = max(max(y_limits), max(x_limits))
        ax_id_line(
            ax = ax,
            mn = mn, 
            mx = mx,
            color = "0.7",
            linestyle = "-",
            linewidth = 1.0,
        )
    if annotate_stats:
        grid.map_dataframe(
            annotate_func,
            x = true_col,
            y = est_col,
            y_error_lower = est_lower_col,
            y_error_upper = est_upper_col,
            position = annot_position,
            cred_level = cred_level,
            stat_label = stat_label,
            **annotate_kwargs,
        )
    if xlabel:
        grid.set_xlabels(xlabel)
    if ylabel:
        grid.set_ylabels(ylabel)
    grid.set_titles(
        col_template = col_title_template,
        row_template = row_title_template,
    )
    return grid

def plot_scatter(
    data,
    x,
    y,
    y_error_lower = None,
    y_error_upper = None,
    ess_col = None,
    psrf_col = None,
    ess_min = 200,
    psrf_max = 1.2,
    bad_sampling_color = "C1",
    **kwargs,
):
    df = data.copy()
    if ess_col and psrf_col:
        df["Poor MCMC sampling"] = (
            (df[ess_col] < ess_min)
            | (df[psrf_col] > psrf_max)
        )
    elif ess_col:
        df["Poor MCMC sampling"] = df[ess_col] < ess_min
    elif psrf_col:
        df["Poor MCMC sampling"] = df[psrf_col] > psrf_max
    d = df
    if "Poor MCMC sampling" in df.columns:
        d = df[df["Poor MCMC sampling"] == False].copy()

    ax = plt.gca()
    shared_args = {
        'elinewidth' : 1.0,
        'capsize' : 1.5,
        'barsabove' : False,
        'marker' : 'o',
        'linestyle' : '',
        'markeredgewidth' : 0.0,
        'markersize' : 6.5,
        'rasterized' : False,
        'alpha' : 0.5,
    }
    shared_args.update(kwargs)
    yerr = get_errors(d[y])
    if y_error_lower and y_error_upper:
        yerr = get_nonneg_errors(d[y], d[y_error_lower], d[y_error_upper])
    # TODO: ax.errorbar does not allow negative error values (i.e., the value
    # falling outside the error bar). However, with Bayesian cred intervals,
    # this can happen. E.g., the mean/mode can be outside the equal-tailed
    # credible interval. For now, we will set any negative values to zero for
    # plotting purposes. This does not effect coverage stats that are annotated
    # on plots (i.e., they use the un-fudged credible interval).
    line = ax.errorbar(
        x = d[x],
        y = d[y],
        yerr = yerr,
        ecolor = 'C0',
        markerfacecolor = 'C0',
        markeredgecolor = 'C0',
        zorder = 100,
        **shared_args,
    )
    if "Poor MCMC sampling" in df.columns:
        d = df[df["Poor MCMC sampling"]].copy()
        bad_yerr = get_errors(d[y])
        if y_error_lower and y_error_upper:
            bad_yerr = get_nonneg_errors(d[y], d[y_error_lower], d[y_error_upper])
        if len(d) > 0:
            bad_line = ax.errorbar(
                x = d[x],
                y = d[y],
                yerr = bad_yerr,
                ecolor = bad_sampling_color,
                markerfacecolor = bad_sampling_color,
                markeredgecolor = bad_sampling_color,
                zorder = 200,
                **shared_args,
            )

def get_grid_orders(data_frame, row_col, column_col, ordered_labels = None):
    """
    Return the orders of the rows and columns of a grid of plots, as
    `(row_order, col_order)`.

    The rows are the labels of `ordered_labels` that are in the `row_col`
    column of `data_frame`, in the order of `ordered_labels`; the columns are
    those in the `column_col` column. Rows (or columns) whose labels are not
    in `ordered_labels` are left out of the grid. If `ordered_labels` has no
    label of a row (or column), the order of the rows (or columns) is None
    (the default order, with every row or column).

    >>> df = pd.DataFrame({"sim": ["s1", "s1", "s2", "s2"],
    ...         "analysis": ["a1", "a2", "a1", "a2"]})
    >>> get_grid_orders(df, "sim", "analysis", ["a2", "s2", "a1"])
    (['s2'], ['a2', 'a1'])
    >>> get_grid_orders(df, "sim", "analysis", ["a2", "a1"])
    (None, ['a2', 'a1'])
    >>> get_grid_orders(df, "sim", "analysis")
    (None, None)
    """
    if not ordered_labels:
        return None, None
    row_labels = set(data_frame[row_col].unique())
    col_labels = set(data_frame[column_col].unique())
    row_order = [l for l in ordered_labels if l in row_labels]
    col_order = [l for l in ordered_labels if l in col_labels]
    return (row_order or None), (col_order or None)

def plot_nevents_heatmap_grid(
    data_frame,
    row_col,
    column_col,
    ordered_labels = None,
    height = 4.5,
    annotate_counts = True,
    include_cbar = True,
    outline_identity = True,
    annotate_stats = True,
    cred_level = 0.95,
    col_title_template = "{col_name}",
    row_title_template = "{row_name}",
):
    data = get_true_v_map_nevents_data_frame(data_frame, row_col, column_col)
    vmin = min(data["count"])
    vmax = max(data["count"])
    row_order, col_order = get_grid_orders(
        data_frame,
        row_col,
        column_col,
        ordered_labels,
    )
    grid = sns.FacetGrid(
        data,
        row = row_col,
        col = column_col,
        margin_titles = True,
        height = height,
        row_order = row_order,
        col_order = col_order,
        sharey = True,
        sharex = True,
    )
    cbar = False
    cbar_ax = None
    if include_cbar:
        cbar = True
        cbar_ax = grid.fig.add_axes([0.92, 0.2, 0.02, 0.6])
    # The color bar's axes, added above, are not compatible with
    # tight_layout, which warns each time it is called (by seaborn and
    # below). The rect given to tight_layout leaves room for the color bar,
    # so the warnings are not needed.
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore",
                message = "This figure includes Axes that are not "
                        "compatible with tight_layout",
                category = UserWarning)
        grid.map_dataframe(
            plot_heatmap,
            index = 'map_num_events',
            columns = 'true_num_events',
            values = 'count',
            annot = annotate_counts,
            # cmap = sns.cubehelix_palette(as_cmap = True),
            cmap = sns.color_palette("Blues", as_cmap=True),
            cbar = cbar,
            cbar_ax = cbar_ax,
            vmin = vmin,
            vmax = vmax,
            outline_identity = outline_identity,
        )
        if annotate_stats:
            grid.map_dataframe(
                annotate_heatmap,
                full_data = data_frame,
                row_col = row_col,
                column_col = column_col,
                true_val_col = "true_num_events",
                est_val_col = "map_num_events",
                true_val_cred_col = 'true_num_events_cred_level',
                true_val_prob_col = 'true_num_events_p',
                cred_level = cred_level,
            )
        grid.set_axis_labels(
            "True number of events",
            "MAP number of events")
        grid.set_titles(
            col_template = col_title_template,
            row_template = row_title_template,
        )
        if include_cbar:
            grid.fig.tight_layout(rect = [0, 0, 0.92, 1])
    # grid.figure.subplots_adjust(wspace = 0.05, hspace = 0.05)
    return grid

def annotate_heatmap(
    data,
    full_data,
    row_col,
    column_col,
    true_val_col,
    est_val_col,
    true_val_cred_col,
    true_val_prob_col,
    cred_level = 0.95,
    position = (0.02, 0.98),
    **kwargs,
):
    ax = plt.gca()
    row_labels = data[row_col].unique()
    assert len(row_labels) == 1
    row_label = row_labels[0]
    col_labels = data[column_col].unique()
    assert len(col_labels) == 1
    col_label = col_labels[0]
    df = full_data.loc[
        (full_data[row_col] == row_label)
        & (full_data[column_col] == col_label)
    ]
    num_within_cs = (
        (df[true_val_cred_col] <= cred_level)
    ).sum()
    prop_within_cs = num_within_cs / len(df[true_val_cred_col])
    prop_map_under = (
        sum(df[true_val_col] > df[est_val_col])
        / len(df[true_val_col])
    )
    median_prob_true = np.median(df[true_val_prob_col])
    annot_str = (
        r"$p(\hat{{k}} < k) = {prop_under:.2g}$"
        "\n"
        r"$p(k \in {cred_level:.2f}\,\text{{CS}}) = {coverage:.2g}$"
        "\n"
        r"median $p(k|D) = {med_prob:.2g}$".format(
            cred_level = cred_level,
            coverage = prop_within_cs,
            prop_under = prop_map_under,
            med_prob = median_prob_true,
        )
    )
    ax.text(
        position[0], position[1],
        annot_str,
        horizontalalignment = "left",
        verticalalignment = "top",
        transform = ax.transAxes,
        zorder = 200,
        fontsize = 'small',
        # bbox = {
        #     'facecolor': 'white',
        #     'edgecolor': 'white',
        #     'pad': 2},
    )

def plot_heatmap(
    data,
    index,
    columns,
    values,
    **kwargs):
    outline_identity = kwargs.pop('outline_identity', True)
    d = data.pivot(index = index, columns = columns, values = values)
    if kwargs.get('annot') is True:
        # Write the count of each cell, leaving empty cells blank (zeros
        # would only crowd the plot, and the corner cells hold the
        # annotations of annotate_heatmap)
        kwargs['annot'] = d.map(lambda v: "" if v == 0 else f"{v:g}")
        kwargs['fmt'] = ""
    ax = sns.heatmap(d, **kwargs)
    ax.invert_yaxis()
    if outline_identity:
        for i in range(len(d)):
            ax.add_patch(matplotlib.patches.Rectangle(
                (i, i), 1, 1,
                fill = False,
                edgecolor = '0.7',
                lw = 2,
            ))
    if len(d) > 10:
        for i, label in enumerate(ax.get_xticklabels()):
            if i % 2 != 0:
                label.set_visible(False)
        for i, label in enumerate(ax.get_yticklabels()):
            if i % 2 != 0:
                label.set_visible(False)

def ax_id_line(
    ax,
    mn,
    mx,
    color = "0.7",
    linestyle = "-",
    linewidth = 1.0,
):
    identity_line, = ax.plot(
            [mn, mx],
            [mn, mx])
    plt.setp(identity_line,
            color = color,
            linestyle = linestyle,
            linewidth = linewidth,
            marker = '',
            zorder = 0)

def ax_compare_samples_to_cdf(
    ax,
    samples,
    prob_dist,
    include_ks_test = True,
):
    samples = sorted(samples)
    sample_cd = np.arange(len(samples)) / float(len(samples))
    emp_line = sns.lineplot(
        x = samples,
        y = sample_cd,
        ax = ax,
        label = "Empirical",
    )
    if hasattr(prob_dist, "ppf"):
        x = np.linspace(prob_dist.ppf(0.001), prob_dist.ppf(0.999), 100)
        model_cd = prob_dist.cdf(x)
    else:
        prob_dist = sorted(prob_dist)
        x = prob_dist
        model_cd = np.arange(len(prob_dist)) / float(len(prob_dist))

    mod_line = sns.lineplot(
        x = x,
        y = model_cd,
        ax = ax,
        label = "Model",
    )
    ax.set(
        xlabel = "X",
        ylabel = "Cumulative probability",
    )
    if include_ks_test:
        prob_arg = prob_dist
        if hasattr(prob_dist, "cdf"):
            prob_arg = prob_dist.cdf
        res = st.kstest(
            samples,
            prob_arg,
            alternative = "two-sided",
        )
        ks_str = f"KS D = {res.statistic:.2g}\np = {res.pvalue:.2g}"
        ax.text(
            0.99, 0.02,
            ks_str,
            horizontalalignment = "right",
            verticalalignment = "bottom",
            transform = ax.transAxes,
            zorder = 500,
            fontsize = 'small',
            # bbox = {
            #     'facecolor': 'white',
            #     'edgecolor': 'white',
            #     'pad': 2},
        )
    # ax.legend(bbox_to_anchor = (1.01, 0.5), loc = "center left")
    ax.legend(loc = "center right")
    return emp_line, mod_line

def ax_compare_nevents_samples_to_cdf(
    ax,
    samples,
    prior_samples,
    number_of_comparisons,
    include_ks_test = True,
):
    emp_line = sns.ecdfplot(
        x = samples,
        ax = ax,
        label = "Empirical",
    )
    mod_line = sns.ecdfplot(
        x = prior_samples,
        ax = ax,
        label = "Model",
    )
    ax.set(
        xlabel = "Number of events",
        ylabel = "Cumulative probability",
        xlim = (1, number_of_comparisons),
    )
    ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer = True))
    if include_ks_test:
        res = st.kstest(
            samples,
            prior_samples,
            alternative = "two-sided",
        )
        ks_str = f"KS D = {res.statistic:.2g}\np = {res.pvalue:.2g}"
        ax.text(
            0.99, 0.02,
            ks_str,
            horizontalalignment = "right",
            verticalalignment = "bottom",
            transform = ax.transAxes,
            zorder = 500,
            fontsize = 'small',
            # bbox = {
            #     'facecolor': 'white',
            #     'edgecolor': 'white',
            #     'pad': 2},
        )
    # ax.legend(bbox_to_anchor = (1.01, 0.5), loc = "center left")
    ax.legend(loc = "center right")
    return emp_line, mod_line

def ax_qq(ax, samples, prob_dist):
    probs = np.linspace(0.01, 0.99, num = 99)
    if hasattr(prob_dist, "ppf"):
        q = prob_dist.ppf(probs)
    else:
        q = np.quantile(prob_dist, probs)
    sample_q = np.quantile(samples, probs)
    mn = min(min(q), min(sample_q))
    mx = max(max(q), max(sample_q))
    identity_line, = ax.plot(
        [mn, mx],
        [mn, mx],
    )
    plt.setp(
        identity_line,
        color = '0.7',
        linestyle = '-',
        linewidth = 1.0,
        marker = '',
        zorder = 0,
    )
    ax.set_xlim(mn, mx)
    ax.set_ylim(mn, mx)
    line, = ax.plot(q, sample_q)
    plt.setp(
        line,
        marker = 'o',
        linestyle = '',
        markerfacecolor = 'none',
        markeredgecolor = '0.35',
        markeredgewidth = 1.0,
        # markersize = 2.5,
        zorder = 100,
    )
    ax.set(
        xlabel = "Model quantiles",
        ylabel = "Sample quantiles",
    )
    return line

def plot_error_scatter(
    data,
    true_val_col,
    est_col,
    est_lower_col = None,
    est_upper_col = None,
    ess_col = None,
    psrf_col = None,
    ess_min = 200,
    psrf_max = 1.2,
    bad_sampling_color = "C1",
    **kwargs,
):
    df = data.copy()
    df["x"] = range(1, len(df) + 1)
    error_col = f"{est_col}_distance"
    df[error_col] = df[est_col].values - df[true_val_col].values
    if ess_col and psrf_col:
        df["Poor MCMC sampling"] = (
            (df[ess_col] < ess_min)
            | (df[psrf_col] > psrf_max)
        )
    elif ess_col:
        df["Poor MCMC sampling"] = df[ess_col] < ess_min
    elif psrf_col:
        df["Poor MCMC sampling"] = df[psrf_col] > psrf_max
    d = df
    if "Poor MCMC sampling" in df.columns:
        d = df[df["Poor MCMC sampling"] == False].copy()

    # Errors will be all zeros
    yerr = get_errors(d[est_col])

    if est_lower_col and est_upper_col:
        yerr = get_nonneg_errors(d[est_col], d[est_lower_col], d[est_upper_col])

    ax = plt.gca()
    shared_args = {
        'elinewidth' : 1.0,
        'capsize' : 1.5,
        'barsabove' : False,
        'marker' : 'o',
        'linestyle' : '',
        'markeredgewidth' : 0.0,
        'markersize' : 6.5,
        'rasterized' : False,
        'alpha' : 0.5,
    }
    shared_args.update(kwargs)
    # TODO: ax.errorbar does not allow negative error values (i.e., the value
    # falling outside the error bar). However, with Bayesian cred intervals,
    # this can happen. E.g., the mean/mode can be outside the equal-tailed
    # credible interval. For now, we will set any negative values to zero for
    # plotting purposes. This does not effect coverage stats that are annotated
    # on plots (i.e., they use the un-fudged credible interval).
    line = ax.errorbar(
        x = d["x"],
        y = d[error_col],
        yerr = yerr,
        ecolor = 'C0',
        markerfacecolor = 'C0',
        markeredgecolor = 'C0',
        zorder = 100,
        **shared_args,
    )
    ax.axhline(
        y = 0.0,
        color = "0.7",
        linestyle = "-",
        linewidth = 1.0,
        zorder = 0,
    )
    # ax.xaxis.set_visible(False)
    ax.set_xticks([])
    if "Poor MCMC sampling" in df.columns:
        d = df[df["Poor MCMC sampling"]].copy()
        bad_yerr = get_errors(d[est_col])
        if est_lower_col and est_upper_col:
            bad_yerr = get_nonneg_errors(d[est_col], d[est_lower_col], d[est_upper_col])
        if len(d) > 0:
            bad_line = ax.errorbar(
                x = d["x"],
                y = d[error_col],
                yerr = bad_yerr,
                ecolor = bad_sampling_color,
                markerfacecolor = bad_sampling_color,
                markeredgecolor = bad_sampling_color,
                zorder = 200,
                **shared_args,
            )

def annotate_true_values_on_error_scatter(
    data,
    true_val_col,
    annot_y_position,
    **kwargs,
):
    df = data.copy()
    df["x"] = range(1, len(df) + 1)
    ax = plt.gca()
    uniq_true_values = df[true_val_col].unique()
    x_range = len(df)
    if len(uniq_true_values) < 30:
        annot_args = {
            "horizontalalignment" : "center",
            "verticalalignment" : "bottom",
            "zorder" : 200,
            "fontsize" : "small",
            # "transform" : ax.transAxes,
            # "bbox" : {
            #     'facecolor': 'white',
            #     'edgecolor': 'white',
            #     'pad': 2,
            # },
        }
        annot_args.update(kwargs)
        annot_args["color"] = "black"
        first_last_buffer = len(df) * 0.05
        prev_x_sep = 1.0 - first_last_buffer
        prev_true_val = uniq_true_values[0]
        prev_x_pos = -1e10
        for i, true_val in enumerate(uniq_true_values[1:]):
            first_row = df.loc[df[true_val_col] == true_val].iloc[0]
            x_sep = first_row["x"] - 0.5
            ax.axvline(
                x = x_sep,
                color = "0.7",
                linestyle = "-",
                linewidth = 1.0,
                zorder = 0,
            )
            annot_str = f"{prev_true_val}"
            x_pos = prev_x_sep + ((x_sep - prev_x_sep) / 2.0)
            space = (x_pos - prev_x_pos) / x_range
            if space > 0.04:
                ax.text(
                    x_pos, annot_y_position,
                    annot_str,
                    **annot_args,
                )
                prev_x_pos = x_pos
            prev_x_sep = x_sep
            prev_true_val = true_val
        x_sep = len(df) + first_last_buffer
        annot_str = f"{prev_true_val}"
        x_pos = prev_x_sep + ((x_sep - prev_x_sep) / 2.0)
        space = (x_pos - prev_x_pos) / x_range
        if space > 0.03:
            ax.text(
                x_pos, annot_y_position,
                annot_str,
                **annot_args,
            )

def plot_error_scatter_grid(
    data_frame,
    true_val_col,
    est_col,
    row_col,
    column_col,
    id_col,
    est_lower_col = None,
    est_upper_col = None,
    ess_col = None,
    psrf_col = None,
    ess_min = 200,
    psrf_max = 1.2,
    bad_sampling_color = "C1",
    ordered_labels = None,
    annotate_true_values = False,
    annotate_stats = True,
    stat_label = None,
    annot_stats_position = (0.02, 0.98),
    cred_level = 0.95,
    height = 4.5,
    scatter_kwargs = {},
    annot_true_vals_kwargs = {},
    annot_stats_kwargs = {},
    col_title_template = "{col_name}",
    row_title_template = "{row_name}",
):
    row_order, col_order = get_grid_orders(
        data_frame,
        row_col,
        column_col,
        ordered_labels,
    )
    cols_to_keep = [
        row_col,
        column_col,
        true_val_col,
        est_col,
        id_col,
    ]
    if ess_col:
        cols_to_keep.append(ess_col)
    if psrf_col:
        cols_to_keep.append(psrf_col)
    if est_lower_col:
        cols_to_keep.append(est_lower_col)
    if est_upper_col:
        cols_to_keep.append(est_upper_col)
    df = data_frame[cols_to_keep].copy()

    df = df.sort_values(
        by = [true_val_col, id_col],
        ascending = [True, True],
    )

    grid = sns.FacetGrid(
        df,
        row = row_col,
        col = column_col,
        margin_titles = True,
        height = height,
        row_order = row_order,
        col_order = col_order,
        sharey = True,
        sharex = True,
    )
    grid.map_dataframe(
        plot_error_scatter,
        true_val_col = true_val_col,
        est_col = est_col,
        est_lower_col = est_lower_col,
        est_upper_col = est_upper_col,
        ess_col = ess_col,
        psrf_col = psrf_col,
        ess_min = ess_min,
        psrf_max = psrf_max,
        bad_sampling_color = bad_sampling_color,
        **scatter_kwargs
    )
    if annotate_stats:
        grid.map_dataframe(
            annotate_scatter,
            x = true_val_col,
            y = est_col,
            y_error_lower = est_lower_col,
            y_error_upper = est_upper_col,
            position = annot_stats_position,
            cred_level = cred_level,
            stat_label = stat_label,
            **annot_stats_kwargs,
        )
    grid.set_ylabels("Error")
    grid.set_xlabels("")
    if annotate_true_values:
        annot_y_position = grid.axes.flat[0].get_ylim()[0]
        grid.map_dataframe(
            annotate_true_values_on_error_scatter,
            true_val_col = true_val_col,
            annot_y_position = annot_y_position,
            **annot_true_vals_kwargs,
        )
        grid.set_xlabels("True value")
    grid.set_titles(
        col_template = col_title_template,
        row_template = row_title_template,
    )
    # grid.figure.subplots_adjust(wspace = 0.05, hspace = 0.05)
    return grid

def process_error_scatter_grid(
    data_frame,
    parameters,
    row_col,
    column_col,
    id_col,
    parameter_root = None,
    use_mean = True,
    use_hpdi = True,
    ess_min = 200,
    psrf_max = 1.2,
    bad_sampling_color = "C1",
    ordered_labels = None,
    annotate_true_values = False,
    annotate_stats = True,
    stat_label = None,
    annot_stats_position = (0.02, 0.98),
    cred_percent = 95,
    height = 4.5,
    scatter_kwargs = {},
    annot_true_vals_kwargs = {},
    annot_stats_kwargs = {},
    col_title_template = "{col_name}",
    row_title_template = "{row_name}",
):
    if not parameters:
        raise Exception(
            "parameters are empty"
        )
    elif len(parameters) > 1:
        if not parameter_root:
            raise Exception(
                "parameter_root is required when processing multiple parameters"
            )
        df = get_stacked_parameter_data_frame(
            data_frame,
            parameters,
            parameter_root,
            extra_cols_to_keep = [row_col, column_col, id_col],
        )
        parameter = parameter_root
    else:
        df = data_frame
        parameter = parameters[0]

    cred_percent = int(cred_percent)
    cred_level = cred_percent / 100.0
    ci_prefix = f"eti_{cred_percent}"
    if use_hpdi:
        ci_prefix = f"hpdi_{cred_percent}"

    # Remove rows for which the parameter was not estimated (standard deviation
    # is zero)
    std_dev_col = f"stddev_{parameter}"
    if std_dev_col in df.columns:
        df = df[df[std_dev_col] > 0.0]
    true_col = f"true_{parameter}"
    true_val_rank_col = f"true_{parameter}_rank"
    est_col = f"median_{parameter}"
    if use_mean:
        est_col = f"mean_{parameter}"
    est_lower_col = None
    est_upper_col = None
    if f"{ci_prefix}_lower_{parameter}" in df.columns:
        est_lower_col = f"{ci_prefix}_lower_{parameter}"
    if f"{ci_prefix}_upper_{parameter}" in df.columns:
        est_upper_col = f"{ci_prefix}_upper_{parameter}"
    ess_col = None
    if f"ess_{parameter}" in df.columns:
        ess_col = f"ess_{parameter}"
    psrf_col = None
    if f"psrf_{parameter}" in df.columns:
        psrf_col = f"psrf_{parameter}"
    grid = None
    if len(df) > 0:
        grid = plot_error_scatter_grid(
            data_frame = df,
            true_val_col = true_col,
            est_col = est_col,
            row_col = row_col,
            column_col = column_col,
            id_col = id_col,
            est_lower_col = est_lower_col,
            est_upper_col = est_upper_col,
            ess_col = ess_col,
            psrf_col = psrf_col,
            ess_min = ess_min,
            psrf_max = psrf_max,
            bad_sampling_color = bad_sampling_color,
            ordered_labels = ordered_labels,
            annotate_true_values = annotate_true_values,
            annotate_stats = annotate_stats,
            stat_label = stat_label,
            annot_stats_position = annot_stats_position,
            cred_level = cred_level,
            height = height,
            scatter_kwargs = scatter_kwargs,
            annot_true_vals_kwargs = annot_true_vals_kwargs,
            annot_stats_kwargs = annot_stats_kwargs,
            col_title_template = col_title_template,
            row_title_template = row_title_template,
        )
    return grid

def plot_violin_grid(
    data,
    value_col,
    plot_col,
    categorical_col,
    spaghettify_col,
    spaghettify = True,
    value_label = None,
    categorical_label = "Model",
    plot_label_template = "Model = {col_name}",
    ordered_labels = None,
    comparisons = None,
    height = 4.5,
    categorical_label_size = None,
    violin_kwargs = {},
    spaghetti_kwargs = {},
):
    plot_order = None
    if ordered_labels:
        plot_labels = data[plot_col].unique()
        cat_labels = data[categorical_col].unique()
        # None (the default order) if no label is listed
        plot_order = [l for l in ordered_labels if l in plot_labels] or None
    grid = sns.FacetGrid(
        data,
        row = None,
        col = plot_col,
        margin_titles = True,
        height = height,
        row_order = None,
        col_order = plot_order,
        sharey = True,
        sharex = True,
    )
    min_max_values = (min(data[value_col]), max(data[value_col]))
    grid.map_dataframe(
        plot_violin,
        value_col = value_col,
        categorical_col = categorical_col,
        spaghettify_col = spaghettify_col,
        spaghettify = spaghettify,
        ordered_labels = ordered_labels,
        comparisons = comparisons,
        min_max_values = min_max_values,
        categorical_label_size = categorical_label_size,
        spaghetti_kwargs = spaghetti_kwargs,
        **violin_kwargs,
    )
    if value_label is not None:
        grid.set_ylabels(value_label)
    if categorical_label is not None:
        grid.set_xlabels(categorical_label)
    if plot_label_template is not None:
        grid.set_titles(
            col_template = plot_label_template,
        )
    # grid.figure.subplots_adjust(wspace = 0.05, hspace = 0.05)
    return grid

def get_bracket_level(end_points, existing_end_points):
    level = 0
    p1, p2 = sorted(end_points)
    for ends in existing_end_points:
        e1, e2 = sorted(ends)
        if max(p1, e1) <= min(p2, e2):
            level += 1
    return level

def plot_violin(
    data,
    value_col,
    categorical_col,
    spaghettify_col,
    spaghettify = True,
    ordered_labels = None,
    comparisons = None,
    min_max_values = None,
    categorical_label_size = None,
    spaghetti_kwargs = {},
    **violin_kwargs,
):
    df = data.copy()
    vio_kwargs = {
        'inner' : 'point',
        # 'inner' : None,
        # Stop the densities at the smallest and largest values
        'cut' : 0,
    }
    vio_kwargs.update(violin_kwargs)
    cat_labels = tuple(df[categorical_col].unique())
    cat_order = sorted(cat_labels)
    if ordered_labels:
        # The default order if no label is listed
        cat_order = [l for l in ordered_labels if l in cat_labels] or cat_order
    vio_kwargs['order'] = cat_order
    ax = sns.violinplot(
        data = df,
        x = categorical_col,
        y = value_col,
        hue = None,
        **vio_kwargs,
    )
    if categorical_label_size is not None:
        ax.tick_params(
            axis = 'x',
            labelsize = categorical_label_size,
        )
    
    x_positions = tuple(range(len(cat_labels)))
    if comparisons:
        if not spaghettify_col:
            sys.stderr.write(
                f"WARNING: Wilcoxon tests between comparisons requested "
                f"without the spaghettify column.\n"
            )
        else:
            bracket_kwargs = {
                'color' : '0.0',
                'marker' : '',
                'linestyle' : '-',
                'linewidth' : 1.0,
                'zorder' : 200,
                'alpha' : 1.0,
            }
            bracket_label_args = {
                'horizontalalignment' : "center",
                'verticalalignment' : "bottom",
                'zorder' : 200,
                'fontsize' : 'small',
            }
            if min_max_values:
                limits = min_max_values
            else:
                limits = (min(df[value_col]), max(df[value_col]))
            bracket_depth = (abs(limits[1] - limits[0]) * 0.01)
            dodge =  (abs(limits[1] - limits[0]) * 0.04)
            bracket_bottom = limits[1] + dodge
            bracket_top = bracket_bottom + bracket_depth
            existing_end_points = []
            highest_label_y = None
            for cat1, cat2 in comparisons:
                if cat1 not in cat_labels:
                    sys.stderr.write(
                        f"WARNING: category '{cat1}' not present; skipping "
                        f"Wilcoxon test of '{cat1}' vs '{cat2}'.\n"
                    )
                    continue
                if cat2 not in cat_labels:
                    sys.stderr.write(
                        f"WARNING: category '{cat2}' not present; skipping "
                        f"Wilcoxon test of '{cat1}' vs '{cat2}'.\n"
                    )
                    continue
                df1 = df[df[categorical_col] == cat1].sort_values(by = spaghettify_col)
                df2 = df[df[categorical_col] == cat2].sort_values(by = spaghettify_col)
                assert tuple(df1[spaghettify_col]) == tuple(df2[spaghettify_col])
                val_diff = df1[value_col].values - df2[value_col].values
                prop_pos = sum(1 for vd in val_diff if vd > 0) / len(val_diff)
                prop_neg = sum(1 for vd in val_diff if vd < 0) / len(val_diff)
                cat1_greater = True
                if prop_neg > prop_pos:
                    cat1_greater = False
                cats_equal = False
                if prop_neg == prop_pos:
                    cats_equal = True
                wtest = st.wilcoxon(val_diff)
                x1 = cat_order.index(cat1)
                x2 = cat_order.index(cat2)
                greater_symbol = ""
                if cats_equal:
                    greater_symbol = "="
                else:
                    if cat1_greater:
                        if x1 < x2:
                            greater_symbol = ">"
                        else:
                            greater_symbol = "<"
                    else:
                        if x1 < x2:
                            greater_symbol = "<"
                        else:
                            greater_symbol = ">"
                level = get_bracket_level((x1, x2), existing_end_points)
                existing_end_points.append((x1, x2))
                level_bump = level * (2.5 * dodge)
                bracket_y_pos = [
                    bracket_bottom + level_bump,
                    bracket_top + level_bump,
                    bracket_top + level_bump,
                    bracket_bottom + level_bump,
                ]
                bracket_x_pos = [x1, x1, x2, x2]
                bracket, = ax.plot(
                    bracket_x_pos,
                    bracket_y_pos,
                )
                plt.setp(
                    bracket,
                    **bracket_kwargs,
                )
                bracket_label_y = bracket_top + level_bump + bracket_depth
                if (highest_label_y is None) or (
                        bracket_label_y > highest_label_y):
                    highest_label_y = bracket_label_y
                bracket_label_x = sum((x1, x2)) / 2.0
                bracket_label = f"{greater_symbol}\n$p = {wtest.pvalue:.2g}$"
                ax.text(
                    bracket_label_x, bracket_label_y,
                    bracket_label,
                    **bracket_label_args,
                )
            if highest_label_y is not None:
                # Make room above the highest bracket for its (two-line)
                # label, which the axes' limits do not include on their own
                label_top = highest_label_y + (3.5 * dodge)
                if label_top > ax.get_ylim()[1]:
                    ax.set_ylim(top = label_top)
    if spaghettify and spaghettify_col:
        spag_kwargs = {
            'color' : '0.7',
            'marker' : '',
            'linestyle' : '-',
            'linewidth' : 1.0,
            'zorder' : 100,
            'alpha' : 0.5,
        }
        spag_kwargs.update(spaghetti_kwargs)

        shared_units = tuple(df[spaghettify_col].unique())
        for u in shared_units:
            sub_df = df[df[spaghettify_col] == u].copy()
            y_positions = []
            for cat in cat_order:
               ss_df = sub_df[sub_df[categorical_col] == cat]
               y_positions.append(ss_df[value_col])
            line, = ax.plot(
                x_positions,
                y_positions,
            )
            plt.setp(
                line,
                **spag_kwargs,
            )

def get_bayes_factor_labels(nevents_table):
    """
    Return labels for the Bayes factors of the numbers of events in
    `nevents_table` (a `posterior.SumcoevolityNeventsTable`): each Bayes
    factor to 3 significant digits, with its annotation ('>' or '<') if it
    has one, and an empty string if it is missing. If there are no prior
    probabilities, every label is "0".
    """
    nevents = nevents_table
    if nevents.no_prior:
        return ["0"] * nevents.number_of_elements
    bfs = []
    for bayes_factor in nevents.bayes_factors:
        if bayes_factor is None:
            bfs.append("")
            continue
        bfs.append("{:.3g}".format(bayes_factor))
    for i, a in enumerate(nevents.bayes_factors_annotations):
        if a:
            bfs[i] = a + bfs[i]
    return bfs

def plot_num_events(
    ax,
    nevents_table,
    x_label = "Number of events",
    y_label = None,
    posterior_color = "0.3",
    prior_color = "0.85",
    bar_width = 0.45,
    bayes_factor_font_size = 8.0,
    full_prob_axis = False,
    add_legend = False,
    legend_in_plot = False,
):
    nevents = nevents_table

    if nevents.no_prior:
        add_legend = False
    bump_bfs = add_legend and legend_in_plot

    if y_label is None:
        y_label = "Probability"
        if nevents.no_prior:
            y_label = "Posterior probability"

    max_prob = max(nevents.posterior_probs)
    prior_probs = [0.0] * nevents.number_of_elements
    bfs = get_bayes_factor_labels(nevents)
    if not nevents.no_prior:
        max_prob = max(nevents.posterior_probs + nevents.prior_probs)
        prior_probs = nevents.prior_probs

    nevents_indices = [float(x) for x in range(nevents.number_of_elements)]
    if nevents.no_prior:
        bar_width *= 2.0

    bars_posterior = ax.bar(
            nevents_indices,
            nevents.posterior_probs,
            bar_width,
            color = posterior_color,
            label = "Posterior")
    if not nevents.no_prior:
        bars_prior = ax.bar(
                [x + bar_width for x in nevents_indices],
                prior_probs,
                bar_width,
                color = prior_color,
                label = "Prior")

    ax.set_xlabel(x_label)
    ax.set_ylabel(y_label)

    x_tick_labels = [str(i + 1) for i in range(nevents.number_of_elements)]
    if nevents.no_prior:
        ax.set_ylabel("Posterior probability")
        ax.set_xticks(
                nevents_indices,
                x_tick_labels
                )
        if full_prob_axis:
            ax.set_ylim(0.0, 1.0)
    else:
        y_min, y_max = ax.get_ylim()
        y_max *= 1.08
        if legend_in_plot:
            y_max *= 1.1
        if full_prob_axis:
            y_min = 0.0
            if y_max < 1.0:
                y_max = 1.0
        ax.set_ylim(y_min, y_max)
        bar_midpoints = [x + (bar_width / 2.0) for x in nevents_indices]
        ax.set_xticks(
                bar_midpoints,
                x_tick_labels
                )
        for i, x in enumerate(bar_midpoints):
            upper_loc = 0.99
            lower_loc = 0.94
            if bump_bfs:
                upper_loc = 0.89
                lower_loc = 0.84
            bf = bfs[i]
            y = y_max * upper_loc
            if ((i + 1) % 2) == 0:
                y = y_max * lower_loc
            ax.text(x, y, bf,
                    horizontalalignment = "center",
                    verticalalignment = "top",
                    size = bayes_factor_font_size,
                    zorder = 300)

    if add_legend:
        loc = 'lower center'
        if legend_in_plot:
            loc = 'upper center'
        ax.legend(loc=loc, bbox_to_anchor=(0.5, 1.0), ncol=2)
    else:
        l = ax.legend()
        if l:
            l.remove()
    return prior_probs, bfs

def plot_num_events_with_bf(
    ax,
    nevents_table,
    x_label = "Number of events",
    left_y_label = None,
    right_y_label = None,
    posterior_color = "0.3",
    prior_color = "0.85",
    bf_marker = "o",
    bf_markersize = 4,
    bf_markerfacecolor = "none",
    bf_markeredgecolor = "black",
    bf_markeredgewidth = 1.0,
    bf_label = "Bayes factor",
    bar_width = 0.45,
    full_prob_axis = False,
    add_legend = False,
    legend_in_plot = False,
):
    nevents = nevents_table
    if nevents.no_prior:
        add_legend = False

    if left_y_label is None:
        left_y_label = "Probability"
        if nevents.no_prior:
            left_y_label = "Posterior probability"

    if right_y_label is None:
        if not nevents.no_prior:
            right_y_label = "Bayes factor"

    nevents_indices = [float(x) for x in range(nevents.number_of_elements)]
    max_prob = max(nevents.posterior_probs)
    prior_probs = [0.0] * nevents.number_of_elements
    bfs = []
    bf_nevent_indices= []
    if not nevents.no_prior:
        max_prob = max(nevents.posterior_probs + nevents.prior_probs)
        prior_probs = nevents.prior_probs
        for i, bayes_factor in enumerate(nevents.bayes_factors):
            if bayes_factor is None:
                continue
            bf_annot = nevents.bayes_factors_annotations[i]
            if bf_annot:
                continue
            bfs.append(bayes_factor)
            bf_nevent_indices.append(i)

    if nevents.no_prior:
        bar_width *= 2.0

    bars_posterior = ax.bar(
            nevents_indices,
            nevents.posterior_probs,
            bar_width,
            color = posterior_color,
            label = "Posterior")
    if not nevents.no_prior:
        bars_prior = ax.bar(
                [x + bar_width for x in nevents_indices],
                prior_probs,
                bar_width,
                color = prior_color,
                label = "Prior")

    ax.set_xlabel(x_label)
    ax.set_ylabel(left_y_label)

    x_tick_labels = [str(i + 1) for i in range(nevents.number_of_elements)]
    if nevents.no_prior:
        ax.set_xticks(
                nevents_indices,
                x_tick_labels
                )
        if full_prob_axis:
            ax.set_ylim(0.0, 1.0)
    else:
        y_min, y_max = ax.get_ylim()
        if legend_in_plot:
            y_max *= 1.1
        if full_prob_axis:
            y_min = 0.0
            if y_max < 1.0:
                y_max = 1.0
        ax.set_ylim(y_min, y_max)
        bar_midpoints = [x + (bar_width / 2.0) for x in nevents_indices]
        ax.set_xticks(
                bar_midpoints,
                x_tick_labels
                )
        twin_ax = ax.twinx()
        twin_ax.set_ylabel(right_y_label)
        bf_x = [bar_midpoints[i] for i in bf_nevent_indices]
        line, = twin_ax.plot(
            bf_x,
            bfs,
            linestyle = '',
            marker = bf_marker,
            markersize = bf_markersize,
            markerfacecolor = bf_markerfacecolor,
            markeredgecolor = bf_markeredgecolor,
            markeredgewidth = bf_markeredgewidth,
        )
        if bf_label:
            line.set_label(bf_label)

    if add_legend:
        loc = 'lower center'
        if legend_in_plot:
            loc = 'upper center'
        ax.legend(loc=loc, bbox_to_anchor=(0.5, 1.0), ncol=2)
    else:
        l = ax.legend()
        if l:
            l.remove()
    return twin_ax

def plot_comparison_times(
    ax,
    posterior_sample,
    label_map = {},
    x_label = None,
    y_label = None,
    comparisons_to_ignore = [],
    include_map_model = False,
    colors = None,
    x_limits = None,
    include_zero = False,
):
    posterior = posterior_sample
    labels, heights = posterior.get_labels_and_heights(
        label_map = label_map,
        comparisons_to_ignore = comparisons_to_ignore,
        include_model_indices = include_map_model,
    )

    if colors and (len(colors) != len(labels)):
        raise Exception(
                "\nError: The number of colors ({0}) does not match the\n"
                "number of comparisons ({1})".format(
                        len(colors),
                        len(labels)))

    positions = range(1, len(heights) + 1)
    v = ax.violinplot(heights,
            positions = positions,
            orientation = "horizontal",
            widths = 0.9,
            showmeans = False,
            showextrema = False,
            showmedians = False,
            points = 100,
            bw_method = None,
            )

    if not colors:
        colors = ["gray"] * len(labels)
    for i in range(len(v["bodies"])):
        v["bodies"][i].set_alpha(1)
        v["bodies"][i].set_facecolor(colors[i])
        v["bodies"][i].set_edgecolor(colors[i])

    means = []
    ci_lower = []
    ci_upper = []
    for sample in heights:
        summary = pycoevolity.stats.get_summary(sample)
        means.append(summary["mean"])
        ci_lower.append(summary["qi_95"][0])
        ci_upper.append(summary["qi_95"][1])
    ax.hlines(positions, ci_lower, ci_upper,
            colors = "black",
            linestyle = "solid",
            zorder = 100)
    ax.scatter(ci_lower, positions,
            marker = "|",
            color = "black",
            s = 120,
            zorder = 200,
            )
    ax.scatter(ci_upper, positions,
            marker = "|",
            color = "black",
            s = 120,
            zorder = 200,
            )
    ax.scatter(means, positions,
            marker = ".",
            color = "white",
            s = 50,
            zorder = 300,
            )

    if x_limits:
        xlims = sorted(x_limits)
        ax.set_xlim(xlims[0], xlims[1])
    elif include_zero:
        xlims = list(ax.get_xlim())
        xlims[0] = 0.0
        ax.set_xlim(xlims[0], xlims[1])

    ax.yaxis.set_ticks(range(1, len(labels) + 1))
    ytick_labels = [item for item in ax.get_yticklabels()]
    assert(len(ytick_labels) == len(labels))
    for i in range(len(ytick_labels)):
        ytick_labels[i].set_text(labels[i])
    ax.set_yticklabels(ytick_labels)

    if not x_label is None:
        ax.set_xlabel(x_label)
    if not y_label is None:
        ax.set_ylabel(y_label)



def _gaussian_kde(grid, samples, bandwidth, chunk_size = 10000):
    """
    Return the Gaussian kernel density estimate of `samples` (with
    `bandwidth`) at each point of `grid`, computed exactly. Samples are
    processed in chunks to limit memory use.
    """
    grid = np.asarray(grid, dtype = float)
    samples = np.asarray(samples, dtype = float)
    totals = np.zeros(len(grid))
    for start in range(0, len(samples), chunk_size):
        chunk = samples[start:start + chunk_size]
        z = (grid[:, np.newaxis] - chunk[np.newaxis, :]) / bandwidth
        totals += np.exp(-0.5 * z * z).sum(axis = 1)
    return totals / (len(samples) * bandwidth * math.sqrt(2.0 * math.pi))

def get_ridge_densities(samples,
        n = 512,
        x_range = None,
        rel_min_height = 0.001):
    """
    Return the grid and the kernel density estimates for a ridge plot, as
    computed by ggplot2's stat_density and ggridges' geom_density_ridges.

    Every density is evaluated on one grid of `n` evenly spaced points
    spanning the range of all `samples` combined; `x_range` (a pair of
    values) widens the grid to include its values. Each density uses a
    Gaussian kernel with the bandwidth from `stats.bw_nrd0` for its own
    sample.

    Points where a density is below `rel_min_height` times the maximum
    density of all of the samples are set to NaN.

    Returns a tuple: the grid (a numpy array) and a list of densities (numpy
    arrays), one per sample.
    """
    arrays = [np.asarray(s, dtype = float) for s in samples]
    if not arrays:
        raise pycoevolity.errors.ArgumentError(
                "No samples were given for the ridge plot")
    bandwidths = [pycoevolity.stats.bw_nrd0(a) for a in arrays]
    lower = min(a.min() for a in arrays)
    upper = max(a.max() for a in arrays)
    if x_range is not None:
        lower = min(lower, min(x_range))
        upper = max(upper, max(x_range))
    grid = np.linspace(lower, upper, n)
    densities = [_gaussian_kde(grid, a, bw)
            for a, bw in zip(arrays, bandwidths)]
    max_density = max(d.max() for d in densities)
    min_height = rel_min_height * max_density
    for d in densities:
        d[d < min_height] = np.nan
    return grid, densities

def plot_ridges(
    ax,
    labels,
    samples,
    scale = 8,
    rel_min_height = 0.001,
    colors = None,
    x_limits = None,
    include_zero = False,
    x_label = None,
    y_label = None,
    n = 512,
    max_x_ticks = 5,
):
    """
    Plot a ridgeline plot of the kernel densities of `samples` on `ax`, in the
    style of ggridges' geom_density_ridges(stat = "density").

    The first sample is in the top row. The tallest ridge is `scale` rows
    tall, and the rest are scaled to match it. Densities are computed by
    `get_ridge_densities` with `n` and `rel_min_height`; the grid includes
    `x_limits` (or zero, if `include_zero` is true).

    `x_limits` (a pair of values) sets the limits of the x axis (it does not
    remove samples). Otherwise, the axis spans the grid plus 5% on each side,
    starting at zero if `include_zero` is true.

    The x axis has at most `max_x_ticks` intervals between ticks (about
    that many ticks) at round values.

    Returns a list with a (fill, line) tuple for each ridge, in the order of
    `labels`.
    """
    if len(labels) != len(samples):
        raise pycoevolity.errors.ArgumentError(
                "The number of labels ({0}) does not match the number of "
                "samples ({1})".format(len(labels), len(samples)))
    if colors and (len(colors) != len(labels)):
        raise pycoevolity.errors.ArgumentError(
                "The number of colors ({0}) does not match the number of "
                "ridges ({1})".format(len(colors), len(labels)))
    if not colors:
        colors = ["0.7"] * len(labels)

    x_range = None
    if x_limits:
        x_range = tuple(x_limits)
    elif include_zero:
        x_range = (0.0, 0.0)
    grid, densities = get_ridge_densities(samples,
            n = n,
            x_range = x_range,
            rel_min_height = rel_min_height)
    max_density = max(np.nanmax(d) for d in densities)

    # ggplot2 line widths are in units of about 0.75 points.
    line_width = 0.5 * (72.27 / 25.4) * 0.75
    number_of_rows = len(labels)
    ridges = []
    top = number_of_rows - 1.0
    for i, d in enumerate(densities):
        baseline = float(number_of_rows - 1 - i)
        y = baseline + (d / max_density * scale)
        # Lower rows are drawn in front of higher ones, and each ridge's line
        # is in front of its own fill.
        fill = ax.fill_between(grid, baseline, y,
                facecolor = colors[i],
                edgecolor = "none",
                linewidth = 0.0,
                zorder = 2 + (2 * i))
        line, = ax.plot(grid, y,
                color = "black",
                linewidth = line_width,
                solid_capstyle = "butt",
                zorder = 3 + (2 * i))
        ridges.append((fill, line))
        top = max(top, np.nanmax(y))

    if x_limits:
        ax.set_xlim(*sorted(x_limits))
    else:
        lower = grid[0]
        upper = grid[-1]
        padding = 0.05 * (upper - lower)
        if padding <= 0.0:
            padding = 0.5
        lower -= padding
        upper += padding
        if include_zero:
            lower = 0.0
        ax.set_xlim(lower, upper)
    y_padding = 0.01 * top
    ax.set_ylim(-y_padding, top + y_padding)

    # About 5 x-axis ticks at round values, like ggplot2; the default number
    # of ticks makes long labels (e.g., 0.0005) overlap.
    ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(
            nbins = max_x_ticks,
            steps = [1, 2, 2.5, 5, 10]))

    positions = [float(number_of_rows - 1 - i) for i in range(number_of_rows)]
    ax.set_yticks(positions)
    ax.set_yticklabels(labels)
    for t in ax.get_yticklabels():
        t.set_verticalalignment("bottom")

    # Mimic ggplot2's theme_minimal
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.tick_params(length = 0)
    ax.grid(True, color = "0.92", linewidth = 0.8)
    ax.set_axisbelow(True)

    if not x_label is None:
        ax.set_xlabel(x_label)
    if not y_label is None:
        ax.set_ylabel(y_label)
    return ridges

def plot_population_sizes(
    ax,
    posterior_sample,
    label_map = {},
    x_label = None,
    y_label = None,
    populations_to_ignore = [],
    relative = False,
    x_limits = None,
):
    """
    Plot violin plots of the population sizes in `posterior_sample` on `ax`,
    with the mean (white dot) and 95% equal-tailed interval (black line) of
    each. If `relative` is true, plot the sizes of the ancestral populations
    relative to the mean size of their descendants.
    """
    posterior = posterior_sample
    if relative:
        labels, sizes = posterior.get_labels_and_relative_sizes(
                label_map = label_map,
                populations_to_ignore = populations_to_ignore)
    else:
        labels, sizes = posterior.get_labels_and_sizes(
                label_map = label_map,
                populations_to_ignore = populations_to_ignore)

    positions = range(1, len(sizes) + 1)
    v = ax.violinplot(sizes,
            positions = positions,
            orientation = "horizontal",
            widths = 0.9,
            showmeans = False,
            showextrema = False,
            showmedians = False,
            points = 100,
            bw_method = None,
            )

    colors = ["gray"] * len(labels)
    for i in range(len(v["bodies"])):
        v["bodies"][i].set_alpha(1)
        v["bodies"][i].set_facecolor(colors[i])
        v["bodies"][i].set_edgecolor(colors[i])

    means = []
    ci_lower = []
    ci_upper = []
    for sample in sizes:
        summary = pycoevolity.stats.get_summary(sample)
        means.append(summary["mean"])
        ci_lower.append(summary["qi_95"][0])
        ci_upper.append(summary["qi_95"][1])
    ax.hlines(positions, ci_lower, ci_upper,
            colors = "black",
            linestyle = "solid",
            zorder = 100)
    ax.scatter(ci_lower, positions,
            marker = "|",
            color = "black",
            s = 120,
            zorder = 200,
            )
    ax.scatter(ci_upper, positions,
            marker = "|",
            color = "black",
            s = 120,
            zorder = 200,
            )
    ax.scatter(means, positions,
            marker = ".",
            color = "white",
            s = 50,
            zorder = 300,
            )

    if x_limits:
        xlims = sorted(x_limits)
        ax.set_xlim(xlims[0], xlims[1])

    ax.yaxis.set_ticks(list(positions))
    ax.set_yticklabels(labels)

    if not x_label is None:
        ax.set_xlabel(x_label)
    if not y_label is None:
        ax.set_ylabel(y_label)
