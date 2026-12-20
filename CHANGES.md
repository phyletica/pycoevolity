Version 0.6 (in development)
============================

Changes
-------

-   Adding a documentation website (source in `docs/`, built with Quarto),
    with a command reference for every tool.
-   Adding a documentation page on converting the NEXUS alignments written
    by `loci2nex`, `fastas2nex`, and `msb2nex` to ecoevolity's YAML data
    format with ecoevolity's `nex2yml`.
-   Adding a description of each command-line tool to its `--help` output,
    and fixing typos in the help text.
-   Adding pyco-compare-partitions command-line tool to compare set
    partitions of the same elements.
    -   For each pair of partitions (or each partition versus a reference
        partition), reports the partition distance, variation of information
        (VI), normalized VI, and adjusted Rand index.
    -   Partitions can be given inline as comma-separated subset labels
        (e.g., `0,0,1,1`) or as columns of a (tab-delimited by default)
        table with `--table`.
-   Adding command-line tools for running and summarizing simulation-based
    analyses with ecoevolity:
    -   `pyco-eco-prep-sims`: simulates data sets with simcoevolity for a
        simulation study defined by a YAML study file, and writes a JSON
        simulation-data file that records the study's settings, the
        simulations, and the analyses to run on them. The study file lists
        the simulations (each with a name, an optional label, an ecoevolity
        config, and simcoevolity options: `singleton_sample_probability`,
        `locus_size`, `max_one_variable_site_per_locus`, `charsets`,
        `nexus`, and the `relax_*` options) and the analyses (each with a
        name, an optional label, an ecoevolity config, and the data to
        analyze), and sets the number of chains per analysis and the
        burn-in; every analysis is run on every simulated data set. An
        analysis's `data` is `as_simulated` (the default; the simulated
        data as they are), `one_snp_per_locus` (a copy of each simulated
        NEXUS file with one randomly chosen variable site per locus, shared
        by every such analysis of a data set and chosen with a seed recorded
        in the JSON file, analyzed with `constant_sites_removed: true`), or
        `variable_sites_only` (the simulated data analyzed with
        `constant_sites_removed: true`, so ecoevolity removes the constant
        sites and corrects for doing so); for example, to compare analyzing
        all the sites of linked loci with analyzing one SNP per locus. The
        study file is checked before anything is simulated (unknown keys,
        types, unique names and labels, existing configs, simcoevolity
        options that cannot be used with configs that remove constant sites,
        `one_snp_per_locus` analyses with simulations that do not simulate
        loci in NEXUS files, and analyses that are identical for every
        simulation), a warning is printed when a `variable_sites_only`
        analysis is the same as an `as_simulated` one for a simulation
        (whose config removes constant sites from every comparison), and its
        format is described on the documentation website. The configs' data files can be YAML
        allele-count files or NEXUS alignments, and the comparisons of the
        analyses' configs are matched to those of the simulations' configs
        by their population labels (as reported by `ecoevolity --dry-run`,
        which also checks the configs and data before anything is
        simulated), so configs can list their comparisons in any order.
        `--append-to` adds simulations to an existing study using the
        settings recorded in the JSON file (the study file is not needed).
        If simulating fails, the files it wrote are removed and the JSON
        file is not changed.
    -   `pyco-eco-analyze-sims`: runs ecoevolity MCMC chains on the simulated
        data sets in parallel, with a per-chain timeout (0 means none) and
        retries. Ctrl-C (or SIGTERM) stops it promptly, killing the running
        chains and recording the ones that finished in the JSON file, so a
        rerun only runs the rest. The JSON file is written atomically. The
        chains of `variable_sites_only` analyses are run with
        `--relax-constant-sites`. The
        numbers of variable sites of each analysis of a simulated data set
        are recorded with the population labels of their comparisons.
    -   `pyco-eco-sum-sims`: summarizes the results into a
        `results-summary.tsv.gz` table with one row per analysis of each
        simulated data set, whose `simulation` and `analysis` columns hold
        the labels of the simulations and analyses from the study file, with
        options for the credible-interval percentage (`--cred-interval`), the
        model distance (partition distance, VI, or ARI), and event times in
        coalescent units. The table includes the numbers of models and
        numbers of events tied for the highest posterior probability
        (`number_of_map_models`, `number_of_map_num_events`).
    -   `pyco-eco-viz-sims`: plots grids of true versus estimated values,
        number-of-events results, and violin plots from the summary table
        (with a row per simulation and a column per analysis, ordered and
        compared by their labels), with options for highlighting poor MCMC
        mixing (PSRF and ESS), showing the counts in the cells of the
        number-of-events heat maps (`--heatmap-counts`), and styling plots.
        Plots are written to `-o`/`--output-dir` (by default, the directory
        of the summary table). A label given to `--order` that is not a
        simulation or analysis label is an error that lists the labels; if
        only analyses (or only simulations) are listed, the others keep their
        default order. So is a label given to `-c`/`--comparison` that is not
        an analysis label.
    -   These tools report errors the user can fix (e.g., an invalid study
        file, a reused seed, or an existing simulation-data file) as an
        `ERROR:` message, and exit with status 1, instead of showing a
        traceback.
    -   These tools report the paths they write as they were given (relative
        paths stay relative), and the ecoevolity programs they use as the
        directory given with `-e/--ecoevolity-dir` or as found on the PATH.
    -   `pyco-eco-vet-prior`: samples from the prior with ecoevolity and plots
        the samples against the expected prior distributions (CDF, Q-Q, and
        number-of-events plots) to check prior sampling. Priors it cannot
        sample (e.g., a gamma prior given with `prior_mean_number_of_events`)
        are skipped with a warning. The `--relax-constant-sites`,
        `--relax-missing-sites`, and `--relax-triallelic-sites` options are
        passed to ecoevolity (which reads the data even when sampling from
        the prior).
-   Adding `--plot-ext` option to `pyco-sumtimes`, `pyco-sumsizes`, and
    `pyco-sumevents` to choose the format of the plot (e.g., pdf, svg, png).
    The plotting code of these tools moved to the new `pycoevolity.plotting`
    module.
-   `pyco-sumtimes` and `pyco-sumsizes` now make their ridge plots with
    matplotlib (`plotting.plot_ridges`), so R is no longer needed. The
    plots mimic the ggridges plots the tools used to make with R (kernel
    densities with R's default bandwidth, `stats.bw_nrd0`). Samples
    outside `--x-limits` are no longer dropped before the densities are
    estimated.
-   The `--use-r` option of `pyco-sumtimes`, `pyco-sumsizes`, and
    `pyco-sumevents` now writes an R script (ggplot2) that makes the plot,
    without running it; run the script with Rscript to make the plot. The
    script saves one plot in the `--plot-ext` format (rather than PDF, PNG,
    and SVG). `--use-r` cannot be used with `--violin`.
-   `pyco-sumevents` no longer falls back to R when matplotlib cannot be
    imported (matplotlib is now required).
-   Adding options to `loci2nex` and `loci2phy`:
    -   `--charpartition` adds a CHARPARTITION of loci to NEXUS output.
    -   `--removal-missing-proportion` removes individuals whose proportion of
        missing data is at or above the given value for every locus (applied
        after `--split` or `--subsample`).
-   When parsing ipyrad `.loci` files, columns that are missing in every
    sequence of a locus (e.g., the `NNNN` that ipyrad inserts between the
    reads of paired-end loci) are now removed.
-   Removing the `pyco-sumsims` command (its entry point is commented out in
    `pyproject.toml`); use the new `pyco-eco-*-sims` tools instead.
-   Adding variation of information (VI) and adjusted Rand index (ARI)
    partition comparisons to `pycoevolity.partition` and to the posterior
    model summaries in `pycoevolity.posterior`.
-   Adding a `step` (thinning) option to `PosteriorSample`,
    `PosteriorSummary`, and the spreadsheet parsing functions.
-   `stats.get_summary` now takes an `interval_percent` argument (default
    95); the interval keys are named accordingly (e.g., `hpdi_90`, `qi_90`).
    `stats.quantile_95` is replaced by `stats.get_et_interval` and
    `stats.get_et_interval_95`.
-   Event times in coalescent units (`PosteriorSample` with
    `include_time_in_coal_units = True`) are now scaled by the mean of the
    sizes of the descendant populations of each comparison, rather than the
    size of the first population only.
-   Adding new library modules `ecoevolity`, `ecoevolity_config`, `sim_study`,
    `sim_nexus`, `plotting`, `interop`, `rng_utils`, and `math_utils`, and
    new argparse validators and help formatters to `argparse_utils`.
-   New package dependencies: matplotlib (>= 3.10), numpy, scipy, seaborn,
    scikit-learn, pandas, and pyyaml.
-   Python 3.11 or newer is now required (scipy >= 1.16 requires it).
-   Faster parsing of loci and FASTA data (by `loci2nex`, `loci2phy`,
    `fastas2nex`, and `fastas2phy`), and faster writing when subsampling or
    splitting large numbers of loci.

Bug fixes
---------

-   Fixing quadratic run time of `SetPartition.check_validity`, which made
    validating large partitions very slow (about 30 seconds for 50,000
    elements).
-   Fixing the error message in `Subset._set_value`, which referred to an
    undefined variable and so raised a `NameError` instead of reporting the
    invalid value.
-   Fixing `pyproject.toml` to include the subpackages (`pycoevolity.cli`
    and `pycoevolity.test`) and the test data files. They were only being
    included in builds made from a git repository (via setuptools_scm); a
    build from a source tree without git history omitted them, breaking the
    command-line tools and the tests.
-   Fixing `Loci.split_loci` (the `--split` option of `loci2nex`,
    `loci2phy`, `fastas2nex`, and `fastas2phy`), which always failed with a
    `NameError`.
-   Fixing an `IndexError` when removing triallelic sites and converting to
    binary characters together, which happened whenever a locus had a
    triallelic site.
-   Fixing temp locus files being deleted while a copy of the loci (e.g., one
    of the two halves made by `--split`) was still using them.
-   Sampling loci with replacement now writes repeated loci (a bootstrap
    sample): `loci2dppmsbayes --with-replacement` previously wrote each drawn
    locus only once, and `fastas2fastas` failed when a locus was drawn twice
    (repeated files are named `<name>-copy2.fasta`, ...).
-   Fixing `loci2dppmsbayes`, which always failed with a `NameError`
    (`make_directory` was not imported).
-   Adding the missing `--with-replacement` option to `fastas2fastas`; using
    `--number-of-loci` previously always failed with an `AttributeError`.
-   Loci left with no sites (all columns missing, or all triallelic with
    `--remove-triallelic-sites`) made writing alignments fail with a
    `ValueError`, and loci left with no sequences after `--sample-to-delete`
    made parsing fail with an `IndexError`. Such loci are now skipped, and
    the number skipped is reported.
-   FASTA files written by `loci2dppmsbayes` now list sequences in a
    reproducible (sorted) order within each population.
-   Fixing an assertion in `PosteriorSample` that checked the number of
    populations of each comparison (it was always true).
-   `pyco-sumsizes` ignored `--ignore` when plotting with R (previously the
    default).
-   In the R script of `pyco-sumevents`, the Bayes factor labels were
    sized in millimeters rather than points (`--bf-font-size 8` made 8 mm
    labels).
-   A burn-in that removes every sample of a log now gives a clear error
    (`NoSamplesError`, naming the files and the burn-in) instead of a bare
    `StopIteration` from the spreadsheet parsing functions (e.g., in
    `pyco-sumtimes` and `pyco-sumsizes`). `pyco-eco-sum-sims` checks each
    state log first and reports a log that the burn-in (set with
    `-b/--burnin` of `pyco-eco-prep-sims`) leaves with fewer than the 2
    samples needed to summarize it.


Version 0.5
===========

Changes
-------

-   Adding pyco-sumloci command-line tool to summarize locus overlap among
    samples.
-   Adding several tests of old and new functionality.


Version 0.4.1
=============

Bug fixes
---------

-   Adding tests and fixing bugs in parsing and converting sequence files
    introduced in Version 0.3.1. 
    -   All of these bugs caused crashes (not incorrect output).


Version 0.4
===========

Changes
-------

-   Updating package management from setup.py to pyproject.toml


Version 0.3.1
=============

Bug fixes
---------

-   Lower case nucleotide character codes were causing errors. Fixing that bug
    to accommodate lower case character codes.

Changes
-------

-   Adding option to treat "N" characters as missing data.


Version 0.3.0
=============

Changes
-------

-   Adding pyco-multi-sumevents CLI tool, which allows for plotting multiple
    nevents probability results for easy comparison.

-   Fixing issues with pyco-sumevents CLI where command line args were being
    ignored.


Version 0.2.13
==============

Changes
-------

-   Updating SumcoevolityNeventsTable to be more flexible when parsing output
    file from sumceovolity.


Version 0.2.12
==============

Changes
-------

-   Updating sumevents CLI tool. Adding '--legend-in-plot' and
    '--full-prob-axis' command line options.  The former puts the
    prior/posterior legend inside the plot box and the latter forces the full
    probability (y) axis of 0--1.


Version 0.2.11
==============

Changes
-------
-   Adding command-line tool ``msb2nex`` (and supporting code in ``parsing.py``
    module) for converting msbayes-formatted configs and data to
    ecoevolity-formatted configs and data.


Version 0.2.10
==============

Changes
-------
-   Removing matplotlib dependencies on Latex.


Version 0.2.9
=============

Changes
-------
-   Adding option to command-line tools ``loci2nex`` and ``loci2phy`` to
    randomly subsample loci.


Version 0.2.8
=============

Bug fixes
---------
-   Fixing issue with pyco-sumevents where it would crash if any Bayes factors
    were "NA".


Version 0.2.7
=============

Changes
-------
-   Adding option to command-line tools ``loci2nex`` and ``loci2phy`` to
    convert names of sequence label. A CSV file can now be provided with the
    current seq labels in the first colum and the desired labels in the second.


Version 0.2.6
=============

Changes
-------
-   Adding pyco-dummy-data command-line tool for generating dummy biallelic
    data in YAML format. Such files are often useful as templates for running
    simulations with simcoevolity.


Version 0.2.5
=============

Changes
-------
-   Updating pyco-sumsims to allow mutlple summary-table files to plot from.
-   Updating pyco-sumevents to plot via matplotlib by default; can still choose
    to use R.
-   Updating posterior classes to summarize model distances (set-partitions
    distances); this uses the Hungarian (Munkres) algorithm via the Munkres
    package.
-   Updating logic in setup script to be more robust/portable.


Version 0.2.4
=============

Changes
-------
-   Fixing highlighting bug in plots of sumsims tool (highlighting estimates
    with poor ESS values, rather than good).


Version 0.2.3
=============

Changes
-------
-   Updating sumsims tool to make plotting more robust across matplotlib
    environments.
-   Adding option to plot directly from previous summary table produced by
    sumsims.


Version 0.2.2
=============

Changes
-------
-   Updating sumsims tool to avoid LaTeX dependencies.


Version 0.2.1
=============

Changes
-------
-   Updating sumsims tool to specify a backend for matplotlib (mpl.use("agg")).
    This should avoid the invalid DISPLAY environmental variable RuntimeError
    on some systems.


Version 0.2.0
=============

Changes
-------
-   Adding sumsims CLI tool for summarizing and plotting results of ecoevolity
    analyses on datasets simulated with simcoevolity.

-   Adding formatting options to CLI plotting tools for greater control over
    output plots.

-   Adding option to output violin plots for sumsizes and sumtimes tools.

-   Adding option to plotting tools to ignore (i.e., do not plot) specified
    comparisons.

-   Adding option to PosteriorSample class to store event times in coalescent
    units.

-   Posterior classes updated to keep track of models and number of events
    separately for divergence and demographic comparisons.

-   Adding option to randomly split loci from one dataset into two datasets.
    This option is offered by CLI tools for converting pyrad loci file or fasta
    files to a nexus or phylip alignment.


Version 0.1.2
=============

Changes
-------

-   Adding CLI option to specify colors for plotting the comparison of
    divergence-time densities.

-   Adding '--charsets' option to include include a 'sets' block that defines
    locus boundaries in output nexus files.

-   Adding CLI tools for converting fasta files (rather than just .loci files
    from iPyrad). There is now a fastas2alignment tool, which converts a bunch
    of fastas into a concatenated nexus or phylip file, and a fastas2 fastas
    tool which 'normalizes' a bunch of fasta files such that they all have the
    same set of sequences.


Version 0.1.1
=============

Changes
-------
-   Adding CLI tool for converting iPyrad loci files into input files for
    PyMsBayes.


Version 0.1.0
=============

-   Initial release.
