#! /usr/bin/env python

"""
CLI program for calculating distances between set partitions.
"""

import sys
import argparse
import logging

import pycoevolity
from pycoevolity import errors
from pycoevolity import partition

_LOG = logging.getLogger(__name__)


_DESCRIPTION = """\
Compare two or more set partitions of the same elements.

For each pair of partitions, report the partition distance, variation of
information (VI), normalized VI, and/or adjusted Rand index (ARI). By
default, all pairs of partitions are compared and all four statistics are
reported. Results are written to standard output as a tab-delimited table.

Partitions can be given in one of two ways:

1.  Inline, as comma-separated subset labels, one label per element. The
    partitions are named 1, 2, ... in the order given. E.g.:

        pyco-partition-distance 0,0,1,1 A,B,A,C

2.  As a table with the --table option. E.g.:

        pyco-partition-distance --table partitions.txt

    The table is tab-delimited by default (see --sep). The first line is a
    header. The first column contains element names (its header is
    ignored), and each remaining column contains a partition named by its
    header. E.g. (with tabs between fields):

        # Comments and blank lines are ignored
        element   true   estimated
        a         0      0
        b         0      1
        c         1      1

Subset labels are arbitrary strings; they are compared exactly after
stripping surrounding whitespace (e.g., "01" and "1" are different labels,
as are "a" and "A"). Only the grouping of elements matters, not the labels
themselves; e.g., 0,0,1 and B,B,A are identical partitions.

Statistics:

partition_distance
    The minimum number of elements that must be moved between subsets to
    make the two partitions identical (also called the transfer distance),
    computed via the assignment problem using the Hungarian algorithm
    [Gusfield 2002; Konovalov et al. 2005; Charon et al. 2006].
vi_distance
    The variation of information, in nats (i.e., using natural logarithms)
    [Meilă 2003].
normalized_vi_distance
    The variation of information divided by ln(n), where n is the number of
    elements, which ranges from 0 to 1 [Meilă 2007].
adjusted_rand_index
    The adjusted Rand index [Hubert & Arabie 1985]. This is a measure of
    similarity, not a distance: it is 1 for identical partitions, about 0
    for agreement expected by chance, and can be negative.
"""

_EPILOG = """\
References:

Charon, I., Denœud, L., Guénoche, A. & Hudry, O. (2006). Maximum transfer
    distance between partitions. Journal of Classification 23(1):103–121.
    doi:10.1007/s00357-006-0006-2
Gusfield, D. (2002). Partition-distance: A problem and class of perfect
    graphs arising in clustering. Information Processing Letters
    82(3):159–164. doi:10.1016/S0020-0190(01)00263-0
Hubert, L. & Arabie, P. (1985). Comparing partitions. Journal of
    Classification 2(1):193–218. doi:10.1007/BF01908075
Konovalov, D. A., Litow, B. & Bajema, N. (2005). Partition-distance via the
    assignment problem. Bioinformatics 21(10):2463–2468.
    doi:10.1093/bioinformatics/bti373
Meilă, M. (2003). Comparing clusterings by the variation of information. In
    B. Schölkopf & M. K. Warmuth (eds.), Learning Theory and Kernel
    Machines, Lecture Notes in Computer Science 2777, pp. 173–187.
    Springer. doi:10.1007/978-3-540-45167-9_14
Meilă, M. (2007). Comparing clusterings—an information based distance.
    Journal of Multivariate Analysis 98(5):873–895.
    doi:10.1016/j.jmva.2006.11.013
"""

# Maps each statistic flag (argparse dest) to the statistic it selects.
_STATISTIC_FLAGS = (
    ("pd", "partition_distance"),
    ("vi", "vi_distance"),
    ("nvi", "normalized_vi_distance"),
    ("ari", "adjusted_rand_index"),
)


def format_value(value):
    if isinstance(value, int):
        return str(value)
    return repr(float(value))


def main(argv = None):
    pycoevolity.write_splash(sys.stderr)
    parser = argparse.ArgumentParser(
            prog = "pyco-partition-distance",
            description = _DESCRIPTION,
            epilog = _EPILOG,
            formatter_class = argparse.RawDescriptionHelpFormatter)

    parser.add_argument('partitions',
            metavar = 'PARTITION',
            nargs = '*',
            type = str,
            help = ('Partitions given as comma-separated subset labels '
                    '(e.g., 0,0,1,1 or A,A,B,C). Cannot be used with '
                    '--table.'))
    parser.add_argument('--table',
            metavar = 'PATH',
            type = pycoevolity.argparse_utils.arg_is_file,
            help = ('Path to a table of partitions (tab-delimited by '
                    'default). The first column contains element names, and '
                    'each remaining column contains a partition named by '
                    'its header.'))
    parser.add_argument('--sep',
            metavar = 'SEP',
            type = str,
            default = None,
            help = ('Field separator for the --table file. Default: tab. '
                    'To specify a tab, \'\\t\' (a backslash followed by '
                    '\'t\') is accepted, as is an actual tab character '
                    '(e.g., $\'\\t\' in bash).'))
    parser.add_argument('--reference',
            metavar = 'REF',
            type = str,
            default = None,
            help = ('Only compare each of the other partitions to this '
                    'partition. With --table, this is the name of a '
                    'partition column; otherwise, it is the position '
                    '(1, 2, ...) of an inline partition.'))
    parser.add_argument('--pd',
            action = 'store_true',
            help = ('Report the partition distance.'))
    parser.add_argument('--vi',
            action = 'store_true',
            help = ('Report the variation of information.'))
    parser.add_argument('--nvi',
            action = 'store_true',
            help = ('Report the normalized variation of information.'))
    parser.add_argument('--ari',
            action = 'store_true',
            help = ('Report the adjusted Rand index. If none of --pd, --vi, '
                    '--nvi, or --ari are given, all four are reported.'))

    args = parser.parse_args(argv)

    if args.table and args.partitions:
        parser.error("partitions cannot be given both inline and with "
                "--table")

    if args.table:
        sep = "\t" if args.sep is None else args.sep
        if sep == "\\t":
            # From a shell, --sep '\t' passes a backslash followed by 't'
            sep = "\t"
        try:
            _, partitions = partition.parse_partition_table(args.table,
                    sep = sep)
        except errors.PycoevolityError as e:
            parser.error(str(e))
        reference = args.reference
    else:
        if args.sep is not None:
            sys.stderr.write("WARNING: --sep is ignored without --table\n")
        partitions = {}
        for i, partition_string in enumerate(args.partitions, start = 1):
            try:
                partitions[str(i)] = partition.parse_partition_string(
                        partition_string)
            except errors.PycoevolityError as e:
                parser.error("invalid partition {0}: {1}".format(i, e))
        reference = None

    if len(partitions) < 2:
        parser.error("at least 2 partitions are required, but {0} "
                "{1} given".format(len(partitions),
                        "was" if len(partitions) == 1 else "were"))

    if (not args.table) and (args.reference is not None):
        try:
            position = int(args.reference)
        except ValueError:
            position = None
        if (position is None) or (position < 1) or (
                position > len(partitions)):
            parser.error(
                    "invalid reference {0!r}: without --table, the "
                    "reference must be the position (1-{1}) of an "
                    "inline partition".format(
                            args.reference, len(partitions)))
        reference = str(position)

    numbers_of_elements = set(len(p) for p in partitions.values())
    if len(numbers_of_elements) > 1:
        parser.error("the partitions have different numbers of elements "
                "({0})".format(", ".join(
                        "partition {0} has {1}".format(name, len(p))
                        for name, p in partitions.items())))

    try:
        pairs = partition.get_partition_pairs(partitions.keys(),
                reference = reference)
    except errors.PycoevolityError as e:
        parser.error(str(e))

    statistics = [stat for flag, stat in _STATISTIC_FLAGS
            if getattr(args, flag)]
    if not statistics:
        statistics = list(partition.PARTITION_STATISTICS)

    sys.stderr.write("Number of elements: {0}\n".format(
            numbers_of_elements.pop()))
    sys.stderr.write("Number of partitions: {0}\n".format(len(partitions)))
    sys.stderr.write("Number of comparisons: {0}\n".format(len(pairs)))

    set_partitions = {
            name: partition.SetPartition.get_from_indices(labels)
            for name, labels in partitions.items()}

    sys.stdout.write("{0}\n".format("\t".join(
            ["partition_1", "partition_2"] +
            [s for s in partition.PARTITION_STATISTICS if s in statistics])))
    for name1, name2 in pairs:
        results = partition.compare_partitions(
                set_partitions[name1],
                set_partitions[name2],
                statistics = statistics)
        sys.stdout.write("{0}\n".format("\t".join(
                [name1, name2] +
                [format_value(v) for v in results.values()])))


if __name__ == "__main__":
    main()
