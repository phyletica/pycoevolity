#! /usr/bin/env python

import sys
import os
import itertools
import collections
import logging

from munkres import Munkres
import numpy as np
import sklearn.metrics

from pycoevolity import errors 
from pycoevolity import fileio

_LOG = logging.getLogger(__name__)

# Names of the statistics reported by `compare_partitions`, in the order in
# which they are always reported.
PARTITION_STATISTICS = (
    "partition_distance",
    "vi_distance",
    "normalized_vi_distance",
    "adjusted_rand_index",
)


def standardize_partition(elements):
    el_map = {}
    next_idx = 0
    partition = []
    values = {}
    for i, el in enumerate(elements):
        if not el in el_map:
            el_map[el] = next_idx
            values[next_idx] = [el]
            next_idx += 1
        partition.append(el_map[el])
    return tuple(partition), values


class Subset(object):
    """
    A set of indices and a corresponding parameter value (float).
    """
    def __init__(self, set_of_indices = set(), value = None):
        self._indices = set()
        for i in set_of_indices:
            self.add_index(i)
        if value is None:
            self._value = value
        else:
            self.value = value

    def __eq__(self, other):
        """
        We ignore value when checking equivalence.
        """
        if type(other) is type(self):
            return self._indices == other._indices
        return False

    def __ne__(self, other):
        return not self.__eq__(other)

    def __lt__(self, other):
        if len(self._indices) < 1:
            if len(other._indices) < 1:
                return False
            return True
        if len(other._indices) < 1:
            return False
        return sorted(self._indices)[0] < sorted(other._indices)[0]

    def __le__(self, other):
        if len(self._indices) < 1:
            if len(other._indices) < 1:
                return True
            return True
        if len(other._indices) < 1:
            return False
        return sorted(self._indices)[0] <= sorted(other._indices)[0]

    def __gt__(self, other):
        if len(self._indices) < 1:
            if len(other._indices) < 1:
                return False
            return False
        if len(other._indices) < 1:
            return True
        return sorted(self._indices)[0] > sorted(other._indices)[0]

    def __ge__(self, other):
        if len(self._indices) < 1:
            if len(other._indices) < 1:
                return True
            return False
        if len(other._indices) < 1:
            return True
        return sorted(self._indices)[0] >= sorted(other._indices)[0]
    
    def add_index(self, i):
        if i in self._indices:
            raise Exception("Subset already has index {0}".format(i))
        self._indices.add(i)

    def _get_value(self):
        return self._value

    def _set_value(self, float_value):
        try:
            self._value = float(float_value)
        except ValueError:
            _LOG.error("Invalid subset value: {0!r}".format(float_value))
            raise

    value = property(_get_value, _set_value)

    def _get_set_of_indices(self):
        return self._indices
    set_of_indices = property(_get_set_of_indices)

    def _get_list_of_indices(self):
        return sorted(self._indices)
    list_of_indices = property(_get_list_of_indices)

    def _get_number_of_elements(self):
        return len(self._indices) 
    number_of_elements = property(_get_number_of_elements)


class SetPartition(object):
    """
    A list of Subset objects.
    """
    def __init__(self, list_of_subset_objects = []):
        self._indices = set()
        self._subsets = []
        for ss in list_of_subset_objects:
            self.add_subset(ss)
        if self._subsets:
            self.check_validity()
        self._subsets_need_sorting = True
        self._sort_subsets()

    def __eq__(self, other):
        """
        We ignore value when checking equivalence.
        """
        if type(other) is type(self):
            return self._subsets == other._subsets
        return False

    @classmethod
    def get_from_indices(self, partition_indices):
        indices_list, values = standardize_partition(partition_indices)
        indices = sorted(set(indices_list))
        assert indices == list(range(len(indices)))
        subsets = [Subset() for i in indices]
        for el_index, subset_index in enumerate(indices_list):
            subsets[subset_index].add_index(el_index)
        return SetPartition(subsets)

    def add_subset(self, subset_object):
        assert isinstance(subset_object, Subset)
        self._subsets.append(subset_object)
        for i in subset_object.set_of_indices:
            if i in self._indices:
                raise errors.InvalidSetPartitionError("Duplicate element: {}".format(i))
            self._indices.add(i)
        self._subsets_need_sorting = True

    def as_indices(self):
        indices = [-1] * self.number_of_elements
        for subset_index, subset in enumerate(self._subsets):
            for element_index in subset.set_of_indices:
                indices[element_index] = subset_index
        return tuple(indices)

    def _get_number_of_subsets(self):
        return len(self._subsets)
    number_of_subsets = property(_get_number_of_subsets)

    def _get_number_of_elements(self):
        n = 0
        for ss in self.subsets:
            n += ss.number_of_elements
        return n
    number_of_elements = property(_get_number_of_elements)

    def _sort_subsets(self):
        if self._subsets_need_sorting:
            self._subsets.sort()
            self._subsets_need_sorting = False

    def _get_subsets(self):
        self._sort_subsets()
        return self._subsets
    subsets = property(_get_subsets)

    def distance(self, other):
        """
        Returns the partition distance between this and another SetPartition.

        The partition distance is the minimum number of elements that must be
        moved between subsets to make the two partitions identical (also
        called the transfer distance). It is computed by solving the
        assignment problem (maximum-overlap matching of subsets) with the
        Hungarian (Munkres) algorithm.

        Gusfield, D. (2002). Partition-distance: A problem and class of perfect
        graphs arising in clustering. Information Processing Letters
        82(3):159-164. doi:10.1016/S0020-0190(01)00263-0

        Konovalov, D. A., Litow, B. & Bajema, N. (2005). Partition-distance via
        the assignment problem. Bioinformatics 21(10):2463-2468.
        doi:10.1093/bioinformatics/bti373
        """
        assert self.number_of_elements == other.number_of_elements
        mat = []
        dim = max(self.number_of_subsets, other.number_of_subsets)
        for x_subset in self.subsets:
            row = [0] * dim
            for i, y_subset in enumerate(other.subsets):
                intersection = x_subset.set_of_indices & y_subset.set_of_indices
                row[i] = len(intersection)
            mat.append(row)
        n_to_add = dim - self.number_of_subsets
        for i in range(n_to_add):
            mat.append([0] * dim)

        cost_matrix = []
        for row in mat:
            cost_row = [sys.maxsize - col for col in row]
            cost_matrix.append(cost_row)

        indexes = Munkres().compute(cost_matrix)

        total = 0
        for row, column in indexes:
            value = mat[row][column]
            total += value
        return self.number_of_elements - total

    def vi_distance(self, other):
        return variation_of_info_distance(
            self.as_indices(),
            other.as_indices(),
        )

    def nvi_distance(self, other):
        return normalized_variation_of_info_distance(
            self.as_indices(),
            other.as_indices(),
        )

    def ari_measure(self, other):
        return adjusted_rand_index(
            self.as_indices(),
            other.as_indices(),
        )

    def check_validity(self):
        all_indices = []
        for subset in self.subsets:
            for i in subset.set_of_indices:
                all_indices.append(i)
        counts = collections.Counter(all_indices)
        duplicates = []
        missing = []
        for i in range(0, (max(all_indices) + 1)):
            n = counts[i]
            if n > 1:
                duplicates.append(i)
            if n < 1:
                missing.append(i)
        if duplicates or missing:
            msg = "ERROR: Invalid SetPartition\n"
            if missing:
                msg += "Missing indices: {0}\n".format(
                        ", ".join(str(x) for x in missing))
            if duplicates:
                msg += "Duplicate indices: {0}\n".format(
                        ", ".join(str(x) for x in duplicates))
            raise errors.InvalidSetPartitionError(msg)


class SetPartitionCollection(object):
    def __init__(self, set_partitions = []):
        self._set_partitions = []
        for p in set_partitions:
            self.add_set_partition(p)

    @classmethod
    def get_from_indices(self, collection_of_partitions):
        spc = SetPartitionCollection()
        for indices in collection_of_partitions:
            spc.add_set_partition(SetPartition.get_from_indices(indices))
        return spc

    def add_set_partition(self, p):
        assert isinstance(p, SetPartition)
        self._set_partitions.append(p)

    def _get_partitions(self):
        return self._set_partitions
    set_partitions = property(_get_partitions)

    def _get_number_of_partitions(self):
        return len(self._set_partitions)
    number_of_partitions = property(_get_number_of_partitions)

    def get_distance_matrix(self):
        lower_triangle = []
        for n, partition in enumerate(self._set_partitions):
            distances = tuple(
                    partition.distance(j) for j in self._set_partitions[:n+1])
            lower_triangle.append(distances)
        return lower_triangle

    def median_sampled_partitions(self):
        distance_matrix = self.get_distance_matrix()
        median_partitions = []
        dim = len(distance_matrix)
        sum_dist = [0] * dim
        for i in range(dim):
            for j in range(i):
                element = distance_matrix[i][j]
                sum_dist[i] += element
                sum_dist[j] += element
        min_dist = min(sum_dist)
        for n, dist in enumerate(sum_dist):
            if dist == min_dist:
                median_partitions.append(self._set_partitions[n])
        return median_partitions, min_dist

    def distances_from(self, set_partition):
        for p in self.set_partitions:
            yield set_partition.distance(p)

    def vi_distances_from(self, set_partition):
        for p in self.set_partitions:
            yield set_partition.vi_distance(p)

    def ari_measures_from(self, set_partition):
        for p in self.set_partitions:
            yield set_partition.ari_measure(p)


def calculate_entropy(partition_indices):
    """
    Calculates the Shannon entropy of a clustering assignment.
    """
    _, counts = np.unique(partition_indices, return_counts = True)
    probs = counts / len(partition_indices)
    return -np.sum(probs * np.log(probs))

def variation_of_info_distance(partition_indices_1, partition_indices_2):
    """
    Calculates the Variation of Information distance between two clusterings.

    Meilă, M. (2003). Comparing Clusterings by the Variation of Information.
    In: Schölkopf, B., Warmuth, M.K. (eds) Learning Theory and Kernel Machines.
    Lecture Notes in Computer Science(), vol 2777. Springer, Berlin,
    Heidelberg. https://doi.org/10.1007/978-3-540-45167-9_14

    PDF posted at: https://sites.stat.washington.edu/mmp/Papers/compare-colt.pdf
    """
    entropy_1 = calculate_entropy(partition_indices_1)
    entropy_2 = calculate_entropy(partition_indices_2)
    mutual_info = sklearn.metrics.mutual_info_score(
        partition_indices_1,
        partition_indices_2,
    )

    # VI = H(A) + H(B) - 2 * mi
    vi_distance = entropy_1 + entropy_2 - (2 * mutual_info)
    return max(0.0, vi_distance)

def normalized_variation_of_info_distance(partition_indices_1,
        partition_indices_2):
    """
    Calculates the Variation of Information distance between two clusterings
    normalized by ln(n), where n is the number of elements.

    Because VI <= ln(n), the normalized distance ranges from 0 to 1. When
    there is only one element, ln(n) = 0, and 0.0 is returned.

    Meilă, M. (2007). Comparing clusterings—an information based distance.
    Journal of Multivariate Analysis 98(5):873–895.
    doi:10.1016/j.jmva.2006.11.013
    """
    n = len(partition_indices_1)
    if n < 2:
        return 0.0
    vi = variation_of_info_distance(partition_indices_1, partition_indices_2)
    return vi / np.log(n)

def adjusted_rand_index(partition_indices_1, partition_indices_2):
    """
    Calculated the adjusted Rand index distance between two clusterings.

    Lawrence Hubert and Phipps Arabie (1985). "Comparing partitions". Journal
    of Classification. 2 (1): 193–218. doi:10.1007/BF01908075
    """
    return sklearn.metrics.adjusted_rand_score(
        partition_indices_1,
        partition_indices_2,
    )

def parse_partition_string(partition_string):
    """
    Parses a comma-separated string of subset labels into a tuple of labels.

    Whitespace surrounding each label is stripped. Labels are kept as
    strings and are compared exactly (e.g., "01" and "1" are different
    labels, as are "a" and "A").

    >>> parse_partition_string("0, 0,1 ,2")
    ('0', '0', '1', '2')
    >>> parse_partition_string("pop A,pop B,pop A")
    ('pop A', 'pop B', 'pop A')
    """
    if not partition_string.strip():
        raise errors.InvalidSetPartitionError(
            "empty partition string {0!r} (no labels found)".format(
                partition_string))
    labels = tuple(label.strip() for label in partition_string.split(","))
    for i, label in enumerate(labels):
        if not label:
            raise errors.InvalidSetPartitionError(
                "empty label (label {0}) in {1!r}".format(
                    i + 1, partition_string))
    return labels

def parse_partition_table(path, sep = "\t"):
    """
    Parses a table of set partitions.

    The first non-comment, non-blank line is a header. The first column
    contains element names (its header is ignored), and each remaining column
    contains the subset labels of a partition named by the column header.
    Lines that are blank or whose first non-whitespace character is '#' are
    ignored anywhere in the file. Fields are separated by `sep` and
    surrounding whitespace is stripped from every field. The file can be
    gzipped.

    Returns a tuple of element names and a dict (in column order) that maps
    each partition name to a tuple of subset labels (in row order).

    Raises errors.PartitionTableError if the table is malformed or is not
    UTF-8 text, or if `sep` is empty.
    """
    if not sep:
        raise errors.PartitionTableError(
            "the field separator (sep) cannot be empty")
    header = None
    element_labels = []
    seen_elements = set()
    columns = []
    try:
        with fileio.ReadFile(path) as stream:
            lines = stream.readlines()
    except UnicodeDecodeError as e:
        raise errors.PartitionTableError(
            "the partition table {0!r} is not UTF-8 text ({1})".format(
                path, e))
    for line_number, line in enumerate(lines, start = 1):
        stripped = line.strip()
        if (not stripped) or stripped.startswith("#"):
            continue
        fields = [f.strip() for f in line.rstrip("\r\n").split(sep)]
        if header is None:
            header = fields
            if len(header) < 2:
                raise errors.PartitionTableError(
                    "the header on line {0} of {1!r} has no partition "
                    "columns (only 1 field found using separator "
                    "{2!r})".format(line_number, path, sep))
            names = header[1:]
            for i, name in enumerate(names):
                if not name:
                    raise errors.PartitionTableError(
                        "empty partition name in column {0} of the "
                        "header on line {1} of {2!r}".format(
                            i + 2, line_number, path))
            seen = set()
            for name in names:
                if name in seen:
                    raise errors.PartitionTableError(
                        "duplicate partition name {0!r} in the header on "
                        "line {1} of {2!r}".format(
                            name, line_number, path))
                seen.add(name)
            columns = [[] for name in names]
            continue
        if len(fields) != len(header):
            raise errors.PartitionTableError(
                "line {0} of {1!r} has {2} fields, but the header has {3} "
                "columns".format(
                    line_number, path, len(fields), len(header)))
        for i, field in enumerate(fields):
            if not field:
                raise errors.PartitionTableError(
                    "empty field in column {0} on line {1} of "
                    "{2!r}".format(i + 1, line_number, path))
        element = fields[0]
        if element in seen_elements:
            raise errors.PartitionTableError(
                "duplicate element name {0!r} on line {1} of "
                "{2!r}".format(element, line_number, path))
        element_labels.append(element)
        seen_elements.add(element)
        for column, label in zip(columns, fields[1:]):
            column.append(label)
    if header is None:
        raise errors.PartitionTableError(
            "the partition table {0!r} is empty (no header found)".format(
                path))
    if not element_labels:
        raise errors.PartitionTableError(
            "the partition table {0!r} has no data rows".format(path))
    partitions = {
        name: tuple(column) for name, column in zip(header[1:], columns)
    }
    return tuple(element_labels), partitions

def get_partition_pairs(names, reference = None):
    """
    Returns a list of pairs of partition names to compare.

    If `reference` is None, all pairwise combinations of `names` are
    returned (in input order). Otherwise, `reference` is paired with each
    of the other names.

    >>> get_partition_pairs(["a", "b", "c"])
    [('a', 'b'), ('a', 'c'), ('b', 'c')]
    >>> get_partition_pairs(["a", "b", "c"], reference = "b")
    [('b', 'a'), ('b', 'c')]
    """
    names = list(names)
    if reference is None:
        return list(itertools.combinations(names, 2))
    if reference not in names:
        raise errors.ArgumentError(
            "reference partition {0!r} not found among the partitions: "
            "{1}".format(reference, ", ".join(repr(n) for n in names)))
    return [(reference, x) for x in names if x != reference]

def compare_partitions(set_partition_1, set_partition_2, statistics = None):
    """
    Compares two SetPartition objects.

    Returns a dict that maps the name of each requested statistic to its
    value, in the order of `PARTITION_STATISTICS` (regardless of the order
    in which they are requested). If `statistics` is None, all statistics are
    returned. The partition distance is an int; all other values are floats.

    Raises errors.ArgumentError if an unknown statistic is requested, and
    errors.InvalidSetPartitionError if the partitions have different numbers
    of elements.
    """
    if statistics is None:
        requested = set(PARTITION_STATISTICS)
    else:
        requested = set(statistics)
    unknown = requested.difference(PARTITION_STATISTICS)
    if unknown:
        raise errors.ArgumentError(
            "unknown partition statistic(s): {0}; options are: {1}".format(
                ", ".join(sorted(repr(s) for s in unknown)),
                ", ".join(PARTITION_STATISTICS)))
    n1 = set_partition_1.number_of_elements
    n2 = set_partition_2.number_of_elements
    if n1 != n2:
        raise errors.InvalidSetPartitionError(
            "cannot compare partitions with different numbers of elements "
            "({0} and {1})".format(n1, n2))
    functions = {
        "partition_distance": lambda: int(
            set_partition_1.distance(set_partition_2)),
        "vi_distance": lambda: float(
            set_partition_1.vi_distance(set_partition_2)),
        "normalized_vi_distance": lambda: float(
            set_partition_1.nvi_distance(set_partition_2)),
        "adjusted_rand_index": lambda: float(
            set_partition_1.ari_measure(set_partition_2)),
    }
    results = {}
    for stat in PARTITION_STATISTICS:
        if stat in requested:
            results[stat] = functions[stat]()
    return results
