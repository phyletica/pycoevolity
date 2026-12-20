#!/usr/bin/env python

"""
Reading and writing the NEXUS files that simcoevolity writes (with
`--nexus`), and making copies of them with one randomly chosen variable site
per locus (charset), for the `one_snp_per_locus` analyses of simulation
studies (see `pyco-eco-prep-sims`).
"""

import os
import re
import random
import logging

from pycoevolity import errors

_LOG = logging.getLogger(__name__)


MISSING_CHARACTERS = ("?", "-")

_DIMENSIONS_PATTERN = re.compile(r"\bdimensions\b([^;]*);", re.IGNORECASE)
_NTAX_PATTERN = re.compile(r"\bntax\s*=\s*(\d+)", re.IGNORECASE)
_NCHAR_PATTERN = re.compile(r"\bnchar\s*=\s*(\d+)", re.IGNORECASE)
_FORMAT_PATTERN = re.compile(r"^\s*(format\b[^;]*;)", re.IGNORECASE | re.MULTILINE)
_MATRIX_PATTERN = re.compile(r"\bmatrix\b(.*?);", re.IGNORECASE | re.DOTALL)
_SETS_BLOCK_PATTERN = re.compile(r"\bbegin\s+sets\s*;(.*?)\bend\s*;",
    re.IGNORECASE | re.DOTALL)
_CHARSET_PATTERN = re.compile(r"\bcharset\s+([^\s=]+)\s*=\s*([^;]*);",
    re.IGNORECASE)
_RANGE_PATTERN = re.compile(r"^\s*(\d+)\s*-\s*(\d+)\s*$")


def _parse_matrix_row(line, error):
    """
    Return the (label, sequence) of a row of a (non-interleaved) matrix.
    """
    line = line.strip()
    if line.startswith("'"):
        # Quoted label; '' is an escaped quote
        i = 1
        label_chars = []
        while True:
            if i >= len(line):
                error(f"unterminated quoted label in the matrix row: {line}")
            c = line[i]
            if c == "'":
                if (i + 1 < len(line)) and (line[i + 1] == "'"):
                    label_chars.append("'")
                    i += 2
                    continue
                i += 1
                break
            label_chars.append(c)
            i += 1
        label = "".join(label_chars)
        rest = line[i:]
    else:
        parts = line.split(None, 1)
        label = parts[0]
        rest = parts[1] if len(parts) > 1 else ""
    sequence = "".join(rest.split())
    return label, sequence

def read_nexus(path):
    """
    Read a (non-interleaved) NEXUS file in the layout written by simcoevolity
    with `--nexus`, and return a dict with the keys

    -   "format": the text of the `Format ...;` line (stripped),
    -   "labels": the taxon labels (without quotes), in file order,
    -   "sequences": the sequences (strings), parallel to "labels",
    -   "charsets": a list of `(name, start, end)` with 1-based inclusive
        positions, in file order (empty if there is no sets block).

    Raises SimulationStudyError if the file is not in this layout, or if its
    sequences or charsets do not agree with its dimensions, or if charsets
    are not contiguous ranges or overlap.
    """
    def error(msg):
        raise errors.SimulationStudyError(f"NEXUS file '{path}': {msg}")

    with open(path, "r") as stream:
        text = stream.read()
    if not text.lstrip().upper().startswith("#NEXUS"):
        error("the file does not start with '#NEXUS'")

    dims_match = _DIMENSIONS_PATTERN.search(text)
    if not dims_match:
        error("no 'Dimensions' line was found")
    ntax_match = _NTAX_PATTERN.search(dims_match.group(1))
    nchar_match = _NCHAR_PATTERN.search(dims_match.group(1))
    if (not ntax_match) or (not nchar_match):
        error("the 'Dimensions' line must give 'ntax' and 'nchar'")
    ntax = int(ntax_match.group(1))
    nchar = int(nchar_match.group(1))

    format_match = _FORMAT_PATTERN.search(text)
    if not format_match:
        error("no 'Format' line was found")
    format_line = format_match.group(1).strip()

    matrix_match = _MATRIX_PATTERN.search(text, format_match.end())
    if not matrix_match:
        error("no 'Matrix' was found")
    labels = []
    sequences = []
    for line in matrix_match.group(1).splitlines():
        if not line.strip():
            continue
        label, sequence = _parse_matrix_row(line, error)
        labels.append(label)
        sequences.append(sequence)
    if len(sequences) != ntax:
        error(f"the matrix has {len(sequences)} sequences, but 'ntax' is "
            f"{ntax}")
    for label, sequence in zip(labels, sequences):
        if len(sequence) != nchar:
            error(f"the sequence of '{label}' has {len(sequence)} "
                f"characters, but 'nchar' is {nchar}")

    charsets = []
    for sets_match in _SETS_BLOCK_PATTERN.finditer(text,
            matrix_match.end()):
        for cs_match in _CHARSET_PATTERN.finditer(sets_match.group(1)):
            name = cs_match.group(1)
            value = cs_match.group(2)
            range_match = _RANGE_PATTERN.match(value)
            if not range_match:
                error(f"charset '{name}' ({value.strip()}) is not a single "
                    f"contiguous range of sites (e.g., '1-50')")
            start = int(range_match.group(1))
            end = int(range_match.group(2))
            if not (1 <= start <= end <= nchar):
                error(f"charset '{name}' ({start}-{end}) is not a range "
                    f"within sites 1 to {nchar}")
            charsets.append((name, start, end))
    ordered = sorted(charsets, key = lambda c: (c[1], c[2]))
    for previous, current in zip(ordered, ordered[1:]):
        if current[1] <= previous[2]:
            error(f"charsets '{previous[0]}' ({previous[1]}-{previous[2]}) "
                f"and '{current[0]}' ({current[1]}-{current[2]}) overlap")

    return {
        "format" : format_line,
        "labels" : labels,
        "sequences" : sequences,
        "charsets" : charsets,
    }

def variable_site_indices(sequences, start, end, missing = MISSING_CHARACTERS):
    """
    Return the 0-based indices of the sites from `start` to `end` (1-based,
    inclusive) at which `sequences` have more than one distinct character
    among their non-missing characters, in increasing order.
    """
    indices = []
    for i in range(start - 1, end):
        states = set()
        for seq in sequences:
            c = seq[i]
            if c in missing:
                continue
            states.add(c)
            if len(states) > 1:
                indices.append(i)
                break
    return indices

def choose_one_variable_site_per_locus(sequences, charsets, rng,
        missing = MISSING_CHARACTERS):
    """
    Return a list of 0-based site indices: one variable site chosen with
    `rng.choice` from each charset (`(name, start, end)`, 1-based inclusive),
    in the order of `charsets`. Charsets without a variable site are skipped
    (and do not use `rng`).
    """
    chosen = []
    for name, start, end in charsets:
        indices = variable_site_indices(sequences, start, end,
            missing = missing)
        if indices:
            chosen.append(rng.choice(indices))
    return chosen

def _quote_label(label):
    escaped = label.replace("'", "''")
    return f"'{escaped}'"

def write_nexus(path, labels, sequences, format_line):
    """
    Write `labels` and `sequences` to a NEXUS file at `path` in the layout
    of simcoevolity's NEXUS files (without a sets block).
    """
    labels = list(labels)
    sequences = list(sequences)
    nchar = len(sequences[0]) if sequences else 0
    with open(path, "w") as out:
        out.write("#NEXUS\n")
        out.write("Begin data;\n")
        out.write(f"    Dimensions ntax={len(labels)} nchar={nchar};\n")
        out.write(f"    {format_line}\n")
        out.write("    Matrix\n")
        for label, seq in zip(labels, sequences):
            out.write(f"{_quote_label(label)}  {seq}\n")
        out.write("    ;\n")
        out.write("End;\n")

def one_snp_per_locus_path(nexus_path):
    """
    Return the path of the one-SNP-per-locus copy of the NEXUS file at
    `nexus_path`: `<nexus_path without its extension>-one-snp-per-locus.nex`.
    """
    return f"{os.path.splitext(nexus_path)[0]}-one-snp-per-locus.nex"

def write_one_snp_per_locus_copy(nexus_path, seed):
    """
    Write a copy of the NEXUS file at `nexus_path` with one variable site
    chosen at random (with `random.Random(seed)`) from each of its charsets
    (loci without a variable site are dropped), to
    `one_snp_per_locus_path(nexus_path)`, and return the path written.

    Raises SimulationStudyError if the file has no charsets, or if none of
    its loci has a variable site.
    """
    nex = read_nexus(nexus_path)
    if not nex["charsets"]:
        raise errors.SimulationStudyError(
            f"NEXUS file '{nexus_path}' has no charsets (loci), so one SNP "
            f"per locus cannot be chosen"
        )
    rng = random.Random(seed)
    chosen = choose_one_variable_site_per_locus(nex["sequences"],
        nex["charsets"], rng)
    if not chosen:
        raise errors.SimulationStudyError(
            f"NEXUS file '{nexus_path}' has no locus with a variable site, "
            f"so its one-SNP-per-locus copy would have no sites"
        )
    sequences = ["".join(seq[i] for i in chosen) for seq in nex["sequences"]]
    out_path = one_snp_per_locus_path(nexus_path)
    write_nexus(out_path, nex["labels"], sequences, nex["format"])
    return out_path
