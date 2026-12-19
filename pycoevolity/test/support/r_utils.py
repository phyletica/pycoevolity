#! /usr/bin/env python

"""
Helpers for tests that run the R scripts written by pycoevolity's tools
(e.g., with ``--use-r``).

These tests need ``Rscript`` on ``PATH`` and the R packages ggplot2 and
ggridges. R finds packages in its usual library paths; to use packages
installed elsewhere, set the ``R_LIBS_USER`` (or ``R_LIBS``) environment
variable. Tests that need R are decorated with ``requires_r_packages`` and
are skipped if R or the packages are not found.
"""

import shutil
import subprocess
import unittest

R_PACKAGES = ("ggplot2", "ggridges")


def get_rscript_path():
    """
    Return the path to Rscript if it is on PATH and can load the R packages
    the scripts need; otherwise, return None.
    """
    rscript = shutil.which("Rscript")
    if not rscript:
        return None
    expression = "; ".join(
            "suppressPackageStartupMessages(library({0}))".format(p)
            for p in R_PACKAGES)
    try:
        result = subprocess.run([rscript, "-e", expression],
                stdout = subprocess.DEVNULL,
                stderr = subprocess.DEVNULL,
                timeout = 60)
    except (OSError, subprocess.SubprocessError):
        return None
    if result.returncode != 0:
        return None
    return rscript

RSCRIPT_PATH = get_rscript_path()

requires_r_packages = unittest.skipUnless(
    RSCRIPT_PATH,
    (
        "Rscript or the R packages {0} not found (set R_LIBS_USER to use "
        "packages installed elsewhere)".format(", ".join(R_PACKAGES))
    ),
)
