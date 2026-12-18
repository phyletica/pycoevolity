#! /usr/bin/env python

"""
Helpers for tests that run ecoevolity's programs (ecoevolity, simcoevolity,
sumcoevolity).

The programs are looked for in, in order:

1.  The directory given by the ``PYCOEVOLITY_ECOEVOLITY_DIR`` environment
    variable.
2.  ``dev-env/bin`` of the repository (where ``dev-env/install_ecoevolity.sh``
    installs them).
3.  The directories in ``PATH``.

Tests that need the programs are decorated with ``requires_ecoevolity`` and
are skipped if the programs are not found.
"""

import os
import shutil
import unittest

from pycoevolity.test.support import package_paths

ENV_VAR = "PYCOEVOLITY_ECOEVOLITY_DIR"
PROGRAMS = ("ecoevolity", "simcoevolity", "sumcoevolity")

# pycoevolity/test/support -> repository root
REPO_DIR = os.path.dirname(os.path.dirname(package_paths.TEST_DIR))
DEV_ENV_BIN_DIR = os.path.join(REPO_DIR, "dev-env", "bin")


def _has_programs(directory):
    for prog in PROGRAMS:
        path = os.path.join(directory, prog)
        if not (os.path.isfile(path) and os.access(path, os.X_OK)):
            return False
    return True

def get_ecoevolity_dir():
    """
    Return the directory containing ecoevolity's programs, or None if they
    cannot be found.
    """
    env_dir = os.environ.get(ENV_VAR)
    if env_dir:
        if _has_programs(env_dir):
            return os.path.abspath(env_dir)
        return None
    if _has_programs(DEV_ENV_BIN_DIR):
        return DEV_ENV_BIN_DIR
    exe = shutil.which(PROGRAMS[0])
    if exe and _has_programs(os.path.dirname(exe)):
        return os.path.dirname(os.path.abspath(exe))
    return None

ECOEVOLITY_DIR = get_ecoevolity_dir()

requires_ecoevolity = unittest.skipUnless(
    ECOEVOLITY_DIR,
    (
        "ecoevolity programs not found (run dev-env/install_ecoevolity.sh "
        f"or set {ENV_VAR})"
    ),
)
