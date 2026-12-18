#! /usr/bin/env python

"""
Regenerate the test fixtures in ``pycoevolity/test/data/ecoevolity`` that are
captured from ecoevolity's programs:

-   ``ecoevolity-stdout.txt``: the standard output of an ``ecoevolity`` run.
-   ``simcoevolity-stderr.txt``: the standard error of a ``simcoevolity`` run
    (simcoevolity writes its data summary to standard error).

Both runs use ``study/configs/exp.yml``. The programs are found as described
in ``pycoevolity/test/support/ecoevolity_utils.py``. Run with:

    python -m pycoevolity.test.support.regenerate_ecoevolity_fixtures

After regenerating, check the values the tests expect from these files (see
``test_ecoevolity.py``).
"""

import os
import sys
import subprocess
import tempfile

from pycoevolity.test.support import package_paths
from pycoevolity.test.support import ecoevolity_utils

FIXTURE_DIR = package_paths.data_path("ecoevolity")
CONFIG_DIR = os.path.join(FIXTURE_DIR, "study", "configs")
CONFIG_NAME = "exp.yml"


def main():
    eco_dir = ecoevolity_utils.get_ecoevolity_dir()
    if not eco_dir:
        sys.stderr.write("ERROR: could not find ecoevolity's programs\n")
        sys.exit(1)
    with tempfile.TemporaryDirectory() as tmp_dir:
        result = subprocess.run(
            [
                os.path.join(eco_dir, "ecoevolity"),
                "--seed=1",
                "--ignore-data",
                f"--prefix={tmp_dir}{os.sep}",
                CONFIG_NAME,
            ],
            cwd = CONFIG_DIR,
            capture_output = True,
            text = True,
            check = True,
        )
        with open(os.path.join(FIXTURE_DIR, "ecoevolity-stdout.txt"), "w") as out:
            out.write(result.stdout)
        result = subprocess.run(
            [
                os.path.join(eco_dir, "simcoevolity"),
                "--seed=1",
                "--number-of-replicates=1",
                f"--output-directory={tmp_dir}",
                CONFIG_NAME,
            ],
            cwd = CONFIG_DIR,
            capture_output = True,
            text = True,
            check = True,
        )
        with open(os.path.join(FIXTURE_DIR, "simcoevolity-stderr.txt"), "w") as out:
            out.write(result.stderr)
    sys.stdout.write(f"Fixtures written to '{FIXTURE_DIR}'\n")


if __name__ == "__main__":
    main()
