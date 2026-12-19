Development and testing environments
====================================

This directory contains conda environments for development and testing, a
script for installing ecoevolity's programs for testing, and a script for
testing a clean install of pycoevolity.

Environments
------------

`environment.yml`
:   The development environment (`pyco`), with all dependencies plus
    development tools, including Quarto, Jupyter, and a bash kernel for
    building the documentation website (see `docs/README.md`). Install
    pycoevolity into it in editable mode, so
    changes to the source are used without reinstalling:

        micromamba create -f dev-env/environment.yml
        micromamba activate pyco
        pip install -e .
        python -m pytest

`install-test-env.yml`
:   A bare environment with only python, pip, pytest, and pytest-cov. It is
    used by `test-install.sh` and should never list pycoevolity's
    dependencies, so that installing pycoevolity must get all of them from
    `pyproject.toml`.

The runtime dependencies are listed in both `pyproject.toml` (used by pip)
and `environment.yml` (so conda installs them). Keep the two lists in
step; `test-install.sh` fails if one is missing from `pyproject.toml`.

Installing ecoevolity for testing
---------------------------------

The `pyco-eco-*` tools run ecoevolity's programs (`ecoevolity`,
`simcoevolity`, `sumcoevolity`), which are not available from conda.
`install_ecoevolity.sh` builds them from source and installs them in
`dev-env/bin` (which git ignores), so they can be tested against a known
version of ecoevolity:

1.  Clones the ecoevolity repository into a temporary directory and checks
    out the pinned commit (set by `pinned_commit` in the script).
2.  Builds ecoevolity with its `build.sh` and installs the programs in
    `dev-env/bin`, replacing any already there.
3.  Deletes the temporary directory.

By default, the clone and build run in the `pyco` environment, which
provides git, cmake, make, and a C++ compiler. On Linux, the programs are
statically linked, so they keep working if you re-create the environment.
macOS does not support static linking, so there the programs are linked to
the environment's C++ library; rebuild them if you re-create the
environment.

Usage:

    dev-env/install_ecoevolity.sh                  # build the pinned commit
    dev-env/install_ecoevolity.sh --commit dev     # build a commit, branch, or tag
    dev-env/install_ecoevolity.sh --env NAME       # build in another environment
    dev-env/install_ecoevolity.sh --no-env         # build with the tools on PATH
    dev-env/install_ecoevolity.sh --dynamic        # link dynamically (default on macOS)
    dev-env/install_ecoevolity.sh --jobs 8         # parallel compile jobs
    dev-env/install_ecoevolity.sh --keep           # keep the temporary directory

A build takes about two minutes.

Testing a clean install
-----------------------

The development environment can hide packaging problems: the source tree is
importable, and dependencies are present whether or not `pyproject.toml`
lists them. `test-install.sh` tests what a user gets from
`pip install git+https://github.com/phyletica/pycoevolity.git`:

1.  Creates a new environment from `install-test-env.yml` in a temporary
    directory. A fresh environment is needed for each test, because
    uninstalling pycoevolity leaves its dependencies behind.
2.  Clones the repository at the given commit and builds a wheel from the
    clone. (The version comes from git via setuptools_scm, so the build
    needs the git history.)
3.  Installs the wheel with pip.
4.  Runs the tests (and doctests) of the installed package from outside the
    repository, so that the source tree is not imported instead.
5.  Runs each command-line tool with `--help`.
6.  Deletes the temporary directory.

Usage:

    dev-env/test-install.sh                    # test HEAD
    dev-env/test-install.sh dev                # test a branch, tag, or commit
    dev-env/test-install.sh --python 3.11      # test a specific Python version
    dev-env/test-install.sh --keep             # keep the temporary directory
    dev-env/test-install.sh "$(git stash create)"  # test uncommitted changes

Only committed changes are tested (the script warns if the working tree has
uncommitted changes). `git stash create` records uncommitted changes to
tracked files as a commit without changing the working tree or any branch;
untracked files are not included. `install-test-env.yml` itself is always
read from the working tree. Set `PYCOEVOLITY_TESTING_LEVEL` to run slower
tests. A run takes about a minute.
