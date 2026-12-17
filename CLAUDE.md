# CLAUDE.md

Pycoevolity is a Python package (with command-line tools) for summarizing the
output of [ecoevolity](https://github.com/phyletica/ecoevolity), plus tools
for preparing data (loci/FASTA/msBayes → NEXUS/PHYLIP) and for running and
summarizing ecoevolity simulation studies.

## Environment and tests

- There is no `python` on PATH. Use the `pyco` micromamba environment
  (defined in `dev-env/environment.yml`), where the package is installed in
  editable mode:
  `/home/jamie/micromamba/envs/pyco/bin/python`
- Run the test suite:
  `/home/jamie/micromamba/envs/pyco/bin/python -m pytest -q -p no:cacheprovider --no-cov`
  (`pyproject.toml` adds `--cov --doctest-modules` by default; `--no-cov`
  keeps output short.)
- Set `PYCOEVOLITY_TESTING_LEVEL` (FAST, NORMAL, SLOW, EXHAUSTIVE; default
  FAST) to run slower tests (see `TestLevel` in `pycoevolity/test/__init__.py`).

## Layout

- `pycoevolity/` — library modules (`partition`, `posterior`, `stats`,
  `parsing`, `ecoevolity`, `ecoevolity_config`, `plotting`, etc.).
- `pycoevolity/cli/` — one module per command-line tool. Entry points are
  registered in `[project.scripts]` in `pyproject.toml`; new tools use the
  `pyco-` prefix (e.g. `pyco-sumtimes`).
- `pycoevolity/test/` — tests; data files in `test/data/`, helpers in
  `test/support/`.

## Conventions

- Keep CLI modules thin: argument parsing and I/O only. Put parsing and
  computation in library modules so they are reusable and unit-testable.
- Use `pycoevolity.argparse_utils` validators (`arg_is_file`,
  `arg_is_positive_int`, ...) for argparse types.
- CLI `main` functions take an `argv` list (excluding the program name) so
  tests can call them in-process.
- Raise exceptions from `pycoevolity/errors.py` (subclasses of
  `PycoevolityError`); add a subclass there when a new kind of error is
  needed.
- Match the existing code style: spaces around `=` in keyword arguments
  (`f(x, burnin = 0)`), properties defined with `_get_x`/`_set_x` methods
  and `x = property(...)`, module-level `_LOG = logging.getLogger(__name__)`.
- Tests are `unittest.TestCase` classes run with pytest. Tests that need
  temporary files subclass `PycoevolityTestCase`
  (`test/support/pycoevolity_test_case.py`) and call `self.set_up()` /
  `self.tear_down()` in `setUp`/`tearDown`.
- Tests must check real expected values derived independently of the code
  under test (not by calling the code or the libraries it wraps).

## Git workflow

- `master` holds releases (tagged `vX.Y`); `dev` is the integration branch;
  features go on their own branches. Fixes that apply to several branches are
  cherry-picked.
- Commit messages are a short gerund phrase ending in a period, e.g.
  "Fixing bug in Subset._set_value" or "Adding charpartition feature.", with
  details in the body if needed.
- Record user-visible changes and bug fixes in `CHANGES.md` under the
  in-development version.
- Do not commit or push unless asked.
