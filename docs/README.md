# Pycoevolity documentation

This directory contains the source of pycoevolity's documentation website,
which is built with [Quarto](https://quarto.org/) and published to GitHub
Pages at <https://phyletica.org/pycoevolity/>.

## Layout

- `_quarto.yml`: site configuration, including the navigation bar and the
  command-reference sidebar.
- `index.qmd`, `installation.qmd`, `changes.qmd` (which includes
  `../CHANGES.md`): top-level pages.
- `tutorials/`: tutorials.
- `reference/`: one page per command-line tool, plus an index page. Each
  page shows the tool's `--help` output via the `cli-help` shortcode.
- `filters/cli-help.lua`: the `cli-help` shortcode
  (`{{< cli-help TOOL >}}`), which runs `TOOL --help` while the page is
  rendered, so the reference always matches the installed tools.
- `scripts/check_reference_pages.py`: run by Quarto before rendering;
  fails if a tool in `[project.scripts]` of `../pyproject.toml` has no page in
  `reference/`, or a page there has no tool. When adding a tool, add a page
  for it in `reference/`, and add it to the sidebar in `_quarto.yml` and to
  `reference/index.qmd`.

## Building

Build the docs in the `pyco` development environment
(`../dev-env/environment.yml`), which has Quarto, Jupyter, and the bash
kernel, and in which pycoevolity is installed. The tools must be on your
`PATH` when the docs are rendered, so activate the environment, then render
from this directory:

    micromamba activate pyco
    quarto render

The site is written to `_site/`. To preview it in a browser, with pages
re-rendered as you edit them, use:

    quarto preview

## Tutorial code and `_freeze/`

The tutorials (`tutorials/*.qmd`) run their code with the bash kernel
(`jupyter: bash`), including ecoevolity analyses, so ecoevolity's programs
must be on your `PATH` when a tutorial is run. If you built them with
`../dev-env/install_ecoevolity.sh`, add them with
`export PATH="$(cd ../dev-env/bin && pwd):$PATH"`.
The site uses Quarto's `freeze: auto` option:
a tutorial's code is run only when its source changes, and the results are
stored in `_freeze/`, **which is committed**, so other renders (and publishing)
reuse them without running ecoevolity. To rerun a tutorial (e.g., after the
tools change), render it explicitly:

    quarto render tutorials/simulation-study.qmd

and commit the changes to `_freeze/`.

Each tutorial includes `tutorials/_bash-setup.qmd`, a hidden cell that turns
off the shell-integration hooks of VTE-based terminals (e.g., GNOME
Terminal), which otherwise make the bash kernel's cells fail.

## Publishing

To render the site and push it to the `gh-pages` branch, from which GitHub
Pages serves it, run this from this directory:

    quarto publish gh-pages

Publish from `master` (or a release tag), so the site documents the
released version.
