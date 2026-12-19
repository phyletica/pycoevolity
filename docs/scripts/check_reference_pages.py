#! /usr/bin/env python

"""
Check that every pycoevolity command-line tool has a page in
`docs/reference/`, and that every page there is for a tool.

Quarto runs this before rendering (see `pre-render` in `_quarto.yml`), so the
command reference cannot silently drift from the package. The tools are the
entries of `[project.scripts]` in `pyproject.toml`.
"""

import os
import sys
import tomllib

DOCS_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REPO_DIR = os.path.dirname(DOCS_DIR)
REFERENCE_DIR = os.path.join(DOCS_DIR, "reference")
PYPROJECT_PATH = os.path.join(REPO_DIR, "pyproject.toml")


def get_tool_names(pyproject_path = PYPROJECT_PATH):
    with open(pyproject_path, "rb") as f:
        pyproject = tomllib.load(f)
    return set(pyproject["project"]["scripts"])


def get_reference_page_names(reference_dir = REFERENCE_DIR):
    return set(
            os.path.splitext(n)[0] for n in os.listdir(reference_dir)
            if n.endswith(".qmd") and n != "index.qmd")


def main():
    tool_names = get_tool_names()
    page_names = get_reference_page_names()
    problems = []
    missing_pages = sorted(tool_names - page_names)
    extra_pages = sorted(page_names - tool_names)
    if missing_pages:
        problems.append("tools without a page in docs/reference: "
                + ", ".join(missing_pages))
    if extra_pages:
        problems.append("pages in docs/reference without a tool: "
                + ", ".join(extra_pages))
    if problems:
        sys.stderr.write("ERROR: " + "\nERROR: ".join(problems) + "\n")
        sys.exit(1)


if __name__ == "__main__":
    main()
