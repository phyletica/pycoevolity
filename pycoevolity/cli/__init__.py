#! /usr/bin/env python

import sys
import functools

from pycoevolity import errors


def reports_errors(main):
    """
    Decorate the `main` function of a command-line tool so that a
    `PycoevolityError` (an error the user can fix, such as an invalid study
    file or an existing output file) is reported as a one-line "ERROR:"
    message on stderr, and the tool exits with status 1, instead of showing a
    traceback. Other exceptions (bugs) still show a traceback.

    >>> @reports_errors
    ... def main(argv = None):
    ...     raise errors.StudyFileError("bad study file")
    >>> import contextlib, io
    >>> err = io.StringIO()
    >>> with contextlib.redirect_stderr(err):
    ...     try:
    ...         main([])
    ...     except SystemExit as e:
    ...         print(e.code)
    1
    >>> print(err.getvalue(), end = "")
    ERROR: bad study file
    """
    @functools.wraps(main)
    def wrapper(argv = None):
        try:
            return main(argv)
        except errors.PycoevolityError as e:
            sys.stderr.write(f"ERROR: {str(e).strip()}\n")
            sys.exit(1)
    return wrapper
