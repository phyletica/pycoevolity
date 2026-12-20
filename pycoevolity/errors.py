#! /usr/bin/env python

class PycoevolityError(Exception):
    def __init__(self, *args, **kwargs):
        Exception.__init__(self, *args, **kwargs)

class ArgumentError(PycoevolityError):
    def __init__(self, *args, **kwargs):
        PycoevolityError.__init__(self, *args, **kwargs)

class TempFSError(PycoevolityError):
    def __init__(self, *args, **kwargs):
        PycoevolityError.__init__(self, *args, **kwargs)

class InvalidSetPartitionError(PycoevolityError):
    def __init__(self, *args, **kwargs):
        PycoevolityError.__init__(self, *args, **kwargs)

class PartitionTableError(PycoevolityError):
    def __init__(self, *args, **kwargs):
        PycoevolityError.__init__(self, *args, **kwargs)

class EcoevolityConfigError(PycoevolityError):
    def __init__(self, *args, **kwargs):
        PycoevolityError.__init__(self, *args, **kwargs)

class EcoevolityRunError(PycoevolityError):
    def __init__(self, *args, **kwargs):
        PycoevolityError.__init__(self, *args, **kwargs)

class SimulationStudyError(PycoevolityError):
    def __init__(self, *args, **kwargs):
        PycoevolityError.__init__(self, *args, **kwargs)

class OutputExistsError(PycoevolityError):
    def __init__(self, *args, **kwargs):
        PycoevolityError.__init__(self, *args, **kwargs)

class NoSamplesError(PycoevolityError):
    def __init__(self, *args, **kwargs):
        PycoevolityError.__init__(self, *args, **kwargs)

class StudyFileError(PycoevolityError):
    def __init__(self, *args, **kwargs):
        PycoevolityError.__init__(self, *args, **kwargs)
