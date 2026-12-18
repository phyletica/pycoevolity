#!/usr/bin/env python

import os
import subprocess
import shutil

from pycoevolity import errors

# Processes started by `run_cmd` that are still running (in this process)
_RUNNING_PROCESSES = set()

def get_exe_dir(exe_name, dir_to_check = None):
    exe_path = None
    if not dir_to_check:
        exe_path = shutil.which(exe_name)
        if not exe_path:
            raise errors.PycoevolityError(
                f"'{exe_name}' was not found in system's PATH"
            )
    else:
        exe_path = os.path.join(dir_to_check, exe_name)

    if not os.path.exists(exe_path):
        raise errors.PycoevolityError(
            f"File does not exist: \'{exe_path}\'"
        )
    elif not os.access(exe_path, os.X_OK):
        raise errors.PycoevolityError(
            f"{exe_name} found at '{exe_path}', but does have execute "
            f"permissions"
        )
    return os.path.dirname(exe_path)

def kill_running_processes():
    """
    Kill the processes started by `run_cmd` (in this process) that are still
    running.
    """
    for process in list(_RUNNING_PROCESSES):
        try:
            process.kill()
        except Exception:
            pass

def run_cmd(cmd, timeout = None, cwd = None):
    """
    Run `cmd` like `subprocess.run(cmd, capture_output = True, text = True,
    check = True, timeout = timeout, cwd = cwd)`, but keep track of the
    process while it runs, so `kill_running_processes` can kill it (e.g.,
    from a signal handler).
    """
    with subprocess.Popen(
        cmd,
        stdout = subprocess.PIPE,
        stderr = subprocess.PIPE,
        text = True,
        cwd = cwd,
    ) as process:
        _RUNNING_PROCESSES.add(process)
        try:
            stdout, stderr = process.communicate(timeout = timeout)
        except subprocess.TimeoutExpired as e:
            process.kill()
            e.output, e.stderr = process.communicate()
            raise
        except BaseException:
            # Including KeyboardInterrupt and SystemExit
            process.kill()
            raise
        finally:
            _RUNNING_PROCESSES.discard(process)
        return_code = process.poll()
    if return_code:
        raise subprocess.CalledProcessError(
            return_code,
            process.args,
            output = stdout,
            stderr = stderr,
        )
    return subprocess.CompletedProcess(process.args, return_code, stdout, stderr)
