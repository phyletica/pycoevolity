#!/usr/bin/env bash
#
# Test that pycoevolity installs from pyproject.toml into a bare environment
# and that the installed package passes its tests.
#
# Steps:
#   1. Create a throwaway micromamba environment (in a temporary directory)
#      from dev-env/install-test-env.yml, which has no pycoevolity
#      dependencies.
#   2. Clone the repository at a commit into the temporary directory and
#      build a wheel from the clone (setuptools_scm needs the git history).
#   3. Install the wheel with pip, which must pull every runtime dependency
#      from pyproject.toml.
#   4. Run the tests of the installed package from outside the repository,
#      so that the source tree cannot be imported in place of the installed
#      package.
#   5. Run each installed command-line tool with --help.
#   6. Delete the temporary directory (unless --keep is given).
#
# Only committed changes are tested; the script warns if the working tree has
# uncommitted changes. To test uncommitted changes without committing them,
# pass the commit object created by `git stash create` (which does not change
# the working tree or any branch):
#
#   dev-env/test-install.sh "$(git stash create)"
#
# Set PYCOEVOLITY_TESTING_LEVEL to run slower tests, as usual.

set -euo pipefail

usage() {
    cat <<EOF
Usage: $(basename "$0") [-h] [--keep] [--python VERSION] [REF]

Test a clean install of pycoevolity in a throwaway environment.

Arguments:
  REF               Git commit, branch, or tag to test (default: HEAD).

Options:
  --keep            Keep the temporary directory (environment, clone, and
                    wheel) for inspection instead of deleting it.
  --python VERSION  Python version for the environment (e.g., 3.11). By
                    default, the version in install-test-env.yml is used.
  -h, --help        Show this message and exit.
EOF
}

keep=0
python_version=""
ref="HEAD"
while [ $# -gt 0 ]; do
    case "$1" in
        -h|--help)
            usage
            exit 0
            ;;
        --keep)
            keep=1
            shift
            ;;
        --python)
            if [ $# -lt 2 ]; then
                echo "ERROR: --python requires a version" >&2
                exit 2
            fi
            python_version="$2"
            shift 2
            ;;
        -*)
            echo "ERROR: unknown option: $1" >&2
            usage >&2
            exit 2
            ;;
        *)
            ref="$1"
            shift
            ;;
    esac
done

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo_dir="$(git -C "$script_dir" rev-parse --show-toplevel)"
env_file="$script_dir/install-test-env.yml"

# The micromamba shell function is not available in scripts; use the
# executable it wraps.
micromamba_exe="${MAMBA_EXE:-$(command -v micromamba || true)}"
if [ -z "$micromamba_exe" ] || [ ! -x "$micromamba_exe" ]; then
    echo "ERROR: could not find the micromamba executable" >&2
    exit 1
fi

commit="$(git -C "$repo_dir" rev-parse --verify "${ref}^{commit}")"
echo "Testing install of pycoevolity at $ref ($commit)"
if [ "$commit" = "$(git -C "$repo_dir" rev-parse HEAD)" ] && \
        [ -n "$(git -C "$repo_dir" status --porcelain --untracked-files=no)" ]; then
    echo "WARNING: the working tree has uncommitted changes; they will NOT be tested" >&2
fi

tmp_dir="$(mktemp -d -t pyco-install-test.XXXXXX)"
cleanup() {
    if [ "$keep" -eq 1 ]; then
        echo "Keeping temporary directory: $tmp_dir"
    else
        rm -rf "$tmp_dir"
    fi
}
trap cleanup EXIT

env_dir="$tmp_dir/env"
src_dir="$tmp_dir/src"
wheel_dir="$tmp_dir/wheel"
run_dir="$tmp_dir/run"
mkdir "$run_dir"

# Keep packages outside the environment from leaking in.
export PYTHONNOUSERSITE=1
unset PYTHONPATH

echo
echo "==> Creating bare environment"
python_spec=()
if [ -n "$python_version" ]; then
    python_spec=("python=$python_version")
fi
"$micromamba_exe" create --yes --quiet --prefix "$env_dir" \
    --file "$env_file" "${python_spec[@]}"
py="$env_dir/bin/python"
"$py" --version

echo
echo "==> Cloning repository at $commit"
git clone --quiet --no-checkout "$repo_dir" "$src_dir"
git -C "$src_dir" checkout --quiet --detach "$commit"

echo
echo "==> Building wheel"
"$py" -m pip wheel --quiet --no-deps --wheel-dir "$wheel_dir" "$src_dir"
ls "$wheel_dir"

echo
echo "==> Installing wheel and its dependencies"
"$py" -m pip install --quiet "$wheel_dir"/*.whl

cd "$run_dir"
installed_at="$("$py" -c 'import os, pycoevolity; print(os.path.dirname(pycoevolity.__file__))')"
case "$installed_at" in
    "$env_dir"/*) echo "pycoevolity imported from: $installed_at" ;;
    *)
        echo "ERROR: pycoevolity was imported from outside the test environment: $installed_at" >&2
        exit 1
        ;;
esac

echo
echo "==> Running tests of the installed package"
"$py" -m pytest -q -p no:cacheprovider --doctest-modules --pyargs pycoevolity

echo
echo "==> Running each command-line tool with --help"
tools="$("$py" - <<'EOF'
from importlib.metadata import distribution
for ep in distribution("pycoevolity").entry_points:
    if ep.group == "console_scripts":
        print(ep.name)
EOF
)"
failed_tools=()
for tool in $tools; do
    if "$env_dir/bin/$tool" --help > "$tmp_dir/help.out" 2>&1; then
        echo "    ok      $tool"
    else
        echo "    FAILED  $tool"
        sed 's/^/        /' "$tmp_dir/help.out"
        failed_tools+=("$tool")
    fi
done
if [ "${#failed_tools[@]}" -gt 0 ]; then
    echo "ERROR: ${#failed_tools[@]} command-line tool(s) failed: ${failed_tools[*]}" >&2
    exit 1
fi

echo
echo "SUCCESS: pycoevolity at $commit installed cleanly and passed its tests"
