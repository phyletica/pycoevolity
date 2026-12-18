#!/usr/bin/env bash
#
# Build ecoevolity's programs (ecoevolity, simcoevolity, sumcoevolity, ...)
# from source and install them in dev-env/bin, for testing the pycoevolity
# code that runs them (the pyco-eco-* tools).
#
# Steps:
#   1. Clone the ecoevolity repository into a temporary directory and check
#      out the pinned commit (or the one given with --commit).
#   2. Build ecoevolity with its build.sh script, installing the programs in
#      dev-env/bin (existing programs there are replaced).
#   3. Delete the temporary directory (unless --keep is given).
#
# By default, the clone and build run inside the `pyco` development
# environment (dev-env/environment.yml), which provides git, cmake, make, and
# a C++ compiler. Use --no-env to use the tools on your PATH instead.
#
# On Linux, the programs are statically linked, so they do not depend on the
# environment's libraries and keep working if the environment is re-created.
# macOS does not support static linking, so there they are dynamically linked
# and need to be rebuilt if the environment is re-created.
#
# Re-running the script rebuilds and replaces the installed programs.

set -euo pipefail

# The ecoevolity commit pycoevolity is tested against.
pinned_commit="903756135a07"
ecoevolity_url="https://github.com/phyletica/ecoevolity.git"

usage() {
    cat <<EOF
Usage: $(basename "$0") [-h] [--commit REF] [--env NAME | --no-env] [--dynamic]
                [--jobs N] [--keep]

Build ecoevolity from source in a temporary directory and install its
programs in dev-env/bin.

Options:
  --commit REF  ecoevolity commit, branch, or tag to build
                (default: $pinned_commit).
  --env NAME    Conda environment in which to clone and build (default: pyco).
  --no-env      Clone and build with the tools on your PATH instead of in a
                conda environment.
  --dynamic     Link the programs dynamically. By default, they are statically
                linked on Linux (macOS does not support static linking).
  --jobs N      Number of parallel compile jobs (default: 4).
  --keep        Keep the temporary directory (clone and build) for
                inspection instead of deleting it.
  -h, --help    Show this message and exit.
EOF
}

commit="$pinned_commit"
env_name="pyco"
use_env=1
static=1
if [ "$(uname -s)" != "Linux" ]; then
    static=0
fi
jobs=4
keep=0
while [ $# -gt 0 ]; do
    case "$1" in
        -h|--help)
            usage
            exit 0
            ;;
        --commit|--env|--jobs)
            if [ $# -lt 2 ] || [ -z "$2" ]; then
                echo "ERROR: $1 requires a value" >&2
                exit 2
            fi
            case "$1" in
                --commit) commit="$2" ;;
                --env) env_name="$2" ;;
                --jobs) jobs="$2" ;;
            esac
            shift 2
            ;;
        --no-env)
            use_env=0
            shift
            ;;
        --dynamic)
            static=0
            shift
            ;;
        --keep)
            keep=1
            shift
            ;;
        *)
            echo "ERROR: unknown argument: $1" >&2
            usage >&2
            exit 2
            ;;
    esac
done

case "$jobs" in
    ''|*[!0-9]*|0)
        echo "ERROR: --jobs must be a positive integer: $jobs" >&2
        exit 2
        ;;
esac

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
bin_dir="$script_dir/bin"

if [ "$use_env" -eq 1 ]; then
    # The micromamba shell function is not available in scripts; use the
    # executable it wraps.
    conda_exe="${MAMBA_EXE:-$(command -v micromamba || command -v mamba || command -v conda || true)}"
    if [ -z "$conda_exe" ] || [ ! -x "$conda_exe" ]; then
        echo "ERROR: could not find micromamba, mamba, or conda; use --no-env" >&2
        echo "to build with the tools on your PATH" >&2
        exit 1
    fi
    if ! "$conda_exe" run -n "$env_name" true >/dev/null 2>&1; then
        echo "ERROR: could not run commands in conda environment '$env_name'." >&2
        echo "Create it with:" >&2
        echo "    micromamba create -f dev-env/environment.yml" >&2
        exit 1
    fi
    build_context="conda environment '$env_name'"
else
    build_context="tools on PATH"
fi

# Run a command in the build environment. (A function rather than an array
# prefix, because expanding an empty array under `set -u` fails in bash 3.2,
# the version macOS ships.)
in_env() {
    if [ "$use_env" -eq 1 ]; then
        "$conda_exe" run -n "$env_name" "$@"
    else
        "$@"
    fi
}

missing=()
for tool in git cmake make; do
    if ! in_env sh -c "command -v $tool" >/dev/null 2>&1; then
        missing+=("$tool")
    fi
done
if ! in_env sh -c 'command -v "${CXX:-c++}"' >/dev/null 2>&1; then
    missing+=("C++ compiler")
fi
if [ "${#missing[@]}" -gt 0 ]; then
    echo "ERROR: missing build tools (${build_context}): ${missing[*]}" >&2
    if [ "$use_env" -eq 1 ]; then
        echo "Update the environment with:" >&2
        echo "    micromamba update -n $env_name -f dev-env/environment.yml" >&2
    fi
    exit 1
fi

tmp_dir="$(mktemp -d -t pyco-ecoevolity-build.XXXXXX)"
cleanup() {
    if [ "$keep" -eq 1 ]; then
        echo "Keeping temporary directory: $tmp_dir"
    else
        rm -rf "$tmp_dir"
    fi
}
trap cleanup EXIT

src_dir="$tmp_dir/ecoevolity"

echo "==> Cloning ecoevolity (using ${build_context})"
# A full clone, because the commit may not be on the default branch, and
# the build records the commit's history info in the programs' version.
in_env git clone --quiet "$ecoevolity_url" "$src_dir"
if ! full_commit="$(in_env git -C "$src_dir" rev-parse --verify --quiet "${commit}^{commit}")"; then
    # Branches other than the default exist only as origin/<branch>.
    if ! full_commit="$(in_env git -C "$src_dir" rev-parse --verify --quiet "origin/${commit}^{commit}")"; then
        echo "ERROR: '$commit' is not a commit, branch, or tag of ecoevolity" >&2
        exit 1
    fi
fi
in_env git -C "$src_dir" checkout --quiet --detach "$full_commit"
echo "Checked out $commit ($full_commit)"

echo
build_args=(--threads -j "$jobs" --prefix "$script_dir")
link_type="dynamically linked"
if [ "$static" -eq 1 ]; then
    build_args+=(--static)
    link_type="statically linked"
fi
echo "==> Building ecoevolity (${link_type}) and installing it in $bin_dir"
in_env "$src_dir/build.sh" "${build_args[@]}"

if [ ! -x "$bin_dir/ecoevolity" ]; then
    echo "ERROR: the build finished, but $bin_dir/ecoevolity was not installed" >&2
    exit 1
fi

echo
echo "SUCCESS: ecoevolity $commit ($full_commit) is installed (${link_type}) in:"
echo "    $bin_dir"
