#!/usr/bin/env bash
# Check (never rewrite) the uncrustify style of C++ files changed since the merge base with a base ref,
# including staged, unstaged and untracked files.
# Usage: check_changed_style.sh [-b <builddir>] [-r <base-ref>] [files...]
#   -b  build dir whose CMakeCache.txt gives UNCRUSTIFY_EXECUTABLE (default: first build*/ that has one)
#   -r  base ref (default: origin/develop); the diff is taken against merge-base(<base-ref>, HEAD)
#   UNCRUSTIFY=/path/to/uncrustify overrides the executable.
# Exit: 0 all pass (or nothing to check), 1 a file fails, 2 usage error or uncrustify missing.
set -euo pipefail

build_dir=""
base=origin/develop
while getopts "b:r:h" opt; do
  case $opt in
    b) build_dir=$(realpath "$OPTARG") ;;
    r) base=$OPTARG ;;
    *) sed -n '2,8p' "$0"; exit 2 ;;
  esac
done
shift $((OPTIND - 1))

# File arguments are relative to the caller's directory; resolve them before moving to the repo root.
args=()
for f in "$@"; do args+=("$(realpath -m "$f")"); done

repo=$(git rev-parse --show-toplevel)
cd "$repo"

uncrustify=${UNCRUSTIFY:-}
if [[ -z $uncrustify ]]; then
  for cache in ${build_dir:+"$build_dir/CMakeCache.txt"} build*/CMakeCache.txt; do
    [[ -f $cache ]] || continue
    uncrustify=$(sed -n 's/^UNCRUSTIFY_EXECUTABLE:[A-Z]*=//p' "$cache")
    [[ -n $uncrustify ]] && break
  done
fi
[[ -x ${uncrustify:-} ]] || { echo "uncrustify not found: set UNCRUSTIFY or pass -b <builddir>" >&2; exit 2; }

if (( ${#args[@]} )); then
  files=("${args[@]}")
else
  git rev-parse -q --verify "$base^{commit}" >/dev/null || { echo "unknown base ref: $base" >&2; exit 2; }
  # Same scope as CI (coreComponents_ and main_uncrustify_check; excludes "cmake" and "constitutive/HPCReact").
  mapfile -t files < <( { git diff --name-only --diff-filter=d --merge-base "$base" -- src
                          git ls-files --others --exclude-standard -- src; } \
    | sort -u | grep -E '^src/(coreComponents|main)/.*\.(cpp|hpp|cxx|hxx|cc|c|h|hh)$' \
    | grep -vE 'cmake|constitutive/HPCReact' || true )
fi
(( ${#files[@]} )) || { echo "No changed C++ files under src/coreComponents or src/main."; exit 0; }

echo "uncrustify: $uncrustify ($("$uncrustify" --version))"
checked=0 failed=0 missing=0
for f in "${files[@]}"; do
  if [[ ! -f $f ]]; then
    echo "MISSING: $f" >&2
    missing=1
    continue
  fi
  checked=$((checked + 1))
  if ! "$uncrustify" -q -c src/uncrustify.cfg --check "$f" >/dev/null 2>&1; then
    echo "FAIL: ${f#"$repo"/}"
    failed=1
  fi
done
if (( failed )); then
  echo "Fix a file you changed: $uncrustify -c src/uncrustify.cfg --replace --no-backup <file>"
  exit 1
fi
(( missing )) && exit 2
echo "PASS: $checked file(s)"
