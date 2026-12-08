#!/usr/bin/env bash
# Build the optional comparison runner; source checkout is never vendored.
set -euo pipefail

revision=dafdc29acee5c4f25e777c6cffe56ecb39b0ec11
source_dir=${1:?Usage: build.sh UPSTREAM_CHECKOUT BUILD_DIRECTORY}
build_dir=${2:?Usage: build.sh UPSTREAM_CHECKOUT BUILD_DIRECTORY}
source_dir=$(cd "$source_dir" && pwd)
mkdir -p "$build_dir"
build_dir=$(cd "$build_dir" && pwd)
here=$(cd "$(dirname "$0")" && pwd)

if [[ $(git -C "$source_dir" rev-parse HEAD) != "$revision" ]]; then
  echo "Expected upstream revision $revision" >&2
  exit 1
fi
if git -C "$source_dir" submodule status --recursive | grep -qE '^[-+U]'; then
  echo "Initialize the pinned upstream submodules first." >&2
  exit 1
fi

cmake -S "$source_dir" -B "$build_dir" -DCMAKE_BUILD_TYPE=Release \
  -DUTILS_ENABLE_TESTS=OFF -DUTILS_BUILD_SHARED=OFF
cmake --build "$build_dir" --target utils_Clothoids_Static utils_UtilsLite_Static \
  utils_quarticRootsFlocke_Static utils_GenericContainer_Static --parallel "${JOBS:-4}"

# Upstream artifact names include a platform suffix. Locate the four
# static archives in the build tree rather than assuming that suffix.
find_lib() {
  local match
  match=$(find "$build_dir" "$source_dir" -name "lib${1}*_static.a" -print -quit)
  if [[ -z "$match" ]]; then
    echo "Could not locate upstream static archive: $1" >&2; return 1
  fi
  printf '%s' "$match"
}

"${CXX:-c++}" -std=c++17 -O2 -pthread \
  -I"$source_dir/src" \
  -I"$source_dir/submodules/UtilsLite/src" \
  -I"$source_dir/submodules/GenericContainer/include" \
  -I"$source_dir/submodules/quarticRootsFlocke/src" \
  -I"$source_dir/submodules/quarticRootsFlocke/include" \
  "$here/reference.cc" \
  "$(find_lib Clothoids)" "$(find_lib UtilsLite)" \
  "$(find_lib quarticRootsFlocke)" "$(find_lib GenericContainer)" \
  -o "$build_dir/reference"
echo "Runner: $build_dir/reference"
