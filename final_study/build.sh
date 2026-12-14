#!/bin/bash
set -e
if [ -z "$WM_PROJECT_DIR" ]; then
  echo 'Source OpenFOAM v2406 etc/bashrc before building.' >&2
  exit 1
fi
study_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export SWE_FINAL_BIN="$study_dir/generated/bin"
mkdir -p "$SWE_FINAL_BIN"
cd "$study_dir/solver"
wmake
