#!/usr/bin/env bash
set -euo pipefail

# Run from the project root regardless of where the script is called from
cd "$(dirname "${BASH_SOURCE[0]}")/../.."
source tests/scripts/_common.sh

export RBMI_CACHE_DIR="$(mktemp -d)"
trap 'rm -rf "${RBMI_CACHE_DIR}"' EXIT
export RBMI_TEST_EXTENDED=FALSE
export RBMI_TEST_CORE=TRUE

print_debug

Rscript vignettes/build.R
