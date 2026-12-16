#!/usr/bin/env bash
set -euo pipefail

# Run from the project root regardless of where the script is called from
cd "$(dirname "${BASH_SOURCE[0]}")/../.."
source tests/scripts/_common.sh

export RBMI_CACHE_DIR="${RBMI_CACHE_DIR:-$(pwd)/local}"
export RBMI_TEST_EXTENDED=FALSE
export RBMI_TEST_CORE=TRUE

print_debug

FILTER="${1:-}"

if [[ -n "${FILTER}" ]]; then
    Rscript -e "devtools::test(filter = '${FILTER}', stop_on_failure = TRUE)"
else
    Rscript -e "devtools::test(stop_on_failure = TRUE)"
fi
