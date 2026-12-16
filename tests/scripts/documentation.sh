#!/usr/bin/env bash
set -euo pipefail

# Run from the project root regardless of where the script is called from
cd "$(dirname "${BASH_SOURCE[0]}")/../.."
source tests/scripts/_common.sh

print_debug

Rscript - <<EOF
    options(crayon.enabled = TRUE, cli.dynamic = FALSE)
    devtools::document()
EOF

if [ -n "${GITHUB_ACTIONS:-}" ]; then
    git config --global --add safe.directory /__w/rbmi/rbmi
fi
if [ -z "$(git status --porcelain -- man NAMESPACE DESCRIPTION)" ]; then
    echo "Is Clean"
else
    echo "Changes Detected"
    # Print the status so user can see it in log
    git status -- man NAMESPACE DESCRIPTION
    exit 2
fi
