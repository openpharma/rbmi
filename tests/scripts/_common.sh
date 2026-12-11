#!/usr/bin/env bash
# Shared helpers for the test scripts. Source this file, don't run it directly.


print_debug() {
    echo "
Debug:
-------
PWD                 = $(pwd)
RBMI_TEST_CORE      = ${RBMI_TEST_CORE:-}
RBMI_TEST_EXTENDED  = ${RBMI_TEST_EXTENDED:-}
RBMI_CACHE_DIR      = ${RBMI_CACHE_DIR:-}
CI                  = ${CI:-}

"
}
