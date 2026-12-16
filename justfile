# List available commands
[private]
default:
    @just --list

# Run core unit tests (optionally filter by test file name regex)
test-core filter="":
    bash tests/scripts/core.sh "{{filter}}"

# Run extended unit tests (slow; optionally filter by test file name regex)
test-extended filter="":
    bash tests/scripts/extended.sh "{{filter}}"

# Run R CMD check as CRAN would
test-cran:
    bash tests/scripts/cran.sh

# Check that roxygen documentation is up to date
test-docs:
    bash tests/scripts/documentation.sh

# Build and check the vignettes
test-vignettes:
    bash tests/scripts/vignettes.sh
