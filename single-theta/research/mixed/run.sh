#!/bin/sh
set -eu
# Preserve saved input/output; no cleanup.
exec "${KIRA_BIN:-kira}" --parallel="${KIRA_PARALLEL:-4}" jobs.yaml
