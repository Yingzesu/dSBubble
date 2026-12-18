#!/bin/sh
set -eu
# No cleanup/reset in this independent workspace.
exec "${KIRA_BIN:-kira}" --parallel="${KIRA_PARALLEL:-4}" jobs.yaml
