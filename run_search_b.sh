#!/bin/bash
# Restart of SEARCH-B after the Gaia service returned HTTP 503 during the cone prefetch of
# run_search.sh (2026-12-17 14:53), before any SEARCH-B star ran. Same command and method. A
# failed command is tried again after 2 minutes, up to 5 times; stars already done are skipped.
cd "$(dirname "$0")"
step() { echo "=== $(date '+%F %T') $*"; }
step "SEARCH-B (restart)"
for pass in 1 2; do
  for try in 1 2 3 4 5; do
    uv run python -u discover.py run SEARCH-B --confirm SEARCH-B --procs 16 && break
    step "command failed, try $try; waiting 2 minutes"; sleep 120
  done
done
step "done"
