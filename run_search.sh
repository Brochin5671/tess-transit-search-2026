#!/bin/bash
# Step 8 of RULES_DISCOVERY.md, "Order and freeze": blocks SEARCH-A and SEARCH-B with the frozen
# method (see "Search with a missed mark"). Each block runs twice; the second pass retries only
# stars that ended in an error. A failing command stops the script.
set -e
cd "$(dirname "$0")"
D="uv run python -u discover.py"
step() { echo "=== $(date '+%F %T') $*"; }
for b in SEARCH-A SEARCH-B; do
  step "$b"
  for pass in 1 2; do $D run $b --confirm $b --procs 16; done
done
step "done"
