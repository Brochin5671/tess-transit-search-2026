#!/bin/bash
# The change round of RULES_DISCOVERY.md ("Change round", items 1 to 3): only the blocks V1 can
# affect, with the thresholds of steps 2 and 3 (copied into results/discovery_round/). No search
# block. Each block runs twice; the second pass retries only stars that ended in an error. A
# failing command stops the script.
set -e
cd "$(dirname "$0")"
D="uv run python -u discover.py"
P="--procs 16 --change-round"
step() { echo "=== $(date '+%F %T') $*"; }

step "K-A-r, K-B-r, INJ-A-r, INJ-B-r"
for b in K-A-r K-B-r INJ-A-r INJ-B-r; do for pass in 1 2; do $D run $b --confirm $b $P; done; done
step "scores"
$D score-k K-A-r --change-round
$D score-k K-B-r --change-round
$D score-inj INJ-A-r --change-round
$D score-inj INJ-B-r --change-round
step "done"
