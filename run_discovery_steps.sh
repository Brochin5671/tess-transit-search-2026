#!/bin/bash
# Steps 2 and 3 of RULES_DISCOVERY.md, "Order and freeze": calibration, then the scored blocks.
# No change round and no search block. Each block runs twice; the second pass retries only
# stars that ended in an error. A failing command stops the script.
set -e
cd "$(dirname "$0")"
D="uv run python -u discover.py"
P="--procs 16"
step() { echo "=== $(date '+%F %T') $*"; }

step "step 2: inverted blocks IA and IC"
for b in IA IC; do for pass in 1 2; do $D run $b --confirm $b $P; done; done
step "step 2: thresholds"
$D threshold IA
$D threshold IC
step "step 2: inverted check blocks IB and ID"
for b in IB ID; do for pass in 1 2; do $D run $b --confirm $b $P; done; done
$D check IB
$D check ID

step "step 3: EB, K, INJ-A, INJ-B"
for b in EB K-A K-B INJ-A INJ-B; do for pass in 1 2; do $D run $b --confirm $b $P; done; done
step "step 3: scores"
$D score-eb EB
$D score-k K-A
$D score-k K-B
$D score-inj INJ-A
$D score-inj INJ-B
step "done"
