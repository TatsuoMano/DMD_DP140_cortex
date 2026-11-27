#!/usr/bin/env bash
# Stage 2 core chain on ncnp-linux (2026-10-21): main core -> main L04 -> r05, r15, noreinst core, one after another,
# each through run_downstream.sh (its locks, thread cap, md5 checks and Telegram notifications). Stops at the first
# failure. Run from the reanalysis root:
#   setsid nohup bash .../run_stage2_core_chain.sh > downstream/stage2_core_chain.log 2>&1 < /dev/null &
set -Eeuo pipefail
export TZ=Asia/Tokyo
D=${DMD_SCI3_ROOT}/scripts/doublet_reanalysis_2026-10-20/run_downstream.sh
cd ${DMD_SCI3_ROOT}/doublet_reanalysis_2026-10-20
echo "$(date '+%F %T') chain start"
bash "$D" --variant main --steps core --run
bash "$D" --variant main --steps L04 --run
for v in r05 r15 noreinst; do
  bash "$D" --variant "$v" --steps core --run
done
echo "$(date '+%F %T') chain done"
