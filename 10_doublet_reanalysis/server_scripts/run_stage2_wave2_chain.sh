#!/usr/bin/env bash
# Stage 2 wave 2 on ncnp-linux (2026-10-21 night), main variant only (sensitivity variants run core steps only, addendum 1 A6
# D-e). Order: short and medium steps first, then L10 (CellChat, about 2.5 h), then L14 (allele pileup, 6-10 h). Each step
# goes through run_downstream.sh (locks, thread cap, md5 and gate checks, notifications). Stops at the first failure.
#   setsid nohup bash .../run_stage2_wave2_chain.sh > downstream/stage2_wave2_chain.log 2>&1 < /dev/null &
set -Eeuo pipefail
export TZ=Asia/Tokyo
D=${DMD_SCI3_ROOT}/scripts/doublet_reanalysis_2026-10-20/run_downstream.sh
cd ${DMD_SCI3_ROOT}/doublet_reanalysis_2026-10-20
echo "$(date '+%F %T') wave 2 chain start"
bash "$D" --variant main --steps L05a,L05b,L05c,L05d,L05a_old136,L05b_old136,L05c_old136,L05d_old136,L08,L09 --run
bash "$D" --variant main --steps L11,L04old8,L12,L13,L15 --run
bash "$D" --variant main --steps L10 --run
bash "$D" --variant main --steps L14 --run
echo "$(date '+%F %T') wave 2 chain done"
