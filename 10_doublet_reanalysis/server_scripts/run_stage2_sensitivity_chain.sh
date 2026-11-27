#!/usr/bin/env bash
# 2026-10-21: sensitivity core (r05, r15, noreinst) after the fold-change fix, one after another through run_downstream.sh.
set -Eeuo pipefail
export TZ=Asia/Tokyo
D=${DMD_SCI3_ROOT}/scripts/doublet_reanalysis_2026-10-20/run_downstream.sh
cd ${DMD_SCI3_ROOT}/doublet_reanalysis_2026-10-20
echo "$(date '+%F %T') start"
REDO=1 bash "$D" --variant r05 --steps core --run
bash "$D" --variant r15 --steps core --run
bash "$D" --variant noreinst --steps core --run
echo "$(date '+%F %T') done"
