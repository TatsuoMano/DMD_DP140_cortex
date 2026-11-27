#!/usr/bin/env bash
# 2026-10-21: rerun after the fold-change fix of downstream/cellwise/_common.R (explicit LogNormalize mean in FindMarkers).
# 1) replay L02 (must still reproduce the old tables), 2) main L02, L02w, L06, L07 (L00, L01, L03, L04 are unaffected).
set -Eeuo pipefail
export TZ=Asia/Tokyo
D=${DMD_SCI3_ROOT}/scripts/doublet_reanalysis_2026-10-20/run_downstream.sh
cd ${DMD_SCI3_ROOT}/doublet_reanalysis_2026-10-20
echo "$(date '+%F %T') start"
REDO=1 bash "$D" --variant replay --steps L02 --run
REDO=1 bash "$D" --variant main --steps L02,L02w,L06,L07 --run
echo "$(date '+%F %T') done"
