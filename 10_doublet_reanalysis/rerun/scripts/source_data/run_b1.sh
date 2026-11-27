#!/bin/bash
# Stage 3 B1 (2026-10-22): rebuild the Source Data from a mirror of the doublet rerun.
#   bash run_b1.sh main
# 1. make_copy.py: the copy of v4/build_source_data_v4.py (edits in SD_EDITS.tsv)
# 2. build_parts_dr.py: mouse blocks of the v3 layout from the mirror (candidate/source_data_v4/parts_DR/)
# 3. the copy: candidate/source_data_v4/Source_Data.xlsx, v4/source_data_manifest_v4.json, v4/report_source_data_v4.md
# Back up candidate/source_data_v4/ to candidate/source_data_v4.bak_before_DR/ before the first run (done 2026-10-22).
set -euo pipefail
V=${1:?mirror variant}
cd "$(dirname "$0")"
LOG=../../_run_logs/B1_source_data_${V}_$(date +%Y%m%d_%H%M%S).log
{
python3 make_copy.py
python3.13 build_parts_dr.py --mirror "$V"
python3.13 build_source_data_v4.py --mirror "$V"
} 2>&1 | tee "$LOG"
