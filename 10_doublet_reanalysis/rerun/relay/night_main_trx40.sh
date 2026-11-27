#!/usr/bin/env bash
# Night of 2026-10-21 (runs on the Mac): once main L12 has an ok row on ncnp-linux, relay the main hand-over to ncnp-trx40
# (through the resumable stage dir) and run the trx40 steps T00, T01, T03, then T02 (scDRS, 8-12 h) through the trx40 driver.
# Stops at the first failure. Log: Analysis/2026-10-20_doublet_reanalysis/rerun/relay/night_main_trx40.log
set -Eeuo pipefail
cd "$(dirname "$0")/../.."
LINUX_STEPS=${DMD_SCI3_ROOT}/doublet_reanalysis_2026-10-20/downstream/main/steps.tsv
TRX_DRIVER='~/projects/DMD-research/doublet_reanalysis_2026-10-20/scripts/run_downstream.sh'
echo "$(date '+%F %T') waiting for main L12 on ncnp-linux"
until ssh -o ConnectTimeout=30 -o BatchMode=yes ncnp-linux "awk -F'\t' '\$1==\"L12\" && \$5==\"ok\"' $LINUX_STEPS | grep -q ." 2>/dev/null; do sleep 300; done
echo "$(date '+%F %T') L12 ok; relaying main"
bash rerun/relay/T00s_relay_via_mac.sh --variant main --stage-dir ~/Library/Caches/dr_relay/stage --run
echo "$(date '+%F %T') relay done; trx40 T00, T01, T03"
ssh -o ConnectTimeout=30 ncnp-trx40 "export TZ=Asia/Tokyo; bash $TRX_DRIVER --variant main --steps T00,T01,T03 --run"
echo "$(date '+%F %T') trx40 T02 (scDRS)"
ssh -o ConnectTimeout=30 ncnp-trx40 "export TZ=Asia/Tokyo; bash $TRX_DRIVER --variant main --steps T02 --run"
echo "$(date '+%F %T') night trx40 chain done"
