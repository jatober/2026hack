#!/usr/bin/env bash
# SEA-AD DREAM challenge 데이터 다운로드 (공개 S3, 로그인 불필요). 서버에서 가장 먼저 백그라운드로 띄운다.
#   bash 00_download.sh                       # 전부 (~95GB) → $SEAAD_ROOT/raw
#   bash 00_download.sh small                 # 정답 csv 만 (val/test)
#   bash 00_download.sh itg                   # 파일 하나만 (itg|stg|mtg|a9)
#   sbatch -J dl -c 4 --mem=4G -o logs/dl_%j.log 00_download.sh
# S3 는 연결당 속도가 낮다(국내 측정 0.3~4MB/s). aria2c 가 있으면 파일당 16 구간 병렬, 없으면 파일별 curl 병렬.
# 이어받기 지원이라 끊기면 같은 명령을 다시 실행. 진행: ls -la $SEAAD_ROOT/raw
set -euo pipefail
cd "$(dirname "$0")"
ROOT=${SEAAD_ROOT:-$PWD/work}
OUT=$ROOT/raw
BASE=https://sea-ad-single-cell-profiling.s3.amazonaws.com/DREAM
mkdir -p "$OUT/logs"

declare -A BIG=(
  [itg]=SEAAD_ITG_RNAseq_DREAM.2025-10-15.h5ad   # test   11GB  (ITG, 하측두회)
  [stg]=SEAAD_STG_RNAseq_DREAM.2025-09-24.h5ad   # valid  16GB  (STG, 상측두회)
  [mtg]=SEAAD_MTG_RNAseq_DREAM.2025-07-15.h5ad   # train  32GB  (MTG, 중측두회)
  [a9]=SEAAD_A9_RNAseq_DREAM.2025-07-15.h5ad     # train  35GB  (PFC, Brodmann 9)
)
SMALL=(validation.csv test.csv)                  # 검증(STG)·테스트(ITG) 정답

size_of() { stat -c%s "$1" 2>/dev/null || stat -f%z "$1" 2>/dev/null || echo 0; }
remote_size() { curl -sI "$BASE/$1" | awk 'tolower($1)=="content-length:"{print $2}' | tr -d '\r'; }

get() {
  local f=$1 want have
  want=$(remote_size "$f")
  have=$(size_of "$OUT/$f")
  if [[ "$have" == "$want" && ! -e "$OUT/$f.aria2" ]]; then echo "[skip] $f"; return; fi
  echo "[get ] $f ($have / $want bytes) $(date +%T)"
  if command -v aria2c >/dev/null; then
    aria2c -c -x 16 -s 16 -k 64M --max-tries=0 --retry-wait=10 --summary-interval=300 \
      --console-log-level=warn -d "$OUT" -o "$f" "$BASE/$f"
  else
    curl -fL --retry 50 --retry-delay 10 --retry-all-errors -C - -sS -o "$OUT/$f" "$BASE/$f"
  fi
  have=$(size_of "$OUT/$f")
  [[ "$have" == "$want" ]] && echo "[ok  ] $f $(date +%T)" || { echo "[FAIL] $f size $have != $want"; return 1; }
}

for f in "${SMALL[@]}"; do get "$f"; done
what=${1:-all}
[[ "$what" == small ]] && exit 0
if [[ "$what" != all ]]; then get "${BIG[$what]}"; exit; fi

pids=()
for k in itg stg mtg a9; do
  get "${BIG[$k]}" > "$OUT/logs/dl_$k.log" 2>&1 &
  pids+=($!)
done
rc=0
for p in "${pids[@]}"; do wait "$p" || rc=1; done
tail -n 2 "$OUT"/logs/dl_*.log
echo "[done] $(date) rc=$rc"
ls -la "$OUT"
exit $rc
