#!/bin/bash
# 아무 단계나 SLURM 으로 돌리는 래퍼 (작업 디렉토리 = 2026hack/, 스크립트의 상대경로 기준). 서버 경로는 아래 "한 번만 고치기" 에서.
#   sbatch -J prep_mtg -c 4 --mem=64G slurm/run.sh Rscript Script/1.Prep.R mtg
#   sbatch -J reg      -c 4 --mem=32G slurm/run.sh Rscript Script/3.Regression.R
# 로그: logs/<jobname>_<jobid>.log (제출한 폴더 기준, sbatch -o 로 바꿀 수 있음)
#SBATCH -J seaad
#SBATCH -o logs/%x_%j.log
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")/..}"
# ---- 서버 환경에 맞게 한 번만 고치기 ----------------------------------------------
# source /BiO/Live/daystar/miniforge3/etc/profile.d/conda.sh && conda activate seaad
# export SEAAD_DATA=/BiO2/Store/Dream-challenge/data   # 기본값 (스크립트 설정 블록)
# export SEAAD_OUT=$PWD/out                       # 기본값 (스크립트 설정 블록)
# ------------------------------------------------------------------------------------
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8} MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
echo "[$(date)] $(hostname) SEAAD_DATA=${SEAAD_DATA:-/BiO2/Store/Dream-challenge/data} :: $*"
"$@"
echo "[$(date)] done"
