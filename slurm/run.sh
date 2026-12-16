#!/bin/bash
# 아무 단계나 SLURM 으로 돌리는 래퍼. 서버 경로는 아래 "한 번만 고치기" 에서.
#   sbatch -J donors -c 4  --mem=64G  slurm/run.sh Rscript 01_donors.R --region mtg,a9,stg,itg
#   sbatch -J pb_mtg -c 4  --mem=48G  slurm/run.sh Rscript 02_pseudobulk.R --region mtg --level Subclass,supertype
#   sbatch -J train  -c 16 --mem=16G  slurm/run.sh Rscript 04_train.R --model ridge,rf
# 로그: logs/<jobname>_<jobid>.log (제출한 폴더 기준, sbatch -o 로 바꿀 수 있음)
#SBATCH -J seaad
#SBATCH -o logs/%x_%j.log
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")/..}"
# ---- 서버 환경에 맞게 한 번만 고치기 ----------------------------------------------
# source /BiO/Live/daystar/miniforge3/etc/profile.d/conda.sh && conda activate seaad
# export SEAAD_ROOT=/BiO/Research/<프로젝트>/seaad
# ------------------------------------------------------------------------------------
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8} MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
echo "[$(date)] $(hostname) SEAAD_ROOT=${SEAAD_ROOT:-./work} :: $*"
"$@"
echo "[$(date)] done"
