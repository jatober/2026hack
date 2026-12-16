"""경로·상수·영역 목록. 모든 스크립트가 여기서만 경로를 읽는다.

작업 폴더는 환경변수 SEAAD_ROOT 로 바꾼다 (기본: 2026hack/work, git 미추적).
  export SEAAD_ROOT=/BiO/Research/.../seaad     # 서버
  export SEAAD_ROOT=$PWD/work_toy               # 가짜 데이터로 연습 (99_toy_data.py)
"""
import os
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]  # 2026hack/
ROOT = Path(os.environ.get("SEAAD_ROOT", HERE / "work"))
RAW = ROOT / "raw"  # 원본 다운로드 (00_download.sh)
PROC = ROOT / "proc"  # 도너 표, pseudobulk (01, 02)
FEAT = ROOT / "feat"  # 도너 단위 feature (03)
OUT = ROOT / "out"  # 예측·지표·그림 (04)

SEED = 0
CHUNK = int(os.environ.get("SEAAD_CHUNK", 50_000))  # h5ad 스트리밍 시 한 번에 읽는 세포 수 (16GB RAM 기준)

# ----------------------------------------------------------------------------
# 영역(= h5ad 하나) 목록
#   h5ad  : 원본. X = log-normalized(CP10k), layers/UMIs = raw count, 36,601 genes
#   split : train(라벨 obs 에 있음) / val(리더보드, 정답 validation.csv) / test(최종, 정답 test.csv)
#   truth : 정답 csv (train 은 None → obs 에서 읽음)
# ----------------------------------------------------------------------------
REGIONS = {
    "mtg": dict(h5ad=RAW / "SEAAD_MTG_RNAseq_DREAM.2025-07-15.h5ad", split="train", truth=None),  # 중측두회 BA21
    "a9": dict(h5ad=RAW / "SEAAD_A9_RNAseq_DREAM.2025-07-15.h5ad", split="train", truth=None),  # 전전두엽 BA9
    "stg": dict(h5ad=RAW / "SEAAD_STG_RNAseq_DREAM.2025-09-24.h5ad", split="val", truth=RAW / "validation.csv"),
    "itg": dict(h5ad=RAW / "SEAAD_ITG_RNAseq_DREAM.2025-10-15.h5ad", split="test", truth=RAW / "test.csv"),
    # 99_toy_data.py 가 만드는 가짜 영역 (파이프라인 연습용)
    "toy_tr": dict(h5ad=RAW / "toy_train.h5ad", split="train", truth=None),
    "toy_va": dict(h5ad=RAW / "toy_val.h5ad", split="val", truth=RAW / "toy_val.csv"),
    "toy_te": dict(h5ad=RAW / "toy_test.h5ad", split="test", truth=RAW / "toy_test.csv"),
}

# obs 컬럼 이름 (챌린지 Data wiki 기준)
DONOR = "Donor ID"
CELLTYPE_LEVELS = ("Class", "Subclass", "supertype")  # 3 / 24 / 139 types
UMI_LAYER = "layers/UMIs"


def ensure_dirs():
    for d in (RAW, PROC, FEAT, OUT):
        d.mkdir(parents=True, exist_ok=True)
