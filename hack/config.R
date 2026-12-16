# 경로·상수·영역 목록. 모든 스크립트가 여기서만 경로를 읽는다.
#
# 작업 폴더는 환경변수 SEAAD_ROOT 로 바꾼다 (기본: 2026hack/work, git 미추적).
#   export SEAAD_ROOT=/BiO/Research/.../seaad     # 서버
#   export SEAAD_ROOT=$PWD/work_toy               # 가짜 데이터로 연습 (99_toy_data.R)

ROOT <- Sys.getenv("SEAAD_ROOT", file.path(HERE, "work"))
RAW <- file.path(ROOT, "raw")    # 원본 다운로드 (00_download.R)
PROC <- file.path(ROOT, "proc")  # 도너 표, pseudobulk (01, 02)
FEAT <- file.path(ROOT, "feat")  # 도너 단위 feature (03)
OUT <- file.path(ROOT, "out")    # 예측·지표 (04)

SEED <- 0L
CHUNK <- as.integer(Sys.getenv("SEAAD_CHUNK", "50000"))  # h5ad 스트리밍 시 한 번에 읽는 세포 수 (16GB RAM 기준)

# ----------------------------------------------------------------------------
# 영역(= h5ad 하나) 목록
#   h5ad  : 원본. X = log-normalized(CP10k), layers/UMIs = raw count, 36,601 genes
#   split : train(라벨 obs 에 있음) / val(리더보드, 정답 validation.csv) / test(최종, 정답 test.csv)
#   truth : 정답 csv (train 은 NULL → obs 에서 읽음)
# ----------------------------------------------------------------------------
REGIONS <- list(
  mtg = list(h5ad = file.path(RAW, "SEAAD_MTG_RNAseq_DREAM.2025-07-15.h5ad"), split = "train", truth = NULL),  # 중측두회 BA21
  a9 = list(h5ad = file.path(RAW, "SEAAD_A9_RNAseq_DREAM.2025-07-15.h5ad"), split = "train", truth = NULL),    # 전전두엽 BA9
  stg = list(h5ad = file.path(RAW, "SEAAD_STG_RNAseq_DREAM.2025-09-24.h5ad"), split = "val", truth = file.path(RAW, "validation.csv")),
  itg = list(h5ad = file.path(RAW, "SEAAD_ITG_RNAseq_DREAM.2025-10-15.h5ad"), split = "test", truth = file.path(RAW, "test.csv")),
  # 99_toy_data.R 가 만드는 가짜 영역 (파이프라인 연습용)
  toy_tr = list(h5ad = file.path(RAW, "toy_train.h5ad"), split = "train", truth = NULL),
  toy_va = list(h5ad = file.path(RAW, "toy_val.h5ad"), split = "val", truth = file.path(RAW, "toy_val.csv")),
  toy_te = list(h5ad = file.path(RAW, "toy_test.h5ad"), split = "test", truth = file.path(RAW, "toy_test.csv"))
)

# obs 컬럼 이름 (챌린지 Data wiki 기준)
DONOR <- "Donor ID"
CELLTYPE_LEVELS <- c("Class", "Subclass", "supertype")  # 3 / 24 / 139 types
UMI_LAYER <- "layers/UMIs"

ensure_dirs <- function() {
  for (d in c(RAW, PROC, FEAT, OUT)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
}
