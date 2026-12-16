# ============================================================
# config.R  —  경로 / 영역 / 파라미터 단일 소스 (single source of truth)
#
# 사용법: 각 스크립트 맨 위에서 한 줄만
#   source("Script/config.R")
# 작업 디렉토리 = 2026hack/ (RStudio 에서 2026hack.Rproj 를 열면 자동, sbatch 는 slurm/run.sh 가 맞춤)
#
# toy 데이터로 연습할 때는 source 전에 USE_TOY <- TRUE  (→ ./work_toy 사용)
# ============================================================

## ---- 매번 바꾸는 값 (여기만 수정) ------------------------
BASE_DIR <- Sys.getenv("SEAAD_ROOT", "/BiO2/Research/<프로젝트>/seaad")   # ← 서버 데이터 폴더 (~95GB + 산출물 수 GB)
N_CORES  <- 8          # saveRDS.pigz / readRDS.gz / ranger 스레드
CHUNK    <- 50000      # h5ad 스트리밍 시 한 번에 읽는 세포 수 (16GB RAM 기준, 서버면 200000)
SEED     <- 0
TARGET   <- "6e10"     # 회귀 타깃: Aβ (percent 6e10 positive area). 이 저장소는 이 하나만 본다

if (!exists("USE_TOY")) USE_TOY <- FALSE

## ============================================================
## ---- 아래는 파생값: 보통 수정 불필요 ----
## ============================================================
ROOT <- if (USE_TOY) file.path(getwd(), "work_toy") else BASE_DIR

RAW_DIR   <- file.path(ROOT, "raw")            # 원본 h5ad + 정답 csv (서버에서 받아 둔 것)
DONOR_DIR <- file.path(ROOT, "1_Donor")        # 도너 표, 도너 × 세포타입 세포 수 (1.Prep.R)
PB_DIR    <- file.path(ROOT, "1_Pseudobulk")   # 도너 × Subclass UMI 합 (1.Prep.R)
MECH_DIR  <- file.path(ROOT, "2_Mechanism")    # 기전 점수 + 기전 유전자 발현 (2.Mechanism_score.R)
REG_DIR   <- file.path(ROOT, "3_Regression")   # 회귀 계수 표 + 그림 (3.Regression.R)
PRED_DIR  <- file.path(ROOT, "4_Predict")      # 기전 점수로 예측한 val/test 점수 (4.Predict.R)

# ----------------------------------------------------------------------------
# 영역(= h5ad 하나) 목록
#   h5ad  : 원본. X = log-normalized(CP10k), layers/UMIs = raw count, 36,601 genes
#   split : train(라벨 obs 에 있음) / val(리더보드, 정답 validation.csv) / test(최종, 정답 test.csv)
#   truth : 정답 csv (train 은 NULL → obs 에서 읽음)
# ----------------------------------------------------------------------------
REGIONS <- list(
  mtg = list(h5ad = file.path(RAW_DIR, "SEAAD_MTG_RNAseq_DREAM.2025-07-15.h5ad"), split = "train", truth = NULL),  # 중측두회 BA21
  a9  = list(h5ad = file.path(RAW_DIR, "SEAAD_A9_RNAseq_DREAM.2025-07-15.h5ad"),  split = "train", truth = NULL),  # 전전두엽 BA9
  stg = list(h5ad = file.path(RAW_DIR, "SEAAD_STG_RNAseq_DREAM.2025-09-24.h5ad"), split = "val",   truth = file.path(RAW_DIR, "validation.csv")),
  itg = list(h5ad = file.path(RAW_DIR, "SEAAD_ITG_RNAseq_DREAM.2025-10-15.h5ad"), split = "test",  truth = file.path(RAW_DIR, "test.csv")),
  # 99.Toy_data.R 가 만드는 가짜 영역 (USE_TOY <- TRUE 일 때)
  toy_tr = list(h5ad = file.path(RAW_DIR, "toy_train.h5ad"), split = "train", truth = NULL),
  toy_va = list(h5ad = file.path(RAW_DIR, "toy_val.h5ad"),   split = "val",   truth = file.path(RAW_DIR, "toy_val.csv")),
  toy_te = list(h5ad = file.path(RAW_DIR, "toy_test.h5ad"),  split = "test",  truth = file.path(RAW_DIR, "toy_test.csv"))
)

# split 별 영역 이름 (USE_TOY 에 맞춰 toy / 실제 중 하나만)
regions_of <- function(split) {
  r <- names(REGIONS)
  r[sapply(REGIONS, function(v) v$split == split) & startsWith(r, "toy") == USE_TOY]
}
ALL_REGIONS <- c(regions_of("train"), regions_of("val"), regions_of("test"))

# obs 컬럼 이름 (챌린지 Data wiki 기준)
DONOR           <- "Donor ID"
CELLTYPE_LEVELS <- c("Class", "Subclass", "supertype")   # 3 / 24 / 139 types
UMI_LAYER       <- "layers/UMIs"

# 산출물 파일 이름 규칙 (스크립트끼리는 이 함수로만 주고받는다)
#   donors_tsv("mtg")               -> 1_Donor/mtg/donors.tsv              도너당 1행: 공변량 + 타깃(y_*) + n_cells
#   counts_tsv("mtg", "Subclass")   -> 1_Donor/mtg/counts_Subclass.tsv     도너 × 세포타입 세포 수
#   pb_rds("mtg", "Subclass")       -> 1_Pseudobulk/mtg/pb_Subclass.rds    list(sums = 그룹 × 유전자 dgCMatrix, groups, genes)
#   score_tsv("mtg")                -> 2_Mechanism/score/mtg.tsv           도너 × 기전 점수 (M01_Abeta ...)
#   gene_tsv("mtg")                 -> 2_Mechanism/gene/mtg.tsv            도너 × "기전|유전자" z 값 (구성비는 "M07|Sst")
donors_tsv <- function(region)        file.path(DONOR_DIR, region, "donors.tsv")
counts_tsv <- function(region, level) file.path(DONOR_DIR, region, paste0("counts_", level, ".tsv"))
pb_rds     <- function(region, level) file.path(PB_DIR, region, paste0("pb_", level, ".rds"))
score_tsv  <- function(region)        file.path(MECH_DIR, "score", paste0(region, ".tsv"))
gene_tsv   <- function(region)        file.path(MECH_DIR, "gene", paste0(region, ".tsv"))

for (d in c(RAW_DIR, DONOR_DIR, PB_DIR, MECH_DIR, REG_DIR, PRED_DIR)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
message("[config] ROOT = ", ROOT, if (USE_TOY) "  (toy)" else "")
