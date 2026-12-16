# ============================================================
# config.R — 경로·파라미터 단일 소스. 각 스크립트 맨 위에서 source("Script/config.R")
# 작업 디렉토리 = 2026hack/ (RStudio 는 2026hack.Rproj, sbatch 는 slurm/run.sh 가 맞춤)
# ============================================================

## ---- 매번 바꾸는 값 ----------------------------------------
DATA_DIR <- Sys.getenv("SEAAD_DATA", "/BiO2/Store/Dream-challenge")   # h5ad 4개 + validation.csv / test.csv (하위 폴더 OK)
OUT_DIR  <- Sys.getenv("SEAAD_OUT", file.path(getwd(), "out"))         # 산출물 (git 에 안 올라감)
N_CORES  <- 8
CHUNK    <- 200000      # h5ad 스트리밍 한 번에 읽는 세포 수
SEED     <- 0
TARGET   <- "6e10"      # 회귀 타깃 (Aβ, percent 6e10 positive area)
COVARS   <- c("cov_age", "cov_male", "cov_apoe4", "cov_pmi")

## ---- 데이터 파일 (DATA_DIR 아래에서 이름으로 찾음) ---------------
find_file <- function(pattern) {
  f <- list.files(DATA_DIR, pattern, recursive = TRUE, full.names = TRUE)
  if (length(f)) sort(f, decreasing = TRUE)[1] else NA_character_   # 여러 버전이면 최신 날짜
}
REGIONS <- data.frame(
  region = c("mtg", "a9", "stg", "itg"),
  split  = c("train", "train", "val", "test"),
  h5ad   = sapply(c("MTG", "A9", "STG", "ITG"), function(r) find_file(paste0("SEAAD_", r, "_.*\\.h5ad$"))),
  truth  = c(NA, NA, find_file("^validation.*\\.csv$"), find_file("^test.*\\.csv$")),
  row.names = c("mtg", "a9", "stg", "itg")
)
TRAIN <- REGIONS$region[REGIONS$split == "train"]
EVAL  <- REGIONS$region[REGIONS$split != "train"]

## ---- obs 컬럼 이름 (챌린지 Data wiki) ------------------------
DONOR <- "Donor ID"
QUANT <- c("6e10" = "percent 6e10 positive area", "AT8" = "percent AT8 positive area",
           "NeuN" = "percent NeuN positive area", "GFAP" = "percent GFAP positive area")

## ---- 산출물 경로: out_file("mtg", "donors.tsv") → OUT_DIR/mtg/donors.tsv ----
#   <region>/donors.tsv     도너 × (공변량 cov_* + 타깃 y_*)               1.Prep
#   <region>/pb.rds         list(sums = (도너·Subclass) × 유전자, groups)   1.Prep
#   <region>/mech_score.tsv 도너 × 기전 점수, mech_gene.tsv 도너 × "기전|유전자" z   2.Mechanism
out_file <- function(...) {
  f <- file.path(OUT_DIR, ...)
  dir.create(dirname(f), showWarnings = FALSE, recursive = TRUE)
  f
}

source("Script/Function/utils.R")
message("[config] DATA = ", DATA_DIR, "  OUT = ", OUT_DIR)
print(REGIONS[, c("split", "h5ad", "truth")])
