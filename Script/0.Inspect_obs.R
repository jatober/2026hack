### 0. 실제 h5ad 하나를 열어 구조와 obs 를 직접 본다 (행렬은 읽지 않음 → 메모리 수 GB, 1~2분)
# 출력: 없음 (화면 확인용). RStudio 에서 섹션 단위로 실행.  Rscript Script/0.Inspect_obs.R stg  도 됨

library(data.table)
library(Matrix)
library(hdf5r)
source("Script/Function/utils.R")         # 작업 디렉토리 = 2026hack/ (getwd() 확인)
source("Script/Function/h5ad_stream.R")   # with_h5, obs_columns, read_obs, read_var_names

## ---- 설정 ----------------------------------------------------
DATA_DIR <- Sys.getenv("SEAAD_DATA", "/BiO2/Store/Dream-challenge/data")
H5AD  <- c(mtg = "SEAAD_MTG_RNAseq_DREAM.2025-07-15.h5ad",
           a9  = "SEAAD_A9_RNAseq_DREAM.2025-07-15.h5ad",
           stg = "SEAAD_STG_RNAseq_DREAM.2025-09-24.h5ad",
           itg = "SEAAD_ITG_RNAseq_DREAM.2025-10-15.h5ad")
REGION <- "mtg"
args <- commandArgs(trailingOnly = TRUE)
if (length(args)) REGION <- args[1]
DONOR <- "Donor ID"
TARGET <- "percent 6e10 positive area"


################################################################################
## 함수
################################################################################

# 파일 안 그룹/데이터셋 이름 (obs, var, X, layers/..., obsm/... 가 있는지)
h5_tree <- function(path) with_h5(path, function(h) {
  top <- names(h)
  sub <- function(k) if (k %in% top && inherits(h[[k]], "H5Group")) names(h[[k]]) else character(0)
  list(top = top, layers = sub("layers"), obsm = sub("obsm"), uns = sub("uns"),
       X_shape = if ("X" %in% top && inherits(h[["X"]], "H5Group")) h5_attr(h[["X"]], "shape") else NA)
})

# 컬럼별 요약: 타입, 결측 수, 고유값 수, 예시 값
obs_overview <- function(obs) data.frame(
  column   = names(obs),
  class    = sapply(obs, function(v) class(v)[1]),
  n_na     = sapply(obs, function(v) sum(is.na(v))),
  n_unique = sapply(obs, function(v) length(unique(v))),
  example  = sapply(obs, function(v) paste(head(unique(as.character(v[!is.na(v)])), 3), collapse = " | ")),
  row.names = NULL)


################################################################################
##Run
################################################################################
h5ad <- file.path(DATA_DIR, H5AD[[REGION]])
message("===== ", REGION, "  ", h5ad, "  (", round(file.size(h5ad) / 1e9, 1), " GB)")

## 1) 파일 구조
tree <- h5_tree(h5ad); print(tree)

## 2) obs 컬럼 전체 이름
cols <- obs_columns(h5ad); print(cols)

## 3) obs 전체 읽기 (세포 × 컬럼, 행렬은 안 읽음)
obs <- read_obs(h5ad)
message("세포 ", format(nrow(obs), big.mark = ","), " × 컬럼 ", ncol(obs))
print(head(obs, 3))
print(obs_overview(obs), right = FALSE)

## 4) 1.Prep.R 이 쓰는 컬럼이 실제로 있는지
need <- c(DONOR, "Subclass", "Age at Death", "Sex", "APOE Genotype", "PMI",
          "percent 6e10 positive area", "percent AT8 positive area", "percent NeuN positive area", "percent GFAP positive area")
print(data.frame(column = need, present = need %in% names(obs)))

## 5) 도너·세포타입·정답
message("도너 ", length(unique(obs[[DONOR]])), " / Subclass ", length(unique(obs$Subclass)))
print(sort(table(obs$Subclass), decreasing = TRUE))
print(summary(as.vector(table(obs[[DONOR]]))))                       # 도너당 세포 수
if (TARGET %in% names(obs)) {                                        # train 만 obs 에 정답 (val/test 는 csv)
  y <- suppressWarnings(as.numeric(as.character(obs[[TARGET]])))[!duplicated(obs[[DONOR]])]
  message(TARGET, " — 도너 단위: 결측 ", sum(is.na(y))); print(summary(y))
} else message(TARGET, " 은 obs 에 없음 (val/test → 정답 csv)")

## 6) 유전자 이름
genes <- read_var_names(h5ad); message("유전자 ", length(genes)); print(head(genes, 10))


###Rstudio
# View(obs_overview(obs))
# table(obs$Sex[!duplicated(obs[[DONOR]])]); table(obs[["APOE Genotype"]][!duplicated(obs[[DONOR]])])
# grep("Braak|Thal|CERAD|ADNC|percent", names(obs), value = TRUE)    # 다른 병리 컬럼
# obs[obs[[DONOR]] == obs[[DONOR]][1], ][1:5, ]                       # 도너 한 명의 세포
