### 1. 도너 표 — obs 만 읽어서 도너당 1행 (공변량 + 타깃) + 도너 × 세포타입 세포 수
# 목적: h5ad 의 X 는 안 읽고 obs(세포 메타데이터)만 읽는다 (영역당 1~3분).
#       train(mtg, a9) 은 obs 에 라벨이 있고, val/test(stg, itg) 는 정답 csv 를 붙인다.
# 출력: 1_Donor/<region>/donors.tsv          (V1 = Donor ID, y_* = 정수/실수 타깃)
#       1_Donor/<region>/counts_<level>.tsv  (도너 × 세포타입 세포 수)
#       1_Donor/<region>/obs_summary.txt     (h5ad 구조 + obs 컬럼 요약)
# 체크: - val/test: 정답 csv 와 도너 ID 가 전부 맞아야 함 ("불일치 0")
#       - 마지막 표: train 도너가 val/test 에도 있으면 누수 → 분할 전략 재검토
# 주의: 섹션 단위 인터랙티브 실행 가정. sbatch 로 돌릴 땐 영역을 인자로:
#         sbatch -J donors -c 4 --mem=64G slurm/run.sh Rscript Script/1.Donors.R mtg,a9,stg,itg

library(data.table)
source("Script/config.R")
source("Script/Function/h5ad_stream.R")
source("Script/Function/labels.R")
source("Script/Function/fread.i.o.R")

## ---- 설정 ----------------------------------------------------
RUN_REGIONS <- ALL_REGIONS                       # 예: c("itg") — 받아진 영역부터
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0) RUN_REGIONS <- strsplit(args[1], ",")[[1]]   # sbatch 인자


################################################################################
## 함수
################################################################################

# 정답 csv (pandas 저장이라 첫 열이 이름 없는 index → fread 가 V1 으로 읽음) → rownames = Donor ID
read_truth <- function(path) {
  t <- fread(path, data.table = FALSE, na.strings = c("", "NA", "NaN", "nan", "None"))
  if ("V1" %in% colnames(t)) t$V1 <- NULL
  rownames(t) <- as.character(t[[DONOR]])
  t[[DONOR]] <- NULL
  t
}

# obs 컬럼 요약 (dtype / 고유값 수 / 결측 비율 / 예시)
summarise_obs <- function(obs) {
  sapply(colnames(obs), function(c) {
    s <- obs[[c]]
    ex <- paste(head(unique(as.character(s[!is.na(s)])), 6), collapse = ", ")
    sprintf("%-45s %-10s nunique=%-8d NaN=%.2f  e.g. %s", c, class(s)[1], length(unique(s)), mean(is.na(s)), ex)
  })
}

# 도너 안에서 값이 하나뿐인 컬럼 = 도너 단위 공변량 (NA 도 값 하나로 셈)
donor_level_cols <- function(obs, dcode) {
  cols <- setdiff(colnames(obs), DONOR)
  is_const <- sapply(cols, function(c) {
    code <- as.integer(factor(obs[[c]], exclude = NULL))
    B <- max(code) + 1
    key <- unique(dcode * B + code)
    !anyDuplicated((key - 1) %/% B)
  })
  cols[is_const]
}

make_donor_table <- function(region) {
  cfg <- REGIONS[[region]]
  message("\n===== ", region, " (", cfg$split, ") ", basename(cfg$h5ad))
  obs <- read_obs(cfg$h5ad)
  message("세포 ", format(nrow(obs), big.mark = ","), ", obs 컬럼 ", ncol(obs))
  summ <- summarise_obs(obs)
  out_dir <- dirname(donors_tsv(region))
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  writeLines(c(describe(cfg$h5ad), "", paste("cells", nrow(obs)), summ), file.path(out_dir, "obs_summary.txt"))
  cat(summ, sep = "\n")

  if (!DONOR %in% colnames(obs)) stop("'", DONOR, "' 컬럼 없음")
  donor  <- as.character(obs[[DONOR]])
  donors <- sort(unique(donor))
  dcode  <- match(donor, donors)

  #1. 도너 단위 컬럼
  const <- donor_level_cols(obs, dcode)
  first <- match(donors, donor)
  don <- data.frame(row.names = donors, check.names = FALSE)
  for (c in const) {
    v <- obs[[c]][first]
    don[[c]] <- if (is.factor(v)) as.character(v) else v
  }
  don$n_cells <- tabulate(dcode, length(donors))
  message("도너 ", length(donors), ", 도너 단위 컬럼 ", length(const), ": ", paste(const, collapse = ", "))

  #2. 타깃: train 은 obs, val/test 는 정답 csv
  tgt <- donor_targets(don)
  if (!is.null(cfg$truth) && file.exists(cfg$truth)) {
    truth <- read_truth(cfg$truth)
    miss <- union(setdiff(donors, rownames(truth)), setdiff(rownames(truth), donors))
    message("정답 csv ", nrow(truth), " 도너, h5ad 와 불일치 ", length(miss), ": ", paste(head(miss, 10), collapse = ", "))
    tgt <- donor_targets(truth)[donors, , drop = FALSE]
    rownames(tgt) <- donors
    for (c in colnames(truth)) don[[c]] <- truth[donors, c]   # 정답 값으로 덮기
  }
  colnames(tgt) <- paste0("y_", colnames(tgt))
  don <- cbind(don, tgt)
  don$region <- region
  don$split  <- cfg$split
  Fwrite(don, donors_tsv(region))

  #3. 도너 × 세포타입 세포 수
  for (lv in intersect(CELLTYPE_LEVELS, colnames(obs))) {
    ct <- as.data.frame.matrix(table(factor(donor, donors), as.character(obs[[lv]])))
    Fwrite(ct, counts_tsv(region, lv))
    message("  ", lv, ": ", ncol(ct), " types")
  }
  return(don)
}

# 타깃 분포 요약
print_targets <- function(don) {
  for (t in names(ORDINAL)) {
    k <- paste0("y_", t)
    if (k %in% colnames(don)) {
      tb <- table(don[[k]])
      message(sprintf("  %-6s NaN %.2f  {%s}", t, mean(is.na(don[[k]])), paste(names(tb), tb, sep = ":", collapse = ", ")))
    }
  }
  for (t in names(QUANT)) {
    k <- paste0("y_", t)
    if (k %in% colnames(don)) {
      v <- don[[k]]
      message(sprintf("  %-6s NaN %.2f  median %.3g  max %.3g", t, mean(is.na(v)),
                      median(v, na.rm = TRUE), suppressWarnings(max(v, na.rm = TRUE))))
    }
  }
}


################################################################################
##Run
################################################################################
donor_tables <- list()
for (region in RUN_REGIONS) {
  donor_tables[[region]] <- make_donor_table(region)
  message("타깃 요약 (NaN 비율 / 분포)")
  print_targets(donor_tables[[region]])
  gc()
}

## 영역 간 공유 도너 수 (누수 확인) — 이미 만든 영역 전부
done <- ALL_REGIONS[file.exists(sapply(ALL_REGIONS, donors_tsv))]
donor_ids <- lapply(setNames(done, done), function(r) rownames(Fread(donors_tsv(r))))
overlap <- outer(done, done, Vectorize(function(a, b) length(intersect(donor_ids[[a]], donor_ids[[b]]))))
dimnames(overlap) <- list(done, done)
message("\n영역 간 공유 도너 수")
print(overlap)


###Rstudio
# don <- Fread(donors_tsv("mtg"))
# table(don$y_ADNC, don$y_Braak)
# cnt <- Fread(counts_tsv("mtg", "Subclass")); head(cnt)
# readLines(file.path(DONOR_DIR, "mtg", "obs_summary.txt"))
