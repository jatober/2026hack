### 1. 준비 — 도너 표 + 도너 × Subclass pseudobulk (h5ad 를 한 번만 스트리밍)
# 목적: 회귀에 필요한 두 가지를 만든다.
#       (1) 도너당 1행: 공변량(나이·성별·APOE·PMI) + 병리 타깃(y_*)   ← obs 만 읽음
#       (2) 도너 × Subclass 별 UMI 합                                 ← layers/UMIs 를 CHUNK 세포씩 스트리밍
#       train(mtg, a9) 은 obs 에 정답, val/test(stg, itg) 는 정답 csv 를 붙인다 (회귀 재현 확인용).
# 출력: 1_Donor/<region>/donors.tsv, counts_Subclass.tsv, counts_Class.tsv
#       1_Pseudobulk/<region>/pb_Subclass.rds   list(sums = 그룹 × 유전자, groups = (donor, celltype, n_cells), genes)
# 체크: val/test 정답 csv 와 도너 ID 불일치 0 / 마지막 표에서 train 도너가 val/test 에 있으면 누수
# 시간: 30GB 파일 하나 10~20분 (디스크 읽기). sbatch 로 영역별로:
#         for r in itg stg mtg a9; do sbatch -J prep_$r -c 4 --mem=48G slurm/run.sh Rscript Script/1.Prep.R $r; done

library(data.table)
library(Matrix)
source("Script/config.R")
source("Script/Function/h5ad_stream.R")
source("Script/Function/labels.R")
source("Script/Function/fread.i.o.R")

## ---- 설정 ----------------------------------------------------
RUN_REGIONS <- ALL_REGIONS                       # 예: c("itg") — 받아진 영역부터
PB_LEVEL    <- "Subclass"                        # 기전 세포타입이 Subclass 이름이라 고정
if (USE_TOY) CHUNK <- 5000
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0) RUN_REGIONS <- strsplit(args[1], ",")[[1]]   # sbatch 인자


################################################################################
## 함수
################################################################################

# 정답 csv (pandas 저장이라 첫 열이 이름 없는 index) → rownames = Donor ID
read_truth <- function(path) {
  t <- fread(path, data.table = FALSE, na.strings = c("", "NA", "NaN", "nan", "None"))
  if ("V1" %in% colnames(t)) t$V1 <- NULL
  rownames(t) <- as.character(t[[DONOR]])
  t[[DONOR]] <- NULL
  t
}

# 도너 안에서 값이 하나뿐인 obs 컬럼 = 도너 단위 공변량
donor_level_cols <- function(obs, dcode) {
  cols <- setdiff(colnames(obs), DONOR)
  cols[sapply(cols, function(c) {
    code <- as.integer(factor(obs[[c]], exclude = NULL))
    B <- max(code) + 1
    key <- unique(dcode * B + code)
    !anyDuplicated((key - 1) %/% B)
  })]
}

# 회귀 공변량: 나이(90+ 는 90 으로), 성별, APOE4 개수, PMI
add_covariates <- function(don) {
  age <- suppressWarnings(as.numeric(gsub("[^0-9.]", "", as.character(don[["Age at Death"]]))))
  don$cov_age   <- age
  don$cov_male  <- as.numeric(don[["Sex"]] == "Male")
  don$cov_apoe4 <- sapply(strsplit(as.character(don[["APOE Genotype"]]), "/"), function(a) sum(a == "4"))
  don$cov_pmi   <- suppressWarnings(as.numeric(don[["PMI"]]))
  don
}

make_donor_table <- function(region, obs) {
  cfg <- REGIONS[[region]]
  donor  <- as.character(obs[[DONOR]])
  donors <- sort(unique(donor))
  dcode  <- match(donor, donors)

  #1. 도너 단위 컬럼
  first <- match(donors, donor)
  don <- data.frame(row.names = donors, check.names = FALSE)
  for (c in donor_level_cols(obs, dcode)) {
    v <- obs[[c]][first]
    don[[c]] <- if (is.factor(v)) as.character(v) else v
  }
  don$n_cells <- tabulate(dcode, length(donors))

  #2. 타깃: train 은 obs, val/test 는 정답 csv
  tgt <- donor_targets(don)
  if (!is.null(cfg$truth) && file.exists(cfg$truth)) {
    truth <- read_truth(cfg$truth)
    miss <- union(setdiff(donors, rownames(truth)), setdiff(rownames(truth), donors))
    message("정답 csv ", nrow(truth), " 도너, h5ad 와 불일치 ", length(miss), ": ", paste(head(miss, 10), collapse = ", "))
    tgt <- donor_targets(truth)[donors, , drop = FALSE]
    rownames(tgt) <- donors
    for (c in colnames(truth)) don[[c]] <- truth[donors, c]
  }
  colnames(tgt) <- paste0("y_", colnames(tgt))
  don <- add_covariates(cbind(don, tgt))
  don$region <- region
  don$split  <- cfg$split
  Fwrite(don, donors_tsv(region))

  #3. 도너 × 세포타입 세포 수 (구성비 기전 M07 용)
  for (lv in intersect(c("Class", "Subclass"), colnames(obs))) {
    Fwrite(as.data.frame.matrix(table(factor(donor, donors), as.character(obs[[lv]]))), counts_tsv(region, lv))
  }
  don
}

do_pseudobulk <- function(region, obs, level = PB_LEVEL) {
  h5ad  <- REGIONS[[region]]$h5ad
  genes <- read_var_names(h5ad)
  donor <- as.character(obs[[DONOR]])
  gkey  <- paste(donor, as.character(obs[[level]]), sep = "\t")
  uniq  <- sort(unique(gkey))
  codes <- match(gkey, uniq)

  # 행 블록마다 (유전자 × 세포) %*% (세포 × 그룹) 누적
  acc <- matrix(0, length(genes), length(uniq))
  t0 <- Sys.time()
  for_rows(h5ad, UMI_LAYER, chunk = CHUNK, fun = function(i0, i1, Mt) {
    idx <- (i0 + 1):i1
    G <- sparseMatrix(i = seq_along(idx), j = codes[idx], x = 1, dims = c(length(idx), length(uniq)))
    cols <- sort(unique(codes[idx]))
    acc[, cols] <<- acc[, cols] + as.matrix((Mt %*% G)[, cols, drop = FALSE])
    el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    message(sprintf("  %10s / %s  %5.1f min", format(i1, big.mark = ","), format(length(codes), big.mark = ","), el))
  })

  parts <- strsplit(uniq, "\t", fixed = TRUE)
  sums <- t(Matrix(acc, sparse = TRUE))
  colnames(sums) <- genes
  groups <- data.frame(donor = sapply(parts, `[`, 1), celltype = sapply(parts, `[`, 2),
                       n_cells = tabulate(codes, length(uniq)))
  save_rds(list(sums = as(sums, "CsparseMatrix"), groups = groups, genes = genes), pb_rds(region, level), n_cores = N_CORES)
  invisible(groups)
}


################################################################################
##Run
################################################################################
for (region in RUN_REGIONS) {
  message("\n===== ", region, " (", REGIONS[[region]]$split, ") ", basename(REGIONS[[region]]$h5ad))
  obs <- read_obs(REGIONS[[region]]$h5ad)
  message("세포 ", format(nrow(obs), big.mark = ","), ", obs 컬럼 ", ncol(obs))
  don <- make_donor_table(region, obs)
  message("도너 ", nrow(don), " / APOE4 개수 ", paste(names(table(don$cov_apoe4)), table(don$cov_apoe4), sep = ":", collapse = " "))
  do_pseudobulk(region, obs[, c(DONOR, PB_LEVEL)])
  rm(obs); gc()
}

## 영역 간 공유 도너 수 (누수 확인)
done <- ALL_REGIONS[file.exists(sapply(ALL_REGIONS, donors_tsv))]
ids <- lapply(setNames(done, done), function(r) rownames(Fread(donors_tsv(r))))
overlap <- outer(done, done, Vectorize(function(a, b) length(intersect(ids[[a]], ids[[b]]))))
dimnames(overlap) <- list(done, done)
message("\n영역 간 공유 도너 수"); print(overlap)


###Rstudio
# don <- Fread(donors_tsv("mtg")); head(don[, grep("^(y_|cov_)", colnames(don))])
# pb <- read_rds(pb_rds("mtg", "Subclass")); dim(pb$sums); table(pb$groups$celltype)
