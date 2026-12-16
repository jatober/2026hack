### 2. Pseudobulk — UMI 를 (도너 × 세포타입) 별로 합친다
# 목적: 수십 GB h5ad 를 한 번만 스트리밍해서 작은 도너×세포타입 행렬로 줄인다. 이후 단계는 이것만 쓴다.
#       h5ad 는 통째로 못 올리므로 for_rows() 로 CHUNK 세포씩 읽어 누적 (RAM ~4GB + 누적 행렬).
# 출력: 2_Pseudobulk/<region>/pb_<level>.rds
#         list(sums = 그룹 × 유전자 dgCMatrix, groups = data.frame(donor, celltype, n_cells), genes)
#         celltype '__all__' = 도너 전체 합 (bulk 처럼 쓰기)
# 메모리: 누적 행렬이 유전자 × 그룹 double → supertype(도너 84 × 139 타입)이면 ~3GB. --mem=48G 면 충분.
# 시간: 디스크 읽기가 병목. 30GB 파일 하나 약 10~20분 (SSD).
# 주의: 섹션 단위 인터랙티브 실행 가정. 영역별로 따로 sbatch 하려면 인자로:
#         for r in itg stg mtg a9; do
#           sbatch -J pb_$r -c 4 --mem=48G slurm/run.sh Rscript Script/2.Pseudobulk.R $r
#         done

library(Matrix)
source("Script/config.R")
source("Script/Function/h5ad_stream.R")
source("Script/Function/fread.i.o.R")

## ---- 설정 ----------------------------------------------------
RUN_REGIONS <- ALL_REGIONS
LEVELS      <- c("Subclass", "supertype")      # 세포타입 수준 (Class 3 / Subclass 24 / supertype 139)
MATRIX_KEY  <- UMI_LAYER                       # 합칠 행렬 (raw count 가 맞다)
TEST_ROWS   <- 0                               # >0 이면 앞 N 세포만 (속도·코드 확인용, 파일명에 _rowsN)
if (USE_TOY) CHUNK <- 5000

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0) RUN_REGIONS <- strsplit(args[1], ",")[[1]]   # sbatch 인자


################################################################################
## 함수
################################################################################
do_pseudobulk <- function(region, levels = LEVELS, key = MATRIX_KEY, chunk = CHUNK, test_rows = TEST_ROWS) {
  h5ad  <- REGIONS[[region]]$h5ad
  obs   <- read_obs(h5ad, columns = c(DONOR, levels))
  genes <- read_var_names(h5ad)
  n <- if (test_rows > 0) min(test_rows, nrow(obs)) else nrow(obs)
  message("\n===== ", region, ": ", format(n, big.mark = ","), " cells × ", length(genes), " genes, levels ", paste(levels, collapse = ","))

  #1. 그룹 코드: 도너 × 세포타입 (+ 도너 전체 '__all__')
  donor <- as.character(obs[[DONOR]])[1:n]
  grp <- list()
  for (lv in levels) {
    gkey <- paste(donor, as.character(obs[[lv]])[1:n], sep = "\t")
    uniq <- sort(unique(gkey))
    grp[[lv]] <- list(codes = match(gkey, uniq), uniq = uniq)
  }
  duniq <- sort(unique(donor))
  grp[["__all__"]] <- list(codes = match(donor, duniq), uniq = duniq)
  rm(obs); gc()

  #2. 행 블록마다 (유전자 × 세포) %*% (세포 × 그룹) 을 누적
  acc <- lapply(grp, function(g) matrix(0, length(genes), length(g$uniq)))
  t0 <- Sys.time()
  for_rows(h5ad, key, chunk = chunk, rows = c(0, n), fun = function(i0, i1, Mt) {
    idx <- (i0 + 1):i1
    for (k in names(grp)) {
      codes <- grp[[k]]$codes[idx]
      G <- sparseMatrix(i = seq_along(idx), j = codes, x = 1, dims = c(length(idx), length(grp[[k]]$uniq)))
      S <- Mt %*% G
      cols <- sort(unique(codes))     # 이 블록에 나온 그룹만 갱신 (세포가 도너 순이면 몇 개 안 됨)
      acc[[k]][, cols] <<- acc[[k]][, cols] + as.matrix(S[, cols, drop = FALSE])
    }
    el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    message(sprintf("  %10s / %s  %5.1f min  (남은 시간 ~%.1f min)",
                    format(i1, big.mark = ","), format(n, big.mark = ","), el, el / i1 * (n - i1)))
  })

  #3. 저장: 세포타입 그룹 + 도너 전체 합
  all_sums  <- t(Matrix(acc[["__all__"]], sparse = TRUE))
  all_ncell <- tabulate(grp[["__all__"]]$codes, length(duniq))
  for (lv in levels) {
    g <- grp[[lv]]
    parts <- strsplit(g$uniq, "\t", fixed = TRUE)
    sums <- rbind(t(Matrix(acc[[lv]], sparse = TRUE)), all_sums)
    colnames(sums) <- genes
    groups <- data.frame(
      donor    = c(sapply(parts, `[`, 1), duniq),
      celltype = c(sapply(parts, function(p) if (length(p) > 1) p[2] else ""), rep("__all__", length(duniq))),
      n_cells  = c(tabulate(g$codes, length(g$uniq)), all_ncell)
    )
    lv_name <- if (test_rows > 0) paste0(lv, "_rows", n) else lv
    save_rds(list(sums = as(sums, "CsparseMatrix"), groups = groups, genes = genes), pb_rds(region, lv_name), n_cores = N_CORES)
    message("  ", lv, ": ", nrow(sums), " groups")
    acc[[lv]] <- NULL
    gc()
  }
  invisible(NULL)
}


################################################################################
##Run
################################################################################
for (region in RUN_REGIONS) {
  do_pseudobulk(region)
}


###Rstudio — 결과 확인
# pb <- read_rds(pb_rds("itg", "Subclass"))
# dim(pb$sums); head(pb$groups)
# table(pb$groups$celltype)                                      # 세포타입별 도너 수
# summary(pb$groups$n_cells[pb$groups$celltype != "__all__"])     # 그룹당 세포 수 (03 의 MIN_CELLS 정할 때)
