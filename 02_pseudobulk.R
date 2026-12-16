# Pseudobulk: UMI 를 (도너 × 세포타입) 별로 합친다. h5ad 를 행 블록으로 스트리밍 (RAM ~4GB + 누적 행렬).
#
#   Rscript 02_pseudobulk.R --region itg                          # Subclass (24) 기본
#   Rscript 02_pseudobulk.R --region mtg,a9,stg,itg --level Subclass,supertype
#   Rscript 02_pseudobulk.R --region itg --rows 200000            # 앞 20만 세포만 (속도·코드 확인)
#
# 출력: PROC/<region>/pb_<level>.rds  list(sums = 그룹 × 유전자 dgCMatrix, groups = data.frame(donor, celltype, n_cells), genes)
#       '__all__' 세포타입 = 도너 전체 합 (bulk 처럼 쓰기)
# 메모리: 누적 행렬이 유전자 × 그룹 double → supertype (도너 84 × 139 타입) 이면 ~3GB. --mem=48G 면 충분.
# 시간: 디스크 읽기가 병목. 30GB 파일 하나 약 10~20분 (SSD).
HERE <- local({ f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); if (length(f)) dirname(normalizePath(f[1])) else getwd() })
source(file.path(HERE, "hack", "init.R"))

a <- parse_args(list(region = "itg", level = "Subclass", key = UMI_LAYER, rows = 0, chunk = CHUNK))
# --key  : 합칠 행렬 (raw count 가 맞다)
# --rows : >0 이면 앞 N 세포만

for (region in split_csv(a$region)) {
  path <- REGIONS[[region]]$h5ad
  levels <- split_csv(a$level)
  obs <- read_obs(path, columns = c(DONOR, levels))
  genes <- read_var_names(path)
  n <- if (a$rows <= 0) nrow(obs) else min(a$rows, nrow(obs))
  cat(sprintf("\n===== %s: %s cells × %s genes, levels %s\n", region, fmt_n(n), fmt_n(length(genes)), paste(levels, collapse = ",")))

  # 그룹 코드: 도너 × 세포타입 (+ 도너 전체). 1-기반
  donor <- as.character(obs[[DONOR]])[seq_len(n)]
  enc <- list()
  for (lv in levels) {
    key <- paste(donor, as.character(obs[[lv]])[seq_len(n)], sep = "\t")
    uniq <- sort(unique(key))
    enc[[lv]] <- list(codes = match(key, uniq), uniq = uniq)
  }
  duniq <- sort(unique(donor))
  enc[["__all__"]] <- list(codes = match(donor, duniq), uniq = duniq)
  rm(obs)

  acc <- lapply(enc, function(e) matrix(0, length(genes), length(e$uniq)))  # 유전자 × 그룹
  t0 <- Sys.time()
  for_rows(path, a$key, chunk = a$chunk, rows = c(0, n), fun = function(i0, i1, Mt) {
    idx <- (i0 + 1):i1
    for (k in names(enc)) {
      codes <- enc[[k]]$codes[idx]
      G <- sparseMatrix(i = seq_along(idx), j = codes, x = 1, dims = c(length(idx), length(enc[[k]]$uniq)))
      S <- Mt %*% G
      cols <- sort(unique(codes))  # 이 블록에 나온 그룹만 갱신 (세포가 도너 순이면 몇 개 안 됨)
      acc[[k]][, cols] <<- acc[[k]][, cols] + as.matrix(S[, cols, drop = FALSE])
    }
    el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    cat(sprintf("  %10s / %s  %5.1f min  (남은 시간 ~%.1f min)\n", fmt_n(i1), fmt_n(n), el, el / i1 * (n - i1)))
    flush.console()
  })

  all_sums <- t(Matrix(acc[["__all__"]], sparse = TRUE))
  all_ncell <- tabulate(enc[["__all__"]]$codes, length(duniq))
  for (lv in levels) {
    e <- enc[[lv]]
    parts <- strsplit(e$uniq, "\t", fixed = TRUE)
    sums <- rbind(t(Matrix(acc[[lv]], sparse = TRUE)), all_sums)  # 도너 전체 합을 '__all__' 로 붙인다
    groups <- data.frame(
      donor = c(vapply(parts, `[`, "", 1), duniq),
      celltype = c(vapply(parts, function(p) if (length(p) > 1) p[2] else "", ""), rep("__all__", length(duniq))),
      n_cells = c(tabulate(e$codes, length(e$uniq)), all_ncell)
    )
    colnames(sums) <- genes
    out <- pb_path(region, if (a$rows <= 0) lv else sprintf("%s_rows%d", lv, n))
    save_rds(list(sums = as(sums, "CsparseMatrix"), groups = groups, genes = genes), out)
    cat(sprintf("→ %s  (%d groups, %.2f GB in memory)\n", out, nrow(sums), as.numeric(object.size(sums)) / 1e9))
    acc[[lv]] <- NULL
    invisible(gc())
  }
}
