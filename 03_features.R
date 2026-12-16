# 도너 단위 feature 만들기. 변환(유전자 선택, PCA 등)은 train 영역에서만 맞추고 val/test 에 그대로 적용.
#
#   Rscript 03_features.R                          # train=mtg,a9 → 모든 영역에 적용
#   Rscript 03_features.R --toy                    # toy_tr → toy_va, toy_te
#   Rscript 03_features.R --sets comp,pb --level Subclass --n-genes 2000 --n-pc 10
#
# feature 묶음 (--sets)
#   comp : 세포타입 구성비 CLR (Subclass / supertype). 신경세포 소실·미세아교 증가 같은 신호
#   pb   : 세포타입별 pseudobulk log-CPM → 세포타입마다 고변이 유전자 → PCA 성분
#   bulk : 도너 전체 pseudobulk log-CPM → PCA (기준선)
#   cov  : 나이·성별·APOE4 수·PMI 등 (해석 주의: 타깃이 아니라 공변량)
# 출력: FEAT/<set>_<level>/<region>.rds (data.frame, rownames = Donor ID), FEAT/manifest.json
HERE <- local({ f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); if (length(f)) dirname(normalizePath(f[1])) else getwd() })
source(file.path(HERE, "hack", "init.R"))

a <- parse_args(list(
  toy = FALSE,
  train = "",                       # 변환을 맞출 영역 (기본: split=train 전부)
  apply = "",                       # 적용할 영역 (기본: 전부)
  sets = "comp,pb,bulk,cov",
  level = "Subclass",               # pb 에 쓸 세포타입 수준
  comp_levels = "Subclass,supertype",
  n_genes = 2000,                   # 세포타입당 고변이 유전자 수
  n_pc = 10,                        # 세포타입당 PCA 성분 수
  min_cells = 20                    # 이보다 적은 (도너, 세포타입) pseudobulk 는 결측
))
SETS <- split_csv(a$sets)
TRAIN <- if (nzchar(a$train)) split_csv(a$train) else regions_of("train", a$toy)
ALL <- if (nzchar(a$apply)) split_csv(a$apply) else names(REGIONS)[startsWith(names(REGIONS), "toy") == a$toy]
ALL <- ALL[file.exists(vapply(ALL, donors_path, ""))]
cat("train:", paste(TRAIN, collapse = ","), " apply:", paste(ALL, collapse = ","), "\n")
manifest <- list()

save_feat <- function(name, region, df) {
  save_rds(df, feat_path(name, region))
  manifest[[name]][[region]] <<- dim(df)
}

# 여러 data.frame 을 rownames(도너) 기준 outer join (없는 도너는 NA)
cbind_outer <- function(dfs) {
  ids <- unique(unlist(lapply(dfs, rownames)))
  out <- do.call(cbind, lapply(dfs, function(d) {
    x <- d[match(ids, rownames(d)), , drop = FALSE]
    rownames(x) <- NULL
    x
  }))
  rownames(out) <- ids
  out
}

# --- comp: 구성비 CLR ------------------------------------------------------------------
if ("comp" %in% SETS) {
  for (lv in split_csv(a$comp_levels)) {
    types <- sort(unique(unlist(lapply(TRAIN, function(r) colnames(readRDS(counts_path(r, lv)))))))
    for (r in ALL) {
      if (!file.exists(counts_path(r, lv))) next
      cn <- readRDS(counts_path(r, lv))
      cm <- matrix(0, nrow(cn), length(types), dimnames = list(rownames(cn), types))
      keep <- intersect(types, colnames(cn))
      cm[, keep] <- as.matrix(cn[, keep, drop = FALSE])
      p <- (cm + 0.5) / rowSums(cm + 0.5)
      clr <- log(p) - rowMeans(log(p))
      colnames(clr) <- paste0("clr|", types)
      save_feat(paste0("comp_", lv), r, as.data.frame(clr, check.names = FALSE))
    }
    cat(sprintf("comp_%s: %d types\n", lv, length(types)))
  }
}

logcpm <- function(sums) {
  sums <- as.matrix(sums)
  lib <- rowSums(sums)
  log1p(sums / pmax(lib, 1) * 1e6)
}

# --- pb / bulk: 세포타입별 고변이 유전자 → PCA -------------------------------------------
if (any(c("pb", "bulk") %in% SETS)) {
  pbs <- lapply(setNames(ALL, ALL), function(r) load_pb(r, a$level))
  genes <- pbs[[TRAIN[1]]]$genes
  for (r in ALL) if (!identical(pbs[[r]]$genes, genes)) stop(r, ": 유전자 순서가 다름")
  tr_types <- Reduce(intersect, lapply(TRAIN, function(r) unique(pbs[[r]]$groups$celltype)))
  want <- character(0)
  if ("pb" %in% SETS) want <- c(want, sort(setdiff(tr_types, "__all__")))
  if ("bulk" %in% SETS) want <- c(want, "__all__")
  blocks <- setNames(lapply(ALL, function(r) list()), ALL)

  mat <- function(r, ct) {
    p <- pbs[[r]]
    m <- p$groups$celltype == ct & p$groups$n_cells >= a$min_cells
    X <- logcpm(p$sums[m, , drop = FALSE])
    rownames(X) <- p$groups$donor[m]
    X
  }

  for (ct in want) {
    Xtr <- do.call(rbind, lapply(TRAIN, mat, ct = ct))
    if (nrow(Xtr) < max(10, a$n_pc + 2)) {
      cat(sprintf("  skip %s: train 도너 %d\n", ct, nrow(Xtr)))
      next
    }
    expr <- colMeans(Xtr > 0) > 0.5  # 절반 이상 도너에서 검출
    v <- apply(Xtr[, expr, drop = FALSE], 2, var)
    g <- names(sort(v, decreasing = TRUE))[seq_len(min(a$n_genes, length(v)))]
    mu <- colMeans(Xtr[, g, drop = FALSE])
    k <- min(a$n_pc, nrow(Xtr) - 1)
    pca <- prcomp(sweep(Xtr[, g, drop = FALSE], 2, mu), center = FALSE, scale. = FALSE)
    rot <- pca$rotation[, seq_len(k), drop = FALSE]
    evr <- sum(pca$sdev[seq_len(k)]^2) / sum(pca$sdev^2)
    tag <- if (ct == "__all__") "bulk" else ct
    for (r in ALL) {
      X <- mat(r, ct)
      if (!nrow(X)) next
      Z <- sweep(X[, g, drop = FALSE], 2, mu) %*% rot
      colnames(Z) <- sprintf("%s|PC%d", tag, seq_len(k))
      blocks[[r]][[length(blocks[[r]]) + 1]] <- as.data.frame(Z, check.names = FALSE)
    }
    cat(sprintf("  %-28s train 도너 %3d  genes %4d  PC%d var %.2f\n", ct, nrow(Xtr), length(g), k, evr))
  }
  for (r in ALL) {
    if (!length(blocks[[r]])) next
    # 같은 도너가 한 영역 안에 한 번씩만 있으므로 열 방향 결합 (세포 부족한 세포타입은 NA)
    df <- cbind_outer(blocks[[r]])
    isb <- startsWith(colnames(df), "bulk|")
    if ("pb" %in% SETS) save_feat(paste0("pb_", a$level), r, df[, !isb, drop = FALSE])
    if ("bulk" %in% SETS) save_feat("bulk", r, df[, isb, drop = FALSE])
  }
}

# --- cov: 공변량 ------------------------------------------------------------------------
if ("cov" %in% SETS) {
  num <- function(x) suppressWarnings(as.numeric(as.character(x)))
  for (r in ALL) {
    d <- readRDS(donors_path(r))
    out <- data.frame(row.names = rownames(d))
    if ("Age at Death" %in% names(d)) out$age <- num(sub("90+", "90", as.character(d[["Age at Death"]]), fixed = TRUE))
    if ("Sex" %in% names(d)) out$male <- as.numeric(as.character(d$Sex) == "Male" & !is.na(d$Sex))
    if ("APOE Genotype" %in% names(d)) {
      ap <- as.character(d[["APOE Genotype"]])
      cnt <- function(ch) vapply(strsplit(ifelse(is.na(ap), "", ap), ""), function(s) sum(s == ch), 0)
      out$apoe4 <- ifelse(is.na(ap) | ap %in% c("nan", "<NA>", "None"), NA, cnt("4"))
      out$apoe2 <- ifelse(is.na(ap) | ap %in% c("nan", "<NA>", "None"), NA, cnt("2"))
    }
    if ("PMI" %in% names(d)) out$pmi <- num(d$PMI)
    if ("Years of education" %in% names(d)) out$edu <- num(d[["Years of education"]])
    out$n_cells_log <- log10(as.numeric(d$n_cells))
    save_feat("cov", r, out)
  }
  cat("cov:", paste(names(out), collapse = ", "), "\n")
}

dir.create(FEAT, recursive = TRUE, showWarnings = FALSE)
jsonlite::write_json(manifest, file.path(FEAT, "manifest.json"), pretty = TRUE, auto_unbox = FALSE)
cat("\nfeature 묶음 × 영역 (도너, 열)\n")
tab <- do.call(rbind, lapply(names(manifest), function(n) {
  vapply(ALL, function(r) if (is.null(manifest[[n]][[r]])) "" else paste(manifest[[n]][[r]], collapse = " x "), "")
}))
dimnames(tab) <- list(names(manifest), ALL)
print(noquote(tab))
