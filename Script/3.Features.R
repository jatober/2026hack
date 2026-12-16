### 3. 도너 단위 feature
# 목적: 도너 × feature 표를 묶음(set)별로 만든다. 변환(유전자 선택, PCA, 세포타입 목록)은
#       train 영역(mtg, a9)에서만 맞추고 val/test 에는 그대로 적용 — val/test 정보 누수 금지.
# feature 묶음 (RUN_SETS)
#   comp : 세포타입 구성비 CLR (Subclass / supertype). 신경세포 소실·미세아교 증가 같은 신호
#   pb   : 세포타입별 pseudobulk log-CPM → 세포타입마다 고변이 유전자 → PCA 성분
#   bulk : 도너 전체 pseudobulk log-CPM → PCA (기준선)
#   cov  : 나이·성별·APOE4 수·PMI 등 (해석 주의: 타깃이 아니라 공변량)
# 출력: 3_Feature/<set>/<region>.tsv  (V1 = Donor ID), 3_Feature/feature_summary.tsv
# 주의: 섹션 단위 인터랙티브 실행 가정. 묶음별 섹션은 따로 돌려도 된다.

library(Matrix)
library(data.table)
source("Script/config.R")
source("Script/Function/fread.i.o.R")

## ---- 설정 ----------------------------------------------------
TRAIN_REGIONS <- regions_of("train")          # 변환을 맞출 영역 (예: "mtg" 만)
APPLY_REGIONS <- ALL_REGIONS                   # 적용할 영역
RUN_SETS      <- c("comp", "pb", "bulk", "cov")
PB_LEVEL      <- "Subclass"                    # pb 에 쓸 세포타입 수준 ("supertype" 도 가능)
COMP_LEVELS   <- c("Subclass", "supertype")
N_GENES       <- 2000                          # 세포타입당 고변이 유전자 수
N_PC          <- if (USE_TOY) 5 else 10        # 세포타입당 PCA 성분 수
MIN_CELLS     <- 20                            # 이보다 적은 (도너, 세포타입) pseudobulk 는 결측

APPLY_REGIONS <- APPLY_REGIONS[file.exists(sapply(APPLY_REGIONS, donors_tsv))]
message("train: ", paste(TRAIN_REGIONS, collapse = ","), "   apply: ", paste(APPLY_REGIONS, collapse = ","))


################################################################################
## 함수
################################################################################
logcpm <- function(sums) {
  sums <- as.matrix(sums)
  log1p(sums / pmax(rowSums(sums), 1) * 1e6)
}

# 여러 data.frame 을 rownames(도너) 기준 outer join (없는 도너는 NA)
cbind_by_donor <- function(dfs) {
  ids <- unique(unlist(lapply(dfs, rownames)))
  out <- do.call(cbind, lapply(dfs, function(d) {
    x <- d[match(ids, rownames(d)), , drop = FALSE]
    rownames(x) <- NULL
    x
  }))
  rownames(out) <- ids
  out
}

#1. comp — 구성비 CLR (pseudocount 0.5). 세포타입 목록은 train 영역 기준
make_comp <- function(level) {
  types <- sort(unique(unlist(lapply(TRAIN_REGIONS, function(r) colnames(Fread(counts_tsv(r, level)))))))
  for (r in APPLY_REGIONS) {
    cn <- Fread(counts_tsv(r, level))
    cm <- matrix(0, nrow(cn), length(types), dimnames = list(rownames(cn), types))
    keep <- intersect(types, colnames(cn))
    cm[, keep] <- as.matrix(cn[, keep, drop = FALSE])
    p <- (cm + 0.5) / rowSums(cm + 0.5)
    clr <- log(p) - rowMeans(log(p))
    colnames(clr) <- paste0("clr|", types)
    Fwrite(clr, feat_tsv(paste0("comp_", level), r))
  }
  message("comp_", level, ": ", length(types), " types")
}

#2. pb / bulk — 세포타입마다: train 에서 고변이 유전자 + PCA → 모든 영역에 투영
make_pb_bulk <- function(level, sets) {
  pbs <- lapply(setNames(APPLY_REGIONS, APPLY_REGIONS), function(r) read_rds(pb_rds(r, level), threads = N_CORES))
  genes <- pbs[[TRAIN_REGIONS[1]]]$genes
  for (r in APPLY_REGIONS) if (!identical(pbs[[r]]$genes, genes)) stop(r, ": 유전자 순서가 다름")

  # (도너, 세포타입) 하나 = 1행, 세포 MIN_CELLS 미만은 뺌
  pb_mat <- function(r, ct) {
    p <- pbs[[r]]
    m <- p$groups$celltype == ct & p$groups$n_cells >= MIN_CELLS
    X <- logcpm(p$sums[m, , drop = FALSE])
    rownames(X) <- p$groups$donor[m]
    X
  }

  tr_types <- Reduce(intersect, lapply(TRAIN_REGIONS, function(r) unique(pbs[[r]]$groups$celltype)))
  want <- c(if ("pb" %in% sets) sort(setdiff(tr_types, "__all__")), if ("bulk" %in% sets) "__all__")
  blocks <- setNames(lapply(APPLY_REGIONS, function(r) list()), APPLY_REGIONS)
  pca_log <- list()

  for (ct in want) {
    Xtr <- do.call(rbind, lapply(TRAIN_REGIONS, pb_mat, ct = ct))
    if (nrow(Xtr) < max(10, N_PC + 2)) {
      message("  skip ", ct, ": train 도너 ", nrow(Xtr))
      next
    }
    expr <- colMeans(Xtr > 0) > 0.5                                   # 절반 이상 도너에서 검출
    v  <- apply(Xtr[, expr, drop = FALSE], 2, var)
    hv <- names(sort(v, decreasing = TRUE))[1:min(N_GENES, length(v))]
    mu <- colMeans(Xtr[, hv, drop = FALSE])
    k  <- min(N_PC, nrow(Xtr) - 1)
    pca <- prcomp(sweep(Xtr[, hv, drop = FALSE], 2, mu), center = FALSE, scale. = FALSE)
    rot <- pca$rotation[, 1:k, drop = FALSE]
    var_k <- sum(pca$sdev[1:k]^2) / sum(pca$sdev^2)
    tag <- if (ct == "__all__") "bulk" else ct
    for (r in APPLY_REGIONS) {
      X <- pb_mat(r, ct)
      if (nrow(X) == 0) next
      Z <- sweep(X[, hv, drop = FALSE], 2, mu) %*% rot
      colnames(Z) <- paste0(tag, "|PC", 1:k)
      blocks[[r]][[length(blocks[[r]]) + 1]] <- as.data.frame(Z, check.names = FALSE)
    }
    pca_log[[ct]] <- data.frame(celltype = ct, n_train_donor = nrow(Xtr), n_genes = length(hv), n_pc = k, var_explained = round(var_k, 3))
    message(sprintf("  %-28s train 도너 %3d  genes %4d  PC%d var %.2f", ct, nrow(Xtr), length(hv), k, var_k))
  }

  # 같은 도너가 한 영역 안에 한 번씩만 → 열 방향 결합 (세포 부족한 세포타입은 NA)
  for (r in APPLY_REGIONS) {
    if (length(blocks[[r]]) == 0) next
    df <- cbind_by_donor(blocks[[r]])
    is_bulk <- startsWith(colnames(df), "bulk|")
    if ("pb" %in% sets)   Fwrite(df[, !is_bulk, drop = FALSE], feat_tsv(paste0("pb_", level), r))
    if ("bulk" %in% sets) Fwrite(df[, is_bulk, drop = FALSE], feat_tsv("bulk", r))
  }
  do.call(rbind, pca_log)
}

#3. cov — 공변량
make_cov <- function() {
  num <- function(x) suppressWarnings(as.numeric(as.character(x)))
  for (r in APPLY_REGIONS) {
    d <- Fread(donors_tsv(r))
    out <- data.frame(row.names = rownames(d))
    if ("Age at Death" %in% colnames(d)) out$age <- num(sub("90+", "90", as.character(d[["Age at Death"]]), fixed = TRUE))
    if ("Sex" %in% colnames(d))          out$male <- as.numeric(!is.na(d$Sex) & d$Sex == "Male")
    if ("APOE Genotype" %in% colnames(d)) {
      ap <- as.character(d[["APOE Genotype"]])
      bad <- is.na(ap) | ap %in% c("nan", "<NA>", "None", "")
      out$apoe4 <- ifelse(bad, NA, nchar(gsub("[^4]", "", ap)))
      out$apoe2 <- ifelse(bad, NA, nchar(gsub("[^2]", "", ap)))
    }
    if ("PMI" %in% colnames(d))                out$pmi <- num(d$PMI)
    if ("Years of education" %in% colnames(d)) out$edu <- num(d[["Years of education"]])
    out$n_cells_log <- log10(d$n_cells)
    Fwrite(out, feat_tsv("cov", r))
  }
  message("cov: ", paste(colnames(out), collapse = ", "))
}


################################################################################
##Run
################################################################################
if ("comp" %in% RUN_SETS) for (lv in COMP_LEVELS) make_comp(lv)

if (any(c("pb", "bulk") %in% RUN_SETS)) {
  pca_log <- make_pb_bulk(PB_LEVEL, RUN_SETS)
  Fwrite(pca_log, file.path(FEAT_DIR, paste0("pca_log_", PB_LEVEL, ".tsv")), rownames = FALSE)
}

if ("cov" %in% RUN_SETS) make_cov()

## 묶음 × 영역 크기표 (도너 x 열)
sets_done <- list.dirs(FEAT_DIR, full.names = FALSE, recursive = FALSE)
feat_summary <- sapply(APPLY_REGIONS, function(r) sapply(sets_done, function(s) {
  f <- feat_tsv(s, r)
  if (!file.exists(f)) return("")
  x <- Fread(f)
  paste(nrow(x), "x", ncol(x))
}))
feat_summary <- matrix(feat_summary, nrow = length(sets_done), dimnames = list(sets_done, APPLY_REGIONS))
print(noquote(feat_summary))
Fwrite(as.data.frame(feat_summary), file.path(FEAT_DIR, "feature_summary.tsv"))


###Rstudio — 확인
# comp <- Fread(feat_tsv("comp_Subclass", "mtg")); don <- Fread(donors_tsv("mtg"))
# boxplot(comp[["clr|Sst"]] ~ don[rownames(comp), "y_ADNC"])     # 취약 세포 비율 vs ADNC
# pca_log
