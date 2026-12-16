### 2. 기전 점수 — 기전별 유전자 발현을 도너 단위 값으로 (3·4 에서 Aβ(6e10) 회귀의 설명변수)
# 목적: Function/mechanism_genes.R 의 기전마다
#       (1) 그 기전 세포타입(cells)의 pseudobulk 를 도너별로 합쳐 log2(CPM+1)  → 유전자 하나하나가 회귀 feature
#       (2) train(MTG·A9) 평균·SD 로 z → 부호(up +1 / down -1)를 곱해 평균 = 기전 점수 (클수록 "AD 쪽")
#       구성비 기전(M07)은 유전자 대신 Subclass 구성비 CLR 을 같은 방식으로.
# 출력: 2_Mechanism/gene/<region>.tsv    도너 × "M02_Microglia|TREM2" (z)
#       2_Mechanism/score/<region>.tsv   도너 × 기전 점수 + n_genes_<기전>
#       2_Mechanism/gene_used.tsv        기전별 실제로 쓴 유전자 (데이터에 없거나 발현 낮은 것 제외 후)
# 주의: z 의 평균·SD 는 train 영역에서만 (SCALE_BY = "train"). "region" 은 영역마다 따로 z (영역 차이 제거, 비교용).

library(data.table)
library(Matrix)
source("Script/config.R")
source("Script/Function/fread.i.o.R")
source("Script/Function/mechanism_genes.R")

## ---- 설정 ----------------------------------------------------
RUN_REGIONS <- ALL_REGIONS
MIN_CELLS   <- 20          # 도너 × (기전 세포타입) 세포 수가 이보다 적으면 그 도너는 NA
MIN_CPM     <- 1           # train 평균 CPM 이 이보다 낮은 유전자는 뺌 (잡음)
PSEUDO      <- 0.5         # 구성비 CLR pseudocount
SCALE_BY    <- "train"     # "train" | "region"
TRAIN       <- regions_of("train")


################################################################################
## 함수
################################################################################

# 도너 × 유전자 log2(CPM+1): cells 에 속한 Subclass 행을 도너별로 합친 뒤 정규화
celltype_logcpm <- function(pb, cells, genes) {
  g <- pb$groups
  keep <- which(g$celltype %in% cells)
  donors <- sort(unique(pb$groups$donor))
  if (length(keep) == 0) return(matrix(NA_real_, length(donors), length(genes), dimnames = list(donors, genes)))
  D <- sparseMatrix(i = match(g$donor[keep], donors), j = seq_along(keep), x = 1, dims = c(length(donors), length(keep)))
  S <- D %*% pb$sums[keep, , drop = FALSE]                 # 도너 × 전체 유전자
  ncell <- as.numeric(D %*% g$n_cells[keep])
  lib <- rowSums(S)
  cpm <- as.matrix(S[, genes, drop = FALSE]) / pmax(lib, 1) * 1e6
  out <- log2(cpm + 1)
  out[ncell < MIN_CELLS | lib == 0, ] <- NA
  dimnames(out) <- list(donors, genes)
  out
}

# 도너 × Subclass CLR 구성비
composition_clr <- function(region, types) {
  cnt <- as.matrix(Fread(counts_tsv(region, "Subclass")))
  miss <- setdiff(types, colnames(cnt))
  if (length(miss)) cnt <- cbind(cnt, matrix(0, nrow(cnt), length(miss), dimnames = list(NULL, miss)))
  l <- log(cnt + PSEUDO)
  (l - rowMeans(l))[, types, drop = FALSE]
}

# train 행으로 평균·SD → z
zscale <- function(M, is_train) {
  mu <- colMeans(M[is_train, , drop = FALSE], na.rm = TRUE)
  sd <- apply(M[is_train, , drop = FALSE], 2, sd, na.rm = TRUE)
  sd[!is.finite(sd) | sd == 0] <- NA
  sweep(sweep(M, 2, mu), 2, sd, "/")
}


################################################################################
##Run
################################################################################

#1. 영역별 raw 값 (기전 × 도너 × feature)
raw  <- list()       # raw[[mech]] = 모든 영역 도너를 rbind 한 행렬 (rownames = region|donor)
cpm_ok <- list()     # 유전자별 train 평균 CPM
genes_all <- NULL
for (region in RUN_REGIONS) {
  message("===== ", region)
  pb <- read_rds(pb_rds(region, "Subclass"))
  genes_all <- pb$genes
  for (id in names(MECHANISMS)) {
    m <- MECHANISMS[[id]]
    if (!is.null(m$comp)) {
      v <- composition_clr(region, names(m$comp))
    } else {
      s <- mechanism_signs(m, pb$genes)
      miss <- setdiff(names(s), pb$genes)
      if (length(miss) && region == RUN_REGIONS[1]) message("  ", id, ": 데이터에 없는 유전자 ", paste(miss, collapse = ","))
      v <- celltype_logcpm(pb, m$cells, intersect(names(s), pb$genes))
    }
    rownames(v) <- paste(region, rownames(v), sep = "|")
    raw[[id]] <- rbind(raw[[id]], v)
  }
  rm(pb); gc()
}
row_region <- sub("\\|.*", "", rownames(raw[[1]]))
is_train   <- row_region %in% TRAIN

#2. 유전자 거르기 (train 평균 CPM) + z + 부호 평균 = 기전 점수
gene_z <- list(); score <- list(); used <- list()
for (id in names(MECHANISMS)) {
  m <- MECHANISMS[[id]]
  M <- raw[[id]][rownames(raw[[1]]), , drop = FALSE]   # 도너 순서 맞추기
  if (is.null(m$comp)) {
    s <- mechanism_signs(m, genes_all)
    mean_cpm <- colMeans(2^M[is_train, , drop = FALSE] - 1, na.rm = TRUE)
    M <- M[, names(which(mean_cpm >= MIN_CPM)), drop = FALSE]
  } else {
    s <- m$comp
  }
  Z <- if (SCALE_BY == "train") zscale(M, is_train) else
    do.call(rbind, lapply(split(seq_len(nrow(M)), row_region), function(i) zscale(M[i, , drop = FALSE], rep(TRUE, length(i)))))[rownames(M), , drop = FALSE]
  Z <- Z[, colSums(!is.na(Z)) > 0, drop = FALSE]
  signed <- sweep(Z, 2, s[colnames(Z)], "*")
  score[[id]] <- rowMeans(signed, na.rm = TRUE)
  score[[paste0("n_genes_", id)]] <- rowSums(!is.na(signed))
  colnames(Z) <- paste(id, colnames(Z), sep = "|")
  gene_z[[id]] <- Z
  used[[id]] <- data.frame(mechanism = id, name = m$name, feature = sub(".*\\|", "", colnames(Z)), sign = s[sub(".*\\|", "", colnames(Z))])
  message(sprintf("  %-15s %-28s feature %3d / %3d", id, m$name, ncol(Z), length(s)))
}
gene_z <- do.call(cbind, gene_z)
score  <- as.data.frame(score, check.names = FALSE)
used   <- do.call(rbind, used)

#3. 저장 (영역별 파일, rownames = Donor ID)
for (region in RUN_REGIONS) {
  i <- row_region == region
  g <- gene_z[i, , drop = FALSE]; rownames(g) <- sub("^[^|]*\\|", "", rownames(g))
  sc <- score[i, , drop = FALSE]; rownames(sc) <- rownames(g)
  Fwrite(g, gene_tsv(region))
  Fwrite(sc, score_tsv(region))
}
Fwrite(used, file.path(MECH_DIR, "gene_used.tsv"), rownames = FALSE)

## 기전 점수끼리 상관 (train) — 너무 높으면 3 의 동시 회귀에서 해석 주의
mech_cols <- names(MECHANISMS)
print(round(cor(score[is_train, mech_cols], use = "pairwise.complete.obs"), 2))


###Rstudio
# sc <- Fread(score_tsv("mtg")); summary(sc[, names(MECHANISMS)])
# g  <- Fread(gene_tsv("mtg")); colnames(g)[1:20]
# Fread(file.path(MECH_DIR, "gene_used.tsv"), rownames = FALSE)
