### 5. Aβ(6e10) RNA 점수 — 문헌 세트 + 데이터 기반 탐색
# 목적: (A) 문헌 유전자 세트(Function/pathology_genes.R, target == "6e10" 인 세트만)로 도너별 점수를 만들고 6e10 와 Spearman 상관
#       (B) 세트 안 유전자 하나하나의 상관 (어느 RNA 가 실제로 따라가는지)
#       (C) 데이터 기반 탐색: Subclass × 유전자 전체를 train 에서 훑어 6e10 상위 유전자 → val/test 에서 재현 확인
# 입력: 1.Prep.R 산출물 — 1_Donor/<region>/donors.tsv (y_*), 1_Pseudobulk/<region>/pb_Subclass.rds
# 출력: 5_Pathology/score/<region>.tsv      도너 × 세트 점수
#       5_Pathology/cor_sets.tsv            region × 세트 rho (6e10)
#       5_Pathology/cor_genes.tsv           region × 세트 × 유전자 rho (6e10)
#       5_Pathology/discover/6e10.tsv       Subclass × 유전자: train rho(mtg, a9 평균) + val/test rho
#       5_Pathology/plot/*.png
# 원칙: z 정규화(평균·SD)는 train 영역에서만 맞춘다. val/test 정답은 상관을 "확인"할 때만 쓴다.
# 체크: cor_sets 에서 6e10 rho 가 train·val·test 모두 같은 부호인지.

library(data.table)
library(Matrix)
library(ggplot2)
source("Script/config.R")
source("Script/Function/labels.R")
source("Script/Function/fread.i.o.R")
source("Script/Function/pathology_genes.R")

## ---- 설정 ----------------------------------------------------
PATH_DIR   <- file.path(ROOT, "5_Pathology")   # (config.R 이 다른 작업으로 바뀌는 중이라 여기 둠 — 나중에 config 로 옮기기)
LEVEL      <- "Subclass"
MIN_CELLS  <- 20         # 도너 × 세포타입 세포 수가 이보다 적으면 그 도너는 그 세포타입에서 결측
CPM_MIN    <- 5          # (C) 탐색: train 평균 CPM 이 이보다 낮은 유전자는 뺌
TOP_N      <- 50         # (C) Subclass 당 저장할 상위 유전자 수 (양·음 각각)
TRAIN      <- regions_of("train")
EVAL       <- c(regions_of("val"), regions_of("test"))
TARGETS_Q  <- TARGET                          # "6e10" 하나만 (config)
PATHO_SETS <- Filter(function(s) s$target %in% TARGETS_Q, PATHO_SETS)   # A1~A3 (Aβ 세트)
for (d in file.path(PATH_DIR, c("score", "discover", "plot"))) dir.create(d, showWarnings = FALSE, recursive = TRUE)


################################################################################
## 함수
################################################################################

# 도너 × 유전자 log1p(CPM). cells 의 Subclass UMI 를 도너별로 합친 뒤 정규화. "ALL" = 전체
donor_logcpm <- function(pb, cells, min_cells = MIN_CELLS) {
  g <- pb$groups
  keep <- if (identical(cells, "ALL")) rep(TRUE, nrow(g)) else g$celltype %in% cells
  if (!any(keep)) return(NULL)
  donors <- sort(unique(g$donor[keep]))
  D <- sparseMatrix(i = match(g$donor[keep], donors), j = seq_len(sum(keep)), x = 1,
                    dims = c(length(donors), sum(keep)))
  S <- D %*% pb$sums[keep, , drop = FALSE]
  n <- as.vector(D %*% g$n_cells[keep])
  S <- S[n >= min_cells, , drop = FALSE]
  donors <- donors[n >= min_cells]
  lib <- rowSums(S)
  X <- log1p(as.matrix(Diagonal(x = 1e6 / pmax(lib, 1)) %*% S))
  dimnames(X) <- list(donors, pb$genes)
  X
}

# Spearman rho + 근사 p (t 분포). x, y 벡터
rho_test <- function(x, y) {
  m <- !is.na(x) & !is.na(y)
  n <- sum(m)
  if (n < 5 || sd(x[m]) == 0 || sd(y[m]) == 0) return(c(rho = NA, p = NA, n = n))
  r <- cor(x[m], y[m], method = "spearman")
  t <- r * sqrt((n - 2) / max(1 - r^2, 1e-12))
  c(rho = r, p = 2 * pt(-abs(t), n - 2), n = n)
}

# 행렬 X (도너 × 유전자) 의 각 열과 y 의 Spearman (빠른 버전: 순위 후 Pearson)
rho_matrix <- function(X, y) {
  m <- !is.na(y)
  if (sum(m) < 5) return(rep(NA_real_, ncol(X)))
  R <- apply(X[m, , drop = FALSE], 2, rank)
  suppressWarnings(as.vector(cor(R, rank(y[m]))))
}

targets_of <- function(don, donors) {
  Y <- sapply(TARGETS_Q, function(t) { k <- paste0("y_", t); if (k %in% colnames(don)) as.numeric(don[donors, k]) else rep(NA_real_, length(donors)) })
  matrix(Y, nrow = length(donors), dimnames = list(donors, TARGETS_Q))
}


################################################################################
##Run
################################################################################
REGS <- c(TRAIN, EVAL)
REGS <- REGS[file.exists(sapply(REGS, pb_rds, level = LEVEL)) & file.exists(sapply(REGS, donors_tsv))]
message("영역: ", paste(REGS, collapse = ", "), "   (train: ", paste(intersect(TRAIN, REGS), collapse = ","), ")")
stopifnot(length(intersect(TRAIN, REGS)) > 0)

pbs  <- lapply(setNames(REGS, REGS), function(r) read_rds(pb_rds(r, LEVEL), threads = N_CORES))
dons <- lapply(setNames(REGS, REGS), function(r) Fread(donors_tsv(r)))
genes <- pbs[[1]]$genes

## 지표 분포 (영역마다 단위가 같아도 분포가 다름)
for (r in REGS) {
  Y <- targets_of(dons[[r]], rownames(dons[[r]]))
  message(sprintf("%-4s 비결측 도너: %s", r, paste(sprintf("%s=%d", colnames(Y), colSums(!is.na(Y))), collapse = " ")))
}


## ---- (A)(B) 문헌 세트 점수 ------------------------------------
gt <- patho_table()
miss <- unique(gt$gene[!gt$gene %in% genes])
if (length(miss)) message("데이터에 없는 유전자 (빠짐): ", paste(miss, collapse = ", "))

scores    <- lapply(setNames(REGS, REGS), function(r) data.frame(row.names = rownames(dons[[r]])))
cor_sets  <- list()
cor_genes <- list()

for (id in names(PATHO_SETS)) {
  s  <- PATHO_SETS[[id]]
  sg <- patho_signs(s, genes)
  if (!length(sg)) { message(id, ": 유전자 없음, 건너뜀"); next }

  Xs <- lapply(setNames(REGS, REGS), function(r) {
    X <- donor_logcpm(pbs[[r]], s$cells)
    if (is.null(X)) NULL else X[, names(sg), drop = FALSE]
  })
  # train 에서만 z 기준
  Xtr <- do.call(rbind, Xs[intersect(TRAIN, REGS)])
  mu <- colMeans(Xtr)
  sdv <- apply(Xtr, 2, sd)
  ok <- sdv > 0
  if (!any(ok)) { message(id, ": train 분산 0"); next }

  for (r in REGS) {
    X <- Xs[[r]]
    if (is.null(X) || !nrow(X)) next
    Z <- sweep(sweep(X[, ok, drop = FALSE], 2, mu[ok]), 2, sdv[ok], "/")
    sc <- as.vector(Z %*% sg[ok]) / sum(ok)
    scores[[r]][[id]] <- sc[match(rownames(scores[[r]]), rownames(X))]

    Y <- targets_of(dons[[r]], rownames(X))
    for (t in TARGETS_Q) {
      cor_sets[[length(cor_sets) + 1]] <- data.frame(region = r, split = REGIONS[[r]]$split, set = id, set_target = s$target,
                                                     target = t, own = t == s$target, t(rho_test(sc, Y[, t])))
    }
    # (B) 유전자별: 자기 지표에 대해서만
    for (g in names(sg)[ok]) {
      cor_genes[[length(cor_genes) + 1]] <- data.frame(region = r, split = REGIONS[[r]]$split, set = id, target = s$target,
                                                       gene = g, expected_sign = sg[[g]], mean_logcpm = mean(X[, g]),
                                                       t(rho_test(X[, g], Y[, s$target])))
    }
  }
  message(sprintf("%-24s %-6s 유전자 %2d / %2d  세포 %s", id, s$target, sum(ok), length(c(s$up, s$down)),
                  if (identical(s$cells, "ALL")) "ALL" else paste(head(s$cells, 3), collapse = ",")))
}

for (r in REGS) Fwrite(scores[[r]], file.path(PATH_DIR, "score", paste0(r, ".tsv")))
cor_sets  <- do.call(rbind, cor_sets)
cor_genes <- do.call(rbind, cor_genes)
cor_genes$agree <- sign(cor_genes$rho) == cor_genes$expected_sign
Fwrite(cor_sets,  file.path(PATH_DIR, "cor_sets.tsv"),  rownames = FALSE)
Fwrite(cor_genes, file.path(PATH_DIR, "cor_genes.tsv"), rownames = FALSE)

## 요약: 자기 지표 rho (영역별)
own <- cor_sets[cor_sets$own, ]
message("\n=== 세트 점수 vs 자기 지표 Spearman rho ===")
print(dcast(as.data.table(own), set + set_target ~ region, value.var = "rho")[order(set_target)], digits = 2)

## 그림: 세트 × 지표 rho 히트맵 (영역별 패널) — 대각(자기 지표)이 진하고 나머지가 옅으면 특이적
cor_sets$region <- factor(cor_sets$region, levels = REGS)
p <- ggplot(cor_sets, aes(target, set, fill = rho)) +
  geom_tile(aes(colour = own), linewidth = 0.6) +
  geom_text(aes(label = ifelse(is.na(rho), "", sprintf("%.2f", rho))), size = 2.6) +
  scale_fill_gradient2(low = "#3B6FB6", mid = "white", high = "#C0392B", limits = c(-1, 1), na.value = "grey90") +
  scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = NA), guide = "none") +
  facet_wrap(~region, nrow = 1) +
  labs(x = "pathology", y = "gene set", fill = "Spearman")   # 한글은 서버 폰트에 따라 깨짐 +
  theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(PATH_DIR, "plot", "cor_sets_heatmap.png"), p, width = 3 + 2.6 * length(REGS), height = 5.5, dpi = 150)


## ---- (C) 데이터 기반 탐색: Subclass × 유전자 --------------------
CTS <- Reduce(intersect, lapply(pbs[intersect(TRAIN, REGS)], function(p) unique(p$groups$celltype)))
CTS <- c("ALL", sort(CTS))
disc <- setNames(vector("list", length(TARGETS_Q)), TARGETS_Q)

for (ct in CTS) {
  Xs <- lapply(setNames(REGS, REGS), function(r) donor_logcpm(pbs[[r]], ct))
  Xs <- Xs[!sapply(Xs, is.null)]
  trn <- intersect(TRAIN, names(Xs))
  if (!length(trn) || min(sapply(Xs[trn], nrow)) < 10) next
  cpm_tr <- colMeans(expm1(do.call(rbind, Xs[trn])))
  keep_g <- names(cpm_tr)[cpm_tr >= CPM_MIN]
  if (length(keep_g) < 10) next

  for (t in TARGETS_Q) {
    R <- sapply(names(Xs), function(r) {
      y <- targets_of(dons[[r]], rownames(Xs[[r]]))[, t]
      rho_matrix(Xs[[r]][, keep_g, drop = FALSE], y)
    })
    R <- matrix(R, nrow = length(keep_g), dimnames = list(keep_g, names(Xs)))
    rtr <- rowMeans(R[, trn, drop = FALSE])    # mtg·a9 는 같은 도너 → 합치지 않고 rho 평균
    if (all(is.na(rtr))) next
    o <- order(rtr)
    pick <- unique(c(head(o, TOP_N), tail(o, TOP_N)))
    disc[[t]][[ct]] <- data.frame(target = t, celltype = ct, gene = keep_g[pick], cpm_train = cpm_tr[keep_g[pick]],
                                  rho_train = rtr[pick], R[pick, , drop = FALSE], check.names = FALSE)
  }
  message("탐색 ", ct, ": 유전자 ", length(keep_g))
}

disc_all <- list()
for (t in TARGETS_Q) {
  d <- do.call(rbind, disc[[t]])
  if (is.null(d)) next
  ev <- intersect(EVAL, colnames(d))
  # 재현: val/test 에서 train 과 같은 부호인 영역 수
  d$replicated <- if (length(ev)) rowSums(sign(as.matrix(d[, ev, drop = FALSE])) == sign(d$rho_train), na.rm = TRUE) else NA
  d <- d[order(-abs(d$rho_train)), ]
  Fwrite(d, file.path(PATH_DIR, "discover", paste0(t, ".tsv")), rownames = FALSE)
  disc_all[[t]] <- d
}

## 요약: 지표별 train 상위 10 (|rho|), val/test 함께
message("\n=== 데이터 기반 상위 유전자 (train |rho| 순) ===")
for (t in names(disc_all)) {
  d <- disc_all[[t]]
  cols <- intersect(c("celltype", "gene", "rho_train", EVAL, "replicated"), colnames(d))
  message("\n-- ", t)
  print(head(d[, cols], 10), digits = 2, row.names = FALSE)
}


###Rstudio
# cs <- Fread(file.path(PATH_DIR, "cor_sets.tsv"), rownames = FALSE)
# dcast(as.data.table(cs[cs$own, ]), set ~ region, value.var = "rho")
# cg <- Fread(file.path(PATH_DIR, "cor_genes.tsv"), rownames = FALSE)
# cg[cg$target == "pTDP43" & cg$region == "mtg", ][order(cg$p[cg$target == "pTDP43" & cg$region == "mtg"]), ]
# d <- Fread(file.path(PATH_DIR, "discover", "AT8.tsv"), rownames = FALSE); head(d[d$replicated == 2, ], 30)
