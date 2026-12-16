### 6. MTG 하나로 6e10(Aβ) 맞히기 — pseudobulk / 세포타입별 ridge + stacking (도너 단위 CV)
# 목적: MTG 만 있는 상태에서 주 지표 6e10 을 얼마나 맞힐 수 있는지, 어느 세포타입이 정보를 가졌는지 본다.
#       블록 = 하나의 feature 행렬 (도너 × feature):
#         ALL          전체 세포 pseudobulk log2CPM
#         <Subclass>   그 세포타입만의 pseudobulk log2CPM  (24개, 세포 수 부족 도너는 결측 → train 평균)
#         COMP         Subclass 구성비 CLR
#         COV          나이·성별·APOE4·PMI
#       블록마다 ridge (폴드 안에서 |r| 상위 TOP_K 유전자 → λ 는 closed-form LOO) → OOF 예측 → CCC.
#       STACK_ridge / STACK_top : 블록 예측을 다시 묶음 (안쪽 CV 의 OOF 로 학습 → 누수 없음).
# 입력: 1.Prep.R mtg 산출물 — 1_Donor/mtg/{donors,counts_Subclass}.tsv, 1_Pseudobulk/mtg/pb_Subclass.rds
# 출력: 6_MTG_6e10/cv_blocks.tsv     rep × 블록 CCC·Spearman (calib 전/후)
#       6_MTG_6e10/summary.tsv       블록별 평균 (CCC 내림차순)
#       6_MTG_6e10/oof.tsv           rep 1 OOF 예측 (원 단위 %, calib 후)
#       6_MTG_6e10/genes/<블록>.tsv  전체 도너로 다시 맞춘 계수 상위 유전자 (상위 블록만)
#       6_MTG_6e10/plot/*.png
# 원칙: 유전자 거르기(|r|)·표준화·λ·stack 가중치 모두 폴드 안 train 도너로만. 지표는 공식 CCC (원 단위 %).
# 시간: 서버 CPU 1개로 수 분 (N_REP 3 기준). sbatch -J mtg6e10 -c 4 --mem=16G slurm/run.sh Rscript Script/6.MTG_6e10.R

library(data.table)
library(Matrix)
library(ggplot2)
source("Script/config.R")
source("Script/Function/fread.i.o.R")
source("Script/Function/labels.R")
source("Script/Function/metrics.R")

## ---- 설정 ----------------------------------------------------
REGION     <- if (USE_TOY) "toy_tr" else "mtg"
# TARGET 은 config.R ("6e10")
LEVEL      <- "Subclass"
MIN_CELLS  <- 20          # 도너 × 세포타입 세포 수 < 이 값이면 그 도너는 그 블록에서 결측
MIN_DONOR  <- 0.7         # 세포 수 충분한 도너 비율이 이보다 낮은 세포타입 블록은 뺌
CPM_MIN    <- 10          # 블록 안 평균 CPM 이 이보다 낮은 유전자는 뺌 (y 안 씀 → 폴드 밖에서 해도 됨)
TOP_K      <- 300         # 폴드 안에서 |Pearson r| 상위 유전자 수 (0 = 거르지 않고 전부)
YLOG       <- TRUE        # log1p(6e10) 로 학습, 예측은 expm1 로 되돌려 CCC
CALIB      <- TRUE        # 예측 SD 를 y SD 에 맞춤 (ridge 수축 → CCC 손해 보정; 폴드 안 LOO 예측 기준)
N_FOLD     <- 5
N_INNER    <- 5           # stacking 용 안쪽 CV
N_REP      <- 3           # 폴드 나누기 반복 (도너 84 명이라 rep 간 편차가 큼)
LAMBDA_REL <- 10^seq(-3, 2, length.out = 21)   # λ = mean(eigen(K)) × 이 값
TOP_STACK  <- 5           # STACK_top: 안쪽 CV 상관 상위 몇 블록을 평균할지
COVARS     <- c("cov_age", "cov_male", "cov_apoe4", "cov_pmi")
OUT_DIR    <- file.path(ROOT, "6_MTG_6e10")
for (d in file.path(OUT_DIR, c("genes", "plot"))) dir.create(d, showWarnings = FALSE, recursive = TRUE)


################################################################################
## 함수
################################################################################

# 도너 × 유전자 log2(CPM+1). cells 의 행을 도너별로 합침. 세포 부족 도너는 NA 행
block_logcpm <- function(pb, cells, donors) {
  g <- pb$groups
  keep <- if (identical(cells, "ALL")) seq_len(nrow(g)) else which(g$celltype %in% cells)
  D <- sparseMatrix(i = match(g$donor[keep], donors), j = seq_along(keep), x = 1, dims = c(length(donors), length(keep)))
  S <- D %*% pb$sums[keep, , drop = FALSE]
  ncell <- as.vector(D %*% g$n_cells[keep])
  lib <- rowSums(S)
  ok <- ncell >= MIN_CELLS & lib > 0
  cpm <- as.matrix(Diagonal(x = 1e6 / pmax(lib, 1)) %*% S)
  gk <- colMeans(cpm[ok, , drop = FALSE]) >= CPM_MIN
  X <- log2(cpm[, gk, drop = FALSE] + 1)
  X[!ok, ] <- NA
  dimnames(X) <- list(donors, pb$genes[gk])
  X
}

# train 평균·SD 로 z, 결측 = 0 (= train 평균)
zfit <- function(X) {
  mu <- colMeans(X, na.rm = TRUE)
  sdv <- apply(X, 2, sd, na.rm = TRUE)
  keep <- is.finite(sdv) & sdv > 0
  list(mu = mu[keep], sd = sdv[keep], cols = colnames(X)[keep])
}
zapply <- function(z, X) {
  Z <- sweep(sweep(X[, z$cols, drop = FALSE], 2, z$mu), 2, z$sd, "/")
  Z[is.na(Z)] <- 0
  Z
}

# 폴드 안 |r| 상위 k 유전자
top_cols <- function(X, y, k) {
  if (k <= 0 || ncol(X) <= k) return(colnames(X))
  Xi <- X
  for (j in which(colSums(is.na(Xi)) > 0)) Xi[is.na(Xi[, j]), j] <- mean(Xi[, j], na.rm = TRUE)
  r <- suppressWarnings(abs(cor(Xi, y)))
  r[is.na(r)] <- 0
  colnames(X)[order(-r)[seq_len(k)]]
}

# ridge (dual: n 작고 p 큼). λ 는 closed-form LOO MSE 최소. loo = 학습 도너 LOO 예측 (calib 용)
ridge_fit <- function(X, y, k = TOP_K) {
  sel <- top_cols(X, y, k)
  z <- zfit(X[, sel, drop = FALSE])
  Z <- zapply(z, X)
  n <- length(y); y0 <- mean(y); yc <- y - y0
  e <- eigen(tcrossprod(Z), symmetric = TRUE)
  d <- pmax(e$values, 0); U <- e$vectors; uy <- as.vector(crossprod(U, yc))
  lams <- mean(d) * LAMBDA_REL
  res <- lapply(lams, function(l) {
    s <- d / (d + l)
    fit <- as.vector(U %*% (s * uy))
    h <- as.vector(U^2 %*% s) + 1 / n
    r <- (yc - fit) / pmax(1 - h, 1e-6)
    list(mse = mean(r^2), loo = y - r)
  })
  best <- which.min(sapply(res, `[[`, "mse"))
  alpha <- U %*% (uy / (d + lams[best]))
  list(z = z, b = as.vector(crossprod(Z, alpha)), b0 = y0, lambda_rel = LAMBDA_REL[best],
       loo = res[[best]]$loo, y = y)
}
ridge_pred <- function(f, X) as.vector(zapply(f$z, X) %*% f$b + f$b0)

# 예측 SD 를 y SD 로 늘림 (CCC 는 예측 분산이 정답과 같을 때 최대). 기준은 학습 도너 LOO 예측
calib <- function(p, f) {
  if (!CALIB) return(p)
  s <- sd(f$loo)
  if (!is.finite(s) || s < 1e-8) return(p)
  mean(f$y) + (p - mean(f$loo)) * min(sd(f$y) / s, 5)
}

y_fwd <- function(y) if (YLOG) log1p(y) else y
y_bwd <- function(p) if (YLOG) pmax(expm1(p), 0) else pmax(p, 0)

evals <- function(y, p) {   # y, p 모두 학습 공간(log1p) → 원 단위 CCC 가 공식 지표
  c(ccc = ccc(y_bwd(y), y_bwd(p)), ccc_log = ccc(y, p),
    spearman = suppressWarnings(cor(y, p, method = "spearman")))
}

# 한 폴드 분할에서 블록별 OOF (raw, calib) — 안쪽 CV 에도 재사용
blocks_oof <- function(idx, fold) {
  raw <- cal <- matrix(NA_real_, length(idx), length(BLOCKS), dimnames = list(NULL, names(BLOCKS)))
  for (k in sort(unique(fold))) {
    tr <- idx[fold != k]; te <- fold == k
    for (b in names(BLOCKS)) {
      f <- ridge_fit(BLOCKS[[b]][tr, , drop = FALSE], yl[tr])
      p <- ridge_pred(f, BLOCKS[[b]][idx[te], , drop = FALSE])
      raw[te, b] <- p
      cal[te, b] <- calib(p, f)
    }
  }
  list(raw = raw, cal = cal)
}

make_fold <- function(n, K, seed) { set.seed(seed); sample(rep(seq_len(K), length.out = n)) }


################################################################################
##Run
################################################################################
stopifnot(file.exists(pb_rds(REGION, LEVEL)), file.exists(donors_tsv(REGION)))
don <- Fread(donors_tsv(REGION))
pb  <- read_rds(pb_rds(REGION, LEVEL), threads = N_CORES)
y_all <- don[[paste0("y_", TARGET)]]
donors <- rownames(don)[!is.na(y_all)]
y  <- y_all[!is.na(y_all)]
yl <- y_fwd(y)
n  <- length(donors)
message(sprintf("%s %s: 도너 %d (결측 %d)  중앙값 %.3f  평균 %.3f  최대 %.3f  0 인 도너 %d",
                REGION, TARGET, n, sum(is.na(y_all)), median(y), mean(y), max(y), sum(y == 0)))

## 블록 만들기
BLOCKS <- list(ALL = block_logcpm(pb, "ALL", donors))
ncell <- as.matrix(Fread(counts_tsv(REGION, LEVEL)))[donors, , drop = FALSE]
for (ct in sort(colnames(ncell))) {
  frac <- mean(ncell[, ct] >= MIN_CELLS)
  if (frac < MIN_DONOR) { message(sprintf("  skip %-22s 세포 충분 도너 %.0f%%", ct, 100 * frac)); next }
  BLOCKS[[ct]] <- block_logcpm(pb, ct, donors)
}
l <- log(ncell + 0.5)
BLOCKS$COMP <- l - rowMeans(l)
cv <- intersect(COVARS, colnames(don))
if (length(cv)) BLOCKS$COV <- as.matrix(don[donors, cv, drop = FALSE])
rm(pb); gc()
message("블록 ", length(BLOCKS), ": ", paste(sprintf("%s(%d)", names(BLOCKS), sapply(BLOCKS, ncol)), collapse = " "))


## ---- 반복 CV: 블록별 + stacking --------------------------------
rows <- list(); oof1 <- NULL
for (rp in seq_len(N_REP)) {
  t0 <- Sys.time()
  fold <- make_fold(n, N_FOLD, SEED + rp)
  out <- blocks_oof(seq_len(n), fold)

  # stacking: 바깥 폴드마다 안쪽 CV OOF 로 가중치 학습 → 바깥 블록 예측(raw)에 적용
  st <- matrix(NA_real_, n, 2, dimnames = list(NULL, c("STACK_ridge", "STACK_top")))
  for (k in seq_len(N_FOLD)) {
    tr <- which(fold != k); te <- fold == k
    inner <- blocks_oof(tr, make_fold(length(tr), N_INNER, SEED + 100 * rp + k))$raw
    f <- ridge_fit(inner, yl[tr], k = 0)
    st[te, "STACK_ridge"] <- calib(ridge_pred(f, out$raw[te, , drop = FALSE]), f)
    r <- suppressWarnings(cor(inner, yl[tr])); r[is.na(r)] <- -Inf
    top <- order(-r)[seq_len(min(TOP_STACK, ncol(inner)))]
    pin <- rowMeans(inner[, top, drop = FALSE])
    g <- list(loo = pin, y = yl[tr])          # calib 기준 = 안쪽 OOF 평균
    st[te, "STACK_top"] <- calib(rowMeans(out$raw[te, top, drop = FALSE]), g)
  }

  for (b in colnames(out$raw)) {
    rows[[length(rows) + 1]] <- data.frame(rep = rp, block = b, calib = FALSE, t(evals(yl, out$raw[, b])))
    rows[[length(rows) + 1]] <- data.frame(rep = rp, block = b, calib = TRUE,  t(evals(yl, out$cal[, b])))
  }
  for (b in colnames(st)) rows[[length(rows) + 1]] <- data.frame(rep = rp, block = b, calib = TRUE, t(evals(yl, st[, b])))
  if (rp == 1) oof1 <- data.frame(row.names = donors, y = y, y_bwd(cbind(out$cal, st)), check.names = FALSE)
  message(sprintf("rep %d / %d  %.1f min", rp, N_REP, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}

cvres <- do.call(rbind, rows)
Fwrite(cvres, file.path(OUT_DIR, "cv_blocks.tsv"), rownames = FALSE)
Fwrite(oof1, file.path(OUT_DIR, "oof.tsv"))

summ <- as.data.table(cvres)[, .(ccc = mean(ccc), ccc_sd = sd(ccc), ccc_log = mean(ccc_log), spearman = mean(spearman)),
                             by = .(block, calib)][order(-ccc)]
Fwrite(summ, file.path(OUT_DIR, "summary.tsv"), rownames = FALSE)
message("\n=== ", REGION, " ", TARGET, "  도너 CV (", N_REP, "×", N_FOLD, "-fold)  CCC = 공식 지표 (원 단위) ===")
print(summ[calib == TRUE], digits = 3)
message("calib 효과 (같은 블록 CCC 평균, 전 → 후): ",
        sprintf("%.3f → %.3f", mean(summ[calib == FALSE]$ccc), mean(summ[calib == TRUE & !grepl("^STACK", block)]$ccc)))


## ---- 전체 도너로 다시 맞춘 상위 블록의 유전자 -------------------
top_blocks <- head(setdiff(summ[calib == TRUE]$block, c("STACK_ridge", "STACK_top")), 5)
for (b in top_blocks) {
  f <- ridge_fit(BLOCKS[[b]], yl)
  X <- BLOCKS[[b]][, f$z$cols, drop = FALSE]
  r <- suppressWarnings(as.vector(cor(X, yl, use = "pairwise.complete.obs")))
  gt <- data.frame(feature = f$z$cols, coef = f$b,
                   r = r, mean_log2cpm = colMeans(X, na.rm = TRUE))
  gt <- gt[order(-abs(gt$coef)), ]
  Fwrite(gt, file.path(OUT_DIR, "genes", paste0(gsub("[^A-Za-z0-9]+", "_", b), ".tsv")), rownames = FALSE)
  message(sprintf("\n-- %s  (λ_rel %.3g)  계수 상위: %s", b, f$lambda_rel,
                  paste(sprintf("%s%s", head(gt$feature, 12), ifelse(head(gt$coef, 12) > 0, "+", "-")), collapse = " ")))
}


## ---- 그림 ----------------------------------------------------
pd <- as.data.frame(cvres[cvres$calib, ])
pd$block <- factor(pd$block, levels = rev(summ[calib == TRUE]$block))
pd$kind <- ifelse(grepl("^STACK", pd$block), "stack", ifelse(pd$block %in% c("ALL", "COMP", "COV"), "global", "celltype"))
p1 <- ggplot(pd, aes(ccc, block, colour = kind)) +
  stat_summary(fun = mean, geom = "point", size = 2.5) +
  geom_point(alpha = 0.35, size = 1) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
  labs(x = paste0("CCC (", TARGET, ", donor CV)"), y = NULL, title = paste(REGION, TARGET, "- ridge per block")) +
  theme_bw(base_size = 10)
ggsave(file.path(OUT_DIR, "plot", "ccc_by_block.png"), p1, width = 6, height = 1.5 + 0.22 * nlevels(pd$block), dpi = 150)

best <- summ[calib == TRUE]$block[1]
sd1 <- data.frame(y = oof1$y, p = oof1[[best]])
p2 <- ggplot(sd1, aes(y, p)) + geom_abline(linetype = 2, colour = "grey50") + geom_point(alpha = 0.7) +
  labs(x = paste("true", TARGET, "(%)"), y = paste("OOF pred (", best, ")"),
       title = sprintf("%s  CCC %.3f (rep 1)", best, ccc(sd1$y, sd1$p))) + theme_bw(base_size = 10)
ggsave(file.path(OUT_DIR, "plot", "oof_best.png"), p2, width = 4.5, height = 4.5, dpi = 150)


###Rstudio
# summ[calib == TRUE]
# TOP_K <- 100; 다시 ##Run  (유전자 수 민감도)   /   YLOG <- FALSE; 다시 ##Run
# head(Fread(file.path(OUT_DIR, "genes", "Microglia_PVM.tsv"), rownames = FALSE), 30)
