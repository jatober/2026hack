### 5. MTG 하나로 6e10 — 블록(전체·Subclass별 pseudobulk / 구성비 / 공변량)별 ridge + stacking, 도너 CV CCC
# 블록마다: 폴드 안 |r| 상위 TOP_K 유전자 → dual ridge (λ = closed-form LOO) → 예측 SD 보정 → OOF CCC
# STACK: 바깥 폴드마다 안쪽 CV 의 블록 OOF 로 ridge 가중치 학습 (누수 없음)
# 입력: out/mtg/{donors.tsv, pb.rds}   출력: out/5_MTG_6e10/{cv.tsv, summary.tsv, oof.tsv, genes_<block>.tsv, ccc_by_block.png}

library(data.table)
library(Matrix)
library(ggplot2)
source("Script/Function/utils.R")

## ---- 설정 ----------------------------------------------------
OUT_DIR <- Sys.getenv("SEAAD_OUT", "out")        # 산출물 폴더 (2026hack/out)
TARGET     <- "6e10"
COVARS     <- c("cov_age", "cov_male", "cov_apoe4", "cov_pmi")
SEED       <- 0
REGION     <- "mtg"
MIN_CELLS  <- 20       # 도너 × 세포타입 세포 수 < 이 값이면 결측 (→ train 평균)
MIN_DONOR  <- 0.7      # 세포 충분한 도너 비율이 이보다 낮은 세포타입 블록은 뺌
CPM_MIN    <- 10       # 블록 평균 CPM 미만 유전자 제외 (y 안 씀)
TOP_K      <- 300      # 폴드 안 |r| 상위 유전자 수 (0 = 전부)
N_FOLD     <- 5
N_REP      <- 3
LAMBDA_REL <- 10^seq(-3, 2, length.out = 21)   # λ = mean(eigen(K)) × 이 값
RES_DIR    <- file.path(OUT_DIR, "5_MTG_6e10")


################################################################################
## 함수
################################################################################
top_cols <- function(X, y, k) {
  if (k <= 0 || ncol(X) <= k) return(colnames(X))
  r <- abs(suppressWarnings(cor(X, y, use = "pairwise.complete.obs"))); r[is.na(r)] <- 0
  colnames(X)[order(-r)[1:k]]
}

# dual ridge (n ≪ p). loo = 학습 도너 LOO 예측 (SD 보정 기준)
ridge_fit <- function(X, y, k = TOP_K) {
  z <- zfit(X[, top_cols(X, y, k), drop = FALSE]); Z <- zapply(z, X)
  yc <- y - mean(y); e <- eigen(tcrossprod(Z), symmetric = TRUE)
  d <- pmax(e$values, 0); U <- e$vectors; uy <- as.vector(crossprod(U, yc)); lams <- mean(d) * LAMBDA_REL
  loo <- lapply(lams, function(l) { s <- d / (d + l); h <- as.vector(U^2 %*% s) + 1 / length(y)
                                    (yc - as.vector(U %*% (s * uy))) / pmax(1 - h, 1e-6) })
  best <- which.min(sapply(loo, function(r) mean(r^2)))
  list(z = z, b = as.vector(crossprod(Z, U %*% (uy / (d + lams[best])))), b0 = mean(y), loo = y - loo[[best]], y = y)
}
# 예측 SD 를 y SD 로 (CCC 는 분산이 맞을 때 최대; ridge 수축 보정)
ridge_pred <- function(f, X) {
  p <- as.vector(zapply(f$z, X) %*% f$b + f$b0); s <- sd(f$loo)
  if (is.finite(s) && s > 1e-8) mean(f$y) + (p - mean(f$loo)) * min(sd(f$y) / s, 5) else p
}

make_fold <- function(n, seed) { set.seed(seed); sample(rep(1:N_FOLD, length.out = n)) }

# 블록별 OOF (idx 도너 안에서)
blocks_oof <- function(idx, fold) {
  P <- matrix(NA_real_, length(idx), length(BLOCKS), dimnames = list(NULL, names(BLOCKS)))
  for (k in unique(fold)) for (b in names(BLOCKS)) {
    f <- ridge_fit(BLOCKS[[b]][idx[fold != k], , drop = FALSE], yl[idx[fold != k]])
    P[fold == k, b] <- ridge_pred(f, BLOCKS[[b]][idx[fold == k], , drop = FALSE])
  }
  P
}


################################################################################
##Run
################################################################################
don <- Fread(out_file(REGION, "donors.tsv"))
pb  <- read_rds(out_file(REGION, "pb.rds"))
y_all <- setNames(don[[paste0("y_", TARGET)]], rownames(don))
donors <- names(y_all)[!is.na(y_all)]; y <- y_all[donors]; yl <- y_fwd(y); n <- length(donors)
message(sprintf("%s %s: 도너 %d, 중앙값 %.3f, 0 인 도너 %d", REGION, TARGET, n, median(y), sum(y == 0)))

## 블록
logcpm_block <- function(cells) {
  X <- pb_logcpm(pb, cells, min_cells = MIN_CELLS)[donors, , drop = FALSE]
  X[, which(colMeans(2^X - 1, na.rm = TRUE) >= CPM_MIN), drop = FALSE]
}
ncell <- as.matrix(as.data.frame.matrix(xtabs(n_cells ~ donor + celltype, pb$groups)))[donors, ]
BLOCKS <- list(ALL = logcpm_block("ALL"))
for (ct in colnames(ncell)[colMeans(ncell >= MIN_CELLS) >= MIN_DONOR]) BLOCKS[[ct]] <- logcpm_block(ct)
BLOCKS$COMP <- pb_clr(pb)[donors, ]
BLOCKS$COV  <- as.matrix(don[donors, COVARS])
rm(pb); gc()
message("블록: ", paste(sprintf("%s(%d)", names(BLOCKS), sapply(BLOCKS, ncol)), collapse = " "))

## 반복 CV
res <- list()
for (rp in 1:N_REP) {
  fold <- make_fold(n, SEED + rp)
  P <- blocks_oof(1:n, fold)
  stack <- rep(NA_real_, n)
  for (k in 1:N_FOLD) {
    tr <- which(fold != k)
    inner <- blocks_oof(tr, make_fold(length(tr), SEED + 100 * rp + k))
    stack[fold == k] <- ridge_pred(ridge_fit(inner, yl[tr], k = 0), P[fold == k, , drop = FALSE])
  }
  P <- cbind(P, STACK = stack)
  res[[rp]] <- data.table(rep = rp, block = colnames(P), ccc = apply(P, 2, function(p) ccc(y, y_bwd(p))),
                          spearman = apply(P, 2, function(p) cor(yl, p, method = "spearman")))
  if (rp == 1) Fwrite(data.frame(y = y, y_bwd(P), check.names = FALSE, row.names = donors), out_file("5_MTG_6e10", "oof.tsv"))
  message("rep ", rp, " / ", N_REP)
}
cv <- rbindlist(res)
summ <- cv[, .(ccc = mean(ccc), ccc_sd = sd(ccc), spearman = mean(spearman)), by = block][order(-ccc)]
Fwrite(cv, out_file("5_MTG_6e10", "cv.tsv"), rownames = FALSE)
Fwrite(summ, out_file("5_MTG_6e10", "summary.tsv"), rownames = FALSE)
print(summ, digits = 3)

## 상위 블록 계수 (전체 도너로 다시 맞춤)
for (b in head(setdiff(summ$block, "STACK"), 3)) {
  f <- ridge_fit(BLOCKS[[b]], yl)
  gt <- data.frame(feature = f$z$cols, coef = f$b)[order(-abs(f$b)), ]
  Fwrite(gt, out_file("5_MTG_6e10", paste0("genes_", gsub("[^A-Za-z0-9]+", "_", b), ".tsv")), rownames = FALSE)
  message(b, ": ", paste0(head(gt$feature, 12), ifelse(head(gt$coef, 12) > 0, "+", "-"), collapse = " "))
}

ggsave(file.path(RES_DIR, "ccc_by_block.png"),
       ggplot(cv, aes(ccc, factor(block, rev(summ$block)))) + stat_summary(fun = mean, geom = "point", size = 2.5, colour = "red") +
         geom_point(alpha = 0.4) + geom_vline(xintercept = 0, linetype = 2) +
         labs(x = paste("CCC", TARGET, "(donor CV)"), y = NULL, title = paste(REGION, TARGET)) + theme_bw(base_size = 10),
       width = 6, height = 1.5 + 0.22 * nrow(summ), dpi = 150)


###Rstudio
# summ
# TOP_K <- 100; 다시 ##Run
