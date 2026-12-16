### 6. 기전 유전자 회귀 — 기전마다 "그 기전 유전자들의 발현" 만으로 6e10 회귀 (공변량·구성비 없음)
#   A. 유전자 하나씩: y ~ 유전자 (train 영역마다) → 표준화 β, FDR, 정리된 부호(up +1 / down -1)와 방향 일치율
#   B. 기전 하나씩: y ~ 그 기전 유전자 전부 (ridge). 도너 묶음 반복 CV (λ·SD 보정은 안쪽 CV) → CV CCC
#      + ALL (모든 기전 유전자 한 번에). 전체 train 으로 다시 맞춰 val(STG)·test(ITG) CCC
#   C. 계수: 전체 train 으로 맞춘 기전별 ridge 계수 — 어떤 유전자가 6e10 을 끄는가, 정리된 부호와 맞는가
# 3.Regression 과 차이: 3 은 부호 평균 점수·유전자 하나씩 + 공변량 보정, 여기는 기전 유전자 세트를 한 모델에 다 넣고 발현만.
# 입력: out/<region>/{donors.tsv, mech_gene.tsv}, out/mech_gene_used.tsv   (1 → 2 먼저)
# 출력: out/6_Mech_Regression/{A_gene.tsv, A_mechanism.tsv, B_cv.tsv, B_summary.tsv, C_coef.tsv, B_ccc.png, C_coef.png}

library(data.table)
library(ggplot2)
source("Script/Function/utils.R")
source("Script/Function/mechanism_genes.R")

## ---- 설정 ----------------------------------------------------
OUT_DIR <- Sys.getenv("SEAAD_OUT", "out")        # 산출물 폴더 (2026hack/out)
TARGET    <- "6e10"
TR        <- c("mtg", "a9")      # 학습 영역 ("mtg" 만 쓰면 측두엽끼리). 같은 도너는 같은 fold
EVAL      <- c("stg", "itg")     # val, test (mech_gene.tsv 가 있는 것만)
EVAL      <- EVAL[file.exists(file.path(OUT_DIR, EVAL, "mech_gene.tsv"))]
MECHS     <- names(Filter(function(m) is.null(m$comp), MECHANISMS))   # 구성비 기전(M07) 제외 → 발현만
SEED      <- 0
N_FOLD    <- 5
N_REP     <- 3
LAMBDAS   <- 10^seq(-1, 4, length.out = 26)    # ridge λ 후보 (Z 는 열마다 z, crossprod 대각 ≈ n)
CALIBRATE <- TRUE      # 예측 SD 를 y SD 쪽으로 늘림 (CCC 는 분산이 맞을 때 최대; 배율은 안쪽 CV OOF 로)
MIN_N     <- 15        # A 에서 유전자 하나 회귀할 최소 도너 수
FDR       <- 0.05
TOP_COEF  <- 15        # C 그림: 기전마다 |계수| 상위 유전자 수
RES_DIR   <- file.path(OUT_DIR, "6_Mech_Regression")


################################################################################
## 함수
################################################################################
# 영역 하나: X = 도너 × "기전|유전자" (2 에서 train z 한 값, 세포 부족 도너는 NA), y = log1p(6e10)
load_region <- function(r) {
  don <- Fread(out_file(r, "donors.tsv")); g <- Fread(out_file(r, "mech_gene.tsv"))
  g <- g[, sub("\\|.*", "", names(g)) %in% MECHS, drop = FALSE]
  ids <- intersect(rownames(don), rownames(g))
  list(X = as.matrix(g[ids, , drop = FALSE]), y = y_fwd(don[ids, paste0("y_", TARGET)]), donor = ids,
       region = rep(r, length(ids)))
}

# 같은 도너는 같은 fold
donor_fold <- function(donor, seed) {
  set.seed(seed); ud <- unique(donor)
  setNames(sample(rep(1:N_FOLD, length.out = length(ud))), ud)[donor]
}

# ridge 한 번 (λ 고정). zfit/zapply: 폴드 train 평균·SD 로 z, 결측 = 0
ridge_fit <- function(X, y, l) {
  z <- zfit(X); Z <- zapply(z, X)
  b <- if (length(z$cols)) as.vector(solve(crossprod(Z) + l * diag(ncol(Z)), crossprod(Z, y - mean(y)))) else numeric(0)
  list(z = z, b = b, b0 = mean(y))
}
ridge_pred <- function(f, X) if (length(f$b)) as.vector(zapply(f$z, X) %*% f$b + f$b0) else rep(f$b0, nrow(X))

# 모델 = 안쪽 도너 CV 로 λ (원 단위 CCC 최대) + SD 보정 배율 → 전체로 다시 맞춤
fit_model <- function(X, y, donor, seed) {
  fold <- donor_fold(donor, seed)
  oof <- matrix(NA_real_, length(y), length(LAMBDAS))
  for (k in unique(fold)) {
    tr <- fold != k
    z <- zfit(X[tr, , drop = FALSE]); Z <- zapply(z, X[tr, , drop = FALSE]); Zt <- zapply(z, X[!tr, , drop = FALSE])
    if (!length(z$cols)) { oof[!tr, ] <- mean(y[tr]); next }
    A <- crossprod(Z); zy <- crossprod(Z, y[tr] - mean(y[tr]))
    for (i in seq_along(LAMBDAS)) oof[!tr, i] <- as.vector(Zt %*% solve(A + LAMBDAS[i] * diag(ncol(Z)), zy)) + mean(y[tr])
  }
  cc <- apply(oof, 2, function(p) ccc(y_bwd(y), y_bwd(p))); cc[is.na(cc)] <- -Inf
  best <- which.max(cc)
  s <- sd(oof[, best]); scale <- if (CALIBRATE && is.finite(s) && s > 1e-8) min(max(sd(y) / s, 1), 5) else 1
  list(f = ridge_fit(X, y, LAMBDAS[best]), lambda = LAMBDAS[best], scale = scale, inner_ccc = cc[best])
}
predict_model <- function(m, X) { p <- ridge_pred(m$f, X); m$f$b0 + (p - m$f$b0) * m$scale }

# 바깥 반복 CV (도너 묶음) → OOF 예측
outer_cv <- function(X, y, donor, rep) {
  fold <- donor_fold(donor, SEED + rep); p <- rep(NA_real_, length(y))
  for (k in unique(fold)) {
    tr <- fold != k
    m <- fit_model(X[tr, , drop = FALSE], y[tr], donor[tr], SEED + 100 * rep + k)
    p[!tr] <- predict_model(m, X[!tr, , drop = FALSE])
  }
  p
}

# 평가 영역 X 를 train 열에 맞춤 (없는 열은 NA → zapply 에서 0)
align <- function(X, cols) { Y <- matrix(NA_real_, nrow(X), length(cols), dimnames = list(rownames(X), cols))
  k <- intersect(cols, colnames(X)); Y[, k] <- X[, k]; Y }


################################################################################
##Run
################################################################################
dir.create(RES_DIR, showWarnings = FALSE, recursive = TRUE)
tr <- lapply(setNames(TR, TR), load_region)
cols <- Reduce(intersect, lapply(tr, function(d) colnames(d$X)))
X <- do.call(rbind, lapply(tr, function(d) d$X[, cols, drop = FALSE]))
y <- unlist(lapply(tr, `[[`, "y"), use.names = FALSE)
donor  <- unlist(lapply(tr, `[[`, "donor"), use.names = FALSE)
region <- unlist(lapply(tr, `[[`, "region"), use.names = FALSE)
ok <- !is.na(y); X <- X[ok, , drop = FALSE]; y <- y[ok]; donor <- donor[ok]; region <- region[ok]
rownames(X) <- paste(region, donor, sep = "|")
col_mech <- sub("\\|.*", "", cols); col_gene <- sub("^[^|]*\\|", "", cols)
used <- Fread(out_file("mech_gene_used.tsv"), rownames = FALSE)
col_sign <- setNames(used$sign, paste(used$mechanism, used$feature, sep = "|"))[cols]
message(sprintf("train %s: 행 %d (도너 %d), 기전 유전자 %d, 기전 %d", paste(TR, collapse = "+"), nrow(X),
                length(unique(donor)), length(cols), length(unique(col_mech))))

#A. 유전자 하나씩 (영역마다, 공변량 없음) — 표준화 β = Pearson r
A <- rbindlist(lapply(TR, function(r) {
  i <- region == r
  rbindlist(lapply(seq_along(cols), function(j) {
    x <- X[i, j]; k <- !is.na(x)
    if (sum(k) < MIN_N || sd(x[k]) == 0) return(NULL)
    t <- cor.test(x[k], y[i][k])
    data.table(region = r, mechanism = col_mech[j], gene = col_gene[j], sign = col_sign[j],
               beta = unname(t$estimate), p = t$p.value, n = sum(k))
  }))
}))
A[, fdr := p.adjust(p, "BH"), by = region]
A[, concordant := sign(beta) == sign]
Fwrite(A, out_file("6_Mech_Regression", "A_gene.tsv"), rownames = FALSE)
# 기전 요약: signed_beta = 평균(β × 정리된 부호) > 0 이면 정리된 방향대로 6e10 과 연결 (M12·M14 는 부호가 약한 가정)
A_mech <- A[, .(n_gene = .N, signed_beta = mean(beta * sign), concordance = mean(concordant),
                n_fdr = sum(fdr < FDR), top = paste(head(gene[order(p)], 5), collapse = ",")), by = .(region, mechanism)]
Fwrite(A_mech, out_file("6_Mech_Regression", "A_mechanism.tsv"), rownames = FALSE)
print(dcast(A_mech, mechanism ~ region, value.var = "signed_beta"), digits = 2)

#B. 기전 하나씩 ridge (+ ALL)
BLOCKS <- c(split(cols, col_mech)[intersect(MECHS, col_mech)], list(ALL = cols))
ev <- lapply(setNames(EVAL, EVAL), load_region)
cv <- list(); summ <- list(); coefs <- list(); fits <- list()
for (b in names(BLOCKS)) {
  Xb <- X[, BLOCKS[[b]], drop = FALSE]
  for (rp in 1:N_REP) {
    p <- outer_cv(Xb, y, donor, rp)
    cv[[length(cv) + 1]] <- data.table(block = b, rep = rp, region = c("train", TR),
      ccc = c(ccc(y_bwd(y), y_bwd(p)), sapply(TR, function(r) ccc(y_bwd(y[region == r]), y_bwd(p[region == r])))),
      spearman = c(cor(y, p, method = "spearman"), sapply(TR, function(r) cor(y[region == r], p[region == r], method = "spearman"))))
  }
  m <- fit_model(Xb, y, donor, SEED); fits[[b]] <- m
  ev_ccc <- sapply(EVAL, function(r) { e <- ev[[r]]; ccc(y_bwd(e$y), y_bwd(predict_model(m, align(e$X, BLOCKS[[b]])))) })
  summ[[b]] <- data.table(block = b, n_gene = length(BLOCKS[[b]]), lambda = m$lambda, scale = m$scale,
                          t(setNames(ev_ccc, paste0("ccc_", EVAL))))
  if (b != "ALL" && length(m$f$b))
    coefs[[b]] <- data.table(mechanism = b, gene = sub("^[^|]*\\|", "", m$f$z$cols), coef = m$f$b,
                             sign = unname(col_sign[m$f$z$cols]))
  message(sprintf("  %-16s 유전자 %3d  CV CCC %.3f", b, length(BLOCKS[[b]]),
                  mean(sapply(tail(cv, N_REP), function(d) d$ccc[1]))))
}
cv <- rbindlist(cv)
B <- merge(cv[region == "train", .(cv_ccc = mean(ccc), cv_ccc_sd = sd(ccc), cv_spearman = mean(spearman)), by = block],
           rbindlist(summ, fill = TRUE), by = "block")[order(-cv_ccc)]
Fwrite(cv, out_file("6_Mech_Regression", "B_cv.tsv"), rownames = FALSE)
Fwrite(B, out_file("6_Mech_Regression", "B_summary.tsv"), rownames = FALSE)
print(B, digits = 3)

#C. 계수 (전체 train ridge, 표준화 계수)
C <- rbindlist(coefs)[, concordant := sign(coef) == sign][order(mechanism, -abs(coef))]
Fwrite(C, out_file("6_Mech_Regression", "C_coef.tsv"), rownames = FALSE)
print(C[, .(concordance = mean(concordant), top = paste0(head(gene, 6), ifelse(head(coef, 6) > 0, "+", "-"), collapse = " ")),
        by = mechanism], digits = 2)

## 그림
lv <- rev(B$block)
pd <- cv[region == "train"]
ev_long <- melt(B[, c("block", paste0("ccc_", EVAL)), with = FALSE], id.vars = "block", variable.name = "set", value.name = "ccc")
p <- ggplot(pd, aes(ccc, factor(block, lv))) + geom_point(alpha = 0.4) +
  stat_summary(fun = mean, geom = "point", size = 2.5, colour = "red") + geom_vline(xintercept = 0, linetype = 2) +
  labs(x = paste("CCC", TARGET), y = NULL, title = paste("Mechanism-gene ridge ->", TARGET),
       subtitle = paste0("red = train(", paste(TR, collapse = "+"), ") donor-CV mean, blue = val/test")) + theme_bw(base_size = 10)
if (nrow(ev_long)) p <- p + geom_point(data = ev_long, aes(shape = set), colour = "#3B6FB6", size = 2.5)
ggsave(file.path(RES_DIR, "B_ccc.png"), p, width = 6.5, height = 1.5 + 0.25 * length(lv), dpi = 150)

top_mech <- head(setdiff(B$block, "ALL"), 4)
pc <- C[mechanism %in% top_mech][, head(.SD, TOP_COEF), by = mechanism]
ggsave(file.path(RES_DIR, "C_coef.png"),
       ggplot(pc, aes(coef, reorder(paste(mechanism, gene, sep = "|"), coef), fill = factor(sign))) + geom_col() +
         facet_wrap(~ factor(mechanism, top_mech), scales = "free_y", ncol = 2) +
         scale_y_discrete(labels = function(s) sub("^[^|]*\\|", "", s)) +
         scale_fill_manual(values = c("-1" = "#3B6FB6", "1" = "#C0392B"), name = "curated sign") +
         labs(x = "ridge coefficient (standardized)", y = NULL, title = paste("Gene coefficients, top mechanisms by CV CCC ->", TARGET)) + theme_bw(base_size = 9),
       width = 9, height = 1.5 + 0.18 * TOP_COEF * ceiling(length(top_mech) / 2), dpi = 150)


###Rstudio
# B                                                    # 기전별 CV CCC / val·test CCC
# A[region == "mtg" & fdr < FDR][order(p)]             # MTG 에서 6e10 과 유의한 기전 유전자
# C[mechanism == "M02_Microglia"]                      # 기전 하나의 계수
# TR <- "mtg"; 다시 ##Run
