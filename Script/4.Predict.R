### 4. 예측 — 기전 점수 ridge 로 val(STG)·test(ITG) 6e10 CCC
# 입력은 유전자 발현에서 만든 기전 점수 / 기전 유전자뿐 (공변량·세포 구성비 안 씀).
# train(MTG·A9) 에서 ridge (λ 는 도너 단위 GroupKFold CV CCC) → STG·ITG 예측 → 공식 CCC (원 단위 %).
# 출력: out/4_Predict/metrics.tsv (실행마다 누적), out/4_Predict/<tag>_<region>.csv ('predicted 6e10')

library(data.table)
source("Script/Function/utils.R")
source("Script/Function/mechanism_genes.R")

## ---- 설정 ----------------------------------------------------
OUT_DIR <- Sys.getenv("SEAAD_OUT", "out")        # 산출물 폴더 (2026hack/out)
TARGET  <- "6e10"
EVAL    <- c("stg", "itg")     # val, test
SEED    <- 0
FEATS   <- c("score")          # "score" (기전 점수) / "gene" (기전 유전자 z) — 둘 다 유전자 발현에서만 나옴
MECHS   <- names(Filter(function(m) is.null(m$comp), MECHANISMS))   # 구성비 기전(M07) 제외 → 발현만
TR      <- c("mtg", "a9")      # "mtg" 만 쓰면 측두엽끼리
LAMBDAS <- 10^seq(-2, 3, length.out = 26)
N_FOLD  <- 5
TAG     <- paste0(TARGET, "_", paste(FEATS, collapse = "+"), "_tr-", paste(TR, collapse = "+"))


################################################################################
## 함수
################################################################################
load_x <- function(r) {
  don <- Fread(out_file(r, "donors.tsv"))
  parts <- list()
  if ("score" %in% FEATS) parts$score <- Fread(out_file(r, "mech_score.tsv"))[, MECHS, drop = FALSE]
  if ("gene" %in% FEATS) { g <- Fread(out_file(r, "mech_gene.tsv")); parts$gene <- g[, sub("\\|.*", "", names(g)) %in% MECHS, drop = FALSE] }
  ids <- Reduce(intersect, lapply(parts, rownames), rownames(don))
  list(X = as.matrix(do.call(cbind, unname(lapply(parts, function(p) p[ids, , drop = FALSE])))),
       y = don[ids, paste0("y_", TARGET)], donor = ids)
}

ridge_fit  <- function(X, y, l) { z <- zfit(X); Z <- zapply(z, X)
  list(z = z, b = solve(crossprod(Z) + l * diag(ncol(Z)), crossprod(Z, y - mean(y))), b0 = mean(y)) }
ridge_pred <- function(f, X) as.vector(zapply(f$z, X) %*% f$b + f$b0)

# 같은 도너(MTG·A9)는 같은 fold
cv_lambda <- function(X, y, donor) {
  set.seed(SEED); ud <- unique(donor)
  fold <- setNames(sample(rep(1:N_FOLD, length.out = length(ud))), ud)[donor]
  cc <- sapply(LAMBDAS, function(l) {
    p <- y
    for (k in 1:N_FOLD) p[fold == k] <- ridge_pred(ridge_fit(X[fold != k, , drop = FALSE], y[fold != k], l), X[fold == k, , drop = FALSE])
    ccc(y_bwd(y), y_bwd(p))
  })
  LAMBDAS[which.max(cc)]
}


################################################################################
##Run
################################################################################
tr <- lapply(TR, load_x)
X <- do.call(rbind, lapply(tr, `[[`, "X")); y <- unlist(lapply(tr, `[[`, "y")); donor <- unlist(lapply(tr, `[[`, "donor"))
ok <- !is.na(y)
lam <- cv_lambda(X[ok, , drop = FALSE], y_fwd(y[ok]), donor[ok])
f <- ridge_fit(X[ok, , drop = FALSE], y_fwd(y[ok]), lam)
message(TAG, ": train ", sum(ok), " × ", ncol(X), ", λ = ", signif(lam, 3))

M <- rbindlist(lapply(EVAL, function(r) {
  e <- load_x(r); p <- y_bwd(ridge_pred(f, e$X))
  fwrite(data.frame("Donor ID" = e$donor, "predicted 6e10" = p, check.names = FALSE), out_file("4_Predict", paste0(TAG, "_", r, ".csv")))
  data.table(date = as.character(Sys.Date()), tag = TAG, region = r, n = sum(!is.na(e$y)), lambda = lam,
             ccc = ccc(e$y, p), spearman = cor(e$y, p, method = "spearman", use = "complete.obs"))
}))
print(M)
print(round(sort(setNames(as.vector(f$b), f$z$cols), decreasing = TRUE), 3))   # 표준화 계수

mf <- out_file("4_Predict", "metrics.tsv")
Fwrite(rbindlist(list(if (file.exists(mf)) fread(mf, colClasses = list(character = "date")), M), fill = TRUE), mf, rownames = FALSE)


###Rstudio
# fread(out_file("4_Predict", "metrics.tsv"))
# FEATS <- c("score", "gene"); 다시 ##Run   /   TR <- "mtg"; 다시 ##Run
