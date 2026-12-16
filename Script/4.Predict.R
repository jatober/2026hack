### 4. 예측력 확인 — 기전 점수만으로 val(STG)·test(ITG) 의 Aβ(6e10) 를 얼마나 맞히나
# 목적: 3 에서 본 Aβ 연관이 "예측"으로도 이어지는지 챌린지 지표(CCC, 원 단위 %)로 확인.
#       train(MTG·A9) 에서 ridge 회귀 (기전 점수 [+ 기전 유전자] [+ 공변량]) → STG·ITG 6e10 예측 → CCC.
#       λ 는 train 도너 단위 GroupKFold CV CCC 로 고른다 (val/test 정답은 점수 계산에만).
# 출력: 4_Predict/metrics.tsv (실행마다 누적), 4_Predict/pred/<tag>/<region>.csv ('predicted 6e10')

library(data.table)
source("Script/config.R")
source("Script/Function/fread.i.o.R")
source("Script/Function/labels.R")
source("Script/Function/metrics.R")
source("Script/Function/mechanism_genes.R")

## ---- 설정 ----------------------------------------------------
TRAIN    <- regions_of("train")          # c("mtg") 만 쓰면 측두엽끼리
EVAL     <- c(regions_of("val"), regions_of("test"))
FEATS    <- c("score")                   # "score" (기전 14개) / "gene" (기전 유전자 전부) / "cov" (나이·성별·APOE4·PMI)
MECHS    <- names(MECHANISMS)            # 일부 기전만: c("M02_Microglia", "M07_Vulnerable")
YLOG     <- TRUE
LAMBDAS  <- 10^seq(-2, 3, length.out = 26)
N_FOLD   <- 5
COVARS   <- c("cov_age", "cov_male", "cov_apoe4", "cov_pmi")
TAG      <- paste0(TARGET, "__ridge__", paste(FEATS, collapse = "+"), "__tr-", paste(TRAIN, collapse = "+"),
                   if (length(MECHS) < length(MECHANISMS)) paste0("__", length(MECHS), "mech") else "")


################################################################################
## 함수
################################################################################
load_x <- function(region) {
  don <- Fread(donors_tsv(region))
  parts <- list()
  if ("score" %in% FEATS) parts$score <- Fread(score_tsv(region))[, MECHS, drop = FALSE]
  if ("gene" %in% FEATS) { g <- Fread(gene_tsv(region)); parts$gene <- g[, sub("\\|.*", "", colnames(g)) %in% MECHS, drop = FALSE] }
  if ("cov" %in% FEATS) parts$cov <- don[, intersect(COVARS, colnames(don)), drop = FALSE]
  ids <- Reduce(intersect, c(list(rownames(don)), lapply(parts, rownames)))
  X <- as.matrix(do.call(cbind, lapply(parts, function(p) p[ids, , drop = FALSE])))
  colnames(X) <- unlist(lapply(parts, colnames))
  list(X = X, don = don[ids, , drop = FALSE], region = rep(region, length(ids)))
}

# ridge 닫힌 해 (train 평균·SD 로 표준화, 결측은 train 평균 = 0 으로)
ridge_fit <- function(X, y, lambda) {
  mu <- colMeans(X, na.rm = TRUE); sd <- apply(X, 2, sd, na.rm = TRUE); sd[!is.finite(sd) | sd == 0] <- 1
  Z <- sweep(sweep(X, 2, mu), 2, sd, "/"); Z[is.na(Z)] <- 0
  b <- solve(crossprod(Z) + lambda * diag(ncol(Z)), crossprod(Z, y - mean(y)))
  list(mu = mu, sd = sd, b = b, b0 = mean(y))
}
ridge_pred <- function(f, X) { Z <- sweep(sweep(X, 2, f$mu), 2, f$sd, "/"); Z[is.na(Z)] <- 0; as.numeric(Z %*% f$b + f$b0) }

y_fwd <- function(y) if (YLOG) log1p(y) else y
y_bwd <- function(p) if (YLOG) pmax(expm1(p), 0) else pmax(p, 0)

# 도너 단위 GroupKFold 로 λ 고르기 (같은 도너의 MTG·A9 는 같은 fold)
cv_lambda <- function(X, y, donor) {
  ud <- unique(donor); set.seed(SEED)
  fold <- setNames(sample(rep(1:N_FOLD, length.out = length(ud))), ud)[donor]
  err <- sapply(LAMBDAS, function(l) {
    p <- rep(NA_real_, length(y))
    for (k in 1:N_FOLD) { tr <- fold != k; p[!tr] <- ridge_pred(ridge_fit(X[tr, , drop = FALSE], y[tr], l), X[!tr, , drop = FALSE]) }
    -ccc(y_bwd(y), y_bwd(p))
  })
  LAMBDAS[which.min(err)]
}


################################################################################
##Run
################################################################################
tr <- lapply(TRAIN, load_x)
Xtr <- do.call(rbind, lapply(tr, `[[`, "X"))
dtr <- do.call(rbind, lapply(tr, function(d) d$don[, grep("^y_", colnames(d$don)), drop = FALSE]))
donor_tr <- unlist(lapply(tr, function(d) rownames(d$don)))
ev <- lapply(setNames(EVAL, EVAL), load_x)
message(TAG, ": train ", nrow(Xtr), " 행 × ", ncol(Xtr), " feature")

rows <- list(); preds <- lapply(ev, function(e) data.frame("Donor ID" = rownames(e$don), check.names = FALSE))
y  <- dtr[[paste0("y_", TARGET)]]
ok <- !is.na(y)
yt <- y_fwd(y[ok])
lam <- cv_lambda(Xtr[ok, , drop = FALSE], yt, donor_tr[ok])
f <- ridge_fit(Xtr[ok, , drop = FALSE], yt, lam)
message(sprintf("train 도너 %d, λ = %.3g", sum(ok), lam))
for (r in EVAL) {
  p <- y_bwd(ridge_pred(f, ev[[r]]$X))
  truth <- ev[[r]]$don[[paste0("y_", TARGET)]]
  if (!is.null(truth)) rows[[length(rows) + 1]] <- c(score_target(TARGET, truth, p), region = r, lambda = lam,
                                                     spearman = suppressWarnings(cor(truth, p, method = "spearman", use = "complete.obs")))
  preds[[r]][[pred_col(TARGET)]] <- p
}

#점수표
M <- rbindlist(lapply(rows, as.data.table), fill = TRUE)
print(M[, intersect(c("region", "target", "n", "ccc", "spearman", "r2", "lambda"), names(M)), with = FALSE])

## 기전별 계수 (표준화 β, 전체 train 으로 맞춘 것)
print(round(setNames(as.vector(f$b), colnames(Xtr))[order(-abs(f$b))], 3))
M$tag <- TAG; M$date <- as.character(Sys.Date())
mf <- file.path(PRED_DIR, "metrics.tsv")
old <- if (file.exists(mf)) as.data.table(Fread(mf, rownames = FALSE)) else NULL
if (!is.null(old)) old$date <- as.character(old$date)          # fread 가 날짜를 IDate 로 읽음 → 문자로 맞춤
Fwrite(rbindlist(list(old, M), fill = TRUE), mf, rownames = FALSE)
for (r in EVAL) Fwrite(preds[[r]], file.path(PRED_DIR, "pred", TAG, paste0(r, ".csv")), rownames = FALSE)


###Rstudio
# Fread(file.path(PRED_DIR, "metrics.tsv"), rownames = FALSE)
# FEATS <- c("score", "cov"); 다시 ##Run   /   TRAIN <- "mtg"; 다시 ##Run
