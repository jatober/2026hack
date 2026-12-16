### 4. 학습 / 평가 — 도너 feature → 병기(순서형)·정량 병리 예측
# 목적: train(mtg, a9) 도너 단위 GroupKFold CV → 전체 train 으로 다시 학습 → val(STG)·test(ITG) 점수.
# 모델: 중앙값 대치 → 표준화 → ridge (α 는 LOO 로 고름, sklearn RidgeCV 와 같은 방식) | rf (ranger 500 trees)
# 순서형: 정수 코드로 회귀 → OOF 예측에서 QWK 를 최대화하는 절단점(threshold) 학습 → 문자열
# 정량  : YLOG 이면 log1p 공간에서 회귀 후 되돌림 (6e10·AT8 은 오른쪽 꼬리가 길다)
# 주 지표: ADNC QWK (Goal 1), 6e10·AT8 CCC 평균 (Goal 2).
# 출력: 4_Model/metrics.tsv                (누적) tag × 평가셋(cv|val|test) × 타깃 지표
#       4_Model/pred/<tag>/<region>.csv    제출 형식 (Donor ID, predicted ADNC, ...)
#       4_Model/plot/<tag>_oof.png         CV OOF 예측 vs 정답
# 주의: 섹션 단위 인터랙티브 실행 가정. 설정(FEATS, MODELS, TRAIN_REGIONS) 바꿔 가며 ##Run 반복.
#       같은 도너가 mtg·a9 두 번 나오므로 CV 는 반드시 도너 단위.

library(data.table)
library(ggplot2)
source("Script/config.R")
source("Script/Function/labels.R")
source("Script/Function/metrics.R")
source("Script/Function/fread.i.o.R")

## ---- 설정 ----------------------------------------------------
TRAIN_REGIONS <- regions_of("train")           # 예: "mtg" (STG/ITG 와 같은 측두엽만)
EVAL_REGIONS  <- c(regions_of("val"), regions_of("test"))
FEATS         <- c("comp_Subclass", "pb_Subclass", "cov")    # 3_Feature 폴더 이름
MODELS        <- c("ridge", "rf")
TARGETS       <- c(ORDINAL_SCORED, QUANT_SCORED)
YLOG          <- TRUE
N_FOLD        <- 5
ALPHAS        <- 10^seq(-1, 5, length.out = 25)               # ridge 후보
TAG_NOTE      <- ""                                           # tag 뒤에 붙일 메모 (예: "_hv3000")

EVAL_REGIONS <- EVAL_REGIONS[file.exists(sapply(EVAL_REGIONS, donors_tsv))]
set.seed(SEED)


################################################################################
## 1. 데이터 불러오기 함수
################################################################################

# 영역 하나 → list(X = 도너 × feature 행렬, region, Y = 타깃 data.frame)
load_region <- function(region) {
  d <- Fread(donors_tsv(region))
  X <- NULL
  for (f in FEATS) {
    F <- as.matrix(Fread(feat_tsv(f, region)))
    colnames(F) <- paste0(f, ":", colnames(F))
    X <- cbind(X, F[match(rownames(d), rownames(F)), , drop = FALSE])
  }
  rownames(X) <- rownames(d)
  ycols <- grep("^y_", colnames(d), value = TRUE)
  Y <- d[, ycols, drop = FALSE]
  colnames(Y) <- sub("^y_", "", ycols)
  list(X = X, region = rep(region, nrow(d)), Y = Y)
}

# 열 맞추기 (없는 feature 는 NA)
align_cols <- function(X, cols) {
  out <- matrix(NA_real_, nrow(X), length(cols), dimnames = list(rownames(X), cols))
  k <- intersect(cols, colnames(X))
  out[, k] <- X[, k]
  out
}


################################################################################
## 2. 모델 함수 (전처리는 train fold 정보만 씀)
################################################################################
prep_fit <- function(X) {
  med <- apply(X, 2, median, na.rm = TRUE)
  med[is.na(med)] <- 0
  for (j in seq_len(ncol(X))) X[is.na(X[, j]), j] <- med[j]
  mu <- colMeans(X)
  sd <- sqrt(colMeans(sweep(X, 2, mu)^2))       # 모표준편차 (sklearn StandardScaler)
  sd[sd == 0] <- 1
  list(med = med, mu = mu, sd = sd)
}

prep_apply <- function(pp, X) {
  for (j in seq_len(ncol(X))) X[is.na(X[, j]), j] <- pp$med[j]
  sweep(sweep(X, 2, pp$mu), 2, pp$sd, "/")
}

# ridge: SVD 로 α 마다 LOO 오차를 한 번에 계산 → 최소 α
ridge_fit <- function(Z, y) {
  ym <- mean(y)
  yc <- y - ym
  s  <- svd(Z)
  d2 <- s$d^2
  Uy <- crossprod(s$u, yc)
  loo <- sapply(ALPHAS, function(al) {
    f <- d2 / (d2 + al)
    yhat <- s$u %*% (f * Uy)
    h <- rowSums(sweep(s$u^2, 2, f, "*")) + 1 / length(y)
    mean(((yc - yhat) / (1 - h))^2)
  })
  al <- ALPHAS[which.min(loo)]
  list(beta = as.vector(s$v %*% ((s$d / (d2 + al)) * Uy)), b0 = ym, alpha = al)
}

fit_model <- function(model, X, y) {
  pp <- prep_fit(X)
  Z  <- prep_apply(pp, X)
  colnames(Z) <- paste0("f", seq_len(ncol(Z)))
  est <- switch(model,
    ridge = ridge_fit(Z, y),
    rf    = ranger::ranger(x = Z, y = y, num.trees = 500, min.bucket = 3, mtry = max(1, floor(0.3 * ncol(Z))),
                           seed = SEED, num.threads = N_CORES),
    stop("모르는 모델: ", model))
  list(model = model, pp = pp, est = est)
}

predict_model <- function(m, X) {
  Z <- prep_apply(m$pp, X)
  colnames(Z) <- paste0("f", seq_len(ncol(Z)))
  if (m$model == "ridge") as.vector(Z %*% m$est$beta) + m$est$b0 else predict(m$est, data = Z)$predictions
}

# sklearn GroupKFold 와 같은 배정: 큰 그룹부터 가장 가벼운 fold 에
group_kfold <- function(g, k) {
  sz <- table(g)
  sz <- sz[order(-as.integer(sz), names(sz))]
  load <- numeric(k)
  fold_of <- c()
  for (nm in names(sz)) {
    f <- which.min(load)
    fold_of[nm] <- f
    load[f] <- load[f] + sz[[nm]]
  }
  unname(fold_of[as.character(g)])
}

# OOF 연속 예측 p 를 k 등급으로 자르는 절단점. 좌표 탐색으로 QWK 최대화
fit_thresholds <- function(y, p, k) {
  th <- 1:(k - 1) - 0.5
  grid <- seq(-0.5, k - 0.5, length.out = 61)
  best <- qwk(y, findInterval(p, th), k)
  for (it in 1:3) for (i in 1:(k - 1)) for (v in grid) {
    t <- th
    t[i] <- v
    t <- sort(t)
    s <- qwk(y, findInterval(p, t), k)
    if (!is.na(s) && (is.na(best) || s > best + 1e-9)) {
      best <- s
      th <- t
    }
  }
  th
}

ytx  <- function(t, y) if (t %in% names(QUANT) && YLOG) log1p(pmax(y, 0)) else y
yinv <- function(t, y) if (t %in% names(QUANT) && YLOG) pmin(pmax(expm1(y), 0), 100) else y


################################################################################
## 3. 학습 + 평가 함수 (모델 하나)
################################################################################
run_model <- function(model) {
  tag <- paste0(model, "__", paste(FEATS, collapse = "+"), "__tr-", paste(TRAIN_REGIONS, collapse = "+"),
                if (YLOG) "__ylog" else "", TAG_NOTE)
  t0 <- Sys.time()
  rows <- list()
  oof_all <- list()
  preds <- lapply(ev, function(e) data.frame(row.names = rownames(e$X)))

  for (t in intersect(TARGETS, colnames(Ytr))) {
    m <- !is.na(Ytr[[t]])
    X <- Xtr[m, , drop = FALSE]
    y <- Ytr[[t]][m]
    g <- rownames(Xtr)[m]                 # 도너 ID = 그룹

    #1. 도너 GroupKFold OOF
    fold <- group_kfold(g, min(N_FOLD, length(unique(g))))
    oof <- numeric(length(y))
    for (f in sort(unique(fold))) {
      te <- fold == f
      oof[te] <- predict_model(fit_model(model, X[!te, , drop = FALSE], ytx(t, y[!te])), X[te, , drop = FALSE])
    }
    th <- NULL
    if (t %in% names(ORDINAL)) {
      th <- fit_thresholds(as.integer(y), oof, length(ORDINAL[[t]]))
      oof_s <- findInterval(oof, th)
    } else {
      oof_s <- yinv(t, oof)
    }
    oof_all[[t]] <- data.frame(target = t, region = reg_tr[m], truth = y, pred = oof_s)
    for (r in c("all", TRAIN_REGIONS)) {
      mm <- if (r == "all") rep(TRUE, length(y)) else reg_tr[m] == r
      rows[[length(rows) + 1]] <- c(list(tag = tag, eval = paste0("cv:", r)), score_target(t, y[mm], oof_s[mm]))
    }

    #2. 전체 train 으로 다시 학습 → val/test
    fit <- fit_model(model, X, ytx(t, y))
    for (r in names(ev)) {
      p <- predict_model(fit, align_cols(ev[[r]]$X, cols))
      p <- if (!is.null(th)) findInterval(p, th) else yinv(t, p)
      preds[[r]][[t]] <- p
      if (t %in% colnames(ev[[r]]$Y)) rows[[length(rows) + 1]] <- c(list(tag = tag, eval = r), score_target(t, ev[[r]]$Y[[t]], p))
    }
  }
  message(sprintf("[%s]  %.0fs", tag, as.numeric(difftime(Sys.time(), t0, units = "secs"))))

  #3. 제출 형식 저장
  od <- file.path(MODEL_DIR, "pred", tag)
  dir.create(od, showWarnings = FALSE, recursive = TRUE)
  for (r in names(preds)) {
    P <- preds[[r]]
    sub <- data.frame(rownames(P), check.names = FALSE)
    colnames(sub) <- DONOR
    for (t in colnames(P)) sub[[pred_col(t)]] <- if (t %in% names(ORDINAL)) decode_ordinal(P[[t]], t) else pmin(pmax(P[[t]], 0), 100)
    fwrite(sub, file.path(od, paste0(r, ".csv")))
  }
  list(tag = tag, rows = rows, oof = do.call(rbind, oof_all))
}

# 지표 표 출력 (순서형 = QWK, 정량 = CCC) + 주 지표
show_scores <- function(res) {
  sc <- rbindlist(lapply(res$rows, as.data.table), fill = TRUE)
  sc[, value := if ("qwk" %in% names(sc)) fifelse(is.na(qwk), ccc, qwk) else ccc]
  print(dcast(sc, target ~ eval, value.var = "value")[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
  for (e in unique(sc$eval)) {
    lb <- leaderboard(Filter(function(x) x$eval == e, res$rows))
    message(sprintf("  %-10s Goal1 ADNC QWK %.3f   Goal2 CCC(6e10,AT8) %.3f", e, lb$goal1_qwk_adnc, lb$goal2_ccc_6e10_at8))
  }
  sc
}


################################################################################
##Run
################################################################################
tr <- lapply(TRAIN_REGIONS, load_region)
cols_all <- unique(unlist(lapply(tr, function(x) colnames(x$X))))
Xtr <- do.call(rbind, lapply(tr, function(x) align_cols(x$X, cols_all)))
ycols <- unique(unlist(lapply(tr, function(x) colnames(x$Y))))
Ytr <- do.call(rbind, lapply(tr, function(x) { y <- x$Y; for (c in setdiff(ycols, colnames(y))) y[[c]] <- NA; y[ycols] }))
reg_tr <- unlist(lapply(tr, `[[`, "region"))
cols <- cols_all[colMeans(!is.na(Xtr)) > 0.5]          # 대부분 결측인 열 제외
Xtr <- Xtr[, cols, drop = FALSE]
ev <- lapply(setNames(EVAL_REGIONS, EVAL_REGIONS), load_region)
message("train ", paste(TRAIN_REGIONS, collapse = ","), ": 표본 ", nrow(Xtr), " (도너 ", length(unique(rownames(Xtr))),
        "), feature ", length(cols), "   feats = ", paste(FEATS, collapse = ","))

METRIC_COLS <- c("tag", "eval", "target", "n", "qwk", "mae", "spearman", "ccc", "mse", "r2")
results <- list()
for (model in MODELS) {
  results[[model]] <- run_model(model)
  sc <- show_scores(results[[model]])
  for (c in setdiff(METRIC_COLS, names(sc))) sc[[c]] <- NA
  sc <- sc[, ..METRIC_COLS]
  sc$time <- format(Sys.time(), "%m-%d %H:%M")
  mp <- file.path(MODEL_DIR, "metrics.tsv")
  fwrite(sc, mp, sep = "\t", append = file.exists(mp), col.names = !file.exists(mp))
}
# metrics.tsv 는 실행마다 아래로 쌓인다. 숫자는 HACKLOG.md 에 옮겨 적기.


################################################################################
## 4. 그림 — CV OOF 예측 vs 정답
################################################################################
plot_dir <- file.path(MODEL_DIR, "plot")
dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)
for (res in results) {
  p <- ggplot(res$oof, aes(x = truth, y = pred, color = region)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
    geom_jitter(width = 0.1, height = 0.1, alpha = 0.7, size = 1.5) +
    facet_wrap(~ target, scales = "free", ncol = 4) +
    theme_bw() +
    labs(title = res$tag, x = "truth (ordinal = stage code)", y = "CV out-of-fold prediction")
  ggsave(file.path(plot_dir, paste0(res$tag, "_oof.png")), p, width = 12, height = 6, dpi = 100)
}


###Rstudio
# mt <- fread(file.path(MODEL_DIR, "metrics.tsv"))
# mt[target == "ADNC", .(tag, eval, qwk)]                    # 실행별 ADNC QWK 비교
# p   (마지막 그림 보기)
