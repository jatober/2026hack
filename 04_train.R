# 도너 feature → 병기(순서형)·정량 병리 예측. train 은 도너 단위 GroupKFold, 그다음 val/test 평가.
#
#   Rscript 04_train.R                                        # 기본: comp_Subclass + pb_Subclass + cov, ridge
#   Rscript 04_train.R --feats comp_Subclass,comp_supertype --model ridge,rf
#   Rscript 04_train.R --train mtg                            # 측두엽(MTG)만으로 학습 (STG/ITG 와 가까움)
#   Rscript 04_train.R --toy
#
# 모델: 중앙값 대치 → 표준화 → ridge (α 는 LOO 로 고름, sklearn RidgeCV 와 같은 방식) | rf (ranger, 500 trees)
# 순서형: 정수 코드로 회귀 → OOF 예측에서 QWK 를 최대화하는 절단점(threshold) 학습 → 문자열
# 정량  : --ylog 1 이면 log1p 공간에서 회귀 후 되돌림 (6e10·AT8 은 오른쪽 꼬리가 길다)
# 출력
#   OUT/metrics.csv                        (누적) tag × 평가셋(cv|val|test) × 타깃 지표
#   OUT/pred/<tag>/<region>.csv            제출 형식 (Donor ID, predicted ADNC, ...)
# 주 지표: ADNC QWK (Goal 1), 6e10·AT8 CCC 평균 (Goal 2).
HERE <- local({ f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); if (length(f)) dirname(normalizePath(f[1])) else getwd() })
source(file.path(HERE, "hack", "init.R"))

a <- parse_args(list(
  toy = FALSE,
  train = "",
  eval = "",                        # 기본: split=val,test 영역
  feats = "comp_Subclass,pb_Subclass,cov",
  model = "ridge",
  targets = paste(c(ORDINAL_SCORED, QUANT_SCORED), collapse = ","),
  ylog = 1,
  folds = 5,
  tag = ""
))
TRAIN <- if (nzchar(a$train)) split_csv(a$train) else regions_of("train", a$toy)
EVAL <- if (nzchar(a$eval)) split_csv(a$eval) else c(regions_of("val", a$toy), regions_of("test", a$toy))
EVAL <- EVAL[file.exists(vapply(EVAL, donors_path, ""))]
FEATS <- split_csv(a$feats)
TARGETS <- split_csv(a$targets)
set.seed(SEED)

# 영역 하나 → list(X = 도너 × feature 행렬, donor, region, Y = 타깃 data.frame)
load_region <- function(region) {
  d <- readRDS(donors_path(region))
  X <- NULL
  for (f in FEATS) {
    F <- as.matrix(readRDS(feat_path(f, region)))
    colnames(F) <- paste0(f, ":", colnames(F))
    F <- F[match(rownames(d), rownames(F)), , drop = FALSE]
    X <- cbind(X, F)
  }
  rownames(X) <- rownames(d)
  yc <- grep("^y_", names(d), value = TRUE)
  Y <- d[, yc, drop = FALSE]
  names(Y) <- sub("^y_", "", yc)
  list(X = X, donor = rownames(d), region = rep(region, nrow(d)), Y = Y)
}

align <- function(X, cols) {
  out <- matrix(NA_real_, nrow(X), length(cols), dimnames = list(rownames(X), cols))
  k <- intersect(cols, colnames(X))
  out[, k] <- X[, k]
  out
}

tr <- lapply(TRAIN, load_region)
cols_all <- unique(unlist(lapply(tr, function(x) colnames(x$X))))
Xtr <- do.call(rbind, lapply(tr, function(x) align(x$X, cols_all)))
ycols <- unique(unlist(lapply(tr, function(x) names(x$Y))))
Ytr <- do.call(rbind, lapply(tr, function(x) { y <- x$Y; for (c in setdiff(ycols, names(y))) y[[c]] <- NA; y[ycols] }))
groups <- unlist(lapply(tr, `[[`, "donor"))   # 같은 도너의 여러 영역은 같은 fold
regs <- unlist(lapply(tr, `[[`, "region"))
cols <- cols_all[colMeans(!is.na(Xtr)) > 0.5]  # 대부분 결측인 열 제외
Xtr <- Xtr[, cols, drop = FALSE]
ev <- lapply(setNames(EVAL, EVAL), load_region)
cat(sprintf("train %s: 표본 %d (도너 %d), feature %d  feats=%s\n",
            paste(TRAIN, collapse = ","), nrow(Xtr), length(unique(groups)), length(cols), paste(FEATS, collapse = ",")))

# --- 전처리 + 모델 (fit 은 train 정보만 씀) ------------------------------------------------
prep_fit <- function(X) {
  med <- apply(X, 2, median, na.rm = TRUE)
  med[is.na(med)] <- 0
  Xi <- X
  for (j in seq_len(ncol(X))) Xi[is.na(Xi[, j]), j] <- med[j]
  mu <- colMeans(Xi)
  sd <- sqrt(colMeans(sweep(Xi, 2, mu)^2))  # 모표준편차 (sklearn StandardScaler)
  sd[sd == 0] <- 1
  list(med = med, mu = mu, sd = sd)
}
prep_apply <- function(pp, X) {
  for (j in seq_len(ncol(X))) X[is.na(X[, j]), j] <- pp$med[j]
  sweep(sweep(X, 2, pp$mu), 2, pp$sd, "/")
}

ALPHAS <- 10^seq(-1, 5, length.out = 25)
ridge_fit <- function(Z, y) {
  ym <- mean(y)
  yc <- y - ym
  s <- svd(Z)
  d2 <- s$d^2
  Uy <- crossprod(s$u, yc)
  n <- length(y)
  loo <- vapply(ALPHAS, function(al) {
    f <- d2 / (d2 + al)
    yhat <- s$u %*% (f * Uy)
    h <- rowSums(sweep(s$u^2, 2, f, "*")) + 1 / n
    mean(((yc - yhat) / (1 - h))^2)
  }, 0)
  al <- ALPHAS[which.min(loo)]
  beta <- s$v %*% ((s$d / (d2 + al)) * Uy)
  list(beta = as.vector(beta), b0 = ym, alpha = al)
}

fit_model <- function(model, X, y) {
  pp <- prep_fit(X)
  Z <- prep_apply(pp, X)
  est <- switch(model,
    ridge = ridge_fit(Z, y),
    rf = {
      colnames(Z) <- sprintf("f%d", seq_len(ncol(Z)))
      ranger::ranger(x = Z, y = y, num.trees = 500, min.bucket = 3, mtry = max(1, floor(0.3 * ncol(Z))),
                     seed = SEED, num.threads = NULL)
    },
    stop("모르는 모델: ", model)
  )
  list(model = model, pp = pp, est = est)
}

predict_model <- function(m, X) {
  Z <- prep_apply(m$pp, X)
  if (m$model == "ridge") return(as.vector(Z %*% m$est$beta) + m$est$b0)
  colnames(Z) <- sprintf("f%d", seq_len(ncol(Z)))
  predict(m$est, data = Z)$predictions
}

# sklearn GroupKFold 와 같은 배정: 큰 그룹부터 가장 가벼운 fold 에
group_kfold <- function(g, k) {
  sz <- table(g)
  sz <- sz[order(-as.integer(sz), names(sz))]
  load <- numeric(k)
  fold_of <- integer(0)
  for (nm in names(sz)) {
    f <- which.min(load)
    fold_of[nm] <- f
    load[f] <- load[f] + sz[[nm]]
  }
  unname(fold_of[as.character(g)])
}

# OOF 연속 예측 p 를 k 개 등급으로 자르는 절단점. 좌표 탐색으로 QWK 최대화
fit_thresholds <- function(y, p, k) {
  th <- seq_len(k - 1) - 0.5
  grid <- seq(-0.5, k - 0.5, length.out = 61)
  best <- qwk(y, findInterval(p, th), k)
  for (it in 1:3) for (i in seq_len(k - 1)) for (v in grid) {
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

ytx <- function(t, y) if (t %in% names(QUANT) && a$ylog) log1p(pmax(y, 0)) else y
yinv <- function(t, y) if (t %in% names(QUANT) && a$ylog) pmin(pmax(expm1(y), 0), 100) else y

rows <- list()
for (model in split_csv(a$model)) {
  tag <- if (nzchar(a$tag)) a$tag else sprintf("%s__%s__tr-%s%s", model, paste(FEATS, collapse = "+"),
                                               paste(TRAIN, collapse = "+"), if (a$ylog) "__ylog" else "")
  t0 <- Sys.time()
  preds <- lapply(ev, function(e) data.frame(row.names = e$donor))
  for (t in TARGETS) {
    if (!t %in% names(Ytr)) next
    m <- !is.na(Ytr[[t]])
    X <- Xtr[m, , drop = FALSE]
    y <- Ytr[[t]][m]
    g <- groups[m]
    # --- 도너 GroupKFold OOF ---
    fold <- group_kfold(g, min(a$folds, length(unique(g))))
    oof <- numeric(length(y))
    for (f in sort(unique(fold))) {
      te <- fold == f
      fit <- fit_model(model, X[!te, , drop = FALSE], ytx(t, y[!te]))
      oof[te] <- predict_model(fit, X[te, , drop = FALSE])
    }
    th <- NULL
    if (t %in% names(ORDINAL)) {
      th <- fit_thresholds(as.integer(y), oof, length(ORDINAL[[t]]))
      oof_s <- findInterval(oof, th)
    } else {
      oof_s <- yinv(t, oof)
    }
    rg <- regs[m]
    for (r in c("all", TRAIN)) {
      mm <- if (r == "all") rep(TRUE, length(y)) else rg == r
      rows[[length(rows) + 1]] <- c(list(tag = tag, eval = paste0("cv:", r)), score_target(t, y[mm], oof_s[mm]))
    }
    # --- 전체 train 으로 다시 학습 → val/test ---
    fit <- fit_model(model, X, ytx(t, y))
    for (r in EVAL) {
      p <- predict_model(fit, align(ev[[r]]$X, cols))
      p <- if (!is.null(th)) findInterval(p, th) else yinv(t, p)
      preds[[r]][[t]] <- p
      if (t %in% names(ev[[r]]$Y)) {
        rows[[length(rows) + 1]] <- c(list(tag = tag, eval = r), score_target(t, ev[[r]]$Y[[t]], p))
      }
    }
  }
  cat(sprintf("\n[%s]  %.0fs\n", tag, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  mine <- Filter(function(x) x$tag == tag, rows)
  evs <- unique(vapply(mine, `[[`, "", "eval"))
  tg <- unique(vapply(mine, `[[`, "", "target"))
  show <- matrix(NA_real_, length(tg), length(evs), dimnames = list(tg, evs))
  for (x in mine) {
    v <- x$qwk %||% x$ccc
    if (!is.null(v)) show[x$target, x$eval] <- v
  }
  cat("(순서형 = QWK, 정량 = CCC)\n")
  print(round(show, 3))
  for (e in evs) {
    lb <- leaderboard(Filter(function(x) x$eval == e, mine))
    cat(sprintf("  %-10s Goal1 ADNC QWK %.3f   Goal2 CCC(6e10,AT8) %.3f\n", e, lb$goal1_qwk_adnc, lb$goal2_ccc_6e10_at8))
  }

  # --- 제출 형식 저장 ---
  od <- file.path(OUT, "pred", tag)
  dir.create(od, recursive = TRUE, showWarnings = FALSE)
  for (r in names(preds)) {
    P <- preds[[r]]
    sub <- data.frame(rownames(P), check.names = FALSE)
    names(sub) <- DONOR
    for (t in names(P)) {
      v <- P[[t]]
      sub[[pred_col(t)]] <- if (t %in% names(ORDINAL)) decode_ordinal(v, t) else pmin(pmax(v, 0), 100)
    }
    write.csv(sub, file.path(od, sprintf("%s.csv", r)), row.names = FALSE)
  }
  cat("→", od, "\n")
}

dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
mp <- file.path(OUT, "metrics.csv")
METRIC_COLS <- c("tag", "eval", "target", "n", "qwk", "mae", "spearman", "ccc", "mse", "r2")
new <- bind_rows_fill(rows)
for (c in setdiff(METRIC_COLS, names(new))) new[[c]] <- NA
new <- new[METRIC_COLS]
new$time <- format(Sys.time(), "%m-%d %H:%M")
write.table(new, mp, sep = ",", row.names = FALSE, col.names = !file.exists(mp), append = file.exists(mp), na = "")
cat("→", mp, "\n")
