# 챌린지 공식 지표 재현 (Evaluation wiki 기준).
#
# Goal 1: QWK = quadratic weighted Cohen's kappa (sklearn cohen_kappa_score(weights='quadratic') 와 같은 식), 보조 MAE·Spearman
# Goal 2: CCC = Lin's concordance (분산은 모분산, numpy 기본과 같음), 보조 MSE·R²
# 정답이 NA 인 도너는 그 타깃에서만 뺀다 (예: STG 의 NeuN 은 전부 NA).

ccc <- function(y, p) {
  y <- as.numeric(y)
  p <- as.numeric(p)
  my <- mean(y)
  mp <- mean(p)
  vy <- mean((y - my)^2)
  vp <- mean((p - mp)^2)
  cv <- mean((y - my) * (p - mp))
  2 * cv / (vy + vp + (my - mp)^2)
}

qwk <- function(y, p, k) {
  lv <- 0:(k - 1)
  O <- unclass(table(factor(as.integer(y), lv), factor(as.integer(p), lv)))
  O <- matrix(as.numeric(O), k)
  E <- outer(rowSums(O), colSums(O)) / sum(O)
  W <- outer(lv, lv, function(i, j) (i - j)^2)
  1 - sum(W * O) / sum(W * E)
}

# t: 타깃 이름, y: 정답(정수코드 or 실수), p: 예측(같은 형식). NA 정답 제외. → 이름 붙은 list
score_target <- function(t, y, p) {
  y <- as.numeric(y)
  p <- as.numeric(p)
  m <- !is.na(y) & !is.na(p)
  y <- y[m]
  p <- p[m]
  if (length(y) < 3) return(list(target = t, n = length(y)))
  if (t %in% names(ORDINAL)) {
    k <- length(ORDINAL[[t]])
    p <- pmin(pmax(round(p), 0), k - 1)
    sp <- suppressWarnings(cor(y, p, method = "spearman"))
    return(list(target = t, n = length(y), qwk = qwk(y, p, k), mae = mean(abs(y - p)), spearman = sp))
  }
  stopifnot(t %in% names(QUANT))
  ss <- sum((y - mean(y))^2)
  list(target = t, n = length(y), ccc = ccc(y, p), mse = mean((y - p)^2),
       r2 = if (ss > 0) 1 - sum((y - p)^2) / ss else NA_real_)
}

# score_target 결과 목록 → 주 지표 두 개 (ADNC QWK, 6e10·AT8 CCC 평균)
leaderboard <- function(rows) {
  get <- function(t, k) {
    for (r in rows) if (identical(r$target, t) && !is.null(r[[k]])) return(r[[k]])
    NA_real_
  }
  g2 <- c(get("6e10", "ccc"), get("AT8", "ccc"))
  list(goal1_qwk_adnc = get("ADNC", "qwk"),
       goal2_ccc_6e10_at8 = if (all(is.na(g2))) NA_real_ else mean(g2, na.rm = TRUE))
}
