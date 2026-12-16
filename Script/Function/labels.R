# 예측 대상 정의: 순서형 병기(Goal 1)와 정량 병리(Goal 2), 제출 파일 컬럼 이름.
#
# 순서형은 정수 코드(0..K-1)로 바꿔 회귀하고, 제출할 때 다시 문자열로 돌린다.

# --- Goal 1: 순서형 (QWK). 주 지표 ADNC, 동점이면 Braak → Thal → CERAD ----------------
ORDINAL <- list(
  ADNC = c("Not AD", "Low", "Intermediate", "High"),
  Braak = c("Braak 0", "Braak I", "Braak II", "Braak III", "Braak IV", "Braak V", "Braak VI"),
  Thal = c("Thal 0", "Thal 1", "Thal 2", "Thal 3", "Thal 4", "Thal 5"),
  CERAD = c("Absent", "Sparse", "Moderate", "Frequent"),
  # 보너스 (채점 안 함)
  LATE = c("Not Identified", "LATE Stage 1", "LATE Stage 2", "LATE Stage 3")
)
ORDINAL_SCORED <- c("ADNC", "Braak", "Thal", "CERAD")

# --- Goal 2: 정량 (CCC). 주 지표 6e10·AT8 평균, 동점이면 NeuN → GFAP ------------------
QUANT <- c(  # 짧은 이름 → obs / 정답 csv 컬럼
  "6e10" = "percent 6e10 positive area",
  "AT8" = "percent AT8 positive area",
  "NeuN" = "percent NeuN positive area",
  "GFAP" = "percent GFAP positive area",
  "aSyn" = "percent aSyn positive area",     # 보너스
  "pTDP43" = "percent pTDP43 positive area"  # 보너스
)
QUANT_SCORED <- c("6e10", "AT8", "NeuN", "GFAP")

TARGETS <- c(ORDINAL_SCORED, QUANT_SCORED)

# 제출 csv 컬럼 이름: 'predicted ADNC', 'predicted 6e10' ...
pred_col <- function(t) paste("predicted", t)

# 문자열 병기 → 0..K-1 (목록 밖 값은 NA). 예: LATE 'Unclassifiable' → NA
encode_ordinal <- function(s, t) as.numeric(match(as.character(s), ORDINAL[[t]]) - 1)

# 연속 예측값 → 가장 가까운 정수 → 문자열 (범위 밖은 끝값으로 자름)
decode_ordinal <- function(x, t) {
  k <- length(ORDINAL[[t]])
  i <- pmin(pmax(round(as.numeric(x)), 0), k - 1)
  ORDINAL[[t]][i + 1]
}

# obs 또는 정답 csv (도너당 1행, rownames = Donor ID) → 정수/실수 타깃 표
donor_targets <- function(df) {
  out <- data.frame(row.names = rownames(df))
  for (t in names(ORDINAL)) if (t %in% names(df)) out[[t]] <- encode_ordinal(df[[t]], t)
  for (t in names(QUANT)) {
    c <- QUANT[[t]]
    if (c %in% names(df)) out[[t]] <- suppressWarnings(as.numeric(as.character(df[[c]])))
  }
  out
}
