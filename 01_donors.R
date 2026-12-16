# 도너 표 만들기: obs 만 읽어서 도너당 1행 (공변량 + 타깃) + 도너 × 세포타입 세포 수.
#
#   Rscript 01_donors.R --region itg            # 하나
#   Rscript 01_donors.R --region mtg,a9,stg,itg # 전부 (각 1~3분, X 는 안 읽음)
#   Rscript 01_donors.R --region toy_tr,toy_va,toy_te
#
# 출력: PROC/<region>/donors.rds, counts_{Class,Subclass,supertype}.rds, obs_summary.txt
# 체크포인트
#   - train(mtg, a9): obs 에 라벨이 있어야 함. val/test: 정답 csv 와 도너 ID 가 전부 맞아야 함.
#   - 마지막에 영역 간 도너 겹침 표를 찍는다. train 도너가 val/test 에도 있으면 누수 → 분할 전략 재검토.
HERE <- local({ f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); if (length(f)) dirname(normalizePath(f[1])) else getwd() })
source(file.path(HERE, "hack", "init.R"))

a <- parse_args(list(region = "itg"))

# 정답 csv (pandas 로 저장돼 첫 열이 이름 없는 index 일 수 있음) → rownames = Donor ID
read_truth <- function(path) {
  t <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE,
                na.strings = c("", "NA", "NaN", "nan", "N/A", "None", "<NA>"))
  if (!DONOR %in% names(t)) stop(path, ": '", DONOR, "' 컬럼 없음: ", paste(names(t), collapse = ", "))
  first <- names(t)[1]
  if (first != DONOR && (first %in% c("", "X", "...1", "Unnamed: 0"))) t <- t[-1]
  rownames(t) <- as.character(t[[DONOR]])
  t[[DONOR]] <- NULL
  t
}

seen <- list()
for (region in split_csv(a$region)) {
  cfg <- REGIONS[[region]]
  path <- cfg$h5ad
  cat(sprintf("\n===== %s (%s) %s\n", region, cfg$split, basename(path)))
  summ <- describe(path)
  obs <- read_obs(path)
  cat(sprintf("세포 %s, obs 컬럼 %d\n", fmt_n(nrow(obs)), ncol(obs)))
  lines <- c(sprintf("cells %s", fmt_n(nrow(obs))))
  for (c in names(obs)) {
    s <- obs[[c]]
    nun <- length(unique(s))
    ex <- paste(head(unique(as.character(s[!is.na(s)])), 6), collapse = ", ")
    lines <- c(lines, sprintf("%-45s %-10s nunique=%-8d NaN=%.2f  e.g. %s", c, class(s)[1], nun, mean(is.na(s)), ex))
  }
  writeLines(c(summ, "", lines), file.path(region_dir(region), "obs_summary.txt"))
  cat(lines, sep = "\n")

  if (!DONOR %in% names(obs)) stop("'", DONOR, "' 컬럼 없음: ", paste(names(obs), collapse = ", "))
  donor <- as.character(obs[[DONOR]])
  donors <- sort(unique(donor))
  dcode <- match(donor, donors)

  # --- 도너 단위 컬럼만 (도너 안에서 값이 하나뿐인 컬럼, NA 도 값 하나로 셈) ------------------
  is_const <- vapply(setdiff(names(obs), DONOR), function(c) {
    code <- as.integer(factor(obs[[c]], exclude = NULL))
    key <- unique(dcode * (max(code) + 1) + code)
    !anyDuplicated((key - 1) %/% (max(code) + 1))
  }, logical(1))
  const <- names(is_const)[is_const]
  first <- match(donors, donor)
  don <- data.frame(row.names = donors, check.names = FALSE)
  for (c in const) {
    v <- obs[[c]][first]
    don[[c]] <- if (is.factor(v)) as.character(v) else v
  }
  don$n_cells <- tabulate(dcode, length(donors))
  cat(sprintf("\n도너 %d, 도너 단위 컬럼 %d: %s\n", length(donors), length(const), paste(const, collapse = ", ")))

  # --- 타깃: train 은 obs, val/test 는 정답 csv ----------------------------------------
  tgt <- donor_targets(don)
  if (!is.null(cfg$truth) && file.exists(cfg$truth)) {
    truth <- read_truth(cfg$truth)
    miss <- union(setdiff(donors, rownames(truth)), setdiff(rownames(truth), donors))
    cat(sprintf("정답 csv %d 도너, h5ad 와 불일치 %d: %s\n", nrow(truth), length(miss), paste(head(sort(miss), 10), collapse = ", ")))
    tgt <- donor_targets(truth)[donors, , drop = FALSE]
    rownames(tgt) <- donors
    for (c in names(truth)) don[[c]] <- truth[donors, c]  # 정답 값으로 덮기 (h5ad 에 가려진 값이 있을 수 있음)
  }
  names(tgt) <- paste0("y_", names(tgt))
  don <- cbind(don, tgt)
  don$region <- region
  don$split <- cfg$split
  cat("\n타깃 요약 (NaN 비율 / 분포)\n")
  for (t in names(ORDINAL)) {
    k <- paste0("y_", t)
    if (k %in% names(don)) {
      tb <- table(don[[k]])
      cat(sprintf("  %-6s NaN %.2f  {%s}\n", t, mean(is.na(don[[k]])), paste(names(tb), tb, sep = ": ", collapse = ", ")))
    }
  }
  for (t in names(QUANT)) {
    k <- paste0("y_", t)
    if (k %in% names(don)) {
      v <- don[[k]]
      mx <- if (all(is.na(v))) NA else max(v, na.rm = TRUE)
      cat(sprintf("  %-6s NaN %.2f  median %.3g  max %.3g\n", t, mean(is.na(v)), median(v, na.rm = TRUE), mx))
    }
  }
  save_rds(don, donors_path(region))
  cat("→", donors_path(region), "\n")

  # --- 도너 × 세포타입 세포 수 ---------------------------------------------------------
  for (lv in CELLTYPE_LEVELS) {
    if (!lv %in% names(obs)) {
      cat("  !", lv, "없음\n")
      next
    }
    ct <- as.data.frame.matrix(table(factor(donor, donors), as.character(obs[[lv]])))
    save_rds(ct, counts_path(region, lv))
    cat(sprintf("  %-10s %4d types → %s\n", lv, ncol(ct), basename(counts_path(region, lv))))
  }
  seen[[region]] <- donors
  rm(obs)
  invisible(gc())
}

# --- 영역 간 도너 겹침 (누수 확인) ---------------------------------------------------------
if (length(seen) > 1) {
  rs <- names(seen)
  m <- outer(rs, rs, Vectorize(function(r, s) length(intersect(seen[[r]], seen[[s]]))))
  dimnames(m) <- list(rs, rs)
  cat("\n영역 간 공유 도너 수\n")
  print(m)
}
