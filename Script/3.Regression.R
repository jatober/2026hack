### 3. 회귀 — 기전 발현이 병리와 어떻게 연결되는가
# 목적: 2 의 기전 점수 / 기전 유전자 발현으로 병리 타깃을 회귀 (공변량: 나이·성별·APOE4 개수·PMI 보정)
#   A. 기전 점수 하나씩   y ~ score_m + 공변량            → 어떤 기전이 어떤 병리와 붙는가 (히트맵)
#   B. 유전자 하나씩      y ~ gene_g + 공변량             → 기전 안에서 어떤 유전자가 끌고 가는가
#   C. 기전 동시 투입     y ~ 모든 score + 공변량         → 서로 보정해도 남는 기전 (drop-one ΔR²)
#   D. 재현              MTG 에서 찾은 방향이 A9 / STG / ITG 에서도 같은가
# 영역마다 따로 회귀한다 (같은 도너가 MTG·A9 에 두 번 → 합치면 독립 가정 깨짐). STG·ITG 정답은 재현 확인에만.
# 계수는 표준화(β: x·y 모두 영역 안에서 z) → 타깃·영역끼리 크기 비교 가능.
# 출력: 3_Regression/{A_mechanism,B_gene,C_joint,D_replication}.tsv, plot/*.png

library(data.table)
library(ggplot2)
source("Script/config.R")
source("Script/Function/fread.i.o.R")
source("Script/Function/labels.R")
source("Script/Function/mechanism_genes.R")

## ---- 설정 ----------------------------------------------------
REG_REGIONS <- ALL_REGIONS                                 # 회귀할 영역 (각각 따로)
DISCOVERY   <- regions_of("train")[1]                      # 재현 비교의 기준 영역 (mtg)
Y_TARGETS   <- c(QUANT_SCORED, ORDINAL_SCORED)              # 6e10 AT8 NeuN GFAP ADNC Braak Thal CERAD
COVARS      <- c("cov_age", "cov_male", "cov_apoe4", "cov_pmi")
YLOG        <- TRUE                                        # 정량 타깃 log1p (오른쪽 꼬리)
ORD_MODEL   <- "lm"                                        # 순서형: "lm" (정수 코드 선형) | "polr" (비례오즈, MASS)
MIN_N       <- 15                                          # 결측 빼고 이보다 적으면 건너뜀
FDR         <- 0.05
PLOT_DIR    <- file.path(REG_DIR, "plot")
dir.create(PLOT_DIR, showWarnings = FALSE, recursive = TRUE)


################################################################################
## 함수
################################################################################
zs <- function(v) { s <- sd(v, na.rm = TRUE); if (!is.finite(s) || s == 0) v * NA else (v - mean(v, na.rm = TRUE)) / s }

# 영역 하나의 도너 표: 타깃 y_* + 공변량 + 기전 점수 + 유전자 z (rownames = Donor ID)
load_region <- function(region) {
  don <- Fread(donors_tsv(region))
  sc  <- Fread(score_tsv(region))
  ge  <- Fread(gene_tsv(region))
  ids <- intersect(rownames(don), rownames(sc))
  list(don = don[ids, , drop = FALSE], score = sc[ids, names(MECHANISMS), drop = FALSE], gene = ge[ids, , drop = FALSE])
}

# 타깃 값 (정량은 log1p)
target_y <- function(don, t) {
  y <- don[[paste0("y_", t)]]
  if (is.null(y)) return(NULL)
  if (t %in% names(QUANT) && YLOG) y <- log1p(y)
  y
}

# 쓸 수 있는 공변량 (값이 있고 변하는 것만)
usable_covs <- function(don) {
  COVARS[sapply(COVARS, function(c) c %in% colnames(don) && sum(!is.na(don[[c]])) >= MIN_N && length(unique(na.omit(don[[c]]))) > 1)]
}

# y ~ x (+ 다른 x) + 공변량 → x 각각의 표준화 β, SE, p, 부분 R²
fit_lm <- function(y, X, C, t) {
  xnames <- colnames(X)
  colnames(X) <- paste0("x", seq_len(ncol(X)))          # "M02|TREM2" 같은 이름은 formula 에서 깨짐 → 임시 이름
  colnames(C) <- paste0("c", seq_len(ncol(C)))
  d <- data.frame(y = y, X, C, check.names = FALSE)
  d <- d[complete.cases(d), , drop = FALSE]
  if (nrow(d) < MIN_N) return(NULL)
  xs <- colnames(X)
  for (c in c(xs, colnames(C))) d[[c]] <- zs(d[[c]])
  if (any(sapply(d[xs], function(v) all(is.na(v))))) return(NULL)
  d <- d[, !sapply(d, function(v) all(is.na(v))), drop = FALSE]   # 이 부분집합에서 상수가 된 공변량 빼기
  ord <- t %in% names(ORDINAL) && ORD_MODEL == "polr"
  if (ord) {
    d$y <- factor(d$y, ordered = TRUE)
    if (nlevels(d$y) < 3) return(NULL)
    f <- tryCatch(MASS::polr(y ~ ., data = d, Hess = TRUE), error = function(e) NULL)
    if (is.null(f)) return(NULL)
    ct <- coef(summary(f))[xs, , drop = FALSE]
    z <- ct[, "t value"]
    return(data.frame(x = xnames, beta = ct[, "Value"], se = ct[, "Std. Error"], p = 2 * pnorm(-abs(z)),
                      r2_partial = NA_real_, n = nrow(d)))
  }
  d$y <- zs(d$y)
  if (all(is.na(d$y))) return(NULL)
  f <- lm(y ~ ., data = d)
  ct <- summary(f)$coefficients
  xs_ok <- intersect(xs, rownames(ct))
  tv <- ct[xs_ok, "t value"]
  data.frame(x = xnames[match(xs_ok, xs)], beta = ct[xs_ok, "Estimate"], se = ct[xs_ok, "Std. Error"], p = ct[xs_ok, "Pr(>|t|)"],
             r2_partial = tv^2 / (tv^2 + f$df.residual), n = nrow(d))
}

# 하나씩 회귀 (A, B 공통): feature 행렬 F 의 열마다 y ~ F[,j] + 공변량
scan_features <- function(region, dat, F, level) {
  covs <- usable_covs(dat$don)
  C <- dat$don[, covs, drop = FALSE]
  out <- list()
  for (t in Y_TARGETS) {
    y <- target_y(dat$don, t)
    if (is.null(y) || sum(!is.na(y)) < MIN_N) next
    res <- do.call(rbind, lapply(colnames(F), function(j) fit_lm(y, F[, j, drop = FALSE], C, t)))
    if (is.null(res)) next
    res$fdr <- p.adjust(res$p, "BH")
    out[[t]] <- cbind(region = region, target = t, level = level, res)
  }
  do.call(rbind, out)
}

# 동시 회귀 (C) + drop-one ΔR²: 그 기전을 빼면 R² 가 얼마나 떨어지나
joint_fit <- function(region, dat) {
  covs <- usable_covs(dat$don)
  out <- list()
  for (t in Y_TARGETS) {
    y <- target_y(dat$don, t)
    if (is.null(y) || sum(!is.na(y)) < MIN_N) next
    S <- dat$score[, colSums(!is.na(dat$score)) >= MIN_N, drop = FALSE]
    if (ncol(S) < 2) next
    d <- data.frame(y = y, S, dat$don[, covs, drop = FALSE], check.names = FALSE)
    d <- d[complete.cases(d), , drop = FALSE]
    if (nrow(d) < ncol(d) + 5) { message("  C: ", region, " ", t, " 도너 수 부족 (", nrow(d), ")"); next }
    d[] <- lapply(d, zs)
    full <- lm(y ~ ., data = d)
    r2 <- summary(full)$r.squared
    r2_cov <- if (length(covs)) summary(lm(reformulate(covs, "y"), data = d))$r.squared else 0
    ct <- summary(full)$coefficients
    i <- match(colnames(S), rownames(ct))               # 공선성으로 빠진 기전은 NA
    res <- data.frame(x = colnames(S), beta = ct[i, "Estimate"], p = ct[i, "Pr(>|t|)"],
                      delta_r2 = sapply(colnames(S), function(m) r2 - summary(lm(y ~ ., data = d[, setdiff(colnames(d), m)]))$r.squared),
                      r2_full = r2, r2_cov_only = r2_cov, n = nrow(d))
    out[[t]] <- cbind(region = region, target = t, res)
  }
  do.call(rbind, out)
}

# β 히트맵 (기전 × 타깃, 영역별 패널). * = FDR < FDR
plot_heatmap <- function(A) {
  A$name <- factor(A$x, levels = rev(names(MECHANISMS)))   # 그림은 기전 id (서버 폰트에 한글이 없을 수 있음)
  A$target <- factor(A$target, levels = Y_TARGETS)
  A$region <- factor(A$region, levels = REG_REGIONS)
  A$star <- ifelse(A$fdr < FDR, "*", "")
  ggplot(A, aes(target, name, fill = beta)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = paste0(sprintf("%.2f", beta), star)), size = 2.8) +
    scale_fill_gradient2(low = "#3B6FB6", mid = "white", high = "#C0392B", limits = c(-1, 1), oob = scales::squish) +
    facet_wrap(~region, nrow = 1) +
    labs(x = NULL, y = NULL, fill = "std beta",
         title = "Mechanism score -> pathology (adj. age, sex, APOE4, PMI)", subtitle = paste0("* BH FDR < ", FDR, "  |  score + = AD direction")) +
    theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

# 타깃 하나에서 유전자 β 상위 (기준 영역)
plot_top_genes <- function(B, t, region = DISCOVERY, k = 25) {
  b <- B[B$target == t & B$region == region, ]
  if (!nrow(b)) return(NULL)
  b <- head(b[order(b$p), ], k)
  b$mech <- sub("\\|.*", "", b$x)
  b$x <- factor(b$x, levels = rev(b$x))
  ggplot(b, aes(beta, x, colour = mech)) +
    geom_vline(xintercept = 0, colour = "grey60") +
    geom_errorbarh(aes(xmin = beta - 1.96 * se, xmax = beta + 1.96 * se), height = 0) +
    geom_point(aes(shape = fdr < FDR), size = 2) +
    labs(x = "std beta (95% CI)", y = NULL, colour = "mechanism", shape = paste0("FDR<", FDR),
         title = paste0(t, " ~ gene (", region, ", top ", k, " by p)")) +
    theme_bw(base_size = 9)
}


################################################################################
##Run
################################################################################
dat <- lapply(setNames(REG_REGIONS, REG_REGIONS), load_region)
cat("회귀에 쓰는 공변량:\n"); print(sapply(dat, function(d) paste(usable_covs(d$don), collapse = ",")))

#A. 기전 점수 하나씩
A <- do.call(rbind, lapply(REG_REGIONS, function(r) scan_features(r, dat[[r]], dat[[r]]$score, "mechanism")))
A$name <- sapply(MECHANISMS[A$x], `[[`, "name")
A$hypothesis <- mapply(function(m, t) t %in% MECHANISMS[[m]]$targets, A$x, A$target)   # 가설에 있던 연결?
Fwrite(A, file.path(REG_DIR, "A_mechanism.tsv"), rownames = FALSE)
ggsave(file.path(PLOT_DIR, "A_mechanism_heatmap.png"), plot_heatmap(A), width = 3 + 2.6 * length(REG_REGIONS), height = 4.5, dpi = 150)

#B. 유전자 하나씩
B <- do.call(rbind, lapply(REG_REGIONS, function(r) scan_features(r, dat[[r]], dat[[r]]$gene, "gene")))
B$mechanism <- sub("\\|.*", "", B$x)
Fwrite(B, file.path(REG_DIR, "B_gene.tsv"), rownames = FALSE)
for (t in intersect(c("6e10", "AT8", "GFAP", "NeuN"), B$target)) {
  p <- plot_top_genes(B, t)
  if (!is.null(p)) ggsave(file.path(PLOT_DIR, paste0("B_top_genes_", t, ".png")), p, width = 6.5, height = 6, dpi = 150)
}

#C. 동시 회귀
C <- do.call(rbind, lapply(REG_REGIONS, function(r) joint_fit(r, dat[[r]])))
Fwrite(C, file.path(REG_DIR, "C_joint.tsv"), rownames = FALSE)

#D. 재현: 기준 영역(mtg) 에서 FDR 통과한 (기전/유전자, 타깃) 의 β 부호가 다른 영역에서도 같은가
replicate <- function(X) {
  key <- paste(X$x, X$target)
  disc <- X[X$region == DISCOVERY & X$fdr < FDR, ]
  if (!nrow(disc)) return(NULL)
  do.call(rbind, lapply(setdiff(REG_REGIONS, DISCOVERY), function(r) {
    o <- X[X$region == r, ]
    m <- match(paste(disc$x, disc$target), paste(o$x, o$target))
    data.frame(level = disc$level, x = disc$x, target = disc$target, beta_disc = disc$beta,
               region = r, beta_rep = o$beta[m], p_rep = o$p[m],
               same_sign = sign(disc$beta) == sign(o$beta[m]))
  }))
}
D <- rbind(replicate(A), replicate(B))
if (!is.null(D)) {
  Fwrite(D, file.path(REG_DIR, "D_replication.tsv"), rownames = FALSE)
  message("\n재현: ", DISCOVERY, " FDR<", FDR, " 인 연결의 부호 일치 비율 (영역 × 수준)")
  print(aggregate(same_sign ~ region + level, D, function(v) round(mean(v), 2)))
}

## 요약: 타깃별 가장 강한 기전 (기준 영역)
a <- A[A$region == DISCOVERY, ]
message("\n", DISCOVERY, " 타깃별 |β| 상위 3 기전")
for (t in unique(a$target)) {
  s <- head(a[a$target == t, ][order(-abs(a$beta[a$target == t])), ], 3)
  message(sprintf("  %-6s %s", t, paste(sprintf("%s %.2f%s", s$name, s$beta, ifelse(s$fdr < FDR, "*", "")), collapse = " | ")))
}


###Rstudio
# A <- Fread(file.path(REG_DIR, "A_mechanism.tsv"), rownames = FALSE)
# subset(A, region == "mtg" & fdr < 0.05)[, c("name", "target", "beta", "fdr", "hypothesis")]
# B <- Fread(file.path(REG_DIR, "B_gene.tsv"), rownames = FALSE)
# head(B[B$region == "mtg" & B$target == "6e10", ][order(B$p[B$region == "mtg" & B$target == "6e10"]), ], 20)
# C <- Fread(file.path(REG_DIR, "C_joint.tsv"), rownames = FALSE); subset(C, region == "mtg" & target == "AT8")
