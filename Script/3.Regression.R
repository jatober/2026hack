### 3. 회귀 — 기전 발현이 Aβ(6e10) 와 어떻게 연결되는가 (영역마다 따로, 공변량 보정, 표준화 β)
#   A. y ~ 기전 점수 하나 + 공변량      B. y ~ 유전자 하나 + 공변량
#   C. y ~ 모든 기전 + 공변량 (drop-one ΔR²)   D. MTG 에서 FDR 통과한 연결이 다른 영역에서도 같은 부호인가
# 출력: out/3_Regression/{A_mechanism,B_gene,C_joint,D_replication}.tsv, A_heatmap.png

library(data.table)
library(ggplot2)
source("Script/Function/utils.R")
source("Script/Function/mechanism_genes.R")

## ---- 설정 ----------------------------------------------------
OUT_DIR <- Sys.getenv("SEAAD_OUT", "out")        # 산출물 폴더 (2026hack/out)
TARGET      <- "6e10"
COVARS      <- c("cov_age", "cov_male", "cov_apoe4", "cov_pmi")
REG_REGIONS <- c("mtg", "a9", "stg", "itg")
REG_REGIONS <- REG_REGIONS[file.exists(file.path(OUT_DIR, REG_REGIONS, "mech_score.tsv"))]
DISCOVERY   <- "mtg"
MIN_N       <- 15
FDR         <- 0.05
REG_DIR     <- file.path(OUT_DIR, "3_Regression")


################################################################################
## 함수
################################################################################
# 영역 하나: y(log1p, z) + 공변량 + 기전 점수 + 유전자 z
load_region <- function(r) {
  don <- Fread(out_file(r, "donors.tsv")); sc <- Fread(out_file(r, "mech_score.tsv")); ge <- Fread(out_file(r, "mech_gene.tsv"))
  ids <- intersect(rownames(don), rownames(sc))
  covs <- COVARS[sapply(COVARS, function(c) length(unique(na.omit(don[ids, c]))) > 1)]
  list(y = y_fwd(don[ids, paste0("y_", TARGET)]), C = don[ids, covs, drop = FALSE],
       score = sc[ids, names(MECHANISMS), drop = FALSE], gene = ge[ids, , drop = FALSE])
}

# y ~ X + C (모두 z) → X 각 열의 β, SE, p
fit_lm <- function(y, X, C) {
  d <- data.frame(y = y, X, C, check.names = FALSE)
  d <- d[complete.cases(d), , drop = FALSE]
  if (nrow(d) < MIN_N) return(NULL)
  names(d) <- c("y", paste0("x", seq_len(ncol(X))), paste0("c", seq_len(ncol(C))))
  d[] <- lapply(d, zs)
  d <- d[, colSums(is.na(d)) == 0, drop = FALSE]
  f <- lm(y ~ ., d); ct <- summary(f)$coefficients
  k <- match(paste0("x", seq_len(ncol(X))), rownames(ct))
  data.frame(x = colnames(X), beta = ct[k, 1], se = ct[k, 2], p = ct[k, 4], n = nrow(d))
}

scan <- function(r, F, level) {
  d <- dat[[r]]
  res <- do.call(rbind, lapply(colnames(F), function(j) fit_lm(d$y, F[, j, drop = FALSE], d$C)))
  if (is.null(res)) return(NULL)
  cbind(region = r, level = level, res, fdr = p.adjust(res$p, "BH"))
}

joint <- function(r) {
  d <- dat[[r]]
  dd <- data.frame(y = d$y, d$score, d$C, check.names = FALSE)
  dd <- dd[complete.cases(dd), , drop = FALSE]
  if (nrow(dd) < ncol(dd) + 5) return(NULL)
  dd[] <- lapply(dd, zs)
  full <- lm(y ~ ., dd); r2 <- summary(full)$r.squared; ct <- summary(full)$coefficients
  k <- match(names(MECHANISMS), rownames(ct))
  data.frame(region = r, x = names(MECHANISMS), beta = ct[k, 1], p = ct[k, 4],
             delta_r2 = sapply(names(MECHANISMS), function(m) r2 - summary(lm(y ~ ., dd[, names(dd) != m]))$r.squared),
             r2_full = r2, n = nrow(dd))
}


################################################################################
##Run
################################################################################
dat <- lapply(setNames(REG_REGIONS, REG_REGIONS), load_region)

#A. 기전 하나씩
A <- do.call(rbind, lapply(REG_REGIONS, function(r) scan(r, dat[[r]]$score, "mechanism")))
A$hypothesis <- sapply(A$x, function(m) TARGET %in% MECHANISMS[[m]]$targets)
Fwrite(A, out_file("3_Regression", "A_mechanism.tsv"), rownames = FALSE)
p <- ggplot(transform(A, x = factor(x, rev(names(MECHANISMS))), region = factor(region, REG_REGIONS)), aes(region, x, fill = beta)) +
  geom_tile(colour = "white") + geom_text(aes(label = paste0(sprintf("%.2f", beta), ifelse(fdr < FDR, "*", ""))), size = 2.8) +
  scale_fill_gradient2(low = "#3B6FB6", high = "#C0392B", limits = c(-1, 1), oob = scales::squish) +
  labs(x = NULL, y = NULL, fill = "std beta", title = paste("Mechanism score ->", TARGET), subtitle = paste("adj. age/sex/APOE4/PMI, * FDR <", FDR)) +
  theme_bw(base_size = 10)
ggsave(file.path(REG_DIR, "A_heatmap.png"), p, width = 3 + 0.9 * length(REG_REGIONS), height = 4.5, dpi = 150)

#B. 유전자 하나씩
B <- do.call(rbind, lapply(REG_REGIONS, function(r) scan(r, dat[[r]]$gene, "gene")))
Fwrite(B, out_file("3_Regression", "B_gene.tsv"), rownames = FALSE)

#C. 동시 회귀
C <- do.call(rbind, lapply(REG_REGIONS, joint))
if (!is.null(C)) Fwrite(C, out_file("3_Regression", "C_joint.tsv"), rownames = FALSE)

#D. 재현
AB <- rbind(A[, names(B)], B)
disc <- AB[AB$region == DISCOVERY & AB$fdr < FDR, ]
D <- do.call(rbind, lapply(setdiff(REG_REGIONS, DISCOVERY), function(r) {
  o <- AB[AB$region == r, ][match(paste(disc$level, disc$x), paste(AB$level[AB$region == r], AB$x[AB$region == r])), ]
  data.frame(level = disc$level, x = disc$x, beta_disc = disc$beta, region = r, beta_rep = o$beta, p_rep = o$p, same_sign = sign(disc$beta) == sign(o$beta))
}))
if (length(D) && nrow(D)) {
  Fwrite(D, out_file("3_Regression", "D_replication.tsv"), rownames = FALSE)
  print(aggregate(same_sign ~ region + level, D, function(v) round(mean(v), 2)))
}

## 요약
for (r in REG_REGIONS) { a <- head(A[A$region == r, ][order(-abs(A$beta[A$region == r])), ], 3)
  message(sprintf("%-4s %s", r, paste(sprintf("%s %.2f%s", a$x, a$beta, ifelse(a$fdr < FDR, "*", "")), collapse = " | "))) }
if (!is.null(C)) print(head(C[C$region == DISCOVERY, ][order(-C$delta_r2[C$region == DISCOVERY]), ], 5), digits = 2)


###Rstudio
# subset(A, region == "mtg" & fdr < 0.05)
# head(B[B$region == "mtg", ][order(B$p[B$region == "mtg"]), ], 20)
