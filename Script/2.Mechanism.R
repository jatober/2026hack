### 2. 기전 점수 — 기전(Function/mechanism_genes.R)마다 세포타입 pseudobulk 발현 → 도너 단위 점수
# 유전자 기전: 기전 세포타입 log2(CPM+1) → train(MTG·A9) 평균·SD 로 z → 부호(up +1 / down -1) 곱해 평균
# 구성비 기전(M07): Subclass 구성비 CLR 을 같은 방식으로
# 출력: out/<region>/mech_score.tsv (도너 × 기전), out/<region>/mech_gene.tsv (도너 × "기전|유전자" z), out/mech_gene_used.tsv

library(data.table)
library(Matrix)
source("Script/Function/utils.R")
source("Script/Function/mechanism_genes.R")

## ---- 설정 ----------------------------------------------------
OUT_DIR <- Sys.getenv("SEAAD_OUT", "out")        # 산출물 폴더 (2026hack/out)
TRAIN       <- c("mtg", "a9")      # z 평균·SD 를 맞추는 영역
RUN_REGIONS <- c("mtg", "a9", "stg", "itg")
RUN_REGIONS <- RUN_REGIONS[file.exists(file.path(OUT_DIR, RUN_REGIONS, "pb.rds"))]
MIN_CELLS   <- 20      # 도너 × 기전 세포타입 세포 수가 이보다 적으면 NA
MIN_CPM     <- 1       # train 평균 CPM 미만 유전자 제외


################################################################################
##Run
################################################################################
#1. 영역 × 기전 raw 값 (행 = "region|donor")
raw <- list()
for (r in RUN_REGIONS) {
  message("===== ", r)
  pb <- read_rds(out_file(r, "pb.rds"))
  clr <- pb_clr(pb)
  for (id in names(MECHANISMS)) {
    m <- MECHANISMS[[id]]
    if (!is.null(m$comp)) {
      v <- clr[, intersect(names(m$comp), colnames(clr)), drop = FALSE]
    } else {
      g <- intersect(names(mechanism_signs(m, colnames(pb$sums))), colnames(pb$sums))
      v <- pb_logcpm(pb, m$cells, g, MIN_CELLS)
    }
    rownames(v) <- paste(r, rownames(v), sep = "|")
    raw[[id]] <- rbind(raw[[id]], v)
  }
  genes_all <- colnames(pb$sums); rm(pb); gc()
}
rows <- rownames(raw[[1]])
row_region <- sub("\\|.*", "", rows)
is_train <- row_region %in% TRAIN

#2. 유전자 거르기 → train z → 부호 평균
gene_z <- list(); score <- list(); used <- list()
for (id in names(MECHANISMS)) {
  m <- MECHANISMS[[id]]
  M <- raw[[id]][rows, , drop = FALSE]
  s <- if (is.null(m$comp)) mechanism_signs(m, genes_all) else m$comp
  if (is.null(m$comp)) M <- M[, which(colMeans(2^M[is_train, , drop = FALSE] - 1, na.rm = TRUE) >= MIN_CPM), drop = FALSE]
  z <- zfit(M[is_train, , drop = FALSE])
  Z <- sweep(sweep(M[, z$cols, drop = FALSE], 2, z$mu), 2, z$sd, "/")     # 결측은 NA 로 둠
  score[[id]] <- rowMeans(sweep(Z, 2, s[colnames(Z)], "*"), na.rm = TRUE)
  used[[id]] <- data.frame(mechanism = rep(id, ncol(Z)), feature = colnames(Z), sign = unname(s[colnames(Z)]))
  if (ncol(Z)) { colnames(Z) <- paste(id, colnames(Z), sep = "|"); gene_z[[id]] <- Z }
  message(sprintf("  %-16s feature %3d / %3d", id, ncol(Z), length(s)))
}
gene_z <- do.call(cbind, gene_z)
score  <- as.data.frame(score, check.names = FALSE)

#3. 영역별 저장 (rownames = Donor ID)
for (r in RUN_REGIONS) {
  i <- row_region == r
  ids <- sub("^[^|]*\\|", "", rows[i])
  Fwrite(`rownames<-`(score[i, , drop = FALSE], ids), out_file(r, "mech_score.tsv"))
  Fwrite(`rownames<-`(as.data.frame(gene_z[i, , drop = FALSE], check.names = FALSE), ids), out_file(r, "mech_gene.tsv"))
}
Fwrite(do.call(rbind, used), out_file("mech_gene_used.tsv"), rownames = FALSE)

## 기전 점수끼리 상관 (train) — 높으면 3 의 동시 회귀 해석 주의
print(round(cor(score[is_train, ], use = "pairwise.complete.obs"), 2))


###Rstudio
# summary(Fread(out_file("mtg", "mech_score.tsv")))
