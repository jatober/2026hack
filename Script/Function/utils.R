library(data.table)
library(Matrix)

# 산출물 경로: out_file("mtg", "donors.tsv") → <OUT_DIR>/mtg/donors.tsv (폴더 자동 생성, OUT_DIR 은 각 스크립트 맨 위)
out_file <- function(...) { f <- file.path(OUT_DIR, ...); dir.create(dirname(f), showWarnings = FALSE, recursive = TRUE); f }

# --- 표 / 객체 입출력 (Fread/Fwrite: tsv, 첫 컬럼 V1 = rownames) ---------------------
Fread <- function(file, rownames = TRUE) {
  dt <- fread(file, sep = "\t", data.table = FALSE)
  if (rownames) { rownames(dt) <- dt$V1; dt$V1 <- NULL }
  dt
}
Fwrite <- function(x, file, rownames = TRUE) {
  x <- as.data.frame(x, check.names = FALSE)
  if (rownames) x <- data.frame(V1 = rownames(x), x, check.names = FALSE)
  fwrite(x, file, sep = "\t", quote = FALSE)
}

HAS_FASTSAVE <- requireNamespace("fastSave", quietly = TRUE)
save_rds <- function(x, file, n_cores = 8) {
  if (HAS_FASTSAVE) fastSave::saveRDS.pigz(x, file = file, n.cores = n_cores) else saveRDS(x, file)
  message("→ ", file)
}
read_rds <- function(file, threads = 8) if (HAS_FASTSAVE) fastSave::readRDS.gz(file, threads = threads) else readRDS(file)

# --- 통계 ---------------------------------------------------------------------
# Lin's CCC (챌린지 Goal 2 공식 지표, 모분산)
ccc <- function(y, p) {
  ok <- !is.na(y) & !is.na(p); y <- y[ok]; p <- p[ok]
  2 * mean((y - mean(y)) * (p - mean(p))) / (mean((y - mean(y))^2) + mean((p - mean(p))^2) + (mean(y) - mean(p))^2)
}
zs <- function(v) { s <- sd(v, na.rm = TRUE); if (!is.finite(s) || s == 0) v * NA else (v - mean(v, na.rm = TRUE)) / s }

# 6e10 는 오른쪽 꼬리 → log1p 로 학습, 예측은 되돌려서 원 단위 CCC
y_fwd <- function(y) log1p(y)
y_bwd <- function(p) pmax(expm1(p), 0)

# train 평균·SD 로 z, 결측 = 0 (= train 평균). zfit 은 상수 열을 뺀다
zfit   <- function(X) { mu <- colMeans(X, na.rm = TRUE); s <- apply(X, 2, sd, na.rm = TRUE); k <- is.finite(s) & s > 0
                        list(mu = mu[k], sd = s[k], cols = colnames(X)[k]) }
zapply <- function(z, X) { Z <- sweep(sweep(X[, z$cols, drop = FALSE], 2, z$mu), 2, z$sd, "/"); Z[is.na(Z)] <- 0; Z }

# --- pseudobulk → 도너 × 유전자 log2(CPM+1) ------------------------------------
# cells = Subclass 이름들 ("ALL" = 전체). 도너별로 UMI 를 합친 뒤 CPM. 세포 < min_cells 인 도너는 NA 행
# "ALL" 이고 pb$all (미리 만든 도너 × 전체 pseudobulk) 이 있으면 그걸 씀
pb_logcpm <- function(pb, cells, genes = colnames(pb$sums), min_cells = 20) {
  g <- pb$groups
  donors <- sort(unique(g$donor))
  if (!length(genes)) return(matrix(NA_real_, length(donors), 0, dimnames = list(donors, NULL)))
  if (identical(cells, "ALL") && !is.null(pb$all)) {
    A <- pb$all$sums; lib <- Matrix::rowSums(A)
    X0 <- log2(sweep(as.matrix(A[, genes, drop = FALSE]), 1, pmax(lib, 1), "/") * 1e6 + 1)
    nc <- pb$all$n_cells[rownames(A)]
    X0[lib == 0 | (!is.na(nc) & nc < min_cells), ] <- NA
    i <- match(donors, rownames(A))                                       # pb$all 에 없는 도너 → NA 행
    X <- matrix(NA_real_, length(donors), length(genes)); X[!is.na(i), ] <- X0[i[!is.na(i)], ]
    dimnames(X) <- list(donors, genes)
    return(X)
  }
  keep <- if (identical(cells, "ALL")) seq_len(nrow(g)) else which(g$celltype %in% cells)
  D <- Matrix::sparseMatrix(i = match(g$donor[keep], donors), j = seq_along(keep), x = 1, dims = c(length(donors), length(keep)))
  S <- D %*% pb$sums[keep, , drop = FALSE]
  lib <- Matrix::rowSums(S)
  X <- log2(sweep(as.matrix(S[, genes, drop = FALSE]), 1, pmax(lib, 1), "/") * 1e6 + 1)
  X[as.vector(D %*% g$n_cells[keep]) < min_cells | lib == 0, ] <- NA
  dimnames(X) <- list(donors, genes)
  X
}

# 도너 × Subclass 구성비 CLR
pb_clr <- function(pb, pseudo = 0.5) {
  cnt <- as.matrix(as.data.frame.matrix(xtabs(n_cells ~ donor + celltype, pb$groups)))
  l <- log(cnt + pseudo)
  l - rowMeans(l)
}
