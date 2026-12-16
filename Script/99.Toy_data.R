### 99. Toy 데이터 — 실제와 같은 파일 이름·obs 컬럼·layers/UMIs 를 가진 작은 h5ad (로컬 연습용)
# 6e10 ← 미세아교 DAM(M02) 만 심어 둠 → 3 에서 M02 β 가 가장 크면 정상
# 사용 (RStudio, 작업 디렉토리 = 2026hack/):
#   Sys.setenv(SEAAD_DATA = "work_toy/raw", SEAAD_OUT = "work_toy/out", SEAAD_PB = "work_toy/pb")
#   for (s in c("99.Toy_data", "1.Prep", "2.Mechanism", "3.Regression", "4.Predict", "5.MTG_6e10")) source(paste0("Script/", s, ".R"))

library(Matrix)
library(hdf5r)
Sys.setenv(SEAAD_DATA = "work_toy/raw", SEAAD_OUT = "work_toy/out", SEAAD_PB = "work_toy/pb")
dir.create("work_toy/raw", recursive = TRUE, showWarnings = FALSE)
source("Script/Function/mechanism_genes.R")
set.seed(0)

## ---- 설정 ----------------------------------------------------
CELLS <- 400
SUBS  <- c("L2/3 IT", "L4 IT", "L5 IT", "Sst", "Pvalb", "Vip", "Astrocyte", "Microglia-PVM", "Oligodendrocyte", "OPC", "Endothelial")
PROB  <- c(0.22, 0.10, 0.08, 0.05, 0.05, 0.04, 0.13, 0.07, 0.18, 0.05, 0.03)
GENES <- c(unique(unlist(lapply(MECHANISMS, function(m) c(m$up, m$down)))), sprintf("FILL%04d", 1:1000))
BASE  <- matrix(rgamma(length(SUBS) * length(GENES), 0.5, scale = 2), length(SUBS), dimnames = list(SUBS, GENES))
M02   <- mechanism_signs(MECHANISMS$M02_Microglia)


################################################################################
## 함수
################################################################################
vstr <- function() H5T_STRING$new(size = Inf)$set_cset(h5const$H5T_CSET_UTF8)
sattr <- function(o, n, v) o$create_attr(n, robj = v, dtype = vstr(), space = H5S$new("scalar"))
enc <- function(o, t, v = "0.2.0") { sattr(o, "encoding-type", t); sattr(o, "encoding-version", v) }

write_h5ad <- function(path, U, obs, dense_X = FALSE) {   # U: 세포 × 유전자. obs 와 layers/UMIs (dense_X = X 에 dense), var 만
  if (file.exists(path)) file.remove(path)
  f <- H5File$new(path, mode = "w"); on.exit(f$close_all()); enc(f, "anndata", "0.1.0")
  o <- f$create_group("obs"); enc(o, "dataframe"); sattr(o, "_index", "_index"); h5attr(o, "column-order") <- names(obs)
  o$create_dataset("_index", robj = rownames(obs), dtype = vstr())
  for (c in names(obs)) {
    v <- obs[[c]]
    if (is.numeric(v)) { o$create_dataset(c, robj = v); next }
    v <- factor(v); g <- o$create_group(c); enc(g, "categorical")
    g$create_dataset("codes", robj = as.integer(v) - 1L); g$create_dataset("categories", robj = levels(v), dtype = vstr())
  }
  v <- f$create_group("var"); enc(v, "dataframe"); sattr(v, "_index", "_index"); h5attr(v, "column-order") <- numeric(0)
  v$create_dataset("_index", robj = colnames(U), dtype = vstr())
  if (dense_X) return(invisible(f$create_dataset("X", robj = t(as.matrix(U)))))   # hdf5r 은 축을 뒤집어 씀 → h5py 에서 (obs, var)
  Ut <- as(t(U), "CsparseMatrix")
  h <- f$create_group("layers")$create_group("UMIs"); enc(h, "csr_matrix", "0.1.0"); h5attr(h, "shape") <- dim(U)
  h$create_dataset("data", robj = as.numeric(Ut@x)); h$create_dataset("indices", robj = Ut@i); h$create_dataset("indptr", robj = Ut@p)
}

make_region <- function(donors, labels_in_obs) {
  obs <- list(); mats <- list(); truth <- list()
  for (d in donors) {
    s <- runif(1)
    ct <- sample(SUBS, CELLS, TRUE, PROB)
    eff <- matrix(0, length(SUBS), length(GENES), dimnames = dimnames(BASE))
    eff["Microglia-PVM", names(M02)] <- M02 * 1.2 * s
    mu <- BASE[ct, ] * exp(eff[ct, ])
    mats[[d]] <- Matrix(matrix(rpois(length(mu), mu / rowSums(mu) * 3000), CELLS), sparse = TRUE)
    y <- c("percent 6e10 positive area" = expm1(3 * s + rnorm(1, 0, 0.2)), "percent AT8 positive area" = runif(1, 0, 5))
    truth[[d]] <- data.frame(`Donor ID` = d, t(y), check.names = FALSE)
    o <- data.frame(`Donor ID` = d, Subclass = ct, `Age at Death` = sample(c(70:89, "90+"), 1), Sex = sample(c("Male", "Female"), 1),
                    `APOE Genotype` = sample(c("3/3", "3/4", "2/3", "4/4"), 1), PMI = runif(1, 3, 10), check.names = FALSE)
    if (labels_in_obs) o <- cbind(o, t(y))
    obs[[d]] <- o
  }
  obs <- do.call(rbind, obs); rownames(obs) <- paste0("cell", seq_len(nrow(obs)))
  U <- do.call(rbind, mats); colnames(U) <- GENES
  list(U = U, obs = obs, truth = do.call(rbind, truth))
}


################################################################################
##Run
################################################################################
spec <- list(MTG = list(sprintf("TR%03d", 1:40), TRUE), A9 = list(sprintf("TR%03d", 1:40), TRUE),
             STG = list(sprintf("VA%03d", 1:15), FALSE), ITG = list(sprintf("TE%03d", 1:15), FALSE))
for (r in names(spec)) {
  x <- make_region(spec[[r]][[1]], spec[[r]][[2]])
  write_h5ad(file.path("work_toy/raw", c(MTG = "SEAAD_MTG_RNAseq_DREAM.2025-07-15.h5ad", A9 = "SEAAD_A9_RNAseq_DREAM.2025-07-15.h5ad",
                                         STG = "SEAAD_STG_RNAseq_DREAM.2025-09-24.h5ad", ITG = "SEAAD_ITG_RNAseq_DREAM.2025-10-15.h5ad")[[r]]), x$U, x$obs)
  if (r == "MTG") {   # 미리 만든 pseudobulk (1.Prep.R 의 PB_SUB / PB_ALL 경로 흉내): 도너 × Subclass = dense X, 도너 = csr
    dir.create("work_toy/pb/01_MTG", recursive = TRUE, showWarnings = FALSE)
    key <- paste(x$obs[["Donor ID"]], x$obs$Subclass, sep = "\t"); u <- sort(unique(key))
    S <- t(sparseMatrix(i = match(key, u), j = seq_along(key), x = 1, dims = c(length(u), length(key)))) |> crossprod(x$U)
    po <- data.frame(donor_id = sub("\t.*", "", u), Subclass = sub(".*\t", "", u), n_cells = as.numeric(table(key)[u]), row.names = make.names(u))
    write_h5ad("work_toy/pb/01_MTG/02_pseudobulk_donor_subclass.h5ad", `colnames<-`(S, GENES), po, dense_X = TRUE)
    d <- x$obs[["Donor ID"]]; D <- crossprod(sparseMatrix(i = seq_along(d), j = match(d, unique(d)), x = 1), x$U)
    write_h5ad("work_toy/pb/01_MTG/02_pseudobulk_donor_all.h5ad", `colnames<-`(D, GENES),
               data.frame(donor_id = unique(d), n_cells = as.numeric(table(d)[unique(d)]), row.names = unique(d)))
  }
  if (r == "STG") data.table::fwrite(x$truth, "work_toy/raw/validation.csv")
  if (r == "ITG") data.table::fwrite(x$truth, "work_toy/raw/test.csv")
  message(r, ": ", nrow(x$U), " cells")
}
