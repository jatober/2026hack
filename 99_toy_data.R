# 가짜 h5ad (실제 파일과 같은 obs 컬럼·layers/UMIs 구조). 다운로드 기다리는 동안 전체 파이프라인 연습.
#
#   export SEAAD_ROOT=$PWD/work_toy
#   Rscript 99_toy_data.R
#   Rscript 01_donors.R --region toy_tr,toy_va,toy_te
#   Rscript 02_pseudobulk.R --region toy_tr,toy_va,toy_te --level Subclass,supertype --chunk 5000
#   Rscript 03_features.R --toy --n-pc 5
#   Rscript 04_train.R --toy --model ridge,rf
#
# 도너마다 잠재 중증도 s∈[0,1] 를 두고: 병기 = s 의 구간, 신경세포 비율↓·미세아교↑, 일부 유전자 발현이 s 에 비례.
# → 04 의 CV/val/test 점수가 0 보다 확실히 높으면 코드가 맞게 연결된 것.
HERE <- local({ f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); if (length(f)) dirname(normalizePath(f[1])) else getwd() })
source(file.path(HERE, "hack", "init.R"))

set.seed(SEED)
dir.create(RAW, recursive = TRUE, showWarnings = FALSE)
N_GENES <- 2000
CELLS <- 400
SUB <- list(  # Subclass → (Class, supertype 수, 기본 비율, s 효과)
  "L2/3 IT" = list("Neuronal: Glutamatergic", 3, 0.25, -1.0),
  "L4 IT" = list("Neuronal: Glutamatergic", 2, 0.10, -0.6),
  "Sst" = list("Neuronal: GABAergic", 2, 0.05, -1.2),
  "Pvalb" = list("Neuronal: GABAergic", 2, 0.05, 0.0),
  "Astrocyte" = list("Non-neuronal and Non-neural", 2, 0.15, 0.5),
  "Microglia-PVM" = list("Non-neuronal and Non-neural", 2, 0.07, 1.0),
  "Oligodendrocyte" = list("Non-neuronal and Non-neural", 2, 0.25, 0.0),
  "OPC" = list("Non-neuronal and Non-neural", 1, 0.08, 0.0)
)
nm <- names(SUB)
K <- length(nm)
base <- matrix(rgamma(K * N_GENES, shape = 0.3, scale = 2.0), K)  # 세포타입별 기본 발현
resp <- matrix(rnorm(K * N_GENES), K) * (matrix(runif(K * N_GENES), K) < 0.03)  # s 반응 유전자
genes <- sprintf("GENE%05d", 0:(N_GENES - 1))

stage <- function(s, t) {
  k <- length(ORDINAL[[t]])
  ORDINAL[[t]][min(max(floor(s * k + rnorm(1, 0, 0.4)), 0), k - 1) + 1]
}

make <- function(n_donors, prefix, labels_in_obs) {
  obs_list <- list()
  mats <- list()
  truth <- list()
  for (di in 0:(n_donors - 1)) {
    d <- sprintf("%s%03d", prefix, di)
    s <- runif(1)
    logit <- log(vapply(SUB, `[[`, 0, 3)) + vapply(SUB, `[[`, 0, 4) * s
    p <- exp(logit) / sum(exp(logit))
    ct <- sample.int(K, CELLS, replace = TRUE, prob = p)
    mu <- base[ct, ] * exp(resp[ct, ] * s)
    lib <- rlnorm(CELLS, 8, 0.4)
    lam <- mu / rowSums(mu) * lib
    umi <- matrix(rpois(length(lam), lam), CELLS)
    mats[[length(mats) + 1]] <- Matrix(umi, sparse = TRUE)
    row <- list("Donor ID" = d, Sex = sample(c("Male", "Female"), 1), "Age at Death" = sample(70:99, 1),
                "APOE Genotype" = sample(c("3/3", "3/4", "2/3", "4/4"), 1), PMI = runif(1, 3, 10),
                "Years of education" = sample(10:19, 1), Method = "3' 10x v3.1")
    lab <- lapply(setNames(names(ORDINAL), names(ORDINAL)), function(t) stage(s, t))
    q <- lapply(setNames(names(QUANT), QUANT), function(k) {
      min(max(expm1(3 * s + rnorm(1, 0, 0.3)) * (if (k %in% c("6e10", "AT8")) 0.5 else 1), 0), 100)
    })
    truth[[length(truth) + 1]] <- data.frame(c(list("Donor ID" = d), lab, q), check.names = FALSE)
    o <- data.frame(c(list(library_prep = paste0(d, "_L1")), row,
                      list(Subclass = nm[ct],
                           Class = vapply(SUB[ct], `[[`, "", 1),
                           supertype = sprintf("%s_%d", nm[ct], vapply(ct, function(i) sample.int(SUB[[i]][[2]], 1), 0L)))),
                    check.names = FALSE)
    if (labels_in_obs) for (k in names(c(lab, q))) o[[k]] <- c(lab, q)[[k]]
    obs_list[[length(obs_list) + 1]] <- o
  }
  obs <- do.call(rbind, obs_list)
  rownames(obs) <- sprintf("cell%d", seq_len(nrow(obs)) - 1)
  U <- do.call(rbind, mats)
  X <- Diagonal(x = 1e4 / pmax(rowSums(U), 1)) %*% U
  X@x <- log1p(X@x)
  list(X = as(X, "CsparseMatrix"), U = as(U, "CsparseMatrix"), obs = obs, truth = do.call(rbind, truth))
}

for (sp in list(list("toy_tr", 40, TRUE), list("toy_va", 15, FALSE), list("toy_te", 15, FALSE))) {
  region <- sp[[1]]
  x <- make(sp[[2]], toupper(substr(strsplit(region, "_")[[1]][2], 1, 2)), sp[[3]])
  write_h5ad(REGIONS[[region]]$h5ad, x$X, x$obs, genes, layers = list(UMIs = x$U))
  if (!is.null(REGIONS[[region]]$truth)) {
    tr <- cbind(data.frame(` ` = seq_len(nrow(x$truth)) - 1, check.names = FALSE), x$truth)
    names(tr)[1] <- ""
    write.csv(tr, REGIONS[[region]]$truth, row.names = FALSE)  # pandas 처럼 첫 열 = 이름 없는 index
  }
  cat(region, nrow(x$X), "x", ncol(x$X), "→", REGIONS[[region]]$h5ad, "\n")
}
