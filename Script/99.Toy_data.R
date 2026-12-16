### 99. Toy 데이터 — 기전 유전자 이름이 들어간 가짜 h5ad 로 1 → 4 연습
# 목적: 실제 파일과 같은 obs 컬럼·layers/UMIs 구조의 작은 h5ad (train 40 / val 15 / test 15 도너).
#       도너마다 잠재 중증도 s∈[0,1] 에 "심어 둔" 기전만 병리와 연결된다:
#         - 6e10 ← 미세아교 DAM(M02)↑     - AT8 ← 시냅스(M06)↓, Sst·L2/3 IT 소실(M07)
#         - GFAP ← 성상세포 반응(M03)↑    - 나머지 기전(M01, M05, M09 …)은 잡음 → 3 에서 β≈0 이어야 정상
# 사용 (RStudio, 작업 디렉토리 = 2026hack/):
#   USE_TOY <- TRUE
#   source("Script/99.Toy_data.R"); source("Script/1.Prep.R"); source("Script/2.Mechanism_score.R")
#   source("Script/3.Regression.R"); source("Script/4.Predict.R")
#   rm(USE_TOY)

library(Matrix)
USE_TOY <- TRUE
source("Script/config.R")
source("Script/Function/h5ad_stream.R")
source("Script/Function/labels.R")
source("Script/Function/mechanism_genes.R")

## ---- 설정 ----------------------------------------------------
set.seed(SEED)
CELLS <- 600                    # 도너당 세포 수
N_FILLER <- 1500                # 기전과 무관한 유전자 수
SUB <- list(                    # Subclass = (Class, 기본 비율, s 효과)
  "L2/3 IT" = list("Neuronal: Glutamatergic", 0.22, -1.0),
  "L4 IT" = list("Neuronal: Glutamatergic", 0.10, -0.3),
  "L5 IT" = list("Neuronal: Glutamatergic", 0.08, 0.0),
  "Sst" = list("Neuronal: GABAergic", 0.05, -1.5),
  "Pvalb" = list("Neuronal: GABAergic", 0.05, 0.0),
  "Vip" = list("Neuronal: GABAergic", 0.04, 0.0),
  "Astrocyte" = list("Non-neuronal and Non-neural", 0.13, 0.5),
  "Microglia-PVM" = list("Non-neuronal and Non-neural", 0.07, 0.8),
  "Oligodendrocyte" = list("Non-neuronal and Non-neural", 0.18, 0.0),
  "OPC" = list("Non-neuronal and Non-neural", 0.05, 0.0),
  "Endothelial" = list("Non-neuronal and Non-neural", 0.03, 0.0)
)
# 심어 둔 신호: (기전, 세포타입, 쓰는 잠재축, 세기). s_a = 아밀로이드 축, s_t = 타우 축
PLANT <- list(
  list("M02_Microglia", "Microglia-PVM", "s_a", 1.2),
  list("M03_Astrocyte", "Astrocyte", "s_g", 1.2),
  list("M06_Synapse", c("L2/3 IT", "L4 IT", "L5 IT", "Sst", "Pvalb", "Vip"), "s_t", 1.0)
)


################################################################################
## 함수
################################################################################
sub_names <- names(SUB); K <- length(sub_names)
mech_genes <- unique(unlist(lapply(MECHANISMS, function(m) c(m$up, m$down))))
oxphos <- c(paste0("NDUFA", 1:6), paste0("COX", 5:7, "A"), "ATP5F1E", "UQCRB")
genes <- c(mech_genes, oxphos, sprintf("FILL%04d", seq_len(N_FILLER)))
G <- length(genes)
base <- matrix(rgamma(K * G, shape = 0.5, scale = 2), K, dimnames = list(sub_names, genes))   # 세포타입별 기본 발현
mech_sign <- lapply(MECHANISMS, mechanism_signs)

toy_stage <- function(s, t) {
  k <- length(ORDINAL[[t]])
  ORDINAL[[t]][min(max(floor(s * k + rnorm(1, 0, 0.4)), 0), k - 1) + 1]
}

make_toy <- function(n_donors, prefix, labels_in_obs) {
  obs_list <- list(); mats <- list(); truth <- list()
  for (di in 0:(n_donors - 1)) {
    d <- sprintf("%s%03d", prefix, di)
    s <- runif(1)                                                     # 전체 중증도
    lat <- c(s_a = s + rnorm(1, 0, 0.15), s_t = s + rnorm(1, 0, 0.15), s_g = s + rnorm(1, 0, 0.15))
    logit <- log(sapply(SUB, `[[`, 2)) + sapply(SUB, `[[`, 3) * lat[["s_t"]]
    ct <- sample.int(K, CELLS, replace = TRUE, prob = exp(logit) / sum(exp(logit)))
    eff <- matrix(0, K, G, dimnames = list(sub_names, genes))
    for (p in PLANT) {
      sg <- mech_sign[[p[[1]]]]
      eff[p[[2]], names(sg)] <- eff[p[[2]], names(sg)] + rep(sg * p[[4]] * lat[[p[[3]]]], each = length(p[[2]]))
    }
    mu <- base[ct, ] * exp(eff[ct, ])
    lam <- mu / rowSums(mu) * rlnorm(CELLS, 8, 0.4)
    mats[[length(mats) + 1]] <- Matrix(matrix(rpois(length(lam), lam), CELLS), sparse = TRUE)

    lab <- lapply(setNames(names(ORDINAL), names(ORDINAL)), function(t) toy_stage(s, t))
    q <- c("6e10" = lat[["s_a"]], "AT8" = lat[["s_t"]], "NeuN" = 1 - lat[["s_t"]], "GFAP" = lat[["s_g"]], "aSyn" = runif(1), "pTDP43" = runif(1))
    q <- lapply(q, function(v) min(max(expm1(3 * v + rnorm(1, 0, 0.2)), 0), 100))
    names(q) <- QUANT[names(q)]
    truth[[length(truth) + 1]] <- data.frame(c(list("Donor ID" = d), lab, q), check.names = FALSE)

    o <- data.frame(library_prep = paste0(d, "_L1"), "Donor ID" = d,
                    Sex = sample(c("Male", "Female"), 1), "Age at Death" = sample(70:99, 1),
                    "APOE Genotype" = sample(c("3/3", "3/4", "2/3", "4/4"), 1), PMI = runif(1, 3, 10),
                    Subclass = sub_names[ct], Class = sapply(SUB[ct], `[[`, 1),
                    supertype = paste0(sub_names[ct], "_1"), check.names = FALSE)
    if (labels_in_obs) for (k in names(c(lab, q))) o[[k]] <- c(lab, q)[[k]]
    obs_list[[length(obs_list) + 1]] <- o
  }
  obs <- do.call(rbind, obs_list)
  rownames(obs) <- paste0("cell", seq_len(nrow(obs)) - 1)
  U <- do.call(rbind, mats)
  X <- Diagonal(x = 1e4 / pmax(rowSums(U), 1)) %*% U
  X@x <- log1p(X@x)
  list(X = as(X, "CsparseMatrix"), U = as(U, "CsparseMatrix"), obs = obs, truth = do.call(rbind, truth))
}


################################################################################
##Run
################################################################################
toy_spec <- list(toy_tr = list(n = 40, prefix = "TR", labels_in_obs = TRUE),
                 toy_va = list(n = 15, prefix = "VA", labels_in_obs = FALSE),
                 toy_te = list(n = 15, prefix = "TE", labels_in_obs = FALSE))
for (region in names(toy_spec)) {
  sp <- toy_spec[[region]]
  x <- make_toy(sp$n, sp$prefix, sp$labels_in_obs)
  write_h5ad(REGIONS[[region]]$h5ad, x$X, x$obs, genes, layers = list(UMIs = x$U))
  if (!is.null(REGIONS[[region]]$truth)) {
    tr <- cbind(idx = seq_len(nrow(x$truth)) - 1, x$truth); colnames(tr)[1] <- ""
    data.table::fwrite(tr, REGIONS[[region]]$truth)
  }
  message(region, ": ", nrow(x$X), " cells x ", ncol(x$X), " genes → ", REGIONS[[region]]$h5ad)
}
