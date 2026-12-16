### 99. Toy 데이터 — 가짜 h5ad 로 1 → 4 전체 연습 (다운로드 기다리는 동안 / 코드 고친 뒤 확인)
# 목적: 실제 파일과 같은 obs 컬럼·layers/UMIs 구조의 작은 h5ad 3개(train 40 / val 15 / test 15 도너)를 만든다.
#       도너마다 잠재 중증도 s∈[0,1]: 병기 = s 의 구간, 신경세포 비율↓·미세아교↑, 일부 유전자 발현이 s 에 비례.
#       → 4.Train 의 val/test ADNC QWK 가 0.5~0.9 면 코드가 맞게 연결된 것.
# 출력: ./work_toy/raw/toy_{train,val,test}.h5ad, toy_{val,test}.csv
# 사용 (RStudio, 작업 디렉토리 = 2026hack/):
#   USE_TOY <- TRUE
#   source("Script/99.Toy_data.R")
#   source("Script/1.Donors.R"); source("Script/2.Pseudobulk.R"); source("Script/3.Features.R"); source("Script/4.Train.R")
#   rm(USE_TOY)            # 실제 데이터로 돌아갈 때 (또는 USE_TOY <- FALSE)

library(Matrix)
USE_TOY <- TRUE
source("Script/config.R")
source("Script/Function/h5ad_stream.R")
source("Script/Function/labels.R")

## ---- 설정 ----------------------------------------------------
set.seed(SEED)
N_GENES <- 2000
CELLS   <- 400        # 도너당 세포 수
SUB <- list(          # Subclass = (Class, supertype 수, 기본 비율, s 효과)
  "L2/3 IT"         = list("Neuronal: Glutamatergic",     3, 0.25, -1.0),
  "L4 IT"           = list("Neuronal: Glutamatergic",     2, 0.10, -0.6),
  "Sst"             = list("Neuronal: GABAergic",         2, 0.05, -1.2),
  "Pvalb"           = list("Neuronal: GABAergic",         2, 0.05,  0.0),
  "Astrocyte"       = list("Non-neuronal and Non-neural", 2, 0.15,  0.5),
  "Microglia-PVM"   = list("Non-neuronal and Non-neural", 2, 0.07,  1.0),
  "Oligodendrocyte" = list("Non-neuronal and Non-neural", 2, 0.25,  0.0),
  "OPC"             = list("Non-neuronal and Non-neural", 1, 0.08,  0.0)
)


################################################################################
## 함수
################################################################################
sub_names <- names(SUB)
K <- length(sub_names)
base  <- matrix(rgamma(K * N_GENES, shape = 0.3, scale = 2.0), K)                       # 세포타입별 기본 발현
resp  <- matrix(rnorm(K * N_GENES), K) * (matrix(runif(K * N_GENES), K) < 0.03)         # s 반응 유전자 (3%)
genes <- sprintf("GENE%05d", 0:(N_GENES - 1))

toy_stage <- function(s, t) {
  k <- length(ORDINAL[[t]])
  ORDINAL[[t]][min(max(floor(s * k + rnorm(1, 0, 0.4)), 0), k - 1) + 1]
}

make_toy <- function(n_donors, prefix, labels_in_obs) {
  obs_list <- list(); mats <- list(); truth <- list()
  for (di in 0:(n_donors - 1)) {
    d <- sprintf("%s%03d", prefix, di)
    s <- runif(1)
    logit <- log(sapply(SUB, `[[`, 3)) + sapply(SUB, `[[`, 4) * s
    ct <- sample.int(K, CELLS, replace = TRUE, prob = exp(logit) / sum(exp(logit)))
    mu <- base[ct, ] * exp(resp[ct, ] * s)
    lam <- mu / rowSums(mu) * rlnorm(CELLS, 8, 0.4)
    mats[[length(mats) + 1]] <- Matrix(matrix(rpois(length(lam), lam), CELLS), sparse = TRUE)

    lab <- lapply(setNames(names(ORDINAL), names(ORDINAL)), function(t) toy_stage(s, t))
    q <- lapply(setNames(names(QUANT), QUANT), function(k)
      min(max(expm1(3 * s + rnorm(1, 0, 0.3)) * (if (k %in% c("6e10", "AT8")) 0.5 else 1), 0), 100))
    truth[[length(truth) + 1]] <- data.frame(c(list("Donor ID" = d), lab, q), check.names = FALSE)

    o <- data.frame(library_prep = paste0(d, "_L1"), "Donor ID" = d,
                    Sex = sample(c("Male", "Female"), 1), "Age at Death" = sample(70:99, 1),
                    "APOE Genotype" = sample(c("3/3", "3/4", "2/3", "4/4"), 1), PMI = runif(1, 3, 10),
                    "Years of education" = sample(10:19, 1), Method = "3' 10x v3.1",
                    Subclass = sub_names[ct], Class = sapply(SUB[ct], `[[`, 1),
                    supertype = paste0(sub_names[ct], "_", sapply(ct, function(i) sample.int(SUB[[i]][[2]], 1))),
                    check.names = FALSE)
    if (labels_in_obs) for (k in names(c(lab, q))) o[[k]] <- c(lab, q)[[k]]
    obs_list[[length(obs_list) + 1]] <- o
  }
  obs <- do.call(rbind, obs_list)
  rownames(obs) <- paste0("cell", seq_len(nrow(obs)) - 1)
  U <- do.call(rbind, mats)
  X <- Diagonal(x = 1e4 / pmax(rowSums(U), 1)) %*% U       # log CP10k (실제 X 와 같은 정규화)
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
    # 실제 validation.csv 처럼 첫 열 = 이름 없는 index
    tr <- cbind(idx = seq_len(nrow(x$truth)) - 1, x$truth)
    colnames(tr)[1] <- ""
    data.table::fwrite(tr, REGIONS[[region]]$truth)
  }
  message(region, ": ", nrow(x$X), " cells x ", ncol(x$X), " genes → ", REGIONS[[region]]$h5ad)
}
