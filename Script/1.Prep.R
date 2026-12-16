### 1. 준비 — 도너 표 + 도너 × Subclass pseudobulk (h5ad 를 한 번만 스트리밍)
# 출력: out/<region>/donors.tsv  도너 × (cov_age, cov_male, cov_apoe4, cov_pmi, y_6e10, y_AT8 ..., n_cells)
#       out/<region>/pb.rds      list(sums = (도너·Subclass) × 유전자 UMI 합, groups = donor/celltype/n_cells)
# train(mtg, a9) 정답은 obs, val/test(stg, itg) 는 정답 csv.
# 시간: 30GB 파일 하나 10~20분. sbatch:  for r in itg stg mtg a9; do sbatch -J prep_$r -c 4 --mem=64G slurm/run.sh Rscript Script/1.Prep.R $r; done

library(data.table)
library(Matrix)
source("Script/config.R")
source("Script/Function/h5ad.R")

## ---- 설정 ----------------------------------------------------
RUN_REGIONS <- REGIONS$region[!is.na(REGIONS$h5ad)]
args <- commandArgs(trailingOnly = TRUE)
if (length(args)) RUN_REGIONS <- strsplit(args[1], ",")[[1]]
OBS_COLS <- c(DONOR, "Subclass", "Age at Death", "Sex", "APOE Genotype", "PMI", QUANT)


################################################################################
## 함수
################################################################################
make_donor_table <- function(obs, truth_csv) {
  first <- obs[!duplicated(obs[[DONOR]]), ]
  don <- data.frame(row.names = as.character(first[[DONOR]]),
                    cov_age   = as.numeric(gsub("[^0-9.]", "", first[["Age at Death"]])),   # "90+" → 90
                    cov_male  = as.numeric(first$Sex == "Male"),
                    cov_apoe4 = sapply(strsplit(as.character(first[["APOE Genotype"]]), "/"), function(a) sum(a == "4")),
                    cov_pmi   = suppressWarnings(as.numeric(as.character(first$PMI))))
  src <- first; rownames(src) <- rownames(don)
  if (!is.na(truth_csv)) {                                   # val/test: 정답 csv
    src <- fread(truth_csv, data.table = FALSE, na.strings = c("", "NA", "NaN", "nan"))
    rownames(src) <- src[[DONOR]]
    message("정답 csv 와 h5ad 도너 불일치: ", length(setdiff(rownames(don), rownames(src))))
    src <- src[rownames(don), , drop = FALSE]
  }
  for (t in names(QUANT)) don[[paste0("y_", t)]] <- if (QUANT[[t]] %in% names(src)) suppressWarnings(as.numeric(src[[QUANT[[t]]]])) else NA
  don$n_cells <- as.vector(table(obs[[DONOR]])[rownames(don)])
  don
}

pseudobulk <- function(h5ad, obs) {
  key <- paste(obs[[DONOR]], obs$Subclass, sep = "\t")
  uniq <- sort(unique(key)); codes <- match(key, uniq)
  genes <- read_var_names(h5ad)
  acc <- NULL                                                # 유전자 × 그룹 (희소 누적)
  t0 <- Sys.time()
  for_rows(h5ad, "layers/UMIs", CHUNK, function(i0, i1, Mt) {
    idx <- (i0 + 1):i1
    P <- Mt %*% sparseMatrix(i = seq_along(idx), j = codes[idx], x = 1, dims = c(length(idx), length(uniq)))
    acc <<- if (is.null(acc)) P else acc + P
    message(sprintf("  %s / %s  %.1f min", format(i1, big.mark = ","), format(length(codes), big.mark = ","),
                    as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  })
  parts <- tstrsplit(uniq, "\t", fixed = TRUE)
  sums <- as(t(acc), "CsparseMatrix"); colnames(sums) <- genes
  list(sums = sums, groups = data.frame(donor = parts[[1]], celltype = parts[[2]], n_cells = tabulate(codes, length(uniq))))
}


################################################################################
##Run
################################################################################
for (r in RUN_REGIONS) {
  h5ad <- REGIONS[r, "h5ad"]
  message("\n===== ", r, " (", REGIONS[r, "split"], ") ", h5ad)
  obs <- read_obs(h5ad, intersect(OBS_COLS, obs_columns(h5ad)))
  obs[[DONOR]] <- as.character(obs[[DONOR]]); obs$Subclass <- as.character(obs$Subclass)
  don <- make_donor_table(obs, REGIONS[r, "truth"])
  Fwrite(don, out_file(r, "donors.tsv"))
  message("세포 ", format(nrow(obs), big.mark = ","), " / 도너 ", nrow(don), " / ", TARGET, " 결측 ", sum(is.na(don[[paste0("y_", TARGET)]])))
  save_rds(pseudobulk(h5ad, obs), out_file(r, "pb.rds"))
  rm(obs); gc()
}

## 영역 간 공유 도너 수 (train ↔ val/test 겹치면 누수)
done <- REGIONS$region[file.exists(file.path(OUT_DIR, REGIONS$region, "donors.tsv"))]
ids <- lapply(setNames(done, done), function(r) rownames(Fread(out_file(r, "donors.tsv"))))
print(outer(done, done, Vectorize(function(a, b) length(intersect(ids[[a]], ids[[b]])))) |> `dimnames<-`(list(done, done)))


###Rstudio
# don <- Fread(out_file("mtg", "donors.tsv")); summary(don)
# pb <- read_rds(out_file("mtg", "pb.rds")); dim(pb$sums); table(pb$groups$celltype)
