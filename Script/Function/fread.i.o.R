library(data.table)

# --- 표 / 객체 입출력 (다른 프로젝트 Function/fread.i.o.R 와 같은 규약) ---
# Fread / Fwrite : 탭 구분 tsv, 첫 컬럼 V1 = rownames (여기서는 Donor ID)
# save_rds / read_rds : fastSave(pigz) 가 있으면 saveRDS.pigz / readRDS.gz, 없으면 base (로컬 toy 용)

Fread <- function(file, rownames = TRUE) {
  dt <- fread(file, sep = "\t", header = TRUE, data.table = FALSE)

  if (rownames) {
    if (!"V1" %in% colnames(dt)) {
      stop("Column 'V1' not found")
    }
    rn <- dt$V1
    dt$V1 <- NULL
    rownames(dt) <- rn
  }

  return(dt)
}


Fwrite <- function(x, file, rownames = TRUE) {
  x <- as.data.frame(x, check.names = FALSE)
  dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)

  if (rownames) {
    if (is.null(rownames(x))) {
      stop("No rownames in data")
    }
    if ("V1" %in% colnames(x)) {
      stop("Column 'V1' already exists")
    }

    x <- data.frame(
      V1 = rownames(x),
      x,
      check.names = FALSE
    )
  }

  fwrite(x, file = file, sep = "\t", quote = FALSE, row.names = FALSE)
}


HAS_FASTSAVE <- requireNamespace("fastSave", quietly = TRUE)

save_rds <- function(x, file, n_cores = 8) {
  dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
  if (HAS_FASTSAVE) fastSave::saveRDS.pigz(x, file = file, n.cores = n_cores) else saveRDS(x, file)
  message("→ ", file)
}

read_rds <- function(file, threads = 8) {
  if (HAS_FASTSAVE) fastSave::readRDS.gz(file, threads = threads) else readRDS(file)
}
