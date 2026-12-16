# 명령줄 인자 (패키지 없이). 기본값 목록의 이름이 곧 옵션 이름 ('_' ↔ '-').
#   a <- parse_args(list(region = "itg", chunk = CHUNK, toy = FALSE))
#   Rscript 02_pseudobulk.R --region mtg,a9 --chunk 5000 --toy     (--key=value 도 됨)
# 논리값 기본(FALSE)인 옵션은 플래그. -h/--help 는 스크립트 맨 위 주석을 보여 준다.

`%||%` <- function(a, b) if (is.null(a)) b else a

script_path <- function() {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) normalizePath(f[1]) else NA_character_
}

parse_args <- function(defaults) {
  a <- commandArgs(trailingOnly = TRUE)
  out <- defaults
  i <- 1
  while (i <= length(a)) {
    x <- a[i]
    if (x %in% c("-h", "--help")) {
      p <- script_path()
      if (!is.na(p)) {
        l <- readLines(p, warn = FALSE)
        l <- l[seq_len(which(!grepl("^#", l))[1] - 1)]
        cat(sub("^# ?", "", l), sep = "\n")
      }
      cat("\n옵션 (기본값):\n")
      for (k in names(defaults)) cat(sprintf("  --%-14s %s\n", gsub("_", "-", k), format(defaults[[k]])))
      quit(status = 0)
    }
    if (!startsWith(x, "--")) stop("인자를 이해하지 못함: ", x)
    kv <- sub("^--", "", x)
    val <- NULL
    if (grepl("=", kv, fixed = TRUE)) {
      val <- sub("^[^=]*=", "", kv)
      kv <- sub("=.*$", "", kv)
    }
    key <- gsub("-", "_", kv)
    if (!key %in% names(defaults)) {
      stop("모르는 옵션 --", kv, "  (가능: ", paste0("--", gsub("_", "-", names(defaults)), collapse = " "), ")")
    }
    d <- defaults[[key]]
    if (is.logical(d)) {
      out[[key]] <- if (is.null(val)) TRUE else as.logical(val)
    } else {
      if (is.null(val)) {
        i <- i + 1
        if (i > length(a)) stop("--", kv, " 값이 없음")
        val <- a[i]
      }
      out[[key]] <- if (is.numeric(d)) as.numeric(val) else val
    }
    i <- i + 1
  }
  out
}

split_csv <- function(x) if (is.null(x) || !nzchar(x)) character(0) else strsplit(x, ",", fixed = TRUE)[[1]]

# 목록의 목록(행) → data.frame. 행마다 이름이 달라도 됨 (없는 칸은 NA)
bind_rows_fill <- function(rows) {
  if (!length(rows)) return(data.frame())
  cols <- unique(unlist(lapply(rows, names)))
  out <- lapply(cols, function(k) {
    v <- lapply(rows, function(r) if (is.null(r[[k]])) NA else r[[k]])
    unlist(v)
  })
  names(out) <- cols
  as.data.frame(out, check.names = FALSE)
}

fmt_n <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
