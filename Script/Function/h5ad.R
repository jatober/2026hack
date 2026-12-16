library(hdf5r)
library(Matrix)

# --- h5ad 읽기 (30GB+ 파일을 통째로 올리지 않음) ---
#   obs   <- read_obs(h5ad, columns = c("Donor ID", "Subclass"))   # 필요한 컬럼만
#   genes <- read_var_names(h5ad)
#   for_rows(h5ad, "layers/UMIs", chunk, function(i0, i1, Mt) ...)  # Mt = 유전자 × 세포(i0+1..i1) dgCMatrix

h5_attr <- function(o, n, d = NULL) if (n %in% h5attr_names(o)) h5attr(o, n) else d

# anndata 인코딩: array / string-array / categorical / nullable-*
read_elem <- function(o) {
  if (inherits(o, "H5D")) return(as.vector(o$read()))
  enc <- h5_attr(o, "encoding-type", "")
  if (enc == "categorical") {
    codes <- as.integer(read_elem(o[["codes"]])); codes[codes < 0] <- NA
    cats <- as.character(read_elem(o[["categories"]]))
    return(factor(cats[codes + 1L], levels = cats))
  }
  if (startsWith(enc, "nullable")) {
    v <- read_elem(o[["values"]]); if (enc == "nullable-boolean") v <- as.logical(v)
    v[as.logical(read_elem(o[["mask"]]))] <- NA
    return(v)
  }
  stop("지원하지 않는 encoding-type: ", enc)
}

with_h5 <- function(path, f) { h <- H5File$new(path, mode = "r"); on.exit(h$close_all()); f(h) }

obs_columns <- function(path) with_h5(path, function(h) as.character(h5_attr(h[["obs"]], "column-order")))

read_obs <- function(path, columns = obs_columns(path)) { force(columns); with_h5(path, function(h) {
  g <- h[["obs"]]
  cols <- intersect(columns, names(g))
  as.data.frame(setNames(lapply(cols, function(c) read_elem(g[[c]])), cols), check.names = FALSE, stringsAsFactors = FALSE)
}) }   # force: columns 를 먼저 계산 (같은 파일을 중첩해 열면 close_all 이 바깥 핸들까지 닫음)

read_var_names <- function(path) with_h5(path, function(h) {
  g <- h[["var"]]
  as.character(read_elem(g[[h5_attr(g, "_index", "_index")]]))
})

# 세포(행) 블록 스트리밍. CSR(세포 × 유전자) 조각을 복사 없이 CSC(유전자 × 세포) 로 본다
for_rows <- function(path, key = "layers/UMIs", chunk = 200000, fun) with_h5(path, function(h) {
  g <- h[[key]]
  stopifnot(h5_attr(g, "encoding-type") == "csr_matrix")
  shape <- as.numeric(h5_attr(g, "shape"))
  indptr <- as.numeric(g[["indptr"]]$read())
  for (i in seq(0, shape[1] - 1, by = chunk)) {
    j <- min(i + chunk, shape[1])
    a <- indptr[i + 1] + 1; b <- indptr[j + 1]
    rng <- if (b >= a) a:b else integer(0)
    Mt <- new("dgCMatrix", i = as.integer(g[["indices"]][rng]), x = as.numeric(g[["data"]][rng]),
              p = as.integer(indptr[(i + 1):(j + 1)] - indptr[i + 1]), Dim = as.integer(c(shape[2], j - i)))
    fun(i, j, Mt)
  }
})
