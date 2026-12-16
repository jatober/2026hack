library(hdf5r)
library(Matrix)

# --- h5ad 스트리밍 읽기/쓰기 (30GB+ 파일을 통째로 메모리에 올리지 않기) ---
# anndata 인코딩(dataframe / categorical / nullable / csr_matrix)을 hdf5r 로 직접 읽는다.
#
#   obs   <- read_obs(h5ad)                         # data.frame (세포 × obs 컬럼)
#   obs   <- read_obs(h5ad, columns = c("Donor ID", "Subclass"))   # 필요한 컬럼만 (빠름)
#   genes <- read_var_names(h5ad)
#   for_rows(h5ad, "layers/UMIs", chunk = 50000, fun = function(i0, i1, Mt) { ... })
#       Mt : dgCMatrix 유전자 × 세포 (i0+1 .. i1). CSR 을 그대로 전치해 읽으므로 복사 없음
#   cat(describe(h5ad), sep = "\n")                 # 파일 구조 요약
#   write_h5ad(path, X, obs, var_names, layers = list(UMIs = U))   # toy 데이터용 (X: 세포 × 유전자)
#
# 큰 배열 조각은 ds[a:b] 로 읽는다: hdf5r 가 a:b 를 펼치지 않고 hyperslab 으로 읽는다.

`%||%` <- function(a, b) if (is.null(a)) b else a

h5_attr <- function(obj, name, default = NULL) {
  if (name %in% h5attr_names(obj)) h5attr(obj, name) else default
}

h5_is_dataset <- function(obj) inherits(obj, "H5D")

# anndata 인코딩 하나 읽기 (array, string-array, categorical, nullable-*, dataframe)
read_elem <- function(obj) {
  enc <- h5_attr(obj, "encoding-type", "")
  if (h5_is_dataset(obj)) {
    v <- obj$read()
    if (is.array(v) && length(dim(v)) == 1) v <- as.vector(v)
    return(v)
  }
  if (enc == "categorical") {
    codes <- as.integer(read_elem(obj[["codes"]]))
    cats <- as.character(read_elem(obj[["categories"]]))
    codes[codes < 0] <- NA
    return(factor(cats[codes + 1L], levels = cats))
  }
  if (enc %in% c("nullable-integer", "nullable-boolean", "nullable-string-array")) {
    v <- read_elem(obj[["values"]])
    m <- as.logical(read_elem(obj[["mask"]]))
    if (enc == "nullable-boolean") v <- as.logical(v)
    v[m] <- NA
    return(v)
  }
  if (enc == "dataframe") return(read_df(obj))
  stop("지원하지 않는 encoding-type: '", enc, "' (", obj$get_obj_name(), ")")
}

df_column_order <- function(g) {
  co <- h5_attr(g, "column-order", NULL)
  if (is.null(co) || !length(co) || !is.character(co)) {
    idx <- h5_attr(g, "_index", "_index")
    co <- setdiff(names(g), c(idx, "__categories"))
  }
  as.character(co)
}

read_df <- function(g, columns = NULL) {
  cols <- columns %||% df_column_order(g)
  out <- lapply(cols[cols %in% names(g)], function(c) read_elem(g[[c]]))
  names(out) <- cols[cols %in% names(g)]
  df <- as.data.frame(out, check.names = FALSE, stringsAsFactors = FALSE)
  if (!length(out)) df <- data.frame(row.names = seq_len(length(read_index(g))))
  df
}

read_index <- function(g) {
  idx <- h5_attr(g, "_index", "_index")
  as.character(read_elem(g[[idx]]))
}

# obs 표. columns 를 주면 그 컬럼만 (02 처럼 도너·세포타입만 필요할 때 빠르고 가볍다)
read_obs <- function(path, columns = NULL) {
  f <- H5File$new(path, mode = "r")
  on.exit(f$close_all())
  read_df(f[["obs"]], columns)
}

obs_columns <- function(path) {
  f <- H5File$new(path, mode = "r")
  on.exit(f$close_all())
  df_column_order(f[["obs"]])
}

read_var_names <- function(path) {
  f <- H5File$new(path, mode = "r")
  on.exit(f$close_all())
  read_index(f[["var"]])
}

# 파일 구조 요약 (처음 받았을 때 컬럼·인코딩 확인용)
describe <- function(path) {
  f <- H5File$new(path, mode = "r")
  on.exit(f$close_all())
  ls <- f$ls(recursive = TRUE)
  ls <- ls[lengths(regmatches(ls$name, gregexpr("/", ls$name))) <= 2, ]
  vapply(seq_len(nrow(ls)), function(i) {
    o <- f[[ls$name[i]]]
    enc <- as.character(h5_attr(o, "encoding-type", ""))
    shp <- if (ls$obj_type[i] == "H5I_DATASET") paste0("(", ls$dataset.dims[i], ")") else ""
    sprintf("%-50s %-18s %s", ls$name[i], enc, shp)
  }, character(1))
}

# 행(세포) 블록 스트리밍. rows = c(start, stop) (0-기반, stop 미포함) 로 일부만.
for_rows <- function(path, key = "layers/UMIs", chunk = 50000, rows = NULL, fun) {
  f <- H5File$new(path, mode = "r")
  on.exit(f$close_all())
  g <- f[[key]]
  if (h5_is_dataset(g)) {  # dense: hdf5r 는 차원을 뒤집어 보여 준다 → R 에서 유전자 × 세포
    n <- g$dims[2]
    r <- rows %||% c(0, n)
    for (i in seq(r[1], r[2] - 1, by = chunk)) {
      j <- min(i + chunk, r[2])
      a <- i + 1
      fun(i, j, Matrix(g[, a:j], sparse = TRUE))
    }
    return(invisible())
  }
  enc <- h5_attr(g, "encoding-type", "")
  if (enc != "csr_matrix") stop(key, ": ", enc, " (csr 만 지원, csc 면 변환 필요)")
  shape <- as.numeric(h5_attr(g, "shape"))
  indptr <- as.numeric(g[["indptr"]]$read())
  dd <- g[["data"]]
  di <- g[["indices"]]
  r <- rows %||% c(0, shape[1])
  for (i in seq(r[1], r[2] - 1, by = chunk)) {
    j <- min(i + chunk, r[2])
    a <- indptr[i + 1] + 1  # 1-기반 시작
    b <- indptr[j + 1]      # 1-기반 끝 (포함)
    if (b >= a) {
      x <- as.numeric(dd[a:b])
      ind <- as.integer(di[a:b])
    } else {
      x <- numeric(0)
      ind <- integer(0)
    }
    # CSR (세포 × 유전자) 의 전치 = CSC (유전자 × 세포): 같은 배열을 그대로 쓴다
    Mt <- new("dgCMatrix", i = ind, p = as.integer(indptr[(i + 1):(j + 1)] - indptr[i + 1]),
              x = x, Dim = as.integer(c(shape[2], j - i)))
    fun(i, j, Mt)
  }
  invisible()
}

# ---------------------------------------------------------------------------------------
# 쓰기 (anndata 0.10+ 이 읽을 수 있는 최소 구조). toy 데이터 전용.
# ---------------------------------------------------------------------------------------
.vlen_str <- function() H5T_STRING$new(size = Inf)$set_cset(h5const$H5T_CSET_UTF8)

# 문자열 속성은 스칼라로 (h5py/anndata 가 길이 1 배열 속성은 못 읽는다)
.attr_str <- function(obj, name, value) {
  obj$create_attr(name, robj = value, dtype = .vlen_str(), space = H5S$new("scalar"))
}

.set_enc <- function(obj, type, version) {
  .attr_str(obj, "encoding-type", type)
  .attr_str(obj, "encoding-version", version)
}

.write_str_array <- function(g, name, x) {
  ds <- g$create_dataset(name, robj = as.character(x), dtype = .vlen_str(), chunk_dims = NULL)
  .set_enc(ds, "string-array", "0.2.0")
}

.write_array <- function(g, name, x) {
  ds <- g$create_dataset(name, robj = x, chunk_dims = NULL)
  .set_enc(ds, "array", "0.2.0")
}

.write_csr <- function(g, name, X) {  # X: 세포 × 유전자. CSR = t(X) 의 CSC
  Xt <- as(t(X), "CsparseMatrix")
  h <- g$create_group(name)
  .set_enc(h, "csr_matrix", "0.1.0")
  h5attr(h, "shape") <- as.integer(dim(X))
  h$create_dataset("data", robj = as.numeric(Xt@x), dtype = h5types$H5T_NATIVE_FLOAT, chunk_dims = NULL)
  h$create_dataset("indices", robj = as.integer(Xt@i), chunk_dims = NULL)
  h$create_dataset("indptr", robj = as.integer(Xt@p), chunk_dims = NULL)
}

.write_df <- function(g, name, df, index) {
  h <- g$create_group(name)
  .set_enc(h, "dataframe", "0.2.0")
  .attr_str(h, "_index", "_index")
  .write_str_array(h, "_index", index)
  if (ncol(df)) {
    h5attr(h, "column-order") <- names(df)  # 문자열 배열 속성
  } else {
    h5attr(h, "column-order") <- numeric(0)
  }
  for (c in names(df)) {
    v <- df[[c]]
    if (is.character(v)) v <- factor(v)
    if (is.factor(v)) {
      cg <- h$create_group(c)
      .set_enc(cg, "categorical", "0.2.0")
      cg$create_attr("ordered", robj = FALSE, space = H5S$new("scalar"))
      .write_array(cg, "codes", as.integer(v) - 1L)
      .write_str_array(cg, "categories", levels(v))
    } else {
      .write_array(h, c, v)
    }
  }
}

write_h5ad <- function(path, X, obs, var_names, layers = list()) {
  if (file.exists(path)) file.remove(path)
  f <- H5File$new(path, mode = "w")
  on.exit(f$close_all())
  .set_enc(f, "anndata", "0.1.0")
  .write_csr(f, "X", X)
  .write_df(f, "obs", obs, rownames(obs))
  .write_df(f, "var", data.frame(row.names = var_names), var_names)
  lg <- f$create_group("layers")
  .set_enc(lg, "dict", "0.1.0")
  for (k in names(layers)) .write_csr(lg, k, layers[[k]])
  for (k in c("obsm", "varm", "obsp", "varp", "uns")) .set_enc(f$create_group(k), "dict", "0.1.0")
  invisible(path)
}
