# 공통 모듈 불러오기. 모든 스크립트 맨 위 두 줄:
#   HERE <- local({ f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); if (length(f)) dirname(normalizePath(f[1])) else getwd() })
#   source(file.path(HERE, "hack", "init.R"))
# HERE = 2026hack/ (스크립트가 있는 폴더). 패키지: hdf5r, Matrix (+ 04 의 rf 는 ranger, 03 의 manifest 는 jsonlite)
if (!exists("HERE")) HERE <- getwd()
suppressPackageStartupMessages({
  library(hdf5r)
  library(Matrix)
})
options(width = 200, warn = 1, stringsAsFactors = FALSE)
for (.f in c("config.R", "args.R", "labels.R", "metrics.R", "h5.R", "data.R")) source(file.path(HERE, "hack", .f))
rm(.f)
