# 파일 위치 규칙. 스크립트끼리는 이 함수들로만 산출물을 주고받는다. 표는 모두 .rds (data.frame, rownames = Donor ID).
#
# PROC/<region>/obs_summary.txt         01  h5ad 구조 + obs 컬럼 요약
# PROC/<region>/donors.rds              01  도너당 1행: 공변량 + 타깃(정답 csv 병합) + 세포 수
# PROC/<region>/counts_<level>.rds      01  도너 × 세포타입 세포 수
# PROC/<region>/pb_<level>.rds          02  pseudobulk UMI 합 list(sums = 그룹 × 유전자 dgCMatrix, groups, genes)
# FEAT/<name>/<region>.rds              03  도너 × feature
# OUT/                                  04  지표·예측

region_dir <- function(region) {
  d <- file.path(PROC, region)
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  d
}

donors_path <- function(region) file.path(PROC, region, "donors.rds")
counts_path <- function(region, level) file.path(PROC, region, sprintf("counts_%s.rds", level))
pb_path <- function(region, level) file.path(PROC, region, sprintf("pb_%s.rds", level))

feat_path <- function(name, region) {
  d <- file.path(FEAT, name)
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  file.path(d, sprintf("%s.rds", region))
}

save_rds <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  saveRDS(x, path)
}

# → list(sums = 그룹 × 유전자 dgCMatrix, groups = data.frame(donor, celltype, n_cells), genes)
load_pb <- function(region, level) readRDS(pb_path(region, level))

regions_of <- function(split, toy = FALSE) {
  r <- names(REGIONS)
  r[vapply(REGIONS, function(v) v$split == split, logical(1)) & startsWith(r, "toy") == toy]
}
