### 0. 데이터 다운로드 (공개 S3, 로그인 불필요) — 서버에서 가장 먼저
# 목적: SEA-AD DREAM h5ad 4개(~95GB) + val/test 정답 csv 를 RAW_DIR 로 받는다.
# 실행: 오래 걸리므로(수 시간) 로그인 노드에서 통째로 백그라운드로
#         nohup Rscript Script/0.Download.R > logs/download.log 2>&1 &
#       RStudio 에서는 "1. 정답 csv" 섹션만 돌려도 됨.
# S3 는 연결당 속도가 낮다(국내 측정 0.3~4MB/s). aria2c 가 있으면 파일당 16 구간 병렬, 없으면 curl.
# 이어받기 지원이라 끊기면 다시 실행. 진행 확인: 맨 아래 RStudio 섹션.

source("Script/config.R")

## ---- 설정 ----------------------------------------------------
GET_FILES <- c("itg", "stg", "mtg", "a9")      # 받을 h5ad (작은 것부터: itg 11GB → a9 35GB)

BASE_URL <- "https://sea-ad-single-cell-profiling.s3.amazonaws.com/DREAM"
BIG <- c(
  itg = "SEAAD_ITG_RNAseq_DREAM.2025-10-15.h5ad",   # test   11GB  (ITG, 하측두회)
  stg = "SEAAD_STG_RNAseq_DREAM.2025-09-24.h5ad",   # valid  16GB  (STG, 상측두회)
  mtg = "SEAAD_MTG_RNAseq_DREAM.2025-07-15.h5ad",   # train  32GB  (MTG, 중측두회)
  a9  = "SEAAD_A9_RNAseq_DREAM.2025-07-15.h5ad"     # train  35GB  (PFC, Brodmann 9)
)
SMALL <- c("validation.csv", "test.csv")            # 검증(STG)·테스트(ITG) 정답
LOG_DIR <- file.path(RAW_DIR, "logs")
dir.create(LOG_DIR, showWarnings = FALSE, recursive = TRUE)


################################################################################
## 함수
################################################################################
remote_size <- function(f) {
  h <- system2("curl", c("-sI", shQuote(file.path(BASE_URL, f))), stdout = TRUE)
  l <- grep("^content-length:", h, ignore.case = TRUE, value = TRUE)
  if (length(l) == 0) return(NA_real_)
  as.numeric(trimws(sub("^[^:]*:", "", l[length(l)])))
}

local_size <- function(f) {
  s <- file.size(file.path(RAW_DIR, f))
  if (is.na(s)) 0 else s
}

is_done <- function(f) {
  want <- remote_size(f)
  !is.na(want) && local_size(f) == want && !file.exists(file.path(RAW_DIR, paste0(f, ".aria2")))
}

# 다운로드 셸 명령 (aria2c 우선)
dl_cmd <- function(f) {
  url <- shQuote(file.path(BASE_URL, f))
  if (nzchar(Sys.which("aria2c"))) {
    paste("aria2c -c -x 16 -s 16 -k 64M --max-tries=0 --retry-wait=10 --summary-interval=300",
          "--console-log-level=warn -d", shQuote(RAW_DIR), "-o", shQuote(f), url)
  } else {
    paste("curl -fL --retry 50 --retry-delay 10 --retry-all-errors -C - -sS -o", shQuote(file.path(RAW_DIR, f)), url)
  }
}

status <- function(files) {
  data.frame(file = files,
             local_GB = round(sapply(files, local_size) / 1e9, 2),
             remote_GB = round(sapply(files, remote_size) / 1e9, 2),
             row.names = NULL)
}


################################################################################
## 1. 정답 csv (몇 KB)
################################################################################
for (f in SMALL) {
  if (is_done(f)) { message("[skip] ", f); next }
  message("[get ] ", f)
  system(dl_cmd(f))
}
print(status(SMALL))


################################################################################
## 2. h5ad 4개 — 동시에 받고 다 끝날 때까지 기다림 (파일별 로그: raw/logs/dl_<region>.log)
################################################################################
todo <- GET_FILES[!sapply(BIG[GET_FILES], is_done)]
message("받을 파일: ", paste(todo, collapse = ", "), "  ", format(Sys.time(), "%H:%M"))

if (length(todo) > 0) {
  cmds <- sprintf("( %s ) > %s 2>&1 &", sapply(BIG[todo], dl_cmd), shQuote(file.path(LOG_DIR, paste0("dl_", todo, ".log"))))
  system(paste(c(cmds, "wait"), collapse = "\n"))
}

st <- status(BIG[GET_FILES])
print(st)
message("[done] ", format(Sys.time()), "  완료 ", sum(st$local_GB == st$remote_GB), " / ", nrow(st))


###Rstudio — 진행 확인 (다른 세션에서 다운로드 도는 중일 때)
# print(status(BIG))
# system(paste("tail -n 2", file.path(LOG_DIR, "dl_*.log")))
