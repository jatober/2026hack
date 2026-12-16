# SEA-AD DREAM challenge 데이터 다운로드 (공개 S3, 로그인 불필요). 서버에서 가장 먼저 백그라운드로 띄운다.
#   Rscript 00_download.R                     # 전부 (~95GB) → $SEAAD_ROOT/raw
#   Rscript 00_download.R --what small        # 정답 csv 만 (val/test)
#   Rscript 00_download.R --what itg          # 파일 하나만 (itg|stg|mtg|a9)
#   nohup Rscript 00_download.R > logs/download.log 2>&1 &
# S3 는 연결당 속도가 낮다(국내 측정 0.3~4MB/s). aria2c 가 있으면 파일당 16 구간 병렬, 없으면 파일별 curl 병렬.
# 이어받기 지원이라 끊기면 같은 명령을 다시 실행. 진행: ls -la $SEAAD_ROOT/raw
HERE <- local({ f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); if (length(f)) dirname(normalizePath(f[1])) else getwd() })
source(file.path(HERE, "hack", "config.R"))
source(file.path(HERE, "hack", "args.R"))

a <- parse_args(list(what = "all"))
BASE <- "https://sea-ad-single-cell-profiling.s3.amazonaws.com/DREAM"
dir.create(file.path(RAW, "logs"), recursive = TRUE, showWarnings = FALSE)

BIG <- c(
  itg = "SEAAD_ITG_RNAseq_DREAM.2025-10-15.h5ad",  # test   11GB  (ITG, 하측두회)
  stg = "SEAAD_STG_RNAseq_DREAM.2025-09-24.h5ad",  # valid  16GB  (STG, 상측두회)
  mtg = "SEAAD_MTG_RNAseq_DREAM.2025-07-15.h5ad",  # train  32GB  (MTG, 중측두회)
  a9 = "SEAAD_A9_RNAseq_DREAM.2025-07-15.h5ad"     # train  35GB  (PFC, Brodmann 9)
)
SMALL <- c("validation.csv", "test.csv")           # 검증(STG)·테스트(ITG) 정답
HAS_ARIA <- nzchar(Sys.which("aria2c"))
now <- function() format(Sys.time(), "%H:%M:%S")

remote_size <- function(f) {
  h <- system2("curl", c("-sI", shQuote(file.path(BASE, f))), stdout = TRUE)
  l <- grep("^content-length:", h, ignore.case = TRUE, value = TRUE)
  if (!length(l)) return(NA_real_)
  as.numeric(trimws(sub("^[^:]*:", "", l[length(l)])))
}
local_size <- function(f) { s <- file.size(file.path(RAW, f)); if (is.na(s)) 0 else s }

# 받을 명령 (셸 문자열). 이미 다 받았으면 NULL
get_cmd <- function(f) {
  want <- remote_size(f)
  have <- local_size(f)
  if (!is.na(want) && have == want && !file.exists(file.path(RAW, paste0(f, ".aria2")))) {
    cat("[skip]", f, "\n")
    return(NULL)
  }
  cat(sprintf("[get ] %s (%s / %s bytes) %s\n", f, fmt_n(have), fmt_n(want), now()))
  url <- shQuote(file.path(BASE, f))
  if (HAS_ARIA) {
    sprintf("aria2c -c -x 16 -s 16 -k 64M --max-tries=0 --retry-wait=10 --summary-interval=300 --console-log-level=warn -d %s -o %s %s",
            shQuote(RAW), shQuote(f), url)
  } else {
    sprintf("curl -fL --retry 50 --retry-delay 10 --retry-all-errors -C - -sS -o %s %s", shQuote(file.path(RAW, f)), url)
  }
}

check <- function(f) {
  want <- remote_size(f)
  have <- local_size(f)
  ok <- !is.na(want) && have == want
  cat(if (ok) sprintf("[ok  ] %s %s\n", f, now()) else sprintf("[FAIL] %s size %s != %s\n", f, fmt_n(have), fmt_n(want)))
  ok
}

for (f in SMALL) {
  cmd <- get_cmd(f)
  if (!is.null(cmd)) system(cmd)
  check(f)
}
if (a$what == "small") quit(status = 0)
if (a$what != "all") {
  if (!a$what %in% names(BIG)) stop("--what 는 all|small|", paste(names(BIG), collapse = "|"))
  cmd <- get_cmd(BIG[[a$what]])
  if (!is.null(cmd)) system(cmd)
  quit(status = if (check(BIG[[a$what]])) 0 else 1)
}

# 네 파일 동시에 (각자 로그 파일), 다 끝날 때까지 기다림
cmds <- lapply(names(BIG), function(k) {
  cmd <- get_cmd(BIG[[k]])
  if (is.null(cmd)) return(NULL)
  sprintf("( %s ) > %s 2>&1", cmd, shQuote(file.path(RAW, "logs", sprintf("dl_%s.log", k))))
})
cmds <- unlist(cmds)
if (length(cmds)) system(paste(paste(paste0(cmds, " &"), collapse = "\n"), "wait", sep = "\n"))
ok <- vapply(BIG, check, logical(1))
cat("[done]", format(Sys.time()), "ok =", sum(ok), "/", length(ok), "\n")
print(file.info(list.files(RAW, full.names = TRUE))[, c("size", "mtime")])
quit(status = if (all(ok)) 0 else 1)
