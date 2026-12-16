# CLAUDE.md

SEA-AD DREAM 챌린지(snRNA-seq → AD 병리 예측) 해커톤 코드. 과제·데이터·실행 순서는 `README.md`, 결과 숫자는 `HACKLOG.md`.

## 작업 방식

- **이 저장소는 스크립트만.** 데이터(`work/`, `*.h5ad`)는 커밋하지 않는다. 로컬 Mac 에는 데이터를 받지 않는다.
- 실행은 서버: Claude 가 로컬에서 고치고 `git push` → 사용자가 서버에서 `git pull` 후 `sbatch slurm/run.sh ...`.
  그래서 Claude 는 실제 데이터 결과를 직접 볼 수 없다. 사용자가 붙여 준 로그/숫자로 판단한다.
- **모든 스크립트는 R, 섹션 단위 인터랙티브(RStudio) 스타일.** Python·CLI 인자 파서(optparse 류)를 만들지 않는다.
  사용자의 다른 저장소(`~/Documents/Github/Lung_singlecell`, `CRC_organotropism`, `bioinfoRutils`) 스타일을 따른다:
  `library()` → `source("Script/Function/utils.R")` → `## ---- 설정 ----` 대문자 상수 (경로 포함) → 함수 → `##Run` → `###Rstudio` 확인 섹션.
  sbatch 용으로 1 만 첫 인자(영역 목록)를 받는다.
- **예측(4·5)은 유전자 발현 행렬에서 나온 feature 만** — 공변량(나이·성별·APOE·PMI)·세포 구성비는 안 쓴다 (사용자 요청). 3 회귀의 공변량 보정은 분석용이라 유지.
- **목표는 Aβ(6e10) 회귀 하나** (각 스크립트의 `TARGET`). 다른 병리(AT8·NeuN·GFAP·병기)는 회귀·예측하지 않는다.
- 분석 축은 **기전별 발현 → 6e10 회귀**. 기전·유전자 세트는 `Script/Function/mechanism_genes.R` 한 곳, Obsidian `PROJECTS/HACK_2026/Mechanism/` 노트와 id 를 맞춘다.
- **push 는 `claude` 브랜치로** (main 직접 push 금지).
<<<<<<< HEAD
- **config.R 을 만들지 않는다** (사용자 요청). 경로·설정은 각 스크립트 맨 위 설정 블록에 직접. 서버 데이터는 `1.Prep.R` 의 `DATA_DIR` (`/BiO2/Store/Dream-challenge/data`), 산출물은 각 스크립트의 `OUT_DIR` (`out/`).
- 코드를 고친 뒤에는 로컬에서 toy 데이터(`Sys.setenv(SEAAD_DATA = "work_toy/raw", SEAAD_OUT = "work_toy/out")` 후 99 → 1 → 5 `source()`, README 의 toy 블록)로 확인하고 push 한다.
=======
- **config.R 을 만들지 않는다** (사용자 요청). 경로·설정은 각 스크립트 맨 위 설정 블록에 직접. 서버 데이터는 `1.Prep.R` 의 `DATA_DIR` (`/BiO2/Store/Dream-challenge`), 미리 만든 MTG pseudobulk 는 `PB_DIR`/`PB_SUB`/`PB_ALL` (`/BiO2/Research/Dream-challenge/hklee/01_MTG/`), 산출물은 각 스크립트의 `OUT_DIR` (`out/`).
- 코드를 고친 뒤에는 로컬에서 toy 데이터(`Sys.setenv(SEAAD_DATA = "work_toy/raw", SEAAD_OUT = "work_toy/out", SEAAD_PB = "work_toy/pb")` 후 99 → 1 → 5 `source()`, README 의 toy 블록)로 확인하고 push 한다.
>>>>>>> origin/claude
  로컬 R 패키지: hdf5r, Matrix, data.table, ggplot2, MASS (로컬 R 4.3 은 `R_LIBS_USER=~/Library/R/4.3/library` 에 Matrix 1.6-5 바이너리, fastSave 없음 → base saveRDS).
- 공용 함수는 `Script/Function/` (`utils.R` 의 `out_file()` 이 산출물 경로).
  표는 `Fread`/`Fwrite` tsv (V1 = rownames), 객체는 `save_rds`/`read_rds` (fastSave pigz).

## 지켜야 할 것

- h5ad 는 30GB+ → 절대 통째로 메모리에 올리지 않는다. `Script/Function/h5ad_stream.R` 의 `for_rows` 로 스트리밍.
- val(STG)/test(ITG) 정답은 **평가에만** 쓴다. feature 변환·모델 선택은 train(MTG, A9) CV 기준.
- CV 는 도너 단위 GroupKFold. 회귀는 영역별로 (MTG·A9 같은 도너 중복).
- 결과를 얻으면 `HACKLOG.md` 에 날짜·명령·숫자를 적는다.
