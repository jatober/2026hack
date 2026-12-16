# 2026hack — SEA-AD DREAM: snRNA-seq 만 보고 알츠하이머 병리 맞히기

[SEA-AD DREAM Challenge](https://dreamchallenges.org/sea-ad-dream-challenge-predicting-alzheimers-pathology-from-snrna-seq-data/)
(Synapse `syn66496696`). 챌린지는 2025-11 에 끝났고, 데이터와 val/test 정답이 공개 S3 에 풀려 있어
리더보드(val=STG)·최종(test=ITG) 점수를 직접 계산할 수 있다. 위키 전문: `docs/challenge_wiki.md`.

**코드는 이 저장소, 실행은 서버.** 로컬(Mac)은 스크립트 편집만 하고 push → 서버에서 pull 해서 SLURM 으로 돌린다.
**모든 스크립트는 R** (`Rscript`). 패키지: hdf5r, Matrix, ranger, jsonlite (`environment.yml`).

## 과제

| | 예측 대상 (도너 단위) | 주 지표 | 동점 처리 |
|---|---|---|---|
| Goal 1 | 순서형 병기 ADNC, Braak, Thal, CERAD | **ADNC QWK** | Braak → Thal → CERAD |
| Goal 2 | 회백질 % 양성 면적 6e10(Aβ), AT8(pTau), NeuN, GFAP | **6e10·AT8 CCC 평균** | NeuN → GFAP |

보너스(채점 안 함): LATE, Lewy body, aSyn, pTDP43. 제출 형식은 `docs/challenge_wiki.md` 의 Evaluation 절.

## 데이터 (공개 S3, ~95GB)

| 영역 | 파일 | split | 크기 | 정답 |
|---|---|---|---|---|
| MTG (중측두회 BA21) | `SEAAD_MTG_RNAseq_DREAM.2025-07-15.h5ad` | train | 32GB | obs |
| A9 (전전두엽 BA9) | `SEAAD_A9_RNAseq_DREAM.2025-07-15.h5ad` | train | 35GB | obs |
| STG (상측두회) | `SEAAD_STG_RNAseq_DREAM.2025-09-24.h5ad` | val | 16GB | `validation.csv` (43 도너, NeuN 전부 결측) |
| ITG (하측두회) | `SEAAD_ITG_RNAseq_DREAM.2025-10-15.h5ad` | test | 11GB | `test.csv` (43 도너) |

- train 84 도너 × 2 영역. val/test 도너 ID(D363, D672 …)가 train 과 겹치는지는 `01_donors.R` 마지막 표로 확인 — **겹치면 누수**.
- `X` = log CP10k, `layers/UMIs` = raw count, 36,601 유전자. 세포타입 `Class`(3) / `Subclass`(24) / `supertype`(139).

## 파이프라인

h5ad 가 수십 GB 라 **02 에서 한 번만 스트리밍해 도너×세포타입 pseudobulk 로 줄이고**, 이후 단계는 작은 파일만 쓴다.

```
2026hack/
├── hack/                 공통 모듈 (모든 스크립트가 hack/init.R 하나로 불러옴, 경로는 config.R 에서만)
│   ├── init.R            패키지 + 아래 모듈 source
│   ├── config.R          SEAAD_ROOT, 영역 목록, obs 컬럼 이름
│   ├── args.R            명령줄 옵션 (--key value, --flag, -h)
│   ├── labels.R          순서형 등급 목록, 정량 컬럼, 제출 컬럼 이름
│   ├── metrics.R         QWK·CCC 등 공식 지표 재현 (sklearn 과 같은 값 확인)
│   ├── h5.R              hdf5r 로 obs 읽기, CSR 행 블록 스트리밍, toy 용 h5ad 쓰기
│   └── data.R            산출물 파일 위치 규칙 (.rds)
├── 00_download.R         데이터 받기 (aria2c 16 구간 병렬, 없으면 curl)
├── 01_donors.R           obs → 도너 표(공변량+타깃) + 도너×세포타입 세포 수 + 누수 확인
├── 02_pseudobulk.R       UMI 를 도너×세포타입별 합 (스트리밍)
├── 03_features.R         구성비 CLR / 세포타입별 pseudobulk PCA / bulk / 공변량 (train 에서만 fit)
├── 04_train.R            도너 GroupKFold CV → val(STG)·test(ITG) 점수 + 제출 csv (ridge | rf)
├── 99_toy_data.R         가짜 h5ad (전체 파이프라인 연습)
├── slurm/run.sh          아무 단계나 sbatch 로
├── environment.yml
├── HACKLOG.md            결과 숫자 기록
└── docs/challenge_wiki.md
```

작업 폴더 `$SEAAD_ROOT` (기본 `./work`, git 미추적): `raw/` → `proc/<region>/` → `feat/<set>/` → `out/`. 중간 산출물은 `.rds`.
각 스크립트 옵션은 `Rscript <스크립트> -h`.

## 서버에서 시작

```bash
git clone https://github.com/jatober/2026hack.git && cd 2026hack
conda env create -f environment.yml && conda activate seaad
export SEAAD_ROOT=/BiO/Research/<프로젝트>/seaad        # 데이터 둘 곳 (~95GB + 산출물 수 GB)
# slurm/run.sh 의 "한 번만 고치기" 두 줄(conda activate, SEAAD_ROOT)도 같은 값으로

# 1) 다운로드 (가장 먼저, 수 시간). 노드에서 외부망이 막혀 있으면 로그인 노드에서 nohup 으로
nohup Rscript 00_download.R > logs/download.log 2>&1 &

# 2) 기다리는 동안 toy 로 한 바퀴 (1분)
export SEAAD_ROOT=$PWD/work_toy
Rscript 99_toy_data.R
Rscript 01_donors.R --region toy_tr,toy_va,toy_te
Rscript 02_pseudobulk.R --region toy_tr,toy_va,toy_te --level Subclass,supertype --chunk 5000
Rscript 03_features.R --toy --n-pc 5
Rscript 04_train.R --toy --model ridge,rf          # val/test ADNC QWK 0.5~0.9 이면 정상
export SEAAD_ROOT=/BiO/Research/<프로젝트>/seaad

# 3) 실제 데이터 (파일이 받아진 영역부터; itg 가 제일 먼저 끝난다)
sbatch -J donors -c 4 --mem=64G slurm/run.sh Rscript 01_donors.R --region mtg,a9,stg,itg
for r in itg stg mtg a9; do
  sbatch -J pb_$r -c 4 --mem=48G slurm/run.sh Rscript 02_pseudobulk.R --region $r --level Subclass,supertype --chunk 200000
done
# 02 가 다 끝나면
sbatch -J feat  -c 8  --mem=32G slurm/run.sh Rscript 03_features.R
sbatch -J train -c 16 --mem=16G slurm/run.sh Rscript 04_train.R --model ridge,rf
```

결과: `$SEAAD_ROOT/out/metrics.csv` (누적), `$SEAAD_ROOT/out/pred/<tag>/{stg,itg}.csv` (제출 형식).
숫자는 `HACKLOG.md` 에 옮겨 적고 push.

## 다음에 해볼 것

1. **기준선 표** — `--feats` 조합(comp / pb / bulk / cov) × `--model ridge,rf` × `--train mtg | mtg,a9`.
   STG·ITG 는 측두엽이라 MTG 만으로 학습한 쪽이 나을 수 있다.
2. **supertype 수준** — `03_features.R --level supertype` (139 타입, 세포 적은 타입은 결측 처리됨).
3. **취약 세포 신호** — SEA-AD 논문(Gabitto 2024)의 초기 소실 타입(Sst+ 억제성, L2/3 IT 일부)과
   미세아교·성상세포 반응 유전자를 직접 feature 로.
4. **순서형 전용 모델** — 현재는 회귀 + QWK 절단점. ordinal logistic, 타깃 간 공동 학습(ADNC 는 Thal·Braak·CERAD 로 정해짐).
5. Docker 제출 형식(`/input/data.h5ad` → `/output/predictions.csv`)으로 묶기 — 단일 영역 h5ad 하나만 입력으로 받는다는 점에 맞춰야 함.

## 주의

- 같은 도너가 MTG·A9 두 번 나오므로 CV 는 **도너 단위 GroupKFold** (04 가 처리).
- 변환(유전자 선택·PCA·구성비 타입 목록)은 train 영역에서만 맞춘다 — val/test 정보 누수 금지.
- 정량 타깃(6e10·AT8)은 영역마다 다르고 오른쪽 꼬리가 길다 → 기본 `--ylog 1`.
- `zsh` 에서 `cp`/`rm` 이 `-i` alias 면 비대화형 실행이 멈춤 → `command rm`.
- 데이터 사용: Allen Institute Terms of Use, 인용 정책 (`docs/challenge_wiki.md` Challenge Rules 절).
