# 2026hack — SEA-AD DREAM: snRNA-seq 만 보고 알츠하이머 병리 맞히기

[SEA-AD DREAM Challenge](https://dreamchallenges.org/sea-ad-dream-challenge-predicting-alzheimers-pathology-from-snrna-seq-data/)
(Synapse `syn66496696`). 챌린지는 2025-11 에 끝났고, 데이터와 val/test 정답이 공개 S3 에 풀려 있어
리더보드(val=STG)·최종(test=ITG) 점수를 직접 계산할 수 있다. 위키 전문: `docs/challenge_wiki.md`.

**코드는 이 저장소, 실행은 서버.** 로컬(Mac)은 스크립트 편집만 하고 push → 서버에서 pull 해서 SLURM 으로 돌린다.
**모든 스크립트는 R** (섹션 단위 인터랙티브). 패키지: hdf5r, Matrix, data.table, ggplot2, MASS (+ 있으면 fastSave) — `environment.yml`.

## 이 저장소의 목표: **Aβ(6e10) 회귀 하나**

챌린지 타깃 중 회백질 6e10 % 양성 면적(Aβ 플라크)만 본다. 타깃은 각 스크립트 설정의 `TARGET <- "6e10"`.
3(회귀)·4(예측)·5(MTG ridge) 모두 이 하나만 회귀·예측·평가한다 (지표: CCC, 원 단위 %).
1(준비)은 타깃과 무관하게 모든 정답 컬럼을 도너 표에 남긴다.

## 챌린지 과제 (참고)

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

- train 84 도너 × 2 영역. val/test 도너 ID 가 train 과 겹치는지는 `Script/1.Prep.R` 마지막 표로 확인 — **겹치면 누수**.
- `X` = log CP10k, `layers/UMIs` = raw count, 36,601 유전자. 세포타입 `Class`(3) / `Subclass`(24) / `supertype`(139).

## 파이프라인 — 기전별 발현 → Aβ(6e10) 회귀

모든 스크립트는 **R, 섹션 단위 인터랙티브 실행**(RStudio). `2026hack.Rproj` 를 열고 각 스크립트 맨 위 `## ---- 설정 ----` 만 바꿔 가며 돌린다.
AD 기전을 14개로 나눠(논문 정리는 Obsidian `PROJECTS/HACK_2026/Mechanism/`, 근거 논문 17편 종합은 `HK_07b_Mechanism_Papers`) 기전마다 **세포타입 × 유전자 세트**를 정하고,
그 발현이 6e10 와 어떻게 연결되는지 회귀로 본다 (가설 타깃 열에 6e10 이 없는 기전은 음성 대조 역할). 마지막에 기전 점수만으로 val/test 6e10 을 예측해 본다.

| id | 기전 | 세포타입 | 가설상 타깃 |
|---|---|---|---|
| M01_Abeta | Aβ 생성·처리 (APP, BACE1, PSEN1, APH1B … / ADAM10, ADAM17, SORL1↓) | 흥분성 뉴런 | 6e10, Thal, CERAD |
| M02_Microglia | 미세아교 반응 DAM·GWAS (TREM2, APOE, CD68, MS4A4A, SPI1 … / P2RY12↓) | Microglia-PVM | 6e10, CERAD |
| M03_Astrocyte | 성상세포 반응 (GFAP, CHI3L1, SERPINA3, HSPB1 … / SLC1A2, KCNJ10, APOE↓) | Astrocyte | GFAP |
| M04_Complement | 보체·염증 (C1Q*, C3, ITGAM, HLA-DRA …) | 미세아교 + 성상 | 6e10, AT8, NeuN |
| M05_Tau | Tau 인산화 kinase / PP2A↓ | 흥분성 뉴런 | AT8, Braak |
| M06_Synapse | 인지 연관 시냅스 (NPTX2, VGF, BDNF, RPH3A … ↓) | 뉴런 전체 | AT8, NeuN, Braak |
| M07_Vulnerable | 취약 뉴런 소실 — **구성비** CLR (Sst, Sncg, L2/3 IT, L5 IT ↓ / 미세아교·성상 ↑) | — | NeuN, AT8, ADNC |
| M08_Myelin | 수초 ↓ · DOL(SERPINA3, C4B, KLK6) ↑ | Oligodendrocyte | 6e10, AT8 |
| M09_Vascular | 혈관·BBB (CLDN5, ABCB1 ↓ / FLT1 ↑) | Endothelial, VLMC | 6e10, Thal |
| M10_Stress | 단백질 항상성 스트레스 ↑ (HSP, ATF4, SQSTM1 …) | 흥분성 뉴런 | AT8, Braak |
| M11_LDAM | 지질 방울 미세아교 (ACSL1, PLIN2 …) | Microglia-PVM | 6e10, AT8 |
| M12_OXPHOS | 뉴런 OXPHOS ↓ (부호는 β 로 판단) | 뉴런 전체 | AT8, Braak |
| M13_OPC | OPC 재수초화 (OLIG1/2, SOX10 …) | OPC | 6e10, Thal |
| M14_SynapseCore | 핵심 시냅스 (SNAP25, SYT1 …, 논문마다 방향이 달라 부호는 β 로 판단) | 뉴런 전체 | AT8, NeuN, Braak |

유전자 목록의 정본: `Script/Function/mechanism_genes.R` (노트와 같은 id).

```
2026hack/Script/
├── Function/
│   ├── utils.R           out_file, Fread/Fwrite, save_rds/read_rds, ccc, z, pseudobulk → log2CPM / 구성비 CLR
│   ├── h5ad_stream.R     h5ad 읽기 (hdf5r): obs_columns, read_obs, read_var_names, for_rows (행 블록 스트리밍)
│   └── mechanism_genes.R 기전 14개: 세포타입, up/down 유전자, 가설 타깃, 근거 논문
<<<<<<< HEAD
├── 0.Inspect_obs.R       실제 h5ad 하나의 구조·obs 를 화면으로 확인 (행렬은 안 읽음, 출력 파일 없음)
├── 1.Prep.R              h5ad 스트리밍 → out/<region>/donors.tsv (공변량 cov_* + y_*) + pb.rds (도너 × Subclass UMI 합)
=======
├── 1.Prep.R              obs → out/<region>/donors.tsv (공변량 cov_* + y_*) + pb.rds (도너 × Subclass UMI 합; 미리 만든 pseudobulk h5ad 가 있으면 읽고, 없으면 h5ad 스트리밍)
>>>>>>> origin/claude
├── 2.Mechanism.R         기전 세포타입 log2CPM → train z → 부호 평균 = out/<region>/mech_score.tsv, mech_gene.tsv
├── 3.Regression.R        6e10 ~ A 기전별 / B 유전자별 / C 동시 + D 영역 간 재현 → out/3_Regression/
├── 4.Predict.R           기전 점수 ridge (발현만, 공변량·구성비 X) → val(STG)·test(ITG) 6e10 CCC → out/4_Predict/metrics.tsv
├── 5.MTG_6e10.R          MTG 만, 발현만: 블록(전체·Subclass별 pseudobulk) ridge + stacking, 도너 CV CCC → out/5_MTG_6e10/
└── 99.Toy_data.R         로컬 연습용 가짜 h5ad (work_toy/)
```

config 파일 없음 — 경로·설정은 **각 스크립트 맨 위 `## ---- 설정 ----`** 에 직접 쓴다.
<<<<<<< HEAD
데이터 경로와 h5ad 파일 이름은 `1.Prep.R` 맨 위 (`DATA_DIR <- "/BiO2/Store/Dream-challenge/data"`, `H5AD`, `TRUTH`), 산출물은 모든 스크립트의 `OUT_DIR` (기본 `2026hack/out/`).
=======
미리 만든 pseudobulk (MTG, hklee): `PB_DIR <- "/BiO2/Research/Dream-challenge/hklee"` 아래
`01_MTG/02_pseudobulk_donor_subclass.h5ad` (도너×Subclass 2,005 × 36,601 → `pb$sums`) 와 `01_MTG/02_pseudobulk_donor_all.h5ad` (도너 84 × 36,601 → `pb$all`, 5 의 ALL 블록).
행렬은 `layers/UMIs` → `layers/counts` → `X` 순서로 찾고 raw count 합이어야 한다 (비정수가 많으면 경고). obs 컬럼 이름이 다르면 `PB_*_COLS` 에 추가.
데이터 경로와 h5ad 파일 이름은 `1.Prep.R` 맨 위 (`DATA_DIR <- "/BiO2/Store/Dream-challenge"`, `H5AD`, `TRUTH`), 산출물은 모든 스크립트의 `OUT_DIR` (기본 `2026hack/out/`).
>>>>>>> origin/claude

### 회귀 설계 (`3.Regression.R`)
- 영역(MTG, A9, STG, ITG)마다 **따로** 회귀 — 같은 도너가 MTG·A9 에 두 번 나오므로 합치지 않는다.
- `y ~ x + 나이 + 성별 + APOE4 개수 + PMI`, x·y 모두 영역 안에서 z → **표준화 β** 로 기전·타깃·영역 비교.
  정량 타깃은 log1p. 순서형은 기본 정수 코드 선형(`ORD_MODEL <- "polr"` 이면 비례오즈).
- A·B 는 (영역 × 타깃) 안에서 BH FDR. C 는 drop-one ΔR² 로 "다른 기전을 보정해도 남는 몫".
- D: MTG 에서 FDR 통과한 연결이 A9·STG·ITG 에서 같은 부호인지 (STG·ITG 정답은 여기서만 씀).

## 실행 (서버, 2026hack/ 에서)

```bash
git clone https://github.com/jatober/2026hack.git && cd 2026hack && git checkout claude
<<<<<<< HEAD
ls /BiO2/Store/Dream-challenge/data     # 1.Prep.R 의 H5AD / TRUTH 파일 이름과 같은지 확인
# 1: 영역별 스트리밍 (영역당 10~20분)
=======
ls /BiO2/Store/Dream-challenge     # 1.Prep.R 의 H5AD / TRUTH 파일 이름과 같은지 확인
# 1: MTG 는 미리 만든 pseudobulk (obs 만 읽음, 몇 분), 나머지는 영역별 스트리밍 (영역당 10~20분)
>>>>>>> origin/claude
for r in itg stg mtg a9; do sbatch -J prep_$r -c 4 --mem=64G slurm/run.sh Rscript Script/1.Prep.R $r; done
# 2 → 3 → 4, 5 (가벼움)
sbatch -J mech -c 4 --mem=32G slurm/run.sh bash -c "Rscript Script/2.Mechanism.R && Rscript Script/3.Regression.R && Rscript Script/4.Predict.R && Rscript Script/5.MTG_6e10.R"
```

SLURM 없이 그냥 돌릴 때: `Rscript Script/1.Prep.R mtg` 처럼 바로 실행하거나 RStudio 에서 섹션별로.

toy 로 한 바퀴 (로컬, 1분):

```r
Sys.setenv(SEAAD_DATA = "work_toy/raw", SEAAD_OUT = "work_toy/out", SEAAD_PB = "work_toy/pb")
for (s in c("99.Toy_data", "1.Prep", "2.Mechanism", "3.Regression", "4.Predict", "5.MTG_6e10")) source(paste0("Script/", s, ".R"))
```

## 주의

- 같은 도너가 MTG·A9 두 번 나오므로 회귀는 영역별, 예측 CV 는 **도너 단위 GroupKFold** (`4.Predict.R`).
- 기전 점수의 z(평균·SD)·유전자 거르기는 train 영역에서만 — val/test 정보 누수 금지.
- 6e10 은 영역마다 다르고 오른쪽 꼬리가 길다 → 기본 `YLOG <- TRUE`.
- `zsh` 에서 `cp`/`rm` 이 `-i` alias 면 비대화형 실행이 멈춤 → `command rm`.
- 데이터 사용: Allen Institute Terms of Use, 인용 정책 (`docs/challenge_wiki.md` Challenge Rules 절).
