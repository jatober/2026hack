# HACKLOG

결과 숫자 기록. 한 줄 = 한 실행. `tag` 는 `Script/4.Predict.R` 이 찍는 것 그대로.

## 2026-12-16

- 저장소 초판: 00 다운로드 → 01 도너 표 → 02 pseudobulk → 03 feature → 04 학습/평가. toy 데이터로 끝까지 동작 확인
  (toy: rf val ADNC QWK 0.84, test 0.81 — 코드 연결 확인용일 뿐 의미 없음).
- 로컬 다운로드 속도: S3 연결당 0.3~4MB/s → 서버에서 aria2c 병렬로 받기로.
- **전체 R 로 전환**: 00~04, 99, hack/ 모듈을 Python → R (hdf5r·Matrix·ranger). 중간 산출물 parquet/npz → .rds.
  R 리더가 anndata(Python) 로 쓴 h5ad(categorical·nullable 컬럼) 를 그대로 읽는 것, QWK·RidgeCV(LOO α) 값이 sklearn 과 같은 것,
  실제 `validation.csv` (43 도너, NeuN 전부 NA) 파싱 확인. toy: ridge val/test ADNC QWK 0.79/0.91, rf 0.90/0.90.
- **인터랙티브 R 스타일로 재구성** (`claude` 브랜치): `Script/config.R` + `Script/Function/` + `0.Download` ~ `4.Train`, `99.Toy_data`.
  CLI 옵션 제거 → 스크립트 맨 위 설정 블록. 표는 tsv(Fread/Fwrite), pseudobulk 는 rds. 4.Train 에 OOF 그림 추가.
  toy (`source()` 로 99→1→4): ridge val/test ADNC QWK 0.93/0.94, rf 0.87/0.92.

- **방향 전환: 기전별 발현 → 병리 회귀.** 기존 0~4·99 스크립트 삭제 (feature 블랙박스 예측 대신 해석 가능한 기전 단위로).
  기전 10개 (`Script/Function/mechanism_genes.R`) × 세포타입 pseudobulk → 기전 점수 → 영역별 공변량 보정 회귀 (A 기전 / B 유전자 / C 동시 / D 재현) → 기전 점수 ridge 예측.
  toy: C_joint 에서 심어 둔 연결 복원 (6e10←M02 β 0.64, AT8←M06 0.69, GFAP←M03 0.88), D 부호 일치 0.98~1.00,
  4.Predict val/test ADNC QWK 0.96/0.88, 6e10·AT8 CCC 0.87/0.85 — 연결 확인용.
- **6.MTG_6e10.R** 추가: MTG 하나로 6e10 만. 블록(ALL·Subclass별 pseudobulk log2CPM·COMP·COV)마다 폴드 안 |r| 상위 300 유전자 → dual ridge (LOO λ) → SD 보정 → STACK.
  toy (3×5-fold): STACK_ridge CCC 0.87, ALL 0.80, Microglia-PVM 0.57 — 심어 둔 미세아교 신호 복원 확인용.

- **목표를 Aβ(6e10) 회귀 하나로 좁힘.** `config.R` 에 `TARGET <- "6e10"`; 3 은 6e10 만 (A/B/C/D, 순서형 polr 제거, 히트맵 = 기전 × 영역),
  4 는 6e10 CCC 만 (λ 도 CV CCC), 5 는 Aβ 세트(A1~A3) + 6e10 탐색만, 6 은 config 의 TARGET 사용.

- **2026-12-16 기전 유전자 세트 개정 (10 → 14개).** 근거 논문 17편 정리 (Obsidian `HK_07b_Mechanism_Papers`) 반영.
  - M07: Oligodendrocyte·OPC (+) 뺌, Sncg·L5 IT (−) 추가
  - M06 을 인지 연관 (NPTX2 …) 과 M14 핵심 시냅스로 나눔
  - M10 에서 OXPHOS 를 M12 로, M02 에서 ACSL1 을 M11 LDAM 으로 분리
  - 신설: M13 OPC 재수초화
  - 세트별 추가·제거는 `mechanism_genes.R` 주석 참고
  - toy (99→1→2→3→4): 기전 14개 모두 계산됨. C_joint 6e10←M02 β 1.03 (ΔR² 0.19, 1위), val/test CCC 0.82/0.95 — 연결 확인용

- **서버 데이터 경로 기준으로 간결화** (`/BiO2/Store/Dream-challenge/`): config 가 파일 이름으로 h5ad·정답 csv 를 찾음, 산출물 `out/<region>/`.
  Function 5개 → `utils.R`·`h5ad.R` 2개, 5.Pathology_score 삭제, 6.MTG_6e10 → 5.MTG_6e10 (STACK 하나만). 2,010 → 911 줄.
  toy: 4.Predict val/test CCC 0.99/0.92, 5 에서 ALL 0.69·Microglia-PVM 0.36 — 연결 확인용.
- **6.Mech_Regression.R** 추가: 기전마다 그 기전 유전자 발현(mech_gene.tsv)만으로 6e10 (공변량 없음).
  A 유전자별 β·정리된 부호 일치, B 기전별 ridge (도너 묶음 반복 CV, λ·SD 보정은 안쪽 CV) + ALL, C 계수.
  toy (99→1→2→6, 5초): M02 CV CCC 0.81 (1위), ALL 0.78, 나머지 ≤ 0.17 — 심어 둔 M02 복원 확인용.

## MTG 6e10 (5.MTG_6e10.R, 도너 CV CCC)

| 날짜 | 설정 | 1위 블록 CCC | ALL | STACK_ridge | 상위 세포타입 | 메모 |
|---|---|---|---|---|---|---|
| | | | | | | |

## 6e10 기전 회귀 결과 (MTG 기준, std β, * FDR<0.05)

| 날짜 | 상위 기전 (A) | 동시 회귀 ΔR² 상위 (C) | A9/STG/ITG 부호 일치 (D) | 메모 |
|---|---|---|---|---|
| | | | | |

## 6e10 예측 결과 표 (4.Predict)

| 날짜 | tag | val CCC | test CCC | 메모 |
|---|---|---|---|---|
| | | | | |
