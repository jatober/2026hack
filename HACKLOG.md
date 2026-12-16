# HACKLOG

결과 숫자 기록. 한 줄 = 한 실행. `tag` 는 `Script/4.Train.R` 이 찍는 것 그대로.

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

## 결과 표

| 날짜 | tag | cv ADNC QWK | val ADNC QWK | test ADNC QWK | cv CCC(6e10,AT8) | val CCC | test CCC | 메모 |
|---|---|---|---|---|---|---|---|---|
| | | | | | | | | |
