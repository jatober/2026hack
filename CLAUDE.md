# CLAUDE.md

SEA-AD DREAM 챌린지(snRNA-seq → AD 병리 예측) 해커톤 코드. 과제·데이터·실행 순서는 `README.md`, 결과 숫자는 `HACKLOG.md`.

## 작업 방식

- **이 저장소는 스크립트만.** 데이터(`work/`, `*.h5ad`)는 커밋하지 않는다. 로컬 Mac 에는 데이터를 받지 않는다.
- 실행은 서버: Claude 가 로컬에서 고치고 `git push` → 사용자가 서버에서 `git pull` 후 `sbatch slurm/run.sh ...`.
  그래서 Claude 는 실제 데이터 결과를 직접 볼 수 없다. 사용자가 붙여 준 로그/숫자로 판단한다.
- **모든 스크립트는 R** (`Rscript`). Python 스크립트를 새로 만들지 않는다.
- 코드를 고친 뒤에는 로컬에서 toy 데이터(`99_toy_data.R`, README 의 toy 블록)로 01→04 가 도는지 확인하고 push 한다.
  로컬 R 패키지: hdf5r, Matrix, ranger, jsonlite (로컬 R 4.3 은 `R_LIBS_USER=~/Library/R/4.3/library` 에 Matrix 1.6-5 바이너리).
- 스타일은 `~/Documents/Github/SPAI/26hack` 을 따른다: 번호 붙은 스크립트, 맨 위 한국어 주석(= `-h` 도움말)에 사용 예·출력·체크포인트,
  경로는 `hack/config.R` 에서만, 산출물 위치는 `hack/data.R` 에서만. 모듈은 `hack/init.R` 로 불러온다.

## 지켜야 할 것

- h5ad 는 30GB+ → 절대 통째로 메모리에 올리지 않는다. `hack/h5.R` 의 `for_rows` 로 스트리밍.
- val(STG)/test(ITG) 정답은 **평가에만** 쓴다. feature 변환·모델 선택은 train(MTG, A9) CV 기준.
- CV 는 도너 단위 GroupKFold.
- 결과를 얻으면 `HACKLOG.md` 에 날짜·명령·숫자를 적는다.
