"""도너 표 만들기: obs 만 읽어서 도너당 1행 (공변량 + 타깃) + 도너 × 세포타입 세포 수.

  python 01_donors.py --region itg            # 하나
  python 01_donors.py --region mtg,a9,stg,itg # 전부 (각 1~3분, X 는 안 읽음)
  python 01_donors.py --region toy_tr,toy_va,toy_te

출력: PROC/<region>/donors.parquet, counts_{Class,Subclass,supertype}.parquet, obs_summary.txt
체크포인트
  - train(mtg, a9): obs 에 라벨이 있어야 함. val/test: 정답 csv 와 도너 ID 가 전부 맞아야 함.
  - 마지막에 영역 간 도너 겹침 표를 찍는다. train 도너가 val/test 에도 있으면 누수 → 분할 전략 재검토.
"""
import argparse

import numpy as np
import pandas as pd

from hack import config as C
from hack import h5
from hack.data import counts_path, donors_path, region_dir
from hack.labels import ORDINAL, QUANT, donor_targets

ap = argparse.ArgumentParser()
ap.add_argument("--region", default="itg")
a = ap.parse_args()

seen = {}
for region in a.region.split(","):
    cfg = C.REGIONS[region]
    path = cfg["h5ad"]
    print(f"\n===== {region} ({cfg['split']}) {path.name}")
    summ = [h5.describe(path)]
    obs = h5.read_obs(path)
    print(f"세포 {len(obs):,}, obs 컬럼 {obs.shape[1]}")
    summ.append(f"\ncells {len(obs):,}\n")
    for c in obs.columns:
        s = obs[c]
        nun = s.nunique(dropna=False)
        ex = ", ".join(map(str, s.dropna().unique()[:6]))
        summ.append(f"{c:45s} {str(s.dtype):10s} nunique={nun:<8d} NaN={s.isna().mean():.2f}  e.g. {ex}")
    (region_dir(region) / "obs_summary.txt").write_text("\n".join(summ))
    print("\n".join(summ[2:]))

    assert C.DONOR in obs, f"'{C.DONOR}' 컬럼 없음: {list(obs.columns)}"
    obs[C.DONOR] = obs[C.DONOR].astype(str)

    # --- 도너 단위 컬럼만 (도너 안에서 값이 하나뿐인 컬럼) ---------------------------------
    g = obs.groupby(C.DONOR, observed=True)
    const = [c for c in obs.columns if c != C.DONOR and (g[c].nunique(dropna=False) <= 1).all()]
    don = g[const].first()
    don["n_cells"] = g.size()
    print(f"\n도너 {len(don)}, 도너 단위 컬럼 {len(const)}: {const}")

    # --- 타깃: train 은 obs, val/test 는 정답 csv ----------------------------------------
    tgt = donor_targets(don)
    if cfg["truth"] is not None and cfg["truth"].exists():
        truth = pd.read_csv(cfg["truth"], index_col=0).astype({C.DONOR: str}).set_index(C.DONOR)
        miss = set(don.index) ^ set(truth.index)
        print(f"정답 csv {len(truth)} 도너, h5ad 와 불일치 {len(miss)}: {sorted(miss)[:10]}")
        tgt = donor_targets(truth).reindex(don.index)
        for c in truth.columns:  # 정답 값으로 덮기 (h5ad 에 가려진 값이 있을 수 있음)
            don[c] = truth[c].reindex(don.index)
    tgt.columns = [f"y_{c}" for c in tgt.columns]
    don = don.join(tgt)
    don["region"], don["split"] = region, cfg["split"]
    print("\n타깃 요약 (NaN 비율 / 분포)")
    for t in ORDINAL:
        if f"y_{t}" in don:
            print(f"  {t:6s} NaN {don[f'y_{t}'].isna().mean():.2f}  {don[f'y_{t}'].value_counts().sort_index().to_dict()}")
    for t in QUANT:
        if f"y_{t}" in don:
            v = don[f"y_{t}"]
            print(f"  {t:6s} NaN {v.isna().mean():.2f}  median {v.median():.3g}  max {v.max():.3g}")

    don.index.name = C.DONOR
    for c in don.columns:  # parquet 저장용: object 섞인 컬럼은 문자열로
        if don[c].dtype == object or str(don[c].dtype) == "category":
            don[c] = don[c].astype("string")
    don.to_parquet(donors_path(region))
    print("→", donors_path(region))

    # --- 도너 × 세포타입 세포 수 ---------------------------------------------------------
    for lv in C.CELLTYPE_LEVELS:
        if lv not in obs:
            print(f"  ! {lv} 없음")
            continue
        ct = pd.crosstab(obs[C.DONOR], obs[lv].astype(str))
        ct.to_parquet(counts_path(region, lv))
        print(f"  {lv:10s} {ct.shape[1]:4d} types → {counts_path(region, lv).name}")
    seen[region] = set(don.index)

# --- 영역 간 도너 겹침 (누수 확인) ---------------------------------------------------------
if len(seen) > 1:
    rs = list(seen)
    m = pd.DataFrame([[len(seen[r] & seen[s]) for s in rs] for r in rs], index=rs, columns=rs)
    print("\n영역 간 공유 도너 수\n" + m.to_string())
