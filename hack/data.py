"""파일 위치 규칙. 스크립트끼리는 이 함수들로만 산출물을 주고받는다.

PROC/<region>/obs_summary.txt      01  h5ad 구조 + obs 컬럼 요약
PROC/<region>/donors.parquet       01  도너당 1행: 공변량 + 타깃(정답 csv 병합) + 세포 수
PROC/<region>/counts_<level>.parquet 01 도너 × 세포타입 세포 수
PROC/<region>/pb_<level>.npz       02  pseudobulk UMI 합 (그룹 × 유전자) + 그룹 표
FEAT/<name>/<region>.parquet       03  도너 × feature
OUT/                               04  지표·예측
"""
import numpy as np
import pandas as pd

from . import config as C


def region_dir(region):
    d = C.PROC / region
    d.mkdir(parents=True, exist_ok=True)
    return d


def donors_path(region):
    return region_dir(region) / "donors.parquet"


def counts_path(region, level):
    return region_dir(region) / f"counts_{level}.parquet"


def pb_path(region, level):
    return region_dir(region) / f"pb_{level}.npz"


def feat_path(name, region):
    p = C.FEAT / name / f"{region}.parquet"
    p.parent.mkdir(parents=True, exist_ok=True)
    return p


def load_pb(region, level):
    """→ sums (G×genes float32), groups DataFrame(donor, celltype, n_cells), genes."""
    z = np.load(pb_path(region, level), allow_pickle=True)
    groups = pd.DataFrame({"donor": z["donor"], "celltype": z["celltype"], "n_cells": z["n_cells"]})
    return z["sums"], groups, z["genes"]


def regions_of(split, toy=False):
    return [r for r, v in C.REGIONS.items() if v["split"] == split and r.startswith("toy") == toy]
