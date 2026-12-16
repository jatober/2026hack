"""예측 대상 정의: 순서형 병기(Goal 1)와 정량 병리(Goal 2), 제출 파일 컬럼 이름.

순서형은 정수 코드(0..K-1)로 바꿔 회귀/분류하고, 제출할 때 다시 문자열로 돌린다.
"""
import numpy as np
import pandas as pd

# --- Goal 1: 순서형 (QWK). 주 지표 ADNC, 동점이면 Braak → Thal → CERAD ----------------
ORDINAL = {
    "ADNC": ["Not AD", "Low", "Intermediate", "High"],
    "Braak": ["Braak 0", "Braak I", "Braak II", "Braak III", "Braak IV", "Braak V", "Braak VI"],
    "Thal": ["Thal 0", "Thal 1", "Thal 2", "Thal 3", "Thal 4", "Thal 5"],
    "CERAD": ["Absent", "Sparse", "Moderate", "Frequent"],
    # 보너스 (채점 안 함)
    "LATE": ["Not Identified", "LATE Stage 1", "LATE Stage 2", "LATE Stage 3"],
}
ORDINAL_SCORED = ["ADNC", "Braak", "Thal", "CERAD"]

# --- Goal 2: 정량 (CCC). 주 지표 6e10·AT8 평균, 동점이면 NeuN → GFAP ------------------
QUANT = {  # 짧은 이름 → obs / 정답 csv 컬럼
    "6e10": "percent 6e10 positive area",
    "AT8": "percent AT8 positive area",
    "NeuN": "percent NeuN positive area",
    "GFAP": "percent GFAP positive area",
    "aSyn": "percent aSyn positive area",  # 보너스
    "pTDP43": "percent pTDP43 positive area",  # 보너스
}
QUANT_SCORED = ["6e10", "AT8", "NeuN", "GFAP"]

TARGETS = ORDINAL_SCORED + QUANT_SCORED


def pred_col(t):
    """제출 csv 컬럼 이름: 'predicted ADNC', 'predicted 6e10' ..."""
    return f"predicted {t}"


def encode_ordinal(s: pd.Series, t: str) -> pd.Series:
    """문자열 병기 → 0..K-1 (목록 밖 값은 NaN). 예: LATE 'Unclassifiable' → NaN."""
    return s.astype("string").map({v: i for i, v in enumerate(ORDINAL[t])}).astype(float)


def decode_ordinal(x, t: str) -> np.ndarray:
    """연속 예측값 → 가장 가까운 정수 → 문자열 (범위 밖은 끝값으로 자름)."""
    k = len(ORDINAL[t])
    i = np.clip(np.rint(np.asarray(x, float)), 0, k - 1).astype(int)
    return np.array(ORDINAL[t], dtype=object)[i]


def donor_targets(df: pd.DataFrame) -> pd.DataFrame:
    """obs 또는 정답 csv (도너당 1행) → 정수/실수 타깃 표. index = Donor ID."""
    out = pd.DataFrame(index=df.index)
    for t in ORDINAL:
        if t in df:
            out[t] = encode_ordinal(df[t], t)
    for t, c in QUANT.items():
        if c in df:
            out[t] = pd.to_numeric(df[c], errors="coerce")
    return out
