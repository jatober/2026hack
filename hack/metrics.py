"""챌린지 공식 지표 재현 (Evaluation wiki 기준).

Goal 1: QWK = sklearn cohen_kappa_score(weights='quadratic'), 보조 MAE·Spearman
Goal 2: CCC = 정의대로 numpy 구현, 보조 MSE·R²
정답이 NaN 인 도너는 그 타깃에서만 뺀다 (예: STG 의 NeuN 은 전부 NaN).
"""
import numpy as np
from scipy.stats import spearmanr
from sklearn.metrics import cohen_kappa_score

from .labels import ORDINAL, QUANT


def ccc(y, p):
    y, p = np.asarray(y, float), np.asarray(p, float)
    my, mp = y.mean(), p.mean()
    vy, vp = y.var(), p.var()
    cov = ((y - my) * (p - mp)).mean()
    return 2 * cov / (vy + vp + (my - mp) ** 2)


def qwk(y, p, k):
    return cohen_kappa_score(np.asarray(y, int), np.asarray(p, int), weights="quadratic", labels=list(range(k)))


def score_target(t, y, p):
    """t: 타깃 이름, y: 정답(정수코드 or 실수), p: 예측(같은 형식). NaN 정답 제외."""
    y, p = np.asarray(y, float), np.asarray(p, float)
    m = ~np.isnan(y) & ~np.isnan(p)
    y, p = y[m], p[m]
    if len(y) < 3:
        return dict(target=t, n=len(y))
    if t in ORDINAL:
        k = len(ORDINAL[t])
        p = np.clip(np.rint(p), 0, k - 1)
        return dict(target=t, n=len(y), qwk=qwk(y, p, k), mae=np.abs(y - p).mean(),
                    spearman=spearmanr(y, p).statistic)
    assert t in QUANT, t
    ss = ((y - y.mean()) ** 2).sum()
    return dict(target=t, n=len(y), ccc=ccc(y, p), mse=((y - p) ** 2).mean(),
                r2=1 - ((y - p) ** 2).sum() / ss if ss > 0 else np.nan)


def leaderboard(rows):
    """score_target 결과 목록 → 주 지표 두 개 (ADNC QWK, 6e10·AT8 CCC 평균)."""
    d = {r["target"]: r for r in rows}
    g1 = d.get("ADNC", {}).get("qwk", np.nan)
    g2 = np.nanmean([d.get(t, {}).get("ccc", np.nan) for t in ("6e10", "AT8")])
    return dict(goal1_qwk_adnc=g1, goal2_ccc_6e10_at8=g2)
