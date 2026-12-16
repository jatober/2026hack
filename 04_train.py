"""도너 feature → 병기(순서형)·정량 병리 예측. train 은 도너 단위 GroupKFold, 그다음 val/test 평가.

  python 04_train.py                                        # 기본: comp_Subclass + pb_Subclass + cov, ridge
  python 04_train.py --feats comp_Subclass,comp_supertype --model ridge,rf
  python 04_train.py --train mtg                            # 측두엽(MTG)만으로 학습 (STG/ITG 와 가까움)
  python 04_train.py --toy

순서형: 정수 코드로 회귀 → OOF 예측에서 QWK 를 최대화하는 절단점(threshold) 학습 → 문자열
정량  : --ylog 면 log1p 공간에서 회귀 후 되돌림 (6e10·AT8 은 오른쪽 꼬리가 길다)
출력
  OUT/metrics.csv                        (누적) tag × 평가셋(cv|val|test) × 타깃 지표
  OUT/pred/<tag>/<region>.csv            제출 형식 (Donor ID, predicted ADNC, ...)
주 지표: ADNC QWK (Goal 1), 6e10·AT8 CCC 평균 (Goal 2).
"""
import argparse
import time

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestRegressor
from sklearn.impute import SimpleImputer
from sklearn.linear_model import RidgeCV
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from hack import config as C
from hack.data import donors_path, feat_path, regions_of
from hack.labels import ORDINAL, ORDINAL_SCORED, QUANT, QUANT_SCORED, decode_ordinal, pred_col
from hack.metrics import leaderboard, qwk, score_target

ap = argparse.ArgumentParser()
ap.add_argument("--toy", action="store_true")
ap.add_argument("--train", default="")
ap.add_argument("--eval", default="", help="기본: split=val,test 영역")
ap.add_argument("--feats", default="comp_Subclass,pb_Subclass,cov")
ap.add_argument("--model", default="ridge")
ap.add_argument("--targets", default=",".join(ORDINAL_SCORED + QUANT_SCORED))
ap.add_argument("--ylog", type=int, default=1)
ap.add_argument("--folds", type=int, default=5)
ap.add_argument("--tag", default="")
a = ap.parse_args()

TRAIN = a.train.split(",") if a.train else regions_of("train", a.toy)
EVAL = a.eval.split(",") if a.eval else regions_of("val", a.toy) + regions_of("test", a.toy)
EVAL = [r for r in EVAL if donors_path(r).exists()]
FEATS = a.feats.split(",")
TARGETS = a.targets.split(",")


def load(region):
    X = pd.concat([pd.read_parquet(feat_path(f, region)).add_prefix(f"{f}:") for f in FEATS], axis=1)
    d = pd.read_parquet(donors_path(region))
    Y = d[[c for c in d.columns if c.startswith("y_")]].rename(columns=lambda c: c[2:])
    X = X.reindex(d.index)
    X.insert(0, "_region", region)
    return X, Y


tr = [load(r) for r in TRAIN]
Xtr = pd.concat([x for x, _ in tr])
Ytr = pd.concat([y for _, y in tr])
groups = Xtr.index.to_numpy()  # 같은 도너의 여러 영역은 같은 fold
cols = [c for c in Xtr.columns if c != "_region"]
cols = [c for c in cols if Xtr[c].notna().mean() > 0.5]  # 대부분 결측인 열 제외
print(f"train {TRAIN}: 표본 {len(Xtr)} (도너 {len(set(groups))}), feature {len(cols)}  feats={FEATS}")


def make(model):
    if model == "ridge":
        est = RidgeCV(alphas=np.logspace(-1, 5, 25))
    elif model == "rf":
        est = RandomForestRegressor(500, min_samples_leaf=3, max_features=0.3, n_jobs=-1, random_state=C.SEED)
    else:
        raise ValueError(model)
    return make_pipeline(SimpleImputer(strategy="median"), StandardScaler(), est)


def fit_thresholds(y, p, k):
    """OOF 연속 예측 p 를 k 개 등급으로 자르는 절단점. 좌표 탐색으로 QWK 최대화."""
    th = np.arange(k - 1) + 0.5
    grid = np.linspace(-0.5, k - 0.5, 61)
    best = qwk(y, np.digitize(p, th), k)
    for _ in range(3):
        for i in range(k - 1):
            for v in grid:
                t = th.copy()
                t[i] = v
                t = np.sort(t)
                s = qwk(y, np.digitize(p, t), k)
                if s > best + 1e-9:
                    best, th = s, t
    return th


def ytx(t, y):
    return np.log1p(np.clip(y, 0, None)) if (t in QUANT and a.ylog) else y


def yinv(t, y):
    return np.clip(np.expm1(y), 0, 100) if (t in QUANT and a.ylog) else y


rows = []
for model in a.model.split(","):
    tag = a.tag or f"{model}__{'+'.join(FEATS)}__tr-{'+'.join(TRAIN)}" + ("__ylog" if a.ylog else "")
    t0 = time.time()
    preds = {r: pd.DataFrame(index=load(r)[0].index) for r in EVAL}
    for t in TARGETS:
        if t not in Ytr:
            continue
        m = Ytr[t].notna().to_numpy()
        X, y, g = Xtr.loc[m, cols], Ytr[t].to_numpy()[m], groups[m]
        # --- 도너 GroupKFold OOF ---
        oof = np.zeros(len(y))
        for f_tr, f_te in GroupKFold(min(a.folds, len(set(g)))).split(X, y, g):
            est = make(model).fit(X.iloc[f_tr], ytx(t, y[f_tr]))
            oof[f_te] = est.predict(X.iloc[f_te])
        th = None
        if t in ORDINAL:
            k = len(ORDINAL[t])
            th = fit_thresholds(y.astype(int), oof, k)
            oof_s = np.digitize(oof, th)
        else:
            oof_s = yinv(t, oof)
        reg = Xtr.loc[m, "_region"].to_numpy()
        for r in ["all", *TRAIN]:
            mm = np.ones(len(y), bool) if r == "all" else reg == r
            rows.append(dict(tag=tag, eval=f"cv:{r}", **score_target(t, y[mm], oof_s[mm])))
        # --- 전체 train 으로 다시 학습 → val/test ---
        est = make(model).fit(X, ytx(t, y))
        for r in EVAL:
            Xe, Ye = load(r)
            p = est.predict(Xe[cols])
            p = np.digitize(p, th) if th is not None else yinv(t, p)
            preds[r][t] = p
            if t in Ye:
                rows.append(dict(tag=tag, eval=r, **score_target(t, Ye[t].to_numpy(), p)))
    print(f"\n[{tag}]  {time.time() - t0:.0f}s")
    res = pd.DataFrame([x for x in rows if x["tag"] == tag])
    show = res.pivot_table(index="target", columns="eval", values=["qwk", "ccc"], aggfunc="first")
    print(show.round(3).to_string())
    for ev in res["eval"].unique():
        lb = leaderboard([x for x in rows if x["tag"] == tag and x["eval"] == ev])
        print(f"  {ev:10s} Goal1 ADNC QWK {lb['goal1_qwk_adnc']:.3f}   Goal2 CCC(6e10,AT8) {lb['goal2_ccc_6e10_at8']:.3f}")

    # --- 제출 형식 저장 ---
    od = C.OUT / "pred" / tag
    od.mkdir(parents=True, exist_ok=True)
    for r, P in preds.items():
        sub = pd.DataFrame({C.DONOR: P.index})
        for t in P.columns:
            v = P[t].to_numpy()
            sub[pred_col(t)] = decode_ordinal(v, t) if t in ORDINAL else np.clip(v, 0, 100)
        sub.to_csv(od / f"{r}.csv", index=False)
    print("→", od)

C.OUT.mkdir(parents=True, exist_ok=True)
mp = C.OUT / "metrics.csv"
new = pd.DataFrame(rows).assign(time=pd.Timestamp.now().strftime("%m-%d %H:%M"))
new.to_csv(mp, mode="a", header=not mp.exists(), index=False)
print("→", mp)
