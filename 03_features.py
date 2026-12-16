"""도너 단위 feature 만들기. 변환(유전자 선택, PCA 등)은 train 영역에서만 맞추고 val/test 에 그대로 적용.

  python 03_features.py                          # train=mtg,a9 → 모든 영역에 적용
  python 03_features.py --toy                    # toy_tr → toy_va, toy_te
  python 03_features.py --sets comp,pb --level Subclass --n-genes 2000 --n-pc 10

feature 묶음 (--sets)
  comp : 세포타입 구성비 CLR (Subclass / supertype). 신경세포 소실·미세아교 증가 같은 신호
  pb   : 세포타입별 pseudobulk log-CPM → 세포타입마다 고변이 유전자 → PCA 성분
  bulk : 도너 전체 pseudobulk log-CPM → PCA (기준선)
  cov  : 나이·성별·APOE4 수·PMI 등 (해석 주의: 타깃이 아니라 공변량)
출력: FEAT/<set>_<level>/<region>.parquet (index = Donor ID), FEAT/manifest.json
"""
import argparse
import json

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA

from hack import config as C
from hack.data import counts_path, donors_path, feat_path, load_pb, regions_of

ap = argparse.ArgumentParser()
ap.add_argument("--toy", action="store_true")
ap.add_argument("--train", default="", help="변환을 맞출 영역 (기본: split=train 전부)")
ap.add_argument("--apply", default="", help="적용할 영역 (기본: 전부)")
ap.add_argument("--sets", default="comp,pb,bulk,cov")
ap.add_argument("--level", default="Subclass", help="pb 에 쓸 세포타입 수준")
ap.add_argument("--comp-levels", default="Subclass,supertype")
ap.add_argument("--n-genes", type=int, default=2000, help="세포타입당 고변이 유전자 수")
ap.add_argument("--n-pc", type=int, default=10, help="세포타입당 PCA 성분 수")
ap.add_argument("--min-cells", type=int, default=20, help="이보다 적은 (도너, 세포타입) pseudobulk 는 결측")
a = ap.parse_args()

TRAIN = a.train.split(",") if a.train else regions_of("train", a.toy)
ALL = a.apply.split(",") if a.apply else [r for r in C.REGIONS if r.startswith("toy") == a.toy]
ALL = [r for r in ALL if donors_path(r).exists()]
print("train:", TRAIN, " apply:", ALL)
manifest = {}


def save(name, region, df):
    df.index.name = C.DONOR
    df.columns = [str(c) for c in df.columns]
    df.to_parquet(feat_path(name, region))
    manifest.setdefault(name, {})[region] = list(df.shape)


# --- comp: 구성비 CLR ------------------------------------------------------------------
if "comp" in a.sets:
    for lv in a.comp_levels.split(","):
        cnt = {r: pd.read_parquet(counts_path(r, lv)) for r in ALL if counts_path(r, lv).exists()}
        types = sorted(set().union(*[set(pd.read_parquet(counts_path(r, lv)).columns) for r in TRAIN]))
        for r, c in cnt.items():
            c = c.reindex(columns=types, fill_value=0).astype(float)
            p = (c + 0.5).div((c + 0.5).sum(axis=1), axis=0)
            clr = np.log(p).sub(np.log(p).mean(axis=1), axis=0)
            save(f"comp_{lv}", r, clr.add_prefix("clr|"))
        print(f"comp_{lv}: {len(types)} types")


def logcpm(sums):
    lib = sums.sum(1, keepdims=True)
    return np.log1p(sums / np.maximum(lib, 1) * 1e6).astype(np.float32)


# --- pb / bulk: 세포타입별 고변이 유전자 → PCA -------------------------------------------
if "pb" in a.sets or "bulk" in a.sets:
    pbs = {r: load_pb(r, a.level) for r in ALL}
    genes = pbs[TRAIN[0]][2]
    for r in ALL:
        assert (pbs[r][2] == genes).all(), f"{r}: 유전자 순서가 다름"
    tr_types = set.intersection(*[set(pbs[r][1].celltype) for r in TRAIN])
    want = []
    if "pb" in a.sets:
        want += sorted(t for t in tr_types if t != "__all__")
    if "bulk" in a.sets:
        want += ["__all__"]
    blocks = {r: [] for r in ALL}
    for ct in want:
        def mat(r):
            sums, grp, _ = pbs[r]
            m = (grp.celltype == ct).to_numpy() & (grp.n_cells >= a.min_cells).to_numpy()
            return pd.DataFrame(logcpm(sums[m]), index=grp.donor[m].to_numpy())

        Xtr = pd.concat([mat(r) for r in TRAIN])
        if len(Xtr) < max(10, a.n_pc + 2):
            print(f"  skip {ct}: train 도너 {len(Xtr)}")
            continue
        expr = (Xtr > 0).mean(axis=0) > 0.5  # 절반 이상 도너에서 검출
        v = Xtr.loc[:, expr].var(axis=0).sort_values(ascending=False)
        g = v.index[: a.n_genes]
        mu = Xtr[g].mean(axis=0)
        k = min(a.n_pc, len(Xtr) - 1)
        pca = PCA(k, random_state=C.SEED).fit(Xtr[g] - mu)
        tag = "bulk" if ct == "__all__" else ct
        for r in ALL:
            X = mat(r)
            if len(X) == 0:
                continue
            Z = pca.transform(X[g] - mu)
            blocks[r].append(pd.DataFrame(Z, index=X.index, columns=[f"{tag}|PC{i + 1}" for i in range(k)]))
        print(f"  {ct:28s} train 도너 {len(Xtr):3d}  genes {len(g):4d}  PC{k} var {pca.explained_variance_ratio_.sum():.2f}")
    for r in ALL:
        if not blocks[r]:
            continue
        # 같은 도너가 한 영역 안에 한 번씩만 있으므로 열 방향 결합 (세포 부족한 세포타입은 NaN)
        df = pd.concat(blocks[r], axis=1)
        if "pb" in a.sets:
            save(f"pb_{a.level}", r, df[[c for c in df.columns if not c.startswith("bulk|")]])
        if "bulk" in a.sets:
            save("bulk", r, df[[c for c in df.columns if c.startswith("bulk|")]])

# --- cov: 공변량 ------------------------------------------------------------------------
if "cov" in a.sets:
    for r in ALL:
        d = pd.read_parquet(donors_path(r))
        out = pd.DataFrame(index=d.index)
        if "Age at Death" in d:
            out["age"] = pd.to_numeric(d["Age at Death"].astype(str).str.replace("90+", "90", regex=False), errors="coerce")
        if "Sex" in d:
            out["male"] = (d["Sex"].astype(str) == "Male").astype(float)
        if "APOE Genotype" in d:
            ap4 = d["APOE Genotype"].astype(str)
            out["apoe4"] = ap4.str.count("4").astype(float)
            out["apoe2"] = ap4.str.count("2").astype(float)
            out.loc[ap4.isin(["nan", "<NA>", "None"]), ["apoe4", "apoe2"]] = np.nan
        if "PMI" in d:
            out["pmi"] = pd.to_numeric(d["PMI"], errors="coerce")
        if "Years of education" in d:
            out["edu"] = pd.to_numeric(d["Years of education"], errors="coerce")
        out["n_cells_log"] = np.log10(d["n_cells"].astype(float))
        save("cov", r, out)
    print("cov:", list(out.columns))

C.FEAT.mkdir(parents=True, exist_ok=True)
(C.FEAT / "manifest.json").write_text(json.dumps(manifest, indent=1))
print("\nfeature 묶음 × 영역 (도너, 열)")
print(pd.DataFrame(manifest).T.to_string())
