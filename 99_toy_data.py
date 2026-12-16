"""가짜 h5ad (실제 파일과 같은 obs 컬럼·layers/UMIs 구조). 다운로드 기다리는 동안 전체 파이프라인 연습.

  export SEAAD_ROOT=$PWD/work_toy
  python 99_toy_data.py
  python 01_donors.py --region toy_tr,toy_va,toy_te
  python 02_pseudobulk.py --region toy_tr,toy_va,toy_te --level Subclass,supertype --chunk 5000
  python 03_features.py --toy
  python 04_train.py --toy

도너마다 잠재 중증도 s∈[0,1] 를 두고: 병기 = s 의 구간, 신경세포 비율↓·미세아교↑, 일부 유전자 발현이 s 에 비례.
→ 04 의 CV/val/test 점수가 0 보다 확실히 높으면 코드가 맞게 연결된 것.
"""
import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from hack import config as C
from hack.labels import ORDINAL, QUANT

rng = np.random.default_rng(0)
C.RAW.mkdir(parents=True, exist_ok=True)
N_GENES, CELLS = 2000, 400
SUB = {  # Subclass → (Class, supertype 수, 기본 비율, s 효과)
    "L2/3 IT": ("Neuronal: Glutamatergic", 3, 0.25, -1.0),
    "L4 IT": ("Neuronal: Glutamatergic", 2, 0.10, -0.6),
    "Sst": ("Neuronal: GABAergic", 2, 0.05, -1.2),
    "Pvalb": ("Neuronal: GABAergic", 2, 0.05, 0.0),
    "Astrocyte": ("Non-neuronal and Non-neural", 2, 0.15, 0.5),
    "Microglia-PVM": ("Non-neuronal and Non-neural", 2, 0.07, 1.0),
    "Oligodendrocyte": ("Non-neuronal and Non-neural", 2, 0.25, 0.0),
    "OPC": ("Non-neuronal and Non-neural", 1, 0.08, 0.0),
}
names = list(SUB)
base = rng.gamma(0.3, 2.0, size=(len(names), N_GENES))  # 세포타입별 기본 발현
resp = rng.normal(0, 1, size=(len(names), N_GENES)) * (rng.random((len(names), N_GENES)) < 0.03)  # s 반응 유전자
genes = np.array([f"GENE{i:05d}" for i in range(N_GENES)])


def stage(s, t):
    k = len(ORDINAL[t])
    return ORDINAL[t][int(np.clip(np.floor(s * k + rng.normal(0, 0.4)), 0, k - 1))]


def make(n_donors, prefix, labels_in_obs):
    obs_list, mats, truth = [], [], []
    for di in range(n_donors):
        d = f"{prefix}{di:03d}"
        s = rng.random()
        logit = np.log([SUB[n][2] for n in names]) + np.array([SUB[n][3] for n in names]) * s
        p = np.exp(logit) / np.exp(logit).sum()
        ct = rng.choice(len(names), CELLS, p=p)
        mu = base[ct] * np.exp(resp[ct] * s)
        lib = rng.lognormal(8, 0.4, CELLS)[:, None]
        umi = rng.poisson(mu / mu.sum(1, keepdims=True) * lib).astype(np.float32)
        mats.append(sp.csr_matrix(umi))
        row = {"Donor ID": d, "Sex": rng.choice(["Male", "Female"]), "Age at Death": int(rng.integers(70, 100)),
               "APOE Genotype": rng.choice(["3/3", "3/4", "2/3", "4/4"]), "PMI": float(rng.uniform(3, 10)),
               "Years of education": int(rng.integers(10, 20)), "Method": "3' 10x v3.1"}
        lab = {t: stage(s, t) for t in ORDINAL}
        q = {c: float(np.clip(np.expm1(3 * s + rng.normal(0, 0.3)) * (0.5 if k in ("6e10", "AT8") else 1), 0, 100))
             for k, c in QUANT.items()}
        truth.append({"Donor ID": d, **lab, **q})
        o = pd.DataFrame({"library_prep": f"{d}_L1", **row,
                          "Subclass": [names[i] for i in ct],
                          "Class": [SUB[names[i]][0] for i in ct],
                          "supertype": [f"{names[i]}_{rng.integers(SUB[names[i]][1]) + 1}" for i in ct]})
        if labels_in_obs:
            for k2, v in {**lab, **q}.items():
                o[k2] = v
        obs_list.append(o)
    obs = pd.concat(obs_list, ignore_index=True)
    obs.index = [f"cell{i}" for i in range(len(obs))]
    for c in obs.columns:
        if obs[c].dtype == object:
            obs[c] = obs[c].astype("category")
    U = sp.vstack(mats).tocsr()
    X = U.multiply(1 / np.maximum(U.sum(1), 1)).tocsr() * 1e4
    X.data = np.log1p(X.data)
    adata = ad.AnnData(X=X.astype(np.float32), obs=obs, var=pd.DataFrame(index=genes), layers={"UMIs": U})
    return adata, pd.DataFrame(truth)


for region, n, lab in [("toy_tr", 40, True), ("toy_va", 15, False), ("toy_te", 15, False)]:
    adata, truth = make(n, region.split("_")[1].upper()[:2], lab)
    adata.write_h5ad(C.REGIONS[region]["h5ad"])
    if C.REGIONS[region]["truth"] is not None:
        truth.to_csv(C.REGIONS[region]["truth"])
    print(region, adata.shape, "→", C.REGIONS[region]["h5ad"])
