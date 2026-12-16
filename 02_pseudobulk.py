"""Pseudobulk: UMI 를 (도너 × 세포타입) 별로 합친다. h5ad 를 행 블록으로 스트리밍 (RAM ~4GB).

  python 02_pseudobulk.py --region itg                          # Subclass (24) 기본
  python 02_pseudobulk.py --region mtg,a9,stg,itg --level Subclass,supertype
  python 02_pseudobulk.py --region itg --rows 200000            # 앞 20만 세포만 (속도·코드 확인)

출력: PROC/<region>/pb_<level>.npz  (sums: 그룹×유전자 float32, donor, celltype, n_cells, genes)
      '__all__' 세포타입 = 도너 전체 합 (bulk 처럼 쓰기)
시간: 디스크 읽기가 병목. 30GB 파일 하나 약 10~20분 (SSD).
"""
import argparse
import time

import numpy as np
import pandas as pd
import scipy.sparse as sp

from hack import config as C
from hack import h5
from hack.data import pb_path

ap = argparse.ArgumentParser()
ap.add_argument("--region", default="itg")
ap.add_argument("--level", default="Subclass")
ap.add_argument("--key", default=C.UMI_LAYER, help="합칠 행렬 (raw count 가 맞다)")
ap.add_argument("--rows", type=int, default=0, help=">0 이면 앞 N 세포만")
ap.add_argument("--chunk", type=int, default=C.CHUNK)
a = ap.parse_args()

for region in a.region.split(","):
    path = C.REGIONS[region]["h5ad"]
    levels = a.level.split(",")
    obs = h5.read_obs(path, columns=[C.DONOR, *levels])
    genes = h5.read_var_names(path)
    n = len(obs) if a.rows <= 0 else min(a.rows, len(obs))
    print(f"\n===== {region}: {n:,} cells × {len(genes):,} genes, levels {levels}")

    # 그룹 코드: 도너 × 세포타입 (+ 도너 전체)
    donor = obs[C.DONOR].astype(str).to_numpy()[:n]
    enc = {}
    for lv in levels:
        key = pd.Series(donor) + "\t" + obs[lv].astype(str).to_numpy()[:n]
        codes, uniq = pd.factorize(key, sort=True)
        enc[lv] = (codes, uniq)
    dcodes, duniq = pd.factorize(pd.Series(donor), sort=True)

    acc = {lv: np.zeros((len(u), len(genes)), np.float64) for lv, (_, u) in enc.items()}
    acc_all = np.zeros((len(duniq), len(genes)), np.float64)
    t0 = time.time()
    for i0, i1, M in h5.iter_rows(path, a.key, chunk=a.chunk, rows=(0, n)):
        M = M.astype(np.float32)
        rows = np.arange(i1 - i0)
        for lv, (codes, uniq) in enc.items():
            G = sp.csr_matrix((np.ones(i1 - i0, np.float32), (codes[i0:i1], rows)), shape=(len(uniq), i1 - i0))
            acc[lv] += (G @ M).toarray()
        G = sp.csr_matrix((np.ones(i1 - i0, np.float32), (dcodes[i0:i1], rows)), shape=(len(duniq), i1 - i0))
        acc_all += (G @ M).toarray()
        el = time.time() - t0
        print(f"  {i1:>10,} / {n:,}  {el / 60:5.1f} min  (남은 시간 ~{el / i1 * (n - i1) / 60:.1f} min)", flush=True)

    for lv, (codes, uniq) in enc.items():
        d, ct = zip(*(u.split("\t") for u in uniq))
        ncell = np.bincount(codes, minlength=len(uniq))
        # 도너 전체 합을 '__all__' 로 붙인다
        sums = np.vstack([acc[lv], acc_all]).astype(np.float32)
        d = np.array(list(d) + list(duniq), dtype=object)
        ct = np.array(list(ct) + ["__all__"] * len(duniq), dtype=object)
        ncell = np.concatenate([ncell, np.bincount(dcodes, minlength=len(duniq))])
        out = pb_path(region, lv if a.rows <= 0 else f"{lv}_rows{n}")
        np.savez_compressed(out, sums=sums, donor=d, celltype=ct, n_cells=ncell, genes=genes)
        print(f"→ {out}  ({len(sums)} groups, {sums.nbytes / 1e9:.2f} GB raw)")
