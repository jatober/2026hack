"""h5ad 를 메모리에 다 올리지 않고 읽기 (30GB+ 파일, 16GB RAM).

anndata 의 backed 모드는 layers 를 통째로 읽으므로 쓰지 않는다. h5py 로 CSR 을 행 블록 단위로 자른다.
  obs   = read_obs(path)                    # DataFrame (세포 수 × 수십 컬럼, 수백 MB)
  genes = read_var_names(path)
  for i0, i1, M in iter_rows(path, "layers/UMIs"):   # M: scipy.sparse.csr_matrix (i1-i0) × genes
      ...
"""
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from anndata.io import read_elem

from . import config as C


def read_obs(path, columns=None) -> pd.DataFrame:
    with h5py.File(path, "r") as f:
        g = f["obs"]
        if columns is None:
            return read_elem(g)
        idx = g.attrs.get("_index", "_index")
        df = pd.DataFrame(index=pd.Index(read_elem(g[idx]).astype(str), name="cell"))
        for c in columns:
            if c in g:
                df[c] = read_elem(g[c])
        return df


def obs_columns(path):
    with h5py.File(path, "r") as f:
        return list(f["obs"].attrs.get("column-order", list(f["obs"].keys())))


def read_var_names(path) -> np.ndarray:
    with h5py.File(path, "r") as f:
        g = f["var"]
        idx = g.attrs.get("_index", "_index")
        return read_elem(g[idx]).astype(str)


def describe(path):
    """파일 구조 요약 (처음 받았을 때 컬럼·인코딩 확인용)."""
    lines = []
    with h5py.File(path, "r") as f:
        def visit(name, obj):
            if name.count("/") > 2:
                return
            enc = obj.attrs.get("encoding-type", "")
            shp = getattr(obj, "shape", "")
            lines.append(f"{name:50s} {enc:18s} {shp}")
        f.visititems(visit)
    return "\n".join(lines)


def iter_rows(path, key=C.UMI_LAYER, chunk=C.CHUNK, rows=None):
    """CSR 행렬을 행 블록으로. rows=(start, stop) 로 일부만 (테스트용)."""
    with h5py.File(path, "r") as f:
        g = f[key]
        enc = g.attrs.get("encoding-type", "")
        if isinstance(g, h5py.Dataset):  # dense
            n = g.shape[0]
            r0, r1 = rows or (0, n)
            for i in range(r0, r1, chunk):
                j = min(i + chunk, r1)
                yield i, j, sp.csr_matrix(g[i:j])
            return
        assert enc == "csr_matrix", f"{key}: {enc} (csr 만 지원, csc 면 변환 필요)"
        shape = tuple(g.attrs["shape"])
        indptr = g["indptr"][:]
        r0, r1 = rows or (0, shape[0])
        for i in range(r0, r1, chunk):
            j = min(i + chunk, r1)
            a, b = indptr[i], indptr[j]
            data = g["data"][a:b]
            ind = g["indices"][a:b]
            yield i, j, sp.csr_matrix((data, ind, indptr[i:j + 1] - a), shape=(j - i, shape[1]))
