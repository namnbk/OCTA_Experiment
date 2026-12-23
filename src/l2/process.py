"""Reconstruct L2 and compute the L8 SV and phase-stabilized NCV on each repeat group."""
from concurrent.futures import ThreadPoolExecutor
from collections import deque
from time import perf_counter

import numpy as np
from scipy import fft
from scipy.ndimage import uniform_filter1d, gaussian_filter1d

from ..l8.compare import FLOOR, unit
from ..l8.reconstruct import calibration, interpolation_matrix, OUT, CACHE
from .background import PROFILE, RAW, SHAPE, validate

TARGET = OUT / "L2"
Z = slice(12, 1012)
METHODS = ("SV", "NCV")
R = interpolation_matrix(calibration()[0])


def reconstruct_row(row, bg):
    # Transform in small blocks to limit the transpose and FFT workspace.
    s = np.empty((10, 2048, Z.stop-Z.start), "complex64")
    for rep in range(10):
        for i in range(0, 2048, 512):
            x = slice(i, i+512)
            lines = row[rep, x] - bg
            s[rep, x] = fft.rfft((R @ lines.T).T, workers=1)[:, Z]
    return s


def measures(s):
    """Same operations as compare.estimate, with the y axis removed."""
    def pool(v):
        return uniform_filter1d(v, 11, axis=-1).clip(0)
    a = abs(s)
    structure = a.mean(0)
    denom = pool((a*a).mean(0)) + FLOOR**2
    sv = np.sqrt(pool(a.var(0)))
    del a
    cross = np.empty((9, s.shape[1]), "complex64")
    for r in range(9):
        cross[r] = (s[r+1] * s[r].conj()).sum(-1)
    h = unit(gaussian_filter1d(unit(cross), 7, axis=-1))
    s[1:] *= np.cumprod(h.conj(), axis=0)[..., None]
    ncv = np.sqrt(pool(s.var(0)) / denom)
    return structure, sv, ncv, sv / np.sqrt(denom)


def process(row, bg):
    structure, sv, ncv, normalized_sv = measures(reconstruct_row(row, bg))
    # Save unsmoothed, full-resolution projections plus depth summaries for QC.
    maps = {"OCT": structure.max(-1), "NSV": normalized_sv.max(-1)}
    for name, values in zip(METHODS, (sv, ncv)):
        maps[name] = values.max(-1)
        maps[name+"_z"] = (values.argmax(-1)+Z.start).astype("uint16")
        maps[name+"_sum"] = (values*(structure > 300)).sum(-1)
    # 4 x 4 averages in fast scan and depth for inspecting alternate slabs.
    qc = np.stack([a.reshape(512, 4, 250, 4).mean((1, 3)) for a in (structure, sv, ncv)])
    return maps, qc


def main():
    validate()
    TARGET.mkdir(exist_ok=True)
    with np.load(PROFILE) as ref:
        bg = ref["bg"]
        if int(ref["mtime"]) != RAW.stat().st_mtime_ns:
            raise ValueError("L2 changed after the reference was computed")
    start = perf_counter()
    qc = np.lib.format.open_memmap(CACHE / "L2_qc.npy", "w+", "f", (512, 3, 512, 250))
    maps = {}
    with ThreadPoolExecutor(max_workers=8) as pool, RAW.open("rb") as f:
        pending = deque()
        for i in range(512+10):
            if i < 512:
                row = np.fromfile(f, "<u2", count=10*2048*2048).reshape(SHAPE[1:])
                pending.append(pool.submit(process, row, bg))
            if i >= 10:
                y = i-10
                result, qc[y] = pending.popleft().result()
                for k, arr in result.items():
                    if k not in maps:
                        maps[k] = np.empty((512, 2048), dtype=arr.dtype)
                    maps[k][y] = arr
                if (y+1) % 32 == 0:
                    print(f"Processed {y+1}/512 in {perf_counter()-start:.1f}s", flush=True)
    qc.flush()
    assert all(np.isfinite(v).all() for v in maps.values())
    np.savez(TARGET / "projections.npz", **maps, background=bg)


if __name__ == "__main__":
    main()
