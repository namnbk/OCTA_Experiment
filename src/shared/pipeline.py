"""Two-pass OCTA for little-endian uint16 repeated B-scans."""
from concurrent.futures import ThreadPoolExecutor
from math import prod
from time import perf_counter

import numpy as np
from scipy.ndimage import uniform_filter1d

from .octa import FLOOR, METHODS, bulk_phase
from .paths import CACHE, arguments
from .reconstruction import calibration, interpolation_matrix, transform


def rows(spec):
    count = prod(spec.shape[1:])
    with spec.raw.open("rb") as f:
        for _ in range(spec.shape[0]):
            yield np.fromfile(f, "<u2", count=count).reshape(spec.shape[1:])


def background(spec):
    spec.validate()
    CACHE.mkdir(exist_ok=True)
    start = perf_counter()
    ny, repeats, nx, samples = spec.shape
    total = np.zeros(samples, dtype=np.float64)
    for i, row in enumerate(rows(spec), 1):
        total += row.reshape(-1, samples).sum(0, dtype=np.float64)
        if i % 64 == 0 or i == ny:
            print(f"Background {i}/{ny} after {perf_counter()-start:.1f}s", flush=True)
    np.savez(spec.profile, bg=(total/(ny*repeats*nx)).astype("f"),
             mtime=spec.raw.stat().st_mtime_ns, shape=spec.shape, raw=str(spec.raw.resolve()))


def reconstruct_row(row, bg, matrix, depth):
    repeats, nx, _ = row.shape
    s = np.empty((repeats, nx, depth.stop-depth.start), "complex64")
    for rep in range(repeats):
        for i in range(0, nx, 512):
            x = slice(i, i+512)
            s[rep, x] = transform(row[rep, x]-bg, matrix, workers=1)[:, depth]
    return s


def measures(s):
    """Pool one row at a time. Phase correction reuses the complex buffer."""
    def pool(v):
        return uniform_filter1d(v, 11, axis=-1).clip(0)
    a = abs(s)
    structure = a.mean(0)
    denom = pool((a*a).mean(0)) + FLOOR**2
    sv = np.sqrt(pool(a.var(0)))
    del a
    cross = np.empty((len(s)-1, s.shape[1]), "complex64")
    for r in range(len(cross)):
        cross[r] = (s[r+1] * s[r].conj()).sum(-1)
    s[1:] *= np.cumprod(bulk_phase(cross).conj(), axis=0)[..., None]
    ncv = np.sqrt(pool(s.var(0)) / denom)
    return structure, sv, ncv, sv / np.sqrt(denom)


def process_row(row, bg, matrix, depth):
    structure, sv, ncv, normalized = measures(reconstruct_row(row, bg, matrix, depth))
    maps = {"OCT": structure.max(-1), "NSV": normalized.max(-1)}
    for name, values in zip(METHODS, (sv, ncv)):
        maps[name] = values.max(-1)
        maps[name+"_z"] = (values.argmax(-1)+depth.start).astype(np.min_scalar_type(depth.stop-1))
        maps[name+"_sum"] = (values*(structure > 300)).sum(-1)
    # Average 4x4 samples for diagnostics, padding partial edge blocks only.
    nx, nz = structure.shape
    def summary(a):
        if nx % 4 or nz % 4:
            a = np.pad(a, ((0, -nx % 4), (0, -nz % 4)), mode="edge")
        return a.reshape(a.shape[0]//4, 4, a.shape[1]//4, 4).mean((1, 3))
    return maps, np.stack([summary(a) for a in (structure, sv, ncv)])


def process(spec, workers=8):
    spec.validate()
    ny, _, nx, samples = spec.shape
    depth = spec.depth
    matrix = interpolation_matrix(calibration(spec.calibration, samples)[0])
    with np.load(spec.profile) as ref:
        bg = ref["bg"]
        if (int(ref["mtime"]) != spec.raw.stat().st_mtime_ns
                or ("shape" in ref and tuple(ref["shape"]) != spec.shape)
                or ("raw" in ref and str(ref["raw"]) != str(spec.raw.resolve()))):
            raise ValueError("Input changed. Recompute the background.")
    start = perf_counter()
    spec.target.mkdir(exist_ok=True, parents=True)
    qc = np.lib.format.open_memmap(CACHE / f"{spec.name}_qc.npy", "w+", "f",
                                   (ny, 3, (nx+3)//4, (depth.stop-depth.start+3)//4))
    maps = {}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        # Python 3.14 buffersize bounds the number of full repeat groups in memory.
        batches = pool.map(lambda row: process_row(row, bg, matrix, depth),
                           rows(spec), buffersize=workers+1)
        for y, (result, summary) in enumerate(batches):
            qc[y] = summary
            for k, arr in result.items():
                if k not in maps:
                    maps[k] = np.empty((ny, nx), dtype=arr.dtype)
                maps[k][y] = arr
            if (y+1) % 32 == 0 or y+1 == ny:
                print(f"Processed {y+1}/{ny} in {perf_counter()-start:.1f}s", flush=True)
    qc.flush()
    if not all(np.isfinite(v).all() for v in maps.values()):
        raise ValueError("Non-finite values in projection")
    np.savez(spec.target / "projections.npz", **maps, background=bg)


def main():
    from .render import render
    spec, args = arguments(__doc__)
    # Fail early for a missing or incompatible workbook before reading the raw volume.
    calibration(spec.calibration, spec.shape[-1])
    background(spec)
    process(spec, args.workers)
    render(spec)


if __name__ == "__main__":
    main()
