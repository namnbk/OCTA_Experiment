"""Compute a volume-wide reference from the 40 GiB L2 acquisition."""
from pathlib import Path
import time
import numpy as np
from ..l8.reconstruct import CACHE

RAW = Path(r"E:\RawData\OCTA\Albino\Part3\intact\3\L2.raw")
SHAPE = (512, 10, 2048, 2048)
PROFILE = CACHE / "L2_reference.npz"


def validate():
    if RAW.stat().st_size != int(np.prod(SHAPE))*2:
        raise ValueError("Unexpected L2 byte count")


def main():
    validate()
    CACHE.mkdir(exist_ok=True)
    start = time.perf_counter()
    sums = np.empty((512, 2048), dtype=np.float64)
    with RAW.open("rb") as f:
        for y in range(512):
            data = np.fromfile(f, "<u2", count=10*2048*2048).reshape(-1, 2048)
            sums[y] = data.sum(0, dtype=np.float64)
            if (y+1) % 64 == 0:
                print(f"Background {y+1}/512 after {time.perf_counter()-start:.1f}s", flush=True)
    np.savez(PROFILE, bg=(sums.sum(0)/np.prod(SHAPE[:3])).astype("f"),
             mtime=RAW.stat().st_mtime_ns)


if __name__ == "__main__":
    main()
