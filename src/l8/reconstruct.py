"""L8 spectral-domain OCT. All FFT amplitudes are unscaled detector-count sums."""
import hashlib
import json
import platform

import numpy as np
import scipy
from scipy import fft

from ..shared.paths import ROOT, CAL, OUT, CACHE
from ..shared.reconstruction import N, calibration, interpolation_matrix, transform

RAW = ROOT / "dataset/L8.raw"
META = ROOT / "dataset/L8_metadata.txt"
Z0, Z1 = 130, 370


def concentration(z):
    power = abs(z[:, Z0:Z1])**2
    p = power / power.mean()
    return float(np.mean(p * np.log(p + 1e-9)))


def main():
    OUT.mkdir(exist_ok=True)
    CACHE.mkdir(exist_ok=True)
    meta = dict(line.split(", ", 1) for line in META.read_text().splitlines() if line.strip())
    shape = tuple(int(meta[k]) for k in ("Bscans / Cscan", "Repeated Bscans in one position",
                                         "Ascans / Bscan", "Pixels / Ascan"))
    if shape != (128, 10, 128, N) or RAW.stat().st_size != np.prod(shape)*2:
        raise ValueError("L8 dimensions or byte count changed")
    raw = np.memmap(RAW, "<u2", "r", shape=shape)
    m, poly = calibration()
    matrix = interpolation_matrix(m)
    bg = raw.mean((0, 1, 2)).astype("f")
    lines = raw[::16, 5, ::2].reshape(-1, N) - bg
    focus = dict(uncalibrated=concentration(fft.rfft(lines)),
                 cubic_inverse=concentration(transform(lines, interpolation_matrix(poly.clip(0, N-1)))),
                 table_inverse=concentration(transform(lines, matrix)))
    volume = np.lib.format.open_memmap(CACHE / "complex.npy", "w+", "complex64",
                                       (*shape[:3], Z1-Z0))
    profile = np.zeros(N//2+1)
    changes = []
    prev = None
    for j in range(0, len(raw), 4):
        z = transform(raw[j:j+4].reshape(-1, N) - bg, matrix)
        profile += abs(z).sum(0, dtype=float)
        block = z[:, Z0:Z1].reshape(4, 10, 128, -1)
        volume[j:j+4] = block
        amp = abs(block.reshape(-1, 128, Z1-Z0))
        if prev is not None:
            amp = np.concatenate([prev, amp])
        changes.extend(abs(np.diff(amp, axis=0)).mean((1, 2)))
        prev = amp[-1:]
    volume.flush()
    np.savez(OUT / "calibration.npz", pixel=m, polynomial=poly, background=bg,
             mean_amplitude=profile / np.prod(shape[:3]))
    hashes = {}
    for path in (RAW, META, CAL):
        with path.open("rb") as f:
            hashes[path.name] = hashlib.file_digest(f, "sha256").hexdigest()
    info = dict(shape=shape, sha256=hashes, python=platform.python_version(),
                numpy=np.__version__, scipy=scipy.__version__, focus=focus,
                extrema=[int(raw.min()), int(raw.max())], zeros=int((raw == 0).sum()),
                at_1023=int((raw == 1023).sum()), inverse_max_error=float(abs(poly-m).max()),
                interframe_MAD=[float(np.mean(changes[i::10])) for i in range(10)])
    (OUT / "reconstruction.json").write_text(json.dumps(info, indent=2))
    print(info)


if __name__ == "__main__":
    main()
