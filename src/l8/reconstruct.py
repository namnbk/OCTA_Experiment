"""L8 spectral-domain OCT. All FFT amplitudes are unscaled detector-count sums."""
from pathlib import Path
from xml.etree import ElementTree
from zipfile import ZipFile
import hashlib
import json
import platform
import numpy as np
import scipy
from scipy import fft
from scipy.sparse import csr_matrix

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "dataset/L8.raw"
META = ROOT / "dataset/L8_metadata.txt"
CAL = ROOT / "850nmCalibrationCurve_0904.xlsx"
OUT = ROOT / "results"
CACHE = ROOT / "work"
Z0, Z1 = 130, 370
N = 2048


def calibration():
    # This workbook stores numeric cells directly in sheet1. No Excel execution.
    with ZipFile(CAL) as book:
        sheet = ElementTree.fromstring(book.read("xl/worksheets/sheet1.xml"))
    row = sheet.find(".//{*}row[@r='1']")
    phase = np.array([float(c.find("{*}v").text) for c in row.findall("{*}c")])
    if phase.shape != (N,) or not np.all(np.diff(phase) > 0):
        raise ValueError("Expected 2048 increasing numeric calibration values")
    pixels = np.arange(N)
    uniform = np.linspace(phase[0], phase[-1], N)
    octsharp = np.polynomial.Polynomial.fit(phase, pixels + 1, 3)(uniform) - 1
    return np.interp(uniform, phase, pixels), octsharp


def interpolation_matrix(m):
    """Catmull-Rom cubic weights. Clamp neighbors at detector boundaries."""
    i = m.astype(int)
    d = m - i
    weights = np.array([-d*(1-d)**2/2, 1-2.5*d**2+1.5*d**3,
                        d*(1+4*d-3*d**2)/2, -(1-d)*d**2/2])
    cols = np.clip(i[:, None] + np.arange(-1, 3), 0, N-1)
    return csr_matrix((weights.T.ravel(), cols.ravel(), np.arange(N+1)*4),
                      shape=(N, N), dtype=np.float32)


def transform(lines, matrix):
    return fft.rfft((matrix @ lines.T).T, workers=6)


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
