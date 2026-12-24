"""850 nm detector calibration and full-band spectral-domain OCT reconstruction."""
from xml.etree import ElementTree
from zipfile import ZipFile

import numpy as np
from scipy import fft
from scipy.sparse import csr_matrix

from .paths import CAL

N = 2048


def calibration(path=CAL, samples=N):
    # This workbook stores numeric cells directly in sheet1. No Excel execution.
    with ZipFile(path) as book:
        sheet = ElementTree.fromstring(book.read("xl/worksheets/sheet1.xml"))
    row = sheet.find(".//{*}row[@r='1']")
    phase = np.array([float(c.find("{*}v").text) for c in row.findall("{*}c")])
    if (phase.shape != (samples,) or not np.isfinite(phase).all()
            or not np.all(np.diff(phase) > 0)):
        raise ValueError(f"Expected {samples} increasing numeric calibration values")
    pixels = np.arange(samples)
    uniform = np.linspace(phase[0], phase[-1], samples)
    octsharp = np.polynomial.Polynomial.fit(phase, pixels + 1, 3)(uniform) - 1
    return np.interp(uniform, phase, pixels), octsharp


def interpolation_matrix(m):
    """Catmull-Rom cubic weights. Clamp neighbors at detector boundaries."""
    i = m.astype(int)
    d = m - i
    weights = np.array([-d*(1-d)**2/2, 1-2.5*d**2+1.5*d**3,
                        d*(1+4*d-3*d**2)/2, -(1-d)*d**2/2])
    n = len(m)
    cols = np.clip(i[:, None] + np.arange(-1, 3), 0, n-1)
    return csr_matrix((weights.T.ravel(), cols.ravel(), np.arange(n+1)*4),
                      shape=(n, n), dtype=np.float32)


def transform(lines, matrix, *, workers=6):
    return fft.rfft((matrix @ lines.T).T, workers=workers)
