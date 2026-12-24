"""Reference OCTA methods for repeated complex B-scans."""
import numpy as np
from scipy.ndimage import uniform_filter1d, gaussian_filter1d

FLOOR = 400.0
METHODS = ("SV", "NCV")


def unit(x):
    return x / np.maximum(abs(x), 1e-12)


def bulk_phase(cross_sum, sigma=7):
    """Estimate a unit phasor for each adjacent pair and fast-scan location."""
    return unit(gaussian_filter1d(unit(cross_sum), sigma, axis=-1))


def estimate(s, width=11, floor=FLOOR, sigma=7):
    """Input y, repeat, x, z. Yield all methods as y, x, z arrays."""
    def pool(a):
        return uniform_filter1d(a, width, axis=-1)
    a = abs(s)
    power = a*a
    energy = power.mean(1)
    denom = pool(energy) + floor**2
    sv = a.var(1)
    yield "SV", np.sqrt(pool(sv).clip(0))
    yield "ISV", np.sqrt(pool(power.var(1)).clip(0))
    yield "NSV", np.sqrt(pool(sv).clip(0) / denom)
    cross = s[:, 1:] * s[:, :-1].conj()
    pair = (power[:, 1:] + power[:, :-1]) * .5
    # Amplitude-only control for CDV. Same pairs, window and regularizer.
    e = pool(pair.mean(1))
    yield "AD", np.sqrt((e - pool(abs(cross).mean(1))).clip(0) / (e + floor**2))
    yield "CDV", np.sqrt((e - abs(pool(cross)).mean(1)).clip(0) / (e + floor**2))
    h = bulk_phase(cross.sum(-1), sigma)[..., None]
    residual = unit(cross) * h.conj()
    phase_var = 1 - abs(residual.mean(1))
    yield "PV", pool(phase_var * (a.mean(1) > 300))
    yield "ACD", pool(abs(s[:, 1:] - s[:, :-1]*h).mean(1))
    yield "RAW", np.sqrt(pool(s.var(1)).clip(0) / denom)
    corrected = s.copy()
    corrected[:, 1:] *= np.cumprod(h.conj(), axis=1)
    yield "NCV", np.sqrt(pool(corrected.var(1)).clip(0) / denom)
