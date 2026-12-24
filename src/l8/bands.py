"""Three Gaussian spectral bands, matched amplitude / complex variance."""
import numpy as np
from scipy import fft
from scipy.ndimage import uniform_filter1d
from ..shared.octa import bulk_phase, FLOOR
from ..shared.paths import OUT
from ..shared.reconstruction import N, interpolation_matrix
from .compare import SETS, summarize, write_csv
from .reconstruct import RAW, Z0, Z1


def band_scores(s):
    def pool(v):
        return uniform_filter1d(v, 11, axis=-1)
    a = abs(s)
    denom = pool((a*a).mean(1)) + FLOOR**2
    cross = (s[:, 1:]*s[:, :-1].conj()).sum(-1)
    h = bulk_phase(cross)
    c = s.copy()
    c[:, 1:] *= np.cumprod(h.conj(), axis=1)[..., None]
    return np.stack([np.sqrt(pool(v.var(1)).clip(0)/denom) for v in (a, c)])


def main():
    raw = np.memmap(RAW, "<u2", "r", shape=(128, 10, 128, N))
    cal = np.load(OUT / "calibration.npz")
    R = interpolation_matrix(cal["pixel"])
    bg = cal["background"]
    windows = np.exp(-.5*((np.arange(N)-np.array([900, 1200, 1500])[:, None])/170)**2)
    source = R @ bg
    windows *= np.linalg.norm(source)/np.linalg.norm(windows*source, axis=1)[:, None]
    keys = ("SS_NSV", "SS_NCV")
    maps = {g: {k: np.empty((128, 128), "f") for k in keys} for g in SETS}
    for j in range(0, 128, 4):
        lines = (R @ (raw[j:j+4].reshape(-1, N) - bg).T).T
        totals = {g: np.zeros((2, 4, 128, Z1-Z0), "f") for g in SETS}
        for w in windows.astype("f"):
            z = fft.rfft(lines*w, workers=6)[:, Z0:Z1].reshape(4, 10, 128, -1)
            for g, idx in SETS.items():
                totals[g] += band_scores(z[:, idx])/len(windows)
        for g in SETS:
            for k, v in zip(keys, totals[g]):
                maps[g][k][j:j+4] = v.max(-1)
    np.savez_compressed(OUT / "bands.npz", windows=windows,
                        **{g+"_"+k: v for g, d in maps.items() for k, v in d.items()})
    reg = np.load(OUT / "regions.npz")
    write_csv("bands.csv", summarize(maps, keys, reg["tissue"], reg["track"], reg["flanks"]))
    print((OUT / "bands.csv").read_text())


if __name__ == "__main__":
    main()
