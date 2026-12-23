"""Run synthetic controls and verify outputs against L8's reconstructed data."""
import csv
import numpy as np
from .compare import estimate, repeatability, METHODS, OUT, CACHE
from .reconstruct import calibration, interpolation_matrix, N
from .bands import band_scores


def check():
    m, _ = calibration()
    assert m[0] == 0 and m[-1] == N-1 and np.all(np.diff(m) > 0)
    R = interpolation_matrix(m)
    np.testing.assert_allclose(R @ np.ones(N), 1, atol=2e-7)
    q = np.arange(N)
    r = interpolation_matrix(q)
    np.testing.assert_allclose(r @ q, q)
    # Uniform k-space cosine maps to the expected depth on resampling.
    k = np.interp(q, m, q)
    y = np.fft.rfft(R @ np.cos(2*np.pi*241*k/N + .4))
    assert abs(y).argmax() == 241 and abs(np.angle(y[241])-.4) < .01
    rng = np.random.default_rng(8)
    ref = np.exp(1j*rng.normal(size=(1, 1, 32, 64))) * 1800
    common = ref * np.exp(1j*np.arange(10)[None, :, None, None]*.3)
    v = dict(estimate(common))
    assert v["RAW"].mean() > .5 and v["NCV"].max() < 1e-6
    assert v["CDV"].max() < 1e-6
    # Local phase-only change, with unchanged magnitude.
    common[:, 1::2, 15:17, 24:28] *= 1j
    v = dict(estimate(common))
    assert v["NSV"].max() < 1e-6 and v["NCV"].max() > .3 and v["CDV"].max() > .2
    data = np.load(CACHE / "complex.npy", mmap_mode="r")
    full = np.load(OUT / "full.npz")
    block = data[80:88]
    v = dict(estimate(block))
    for k in METHODS:
        assert full[k].shape == (128, 128) and np.isfinite(full[k]).all()
        np.testing.assert_allclose(v[k].max(-1), full[k][80:88])
    np.testing.assert_allclose(band_scores(block), np.stack([v["NSV"], v["NCV"]]), atol=1e-5)
    np.testing.assert_allclose(dict(estimate(abs(block).astype("F")))["NCV"], v["NSV"], atol=1e-5)
    reg = np.load(OUT / "regions.npz")
    early, late = (np.load(OUT / (g+".npz")) for g in ("early", "late"))
    with (OUT / "metrics.csv").open() as f:
        for row in csv.DictReader(f):
            k = row["method"]
            np.testing.assert_allclose(repeatability(early[k], late[k], reg["tissue"]),
                                       [float(row["early_late_r"]), float(row["early_late_Dice"])])
    print("Calibration, phase controls, magnitude ablation, L8 projections and split metrics passed.")


if __name__ == "__main__":
    check()
