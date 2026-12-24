"""Validate a two-method run or the extended L8 study."""
import csv
import json
import numpy as np
from PIL import Image

from .octa import estimate, METHODS
from .paths import CAL, OUT, CACHE, arguments
from .reconstruction import calibration, interpolation_matrix, transform
from .render import scale, bin_columns


def check_map(a, shape):
    if a.shape != shape or not np.isfinite(a).all():
        raise ValueError(f"Expected a finite projection of shape {shape}")


def controls(spec):
    n = spec.shape[-1]
    m, _ = calibration(spec.calibration, n)
    assert m[0] == 0 and m[-1] == n-1 and np.all(np.diff(m) > 0)
    R = interpolation_matrix(m)
    np.testing.assert_allclose(R @ np.ones(n), 1, atol=2e-7)
    q = np.arange(n)
    r = interpolation_matrix(q)
    np.testing.assert_allclose(r @ q, q)
    # The bin-241 phase tolerance was established on the supplied 850 nm curve.
    if spec.calibration.resolve() == CAL.resolve():
        k = np.interp(q, m, q)
        y = np.fft.rfft(R @ np.cos(2*np.pi*241*k/n + .4))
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


def check_study():
    """Extra checks for the original nine-method experiment and split metrics."""
    from ..l8.compare import repeatability, METHODS
    from ..l8.bands import band_scores

    data = np.load(CACHE / "complex.npy", mmap_mode="r")
    full = np.load(OUT / "full.npz")
    sample = slice(80, 88)
    block = data[sample]
    v = dict(estimate(block))
    for k in METHODS:
        check_map(full[k], (data.shape[0], data.shape[2]))
        np.testing.assert_allclose(v[k].max(-1), full[k][sample])
    np.testing.assert_allclose(band_scores(block), np.stack([v["NSV"], v["NCV"]]), atol=1e-5)
    np.testing.assert_allclose(dict(estimate(abs(block).astype("F")))["NCV"], v["NSV"], atol=1e-5)
    reg = np.load(OUT / "regions.npz")
    early, late = (np.load(OUT / (g+".npz")) for g in ("early", "late"))
    with (OUT / "metrics.csv").open() as f:
        for row in csv.DictReader(f):
            k = row["method"]
            np.testing.assert_allclose(repeatability(early[k], late[k], reg["tissue"]),
                                       [float(row["early_late_r"]), float(row["early_late_Dice"])])


def check_projections(spec):
    spec.validate()
    ny, repeats, nx, samples = spec.shape
    depth = spec.depth
    matrix = interpolation_matrix(calibration(spec.calibration, samples)[0])
    raw = np.memmap(spec.raw, "<u2", mode="r", shape=spec.shape)
    settings = json.loads((spec.target / "display.json").read_text())
    with np.load(spec.target / "projections.npz") as maps:
        for k in METHODS:
            a = maps[k]
            check_map(a, (ny, nx))
            if nx > 1 and (np.ptp(a, axis=1) == 0).any():
                raise ValueError(f"Constant row in {k}")
            peak = maps[k+"_z"]
            if not ((peak >= depth.start) & (peak < depth.stop)).all():
                raise ValueError(f"Invalid peak depth in {k}")
            p = settings[k]
            rendered = scale(bin_columns(a, spec.bin_x), p["black"], p["white"], p["power"])
            with Image.open(spec.target / f"{spec.name}_{k}.png") as im:
                np.testing.assert_array_equal(rendered, np.asarray(im))
            with Image.open(spec.target / f"{spec.name}_{k}_native.tif") as im:
                np.testing.assert_array_equal(a, np.asarray(im))

        # Include the phase filter's full support, even on narrow or edge strips.
        width = min(128, nx)
        for y, fraction in [(0, .8), (ny//2, .32), (ny-1, .63)]:
            x = round((nx-width)*fraction)
            left, right = max(0, x-40), min(nx, x+width+40)
            lines = raw[y, :, left:right].reshape(-1, samples)-maps["background"]
            z = transform(lines, matrix)[:, depth].reshape(1, repeats, right-left, -1)
            for k, v in estimate(z):
                if k in (*METHODS, "NSV"):
                    expected = v[0, x-left:x-left+width].max(-1)
                    np.testing.assert_allclose(expected, maps[k][y, x:x+width],
                                               atol=1e-5, rtol=1e-5)
            print("Verified row", y)


def main():
    spec, args = arguments(__doc__, checking=True)
    controls(spec)
    if args.study:
        check_study()
    else:
        check_projections(spec)
    print(f"{spec.name} validation passed.")


if __name__ == "__main__":
    main()
