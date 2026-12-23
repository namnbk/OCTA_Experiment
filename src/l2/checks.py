"""Cross-check the two saved L2 images against the L8 implementation."""
import json
import numpy as np
from PIL import Image
from ..l8.compare import estimate
from ..l8.reconstruct import transform
from .background import RAW, SHAPE
from .process import TARGET, Z, R, METHODS
from .render import scale, square


def main():
    s = np.memmap(RAW, "<u2", mode="r", shape=SHAPE)
    settings = json.loads((TARGET / "display.json").read_text())
    with np.load(TARGET / "projections.npz") as maps:
        for k in METHODS:
            a = maps[k]
            assert a.shape == (512, 2048) and np.isfinite(a).all()
            assert (np.ptp(a, axis=1)>0).all()
            assert ((maps[k+"_z"] >= Z.start) & (maps[k+"_z"] < Z.stop)).all()
            p = settings[k]
            rendered = scale(square(a), p["black"], p["white"], p["power"])
            with Image.open(TARGET / f"L2_{k}.png") as im:
                np.testing.assert_array_equal(rendered, np.asarray(im))
            with Image.open(TARGET / f"L2_{k}_native.tif") as im:
                np.testing.assert_array_equal(a, np.asarray(im))
        # Original code paths on the first, center and final groups. A 40-column
        # margin keeps the check independent of Gaussian boundary handling.
        for y, x in [(0, 1500), (256, 610), (511, 1200)]:
            lines = s[y, :, x-40:x+168].reshape(-1, 2048)-maps["background"]
            z = transform(lines, R)[:, Z].reshape(1, 10, 208, -1)
            for k, v in estimate(z):
                if k in (*METHODS, "NSV"):
                    np.testing.assert_allclose(v[0, 40:-40].max(-1), maps[k][y, x:x+128],
                                               atol=1e-5, rtol=1e-5)
            print("Verified row", y)
    print("All rows populated. Native TIFFs and display PNGs match the projections.")


if __name__ == "__main__":
    main()
