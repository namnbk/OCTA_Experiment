"""Display and verify the L2 projections. Source maps are never modified."""
import json

import numpy as np
from PIL import Image
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt

from .process import METHODS, TARGET


def square(a):
    """Four consecutive fast-axis samples per display pixel."""
    return a.reshape(512, 512, 4).mean(-1)


def scale(a, lo, hi, power):
    return np.rint(255*np.clip((a-lo)/(hi-lo), 0, 1)**power).astype("uint8")


def main():
    settings = {}
    with np.load(TARGET / "projections.npz") as maps:
        fig, axes = plt.subplots(1, 2, figsize=(10.65, 5.65), dpi=120, facecolor="white")
        fig.subplots_adjust(left=.012, right=.988, top=.915, bottom=.01, wspace=.025)
        for ax, k, title in zip(axes, METHODS, ("Speckle variance", "Phase-stabilized complex SD")):
            native = maps[k]
            assert native.shape == (512, 2048) and np.isfinite(native).all()
            v = square(native)
            lo, hi = np.percentile(v, (25, 99.8))
            power = .55
            settings[k] = dict(black=float(lo), white=float(hi), power=power)
            print(k, np.percentile(v, [0, 5, 25, 45, 50, 75, 90, 95, 99, 99.8, 100]))
            gray = scale(v, lo, hi, power)
            Image.fromarray(gray).save(TARGET / f"L2_{k}.png")
            Image.fromarray(native).save(TARGET / f"L2_{k}_native.tif")
            with Image.open(TARGET / f"L2_{k}_native.tif") as im:
                np.testing.assert_array_equal(np.asarray(im), native)
            ax.imshow(gray, cmap="gray", vmin=0, vmax=255, interpolation="nearest")
            ax.set_title(title, loc="left", fontsize=14, weight="bold", color="#16354a", pad=10)
            ax.axis("off")
        fig.savefig(TARGET / "L2_comparison.png")
        plt.close(fig)
    (TARGET / "display.json").write_text(json.dumps(settings, indent=2))


if __name__ == "__main__":
    main()
