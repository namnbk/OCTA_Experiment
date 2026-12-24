"""Export en face projections as native TIFFs and contrast-scaled PNGs."""
import json

import numpy as np
from PIL import Image
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt

from .octa import METHODS


def bin_columns(a, factor):
    """Average consecutive fast-axis samples per display pixel."""
    return a.reshape(a.shape[0], -1, factor).mean(-1)


def scale(a, lo, hi, power):
    if hi <= lo:
        raise ValueError("Insufficient contrast for display. Check the input and depth interval.")
    return np.rint(255*np.clip((a-lo)/(hi-lo), 0, 1)**power).astype("uint8")


def print_overlap(maps):
    """Compare the brightest deciles before rescaling or lateral averaging."""
    phase = maps["NCV"]
    b = phase >= np.percentile(phase, 90)
    for name in ("SV", "NSV"):
        values = maps[name]
        a = values >= np.percentile(values, 90)
        shared = np.count_nonzero(a & b)
        dice = 2 * shared / (a.sum() + b.sum())
        print(f"{name} vs NCV, top 10%: {shared:,} shared pixels, Dice {dice:.3f}")


def render(spec):
    target = spec.target
    settings = {}
    with np.load(target / "projections.npz") as maps:
        print_overlap(maps)
        fig, axes = plt.subplots(1, 2, figsize=(10.65, 5.65), dpi=120, facecolor="white")
        fig.subplots_adjust(left=.012, right=.988, top=.915, bottom=.01, wspace=.025)
        for ax, k, title in zip(axes, METHODS, ("Speckle variance", "Phase-stabilized complex SD")):
            native = maps[k]
            assert native.shape == (spec.shape[0], spec.shape[2]) and np.isfinite(native).all()
            v = bin_columns(native, spec.bin_x)
            lo, hi = np.percentile(v, (25, 99.8))
            power = .55
            settings[k] = dict(black=float(lo), white=float(hi), power=power)
            print(k, np.percentile(v, [0, 5, 25, 45, 50, 75, 90, 95, 99, 99.8, 100]))
            gray = scale(v, lo, hi, power)
            Image.fromarray(gray).save(target / f"{spec.name}_{k}.png")
            Image.fromarray(native).save(target / f"{spec.name}_{k}_native.tif")
            with Image.open(target / f"{spec.name}_{k}_native.tif") as im:
                np.testing.assert_array_equal(np.asarray(im), native)
            ax.imshow(gray, cmap="gray", vmin=0, vmax=255, interpolation="nearest")
            ax.set_title(title, loc="left", fontsize=14, weight="bold", color="#16354a", pad=10)
            ax.axis("off")
        fig.savefig(target / f"{spec.name}_comparison.png")
        plt.close(fig)
    (target / "display.json").write_text(json.dumps(settings, indent=2))
