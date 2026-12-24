"""Within-volume comparisons. Metrics use native projections before any display changes."""
import csv
import numpy as np
from ..shared.octa import estimate
from ..shared.paths import OUT, CACHE
from .reconstruct import Z0

METHODS = {
    "SV": "Amplitude SV", "ISV": "Intensity SV", "NSV": "Normalized SV",
    "AD": "Amplitude decorrelation", "PV": "Circular phase variance",
    "ACD": "Complex difference", "CDV": "Local CDV",
    "NCV": "Stabilized complex SD", "RAW": "Uncorrected complex SD",
}


def project(data, repeats, keep=False, **kwargs):
    maps = {k: np.empty((128, 128), "f") for k in METHODS}
    if keep:
        bscans = {}
        peaks = {}
    for j in range(0, 128, 8):
        rows = slice(j, j+8)
        s = data[rows, repeats]
        for k, v in estimate(s, **kwargs):
            maps[k][rows] = v.max(-1)
            if keep:
                if j == 0:
                    peaks[k] = np.empty((128, 128), "i2")
                peaks[k][rows] = v.argmax(-1) + Z0
                for y in (51, 86, 103):
                    if j <= y < j+8:
                        bscans[f"{k}_{y}"] = v[y-j]
        if keep:
            for y in (51, 86, 103):
                if j <= y < j+8:
                    bscans[f"OCT_{y}"] = abs(s[y-j]).mean(0)
    if keep:
        np.savez_compressed(OUT / "cross_sections.npz", **bscans)
        np.savez_compressed(OUT / "peak_bins.npz", **peaks)
    return maps


def repeatability(a, b, mask):
    u, v = a[mask], b[mask]
    x, y = u >= np.percentile(u, 90), v >= np.percentile(v, 90)
    return np.corrcoef(u, v)[0, 1], 2*(x & y).sum() / (x.sum()+y.sum())


def contrast(image, roi, flanks):
    u, v = image[roi], image[flanks]
    cnr = (u.mean()-v.mean()) / np.sqrt(u.var()+v.var())
    coverage = (u > np.percentile(v, 95)).mean()
    return [cnr, coverage, u.mean(), v.mean()]


def write_csv(name, rows):
    with (OUT / name).open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def summarize(maps, keys, tissue, roi, flanks):
    rows = []
    for k in keys:
        im = maps["full"][k]
        r, dice = repeatability(maps["early"][k], maps["late"][k], tissue)
        r2, dice2 = repeatability(maps["even"][k], maps["odd"][k], tissue)
        cnr, cov, fg, bg = contrast(im, roi, flanks)
        rows.append(dict(method=k, CNR=cnr, coverage=cov, early_late_r=r,
                         early_late_Dice=dice, even_odd_r=r2, even_odd_Dice=dice2,
                         track_mean=fg, flank_mean=bg))
    return rows


SETS = dict(full=slice(None), early=slice(5), late=slice(5, 10),
            even=slice(0, 10, 2), odd=slice(1, 10, 2))


def main():
    data = np.load(CACHE / "complex.npy", mmap_mode="r")
    structure = abs(data).mean(1)
    strength = structure.max(-1)
    tissue = strength > 1000
    y, x = np.indices(tissue.shape)
    # Exploratory regions based on the lower track visible in the original SV map.
    band = (y >= 70) & (y < 120) & tissue
    roi = band & (x >= 32) & (x < 44)
    flanks = band & (((x >= 12) & (x < 24)) | ((x >= 52) & (x < 64)))
    print("tissue, track, flanks", tissue.sum(), roi.sum(), flanks.sum())
    np.savez(OUT / "regions.npz", tissue=tissue, track=roi, flanks=flanks, strength=strength)
    maps = {}
    for group, idx in SETS.items():
        maps[group] = project(data, idx, keep=group == "full")
        np.savez_compressed(OUT / (group + ".npz"), **maps[group])
    rows = summarize(maps, METHODS, tissue, roi, flanks)
    write_csv("metrics.csv", rows)
    print((OUT / "metrics.csv").read_text())
    rows = []
    for width, floor in [(11, 400), (5, 400), (21, 400), (11, 200), (11, 800)]:
        group = maps["full"] if (width, floor) == (11, 400) else project(
            data, slice(None), width=width, floor=floor)
        for k in ("NSV", "NCV", "AD", "CDV"):
            cnr, cov, _, _ = contrast(group[k], roi, flanks)
            rows.append(dict(method=k, width=width, floor=floor, CNR=cnr, coverage=cov))
    write_csv("sensitivity.csv", rows)


if __name__ == "__main__":
    main()
