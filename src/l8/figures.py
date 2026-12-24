"""Render observed data only. Run after compare.py and bands.py."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle
from PIL import Image
from scipy.ndimage import gaussian_filter
from ..shared.paths import OUT
from .compare import METHODS, write_csv

plt.rcParams.update({"font.size": 10, "text.color": "#142d40", "axes.titleweight": "bold",
                     "axes.titlelocation": "left", "axes.spines.top": False,
                     "axes.spines.right": False, "axes.labelcolor": "#284860",
                     "xtick.color": "#284860", "ytick.color": "#284860"})
full = dict(np.load(OUT / "full.npz"))
bands = np.load(OUT / "bands.npz")
full.update({k: bands["full_"+k] for k in ("SS_NSV", "SS_NCV")})
titles = dict(METHODS, SS_NSV="Three-band amplitude", SS_NCV="Three-band complex")
limits = []


def render(v, smooth=False, ref=None):
    if smooth:
        v = gaussian_filter(v, (1.8, .8))
    lo, hi = np.percentile(v if ref is None else ref, (45, 99.8))
    return ((v-lo)/(hi-lo)).clip(0, 1)**.55, lo, hi


def panel(ax, v, title="", axes=False):
    ax.imshow(v, cmap="gray", vmin=0, vmax=1, interpolation="nearest")
    ax.set_title(title, fontsize=10, pad=6)
    if not axes:
        ax.axis("off")


def export(fig, stem):
    fig.savefig(OUT / (stem+".png"), dpi=180, facecolor="white")
    plt.close(fig)


def projection_check():
    z = np.load(OUT / "alternate_maps.npz")
    gate = np.load(OUT / "gate.npy")
    fig, axes = plt.subplots(1, 3, figsize=(9, 3.25), layout="constrained")
    panel(axes[0], (gate/80).clip(0, 1), "Accepted depth bins · 0–80")
    for ax, k, title in zip(axes[1:], ("AmpSD_root", "CSD_local_root"),
                            ("Amplitude SD", "Local complex SD")):
        v = z[k]
        lo, hi = np.percentile(v, (10, 99.8))
        panel(ax, ((v-lo)/(hi-lo)).clip(0, 1), title)
    export(fig, "projection_check")


def gallery():
    for k, v in full.items():
        for smooth in [False, True]:
            im, lo, hi = render(v, smooth)
            label = k + ("_display" if smooth else "_native")
            Image.fromarray(np.rint(im*255).astype("uint8")).save(OUT / (label+".png"))
            limits.append(dict(image=label, black=lo, white=hi, gamma=.55))
    write_csv("display.csv", limits)
    fig, axes = plt.subplots(2, 3, figsize=(9.6, 6.55), layout="constrained")
    for i, k in enumerate(("SV", "NSV", "NCV")):
        panel(axes[0, i], render(full[k])[0], titles[k])
        panel(axes[1, i], render(full[k], True)[0])
    export(fig, "comparison")
    fig, axes = plt.subplots(3, 4, figsize=(11, 8.8), layout="constrained")
    for ax, k in zip(axes.flat, ["SV", "ISV", "NSV", "AD", "PV", "ACD", "CDV", "NCV",
                                 "RAW", "SS_NSV", "SS_NCV"]):
        panel(ax, render(full[k])[0], titles[k])
    strength = np.load(OUT / "regions.npz")["strength"]
    panel(axes[-1, -1], np.clip((20*np.log10(strength)-40)/48, 0, 1), "OCT peak amplitude · dB")
    export(fig, "gallery")


def anatomy():
    reg = np.load(OUT / "regions.npz")
    b = np.load(OUT / "cross_sections.npz")
    fig, ax = plt.subplots(2, 3, figsize=(10.1, 6.6), layout="constrained")
    panel(ax[0, 0], render(full["SV"])[0], "SV measurement regions", True)
    for x in [12, 32, 52]:
        ax[0, 0].add_patch(Rectangle((x-.5, 69.5), 12, 50, fill=False,
                                     ec="#ffca56" if x == 32 else "#70e3ff",
                                     ls="-" if x == 32 else "--", lw=1.3))
    ax[0, 0].set(xlabel="Fast scan x", ylabel="Slow scan y")
    panel(ax[0, 1], reg["tissue"].astype(float), "Repeatability mask", True)
    ax[0, 1].axhline(86, color="#d25721", ls="--")
    ax[0, 1].set(xlabel="Fast scan x", ylabel="Slow scan y")
    a = ax[0, 2]
    d = np.load(OUT / "calibration.npz")["mean_amplitude"]
    a.plot(20*np.log10(d), color="#004e66", lw=1.3)
    a.axvspan(130, 370, color="#00a194", alpha=.18)
    a.set(xlabel="FFT bin", ylabel="Mean amplitude (dB re 1)", xlim=(0, 1024))
    a.set_title("Selected depth range")
    for a, k, label in zip(ax[1], ["OCT", "NSV", "NCV"],
                           ["OCT · 30–85 dB", "Normalized SV · 0–0.6", "Complex SD · 0–1"]):
        v = b[k+"_86"].T
        if k == "OCT":
            v = 20*np.log10(v)
        lo, hi = dict(OCT=(30, 85), NSV=(0, .6), NCV=(0, 1))[k]
        a.imshow(v, cmap="gray" if k == "OCT" else "inferno", vmin=lo, vmax=hi,
                 interpolation="nearest", extent=(-.5, 127.5, 369.5, 129.5), aspect="auto")
        a.set_box_aspect(1)
        a.set_title(label)
        a.set(xlabel="Fast scan x", ylabel="Depth bin")
    export(fig, "anatomy")
    fig, ax = plt.subplots(2, 3, figsize=(9, 6.25), layout="constrained")
    for row, k in enumerate(["NSV", "NCV"]):
        for a, g, label in zip(ax[row], ("early", "late", "full"), ("1–5", "6–10", "1–10")):
            v = np.load(OUT / (g+".npz"))[k]
            panel(a, render(v, ref=full[k])[0], f"{k}  /  repeats {label}")
    export(fig, "splits")


if __name__ == "__main__":
    gallery()
    anatomy()
    projection_check()
