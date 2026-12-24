"""Post hoc sensitivity analyses. All metrics use unscaled maps."""
import numpy as np
from scipy.ndimage import uniform_filter1d, gaussian_filter1d
from ..shared.octa import unit
from ..shared.paths import OUT, CACHE
from .compare import project, write_csv, repeatability, contrast

reg = np.load(OUT / "regions.npz")
data = np.load(CACHE / "complex.npy", mmap_mode="r")


def stripes():
    rows = []
    for k, v in np.load(OUT / "full.npz").items():
        masked = np.where(reg["tissue"], v, np.nan)
        centers = np.nanmedian(masked, axis=1)
        scale = np.diff(np.nanpercentile(masked, (50, 99)))[0]
        rows.append(dict(method=k, row_index=np.mean(abs(np.diff(centers)))/scale))
    write_csv("row_variation.csv", rows)
    print(rows, flush=True)


def pairs():
    rows = []
    for i in range(0, 10, 2):
        res = project(data, slice(i, i+2))
        ref = project(data, [j for j in range(10) if j//2 != i//2])
        for k, image in res.items():
            if k == "PV":  # circular variance of one increment is degenerate
                continue
            cnr, coverage, _, _ = contrast(image, reg["track"], reg["flanks"])
            a, b = repeatability(image, ref["NSV"], reg["tissue"])
            c, d = repeatability(image, ref["SV"], reg["tissue"])
            rows.append(dict(first_repeat=i+1, method=k, CNR=cnr, coverage=coverage,
                             r_NSV=a, Dice_NSV=b, r_SV=c, Dice_SV=d))
    write_csv("pairs.csv", rows)


def alternatives(s):
    a = abs(s)
    p = s[:, 1:]*s[:, :-1].conj()
    h = unit(p.sum(-1))[..., None]
    yield "AmpSD", a.std(1)
    yield "AAD", abs(a[:, 1:]-a[:, :-1]).mean(1)
    for name, g in [("local", h), ("smooth", unit(gaussian_filter1d(h, 7, axis=-2)))]:
        c = s.copy()
        c[:, 1:] *= np.cumprod(g.conj(), 1)
        yield "CSD_"+name, c.std(1)
        yield "ACD_"+name, abs(s[:, 1:]-s[:, :-1]*g).mean(1)


def alternate_maps(block):
    out = {}
    for j in range(0, 128, 8):
        s = block[j:j+8]
        b = abs(s).mean(1)
        for k, v in alternatives(s):
            soft = uniform_filter1d(v**2, 11) / np.sqrt(uniform_filter1d(b**2, 11)+800**2)
            for name, m in [("max", uniform_filter1d(v, 11).max(-1)),
                            ("sum", (v*(b>300)).sum(-1)),
                            ("root", (np.sqrt(v)*(b>300)).sum(-1)),
                            ("rms", np.sqrt((v**2).mean(-1))),
                            ("soft", np.sqrt(soft).max(-1))]:
                out.setdefault((k, name), []).append(m)
    return {k: np.vstack(v) for k, v in out.items()}


def projections():
    m, u, v = (alternate_maps(d) for d in (data, data[:, :5], data[:, 5:]))
    np.savez_compressed(OUT / "alternate_maps.npz",
                        **{key+"_"+p: z for (key, p), z in m.items()})
    gate = (abs(data).mean(1) > 300).sum(-1)
    np.save(OUT / "gate.npy", gate)
    print("Gate CNR, coverage", contrast(gate, reg["track"], reg["flanks"])[:2])
    for name in ("AmpSD", "CSD_local"):
        mask = reg["tissue"]
        print(name, "association with gate", np.corrcoef(gate[mask], m[name, "root"][mask])[0, 1])
    rows = []
    for k, image in m.items():
        cnr, cov, _, _ = contrast(image, reg["track"], reg["flanks"])
        r, dice = repeatability(u[k], v[k], reg["tissue"])
        rows.append(dict(method=k[0], projection=k[1], CNR=cnr, coverage=cov, r=r, Dice=dice))
    write_csv("projections.csv", rows)


if __name__ == "__main__":
    stripes()
    projections()
    pairs()
