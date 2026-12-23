# OCT angiography experiments

- [src/l8/](src/l8/) contains the L8 reconstruction, algorithm comparison, checks and report generation.
- [src/l2/](src/l2/) processes the 40 GiB acquisition in batches using the L8 calibration and methods. See [L2 images and run instructions](results/L2/README.md).

Run the modules from the repository root. Data, caches and outputs remain in `dataset/`, `work/` and `results/`. L2 reads its raw file from the external drive.

## L8 results

Open [the illustrated report](REPORT.md) or the self-contained [HTML version](L8_report.html). The full-band comparison is in [results/comparison.png](results/comparison.png). The first row preserves native sampling and the second is smoothed for viewing.

## Reproduce L8

Use Python 3.14 (tested on 3.14.6) with the supplied `dataset/L8.raw`, `dataset/L8_metadata.txt` and `850nmCalibrationCurve_0904.xlsx` in their original locations. The scripts read the source files and replace their own derived outputs on rerun. Allow at least 400 MiB for generated files and several GiB of available RAM.

```powershell
python -m pip install -r requirements.txt
python -m src.l8.reconstruct
python -m src.l8.compare
python -m src.l8.bands
python -m src.l8.supplement
python -m src.l8.checks
python -m src.l8.figures
python -m src.l8.render_report
```

- `reconstruct.py` checks dimensions, records SHA-256 hashes, and writes `work/complex.npy` in [y, repeat, x, depth] order. Depth index 0 corresponds to FFT bin 130. The cache is about 300 MiB and excluded from Git.
- `compare.py` generates the principal maps, split comparisons and parameter sensitivity. `bands.py` rereads the spectra for the three-band comparison. `supplement.py` checks row variation, projection choices and reduced repeat counts.
- `checks.py` tests a synthetic calibrated reflector, common phase, local phase-only motion, the amplitude ablation, and consistency of real projections and repeat metrics. `figures.py` generates the PNGs. `render_report.py` embeds them in the HTML. The narrative and rounded table in REPORT.md describe L8 and are fixed, so update them if changing data or settings.

## Data products in results/

All en face arrays are [y, x] and retain acquisition order. Use these floating-point maps for analysis. The 128 × 128 PNGs have display scaling recorded in `display.csv`. Files ending in `_native.png` have no lateral smoothing. Files ending in `_display.png` use the filter described in the report.

```python
import numpy as np
m = np.load("results/full.npz")
amplitude, phase_sensitive = m["NSV"], m["NCV"]
z = np.load("results/peak_bins.npz")["NCV"]  # absolute bin of the maximum
cross = np.load("results/cross_sections.npz")["NCV_86"]  # [x, depth]
```

| File | Contents |
|---|---|
| reconstruction.json, calibration.npz | Hashes, dimensions, detector QC, software, pixel maps, mean spectrum and FFT profile |
| full, early, late, even, odd (.npz) | All ten, first five, last five, zero-based even and zero-based odd repeats |
| regions.npz | Shared tissue, track and flanks masks plus peak mean amplitude |
| metrics.csv, sensitivity.csv | Native map comparisons and settings sweep |
| bands.npz, bands.csv | Windows, split and full three-band projections and metrics |
| cross_sections.npz, peak_bins.npz | OCT and method slices at y = 51, 86, 103 and full-volume peak indices |
| row_variation.csv, pairs.csv | Row changes and individual two-repeat tests against eight remaining repeats |
| projections.csv, alternate_maps.npz, gate.npy | Secondary projections, ten-repeat maps and accepted depth counts |

Method codes follow the report. ISV means intensity SV, AD means regularized amplitude decorrelation, RAW means unstabilized complex SD, and SS denotes three Gaussian bands. In the supplementary sweep AAD is mean absolute amplitude difference, CSD is unnormalized complex SD and local uses each A-line's own phase estimate. The projection suffixes mean maximum after averaging 11 bins (max), gated sum (sum), gated sum of square roots (root), whole-slab root mean square (rms), or maximum 11-bin RMS divided by the fourth root of pooled squared mean amplitude plus 800² (soft).
