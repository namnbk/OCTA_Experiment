# OCT angiography experiments

- [L2 report](L2_REPORT.md) and [L2 images](results/L2/README.md) compare speckle variance (SV) with phase-stabilized normalized complex SD (NCV).
- [L8 report](REPORT.md) covers the extended method comparison. The [comparison figure](results/comparison.png) shows native sampling above and smoothed display copies below.

## Run the same two methods on a scan

Use Python 3.14 and run these commands from the repository root. The two-method pipeline needs `requirements.txt`, `src/__init__.py` and [src/shared/](src/shared/) including the calibration workbook. Supply the raw scan separately. Install dependencies once.

```powershell
python -m pip install -r requirements.txt
```

Choose the preset matching your acquisition. For L2, change the example path to your copy of the 40 GiB file. L8 defaults to `dataset/L8.raw`.

```powershell
$env:OCTA_L2_RAW = 'D:\data\L2.raw'
python -m src.shared.pipeline L2
python -m src.shared.checks L2
```

```powershell
python -m src.shared.pipeline L8
python -m src.shared.checks L8
```

These commands write `results/L2/` or `results/L8/`. Each contains `projections.npz`, native float32 TIFFs, contrast-scaled PNGs, a side-by-side comparison and `display.json`. Temporary files go to `work/`. Reusing a name replaces that run's outputs. The L8 two-method run leaves the original extended study in `results/` intact.

### New acquisitions

Use a new name and pass the same acquisition settings to both commands. This PowerShell example assumes 320 positions, five repeats, 640 A-scans, 2,048 detector samples and a selected depth range of bins 30–599. Replace those values for your scan.

```powershell
$scan = 'Eye03', '--raw', 'D:\data\Eye03.raw', '--shape', '320', '5', '640', '2048', '--depth', '30', '600', '--bin-x', '2'
python -m src.shared.pipeline @scan
python -m src.shared.checks @scan
```

- The raw layout is headerless little-endian unsigned 16-bit [slow position, repeated B-scan, fast A-scan, detector sample]. At least two repeats must be contiguous at each position.
- `--depth START STOP` uses zero-based FFT bins with an exclusive stop. `--bin-x` averages adjacent columns for display and must divide the fast-axis width. It defaults to 1 for new scans.
- The supplied `src/shared/850nmCalibrationCurve_0904.xlsx` applies to the original spectrometer. For another calibration, pass `--calibration path.xlsx` to both commands. The first row of sheet 1 must contain one increasing numeric value per detector sample.
- `--workers` controls processing concurrency. The default is eight. Use a smaller value on memory-limited systems.
- Shared validation runs synthetic calibration and phase controls, checks exported pixels and peak depths, and compares samples at the first, middle and last positions with the reference algorithms.

For the separate L2 stages, see the [L2 instructions](results/L2/README.md). To redraw existing L2 projections without reading the raw data, run `python -m src.l2.render`.

## Reproduce the extended L8 study

Keep `src/l8/` in addition to the shared files, `dataset/L8.raw` and `dataset/L8_metadata.txt`. The study needs about 400 MiB of generated files and several GiB of available RAM.

```powershell
python -m src.l8.reconstruct
python -m src.l8.compare
python -m src.l8.bands
python -m src.l8.supplement
python -m src.shared.checks L8 --study
python -m src.l8.figures
```

The `--study` option checks the cached complex volume, all nine full-band methods, magnitude-only control, band implementation and split-repeat metrics. The numerical results in the Markdown reports describe the original acquisitions and must be reviewed if the inputs change.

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
