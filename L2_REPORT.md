# L2 · En face OCT angiography of a newt eye

**40 GiB acquisition · 512 positions · 10 repeated B-scans per position · 850 nm calibration**

The phase-stabilized image makes branching vessel-like tracks easier to follow along the lower and outer edges of the eye. Both methods show a bright ring around the central opening. Horizontal bands remain visible in the phase-sensitive map, particularly across the center. This single acquisition has no independent vessel labels.

![The speckle variance image on the left shows a bright ring and faint peripheral branches. The phase-stabilized image on the right shows a more conspicuous branching network and horizontal streaks.](results/L2/L2_comparison.png)

*Each image averages four adjacent fast-axis samples to give 512 × 512 display pixels. Each uses its own 25th and 99.8th percentile limits, clipping and a power of 0.55. The underlying maps retain 2,048 × 512 samples. The square view follows the companion images and does not establish physical pixel spacing.*

## What the comparison shows

Amplitude speckle variance (SV) uses magnitude alone. Phase-stabilized normalized complex standard deviation (NCV) uses magnitude and phase, and divides by local signal power with a floor. To check the effect of normalization, we also compared NCV with normalized amplitude speckle variance (NSV) using the same denominator.

| Full-field comparison | Shared bright pixels | Dice overlap |
|:--|--:|--:|
| SV versus NCV | 74,888 | 0.714 |
| NSV versus NCV | 91,539 | 0.873 |

For each native map, select pixels at or above its 90th percentile before averaging or display scaling. Each set contains 104,858 pixels. Dice is twice the shared count divided by the sum of the two set sizes. Normalizing the amplitude baseline brought its selected locations closer to NCV. **The visible difference between SV and NCV cannot be assigned to phase alone.** Overlap measures agreement between methods. It cannot determine which pixels contain flowing blood.

The [shared renderer](src/shared/render.py) prints both scores from [the saved native projections](results/L2/projections.npz). The [extended L8 study](REPORT.md#how-the-comparison-works) uses Dice for a different question, comparing repeat groups within each method over a tissue mask.

## Files needed to reproduce L2

Keep [src/shared/](src/shared/), [`src/__init__.py`](src/__init__.py) and [requirements.txt](requirements.txt) relative to the repository root. The shared pipeline runs independently of the L8 study. Keep [src/l2/](src/l2/) as well if you want to run individual stages.

| File or directory | Purpose |
|:--|:--|
| `L2.raw` supplied separately | Original 42,949,672,960-byte file, stored anywhere accessible |
| [requirements.txt](requirements.txt) | Tested Python dependencies |
| [`src/__init__.py`](src/__init__.py), [`src/shared/__init__.py`](src/shared/__init__.py) | Python package structure |
| [src/shared/850nmCalibrationCurve_0904.xlsx](src/shared/850nmCalibrationCurve_0904.xlsx) | 2,048 calibration values in row 1 |
| [src/shared/paths.py](src/shared/paths.py), [src/shared/reconstruction.py](src/shared/reconstruction.py) | Dataset presets, file locations, inverse calibration, cubic interpolation and FFT |
| [src/shared/octa.py](src/shared/octa.py) | Reference OCTA methods, power floor and bulk phase correction |
| [src/shared/pipeline.py](src/shared/pipeline.py) | Background estimation, batched reconstruction, SV, NCV and depth projections |
| [src/shared/render.py](src/shared/render.py), [src/shared/checks.py](src/shared/checks.py) | Image export, overlap scores and validation |
| [src/l2/](src/l2/) (optional) | Shortcuts for individual background, processing and rendering stages |

## Run from the repository root

Tested with 64-bit Python 3.14.6 on Windows. These PowerShell commands use an isolated environment. Substitute your full path to the original raw file. The original workstation uses `E:\RawData\OCTA\Albino\Part3\intact\3\L2.raw` by default.

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
$env:OCTA_L2_RAW = 'D:\data\L2.raw'
.\.venv\Scripts\python.exe -m src.shared.pipeline L2
.\.venv\Scripts\python.exe -m src.shared.checks L2
```

The pipeline reads the 40 GiB source twice, first for the background and again for reconstruction and projection. It then renders the images. The original CPU run took about 5 min 31 s and 2 min 52 s for the two passes. Timing depends on storage and CPU speed. Processing defaults to eight workers and requires several GiB of free RAM. Add `--workers 2` to the pipeline command to reduce memory use. Allow about 1 GiB for generated outputs and caches in addition to the input and Python environment. Reruns replace derived files under `work/` and `results/L2/`.

**Redraw the checked-in images without raw data.** Keep the optional [L2 rendering shortcut](src/l2/render.py) and [results/L2/projections.npz](results/L2/projections.npz). After installation, run `.\.venv\Scripts\python.exe -m src.l2.render`. It redraws the figures and prints the overlap scores. The [individual processing stages](results/L2/README.md#reproduce) are also available separately.

For different scan dimensions, repeat counts, calibration workbooks or depth ranges, see the [new acquisition example](README.md#new-acquisitions). This report describes the original L2 acquisition.

## Processing and verification

Read little-endian unsigned 16-bit samples in [position, repeat, A-scan, detector] order with shape [512, 10, 2048, 2048]. Subtract the volume mean spectrum, invert the calibration curve onto a uniform grid, interpolate the spectra with a four-point cubic kernel and take the FFT. Both methods use all ten repeats and project the maximum over depth bins 12–1011 inclusive. The wide range follows the curved eye but can combine signals from different depths.

- **SV** takes the square root of the 11-bin axial average of temporal amplitude variance.
- **NCV** estimates adjacent-repeat phase shifts from depth-summed complex cross-products, smooths unit phasors across the fast axis with Gaussian σ = 7 samples, and applies cumulative phase correction. It divides the pooled temporal complex variance by the pooled mean power plus 400² before taking the square root. NSV uses the same normalization with amplitude variance.

The shared checks run synthetic calibration and phase controls, compare each method’s PNG and native TIFF pixel-for-pixel with its projection, and check for constant rows and out-of-range peak depths. They also use the original raw file to verify 128-column strips of SV, NSV and NCV at positions 0, 256 and 511 against the shared reference implementation. These checks passed for L2.

## Where to find the results

The [L2 results directory](results/L2/) contains the comparison, individual images and arrays. Use the float32 TIFFs or the native arrays in `projections.npz` for measurement.

| Method | Viewing PNG | Native float32 TIFF |
|:--|:--|:--|
| Amplitude speckle variance | [L2_SV.png](results/L2/L2_SV.png) | [L2_SV_native.tif](results/L2/L2_SV_native.tif) |
| Phase-stabilized normalized complex SD | [L2_NCV.png](results/L2/L2_NCV.png) | [L2_NCV_native.tif](results/L2/L2_NCV_native.tif) |

[L2_comparison.png](results/L2/L2_comparison.png) shows both methods. [display.json](results/L2/display.json) contains the contrast limits. [projections.npz](results/L2/projections.npz) stores SV, NSV, NCV, peak depth indices, diagnostic sums, peak mean OCT amplitude and the mean spectrum. The pipeline creates the local background cache and downsampled depth summaries in `work/L2_reference.npz` and `work/L2_qc.npy`.
