# L2 en face OCT angiography

![Full-field amplitude speckle variance and phase-stabilized complex standard deviation](L2_comparison.png)

| Method | 512 × 512 display | 2,048 × 512 native float32 |
|---|---|---|
| Amplitude speckle variance | [SV PNG](L2_SV.png) | [SV TIFF](L2_SV_native.tif) |
| Phase-stabilized normalized complex standard deviation | [NCV PNG](L2_NCV.png) | [NCV TIFF](L2_NCV_native.tif) |

The TIFFs contain the original projection values. The square PNGs average four neighboring fast-axis samples and retain all 512 slow-axis positions. Square presentation follows the companion image dimensions. No physical pixel scale is assumed. Each PNG maps its 25th and 99.8th percentiles to black and white, clips and applies power 0.55. The limits are in `display.json`. Compare spatial patterns across panels since brightness has different units.

## Processing

- The 40 GiB source was read as [512 positions, 10 repeats, 2048 A-scans, 2048 detector samples] in little-endian unsigned 16-bit format. The input path is in [src/l2/background.py](../../src/l2/background.py). No precomputed angiograms enter the calculation.
- Subtract the volume mean spectrum, invert the 850 nm calibration curve and use the L8 cubic resampling and FFT. Maximum projections span FFT bins 12–1011 inclusive to accommodate the curved eye and exclude near-DC bins.
- SV takes the square root of the 11-bin axial mean of temporal amplitude variance. NCV uses temporal complex variance after compensating adjacent-repeat phase using the depth cross-product and a Gaussian across the fast axis (σ = 7). Before the square root, divide the pooled complex variance by pooled mean power plus 400². All ten repeats contribute. Both methods take the maximum after pooling. See [the L8 report](../../REPORT.md) for the mathematical details.
- Full-depth projection can superimpose signals from different layers. Motion, reflections and attenuation can affect visibility. No vessel tracing or gap filling was applied.

The optional `projections.npz` contains both native maps, normalized amplitude SV (`NSV`), peak-depth indices (`SV_z`, `NCV_z`), diagnostic sums over bins with mean amplitude above 300 (`SV_sum`, `NCV_sum`), peak mean amplitude (`OCT`) and the reference spectrum. The native maps use [slow y, fast x] acquisition order.

## Reproduce

Run these commands in the repository root with the dependencies in `requirements.txt`. The first two commands each read the source once. Temporary files go to `work/`.

```powershell
python -m src.l2.background
python -m src.l2.process
python -m src.l2.render
python -m src.l2.checks
```

The check compares saved image pixels to the projections and verifies 128-column strips at y = 0, 256 and 511 against the original L8 method implementation.
