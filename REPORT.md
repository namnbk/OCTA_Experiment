# L8 · What phase adds to newt-eye OCT angiography

**L8  /  850 nm  /  one volume  /  22 December 2026**

Use **full-band, phase-stabilized normalized complex standard deviation (NCV)** alongside **normalized amplitude speckle variance (NSV)**. They show a similar intermittent vessel-like track near x ≈ 38 in the lower field and a possible junction toward the left near y ≈ 60. The upper dots and horizontal streaks are ambiguous. At y = 86 both methods localize a hotspot within the tissue band around depth bins 220–245. There is no independent vessel label or second acquisition to confirm flow or continuity.

![Amplitude speckle variance, normalized amplitude variance and stabilized complex SD show a broken vertical track below a wider leftward feature.](results/comparison.png)

*Top row shows native samples. Bottom row uses a Gaussian display filter with σ = 1.8 rows and 0.8 columns. Smoothing can bridge gaps. Each panel independently maps percentiles 45–99.8 to black–white, clips and applies power 0.55. Compare spatial patterns, not brightness. Metrics use unfiltered floating-point projections.*

## Results of the extended study

Against its matched amplitude control, phase raised early/late overlap from **0.693 to 0.704** and interleaved overlap from **0.873 to 0.916**. Lower-track contrast fell from **1.30 to 1.23**. Against plain amplitude SV, NCV improved early/late correlation but lost some overlap and track coverage. No method consistently won. **The strongest evidence for retaining spectra is the freedom to reconstruct, stabilize phase and change spectral bands.** Conventional magnitude images discard phase. Stored complex OCT would also support the full-band phase methods tested here.

| Method | Track CNR | Coverage | Early/late r | Early/late Dice | Interleaved r | Interleaved Dice |
|:--|--:|--:|--:|--:|--:|--:|
| Amplitude SV | 1.19 | 80.2% | .708 | .711 | .949 | .908 |
| Intensity SV | 0.80 | 68.5% | .558 | .669 | .886 | .834 |
| NSV | 1.30 | 71.8% | .769 | .693 | .946 | .873 |
| Amplitude decorrelation | 1.17 | 73.5% | .722 | .701 | .915 | .863 |
| Circular phase variance | 1.03 | 73.0% | .719 | .690 | .947 | .865 |
| Absolute complex difference | 0.92 | 76.5% | .752 | .717 | .970 | .921 |
| Local CDV | 1.16 | 74.0% | .736 | .714 | .956 | .897 |
| NCV | 1.23 | 70.2% | .773 | .704 | .970 | .916 |
| NCV without stabilization | 1.18 | 67.7% | .641 | .631 | .790 | .846 |
| Three-band NSV | 1.29 | 70.8% | .774 | .690 | .952 | .887 |
| Three-band NCV | 1.18 | 70.0% | .770 | .718 | .971 | .913 |

The [full-band results](results/metrics.csv) and [three-band results](results/bands.csv) contain the unrounded values. Here Dice measures **repeatability within each method**. The [L2 report](L2_REPORT.md) measures **agreement between methods** over the full image. The two sets of scores answer different questions.

![All methods at native sampling. Uncorrected complex SD shows horizontal banding. Structural OCT shows a weak lower-right region.](results/gallery.png)

*Same native display rule as above. OCT shows 40–88 dB relative to one FFT amplitude unit. Weak signal at lower right limits interpretation.*

## How the comparison works

![Measurement boxes on SV, shared tissue mask, depth profile and cross-sections through row 86.](results/anatomy.png)

Coordinates are zero-based. The solid box covers x = 32–43, y = 70–119 (600 pixels). Dashed flanks cover x = 12–23 and 52–63 on the same rows (1,200 pixels). I chose these regions after viewing SV, which may favor it. **CNR** = (track mean − flank mean) / √(track variance + flank variance). **Coverage** is the fraction of track pixels above the flank 95th percentile. Neither measures detection accuracy.

For **repeatability**, each method runs separately on repeats 1–5 versus 6–10 and odd versus even repeats. Pearson r compares maps over the 13,727 white-mask pixels with peak mean amplitude above 1,000. Dice = twice the intersection size divided by the sum of set sizes for the brightest 10% in each masked map. The splits share anatomy, calibration, global background and mask. Interleaving changes the time interval and samples the same time span. Stable anatomy and artifacts can increase agreement. Pixels are correlated and represent one eye.

![Early, late and full maps for NSV and NCV show changes in the bright spots.](results/splits.png)

*Each row uses its ten-repeat display limits. The orange line in the mask above marks the cross-section. Scan pitch, axial scaling and repeat timing were unavailable, so no physical scale or velocity is assigned.*

## Reconstruction

1. Read `dataset/L8.raw` as little-endian unsigned 16-bit, ordered [slow y, repeat, fast x, detector] = [128, 10, 128, 2048]. Its 671,088,640 bytes exactly match the metadata. Observed counts span 0–1,023 with 17.31% zeros and 2,572 values at 1,023. The mean absolute amplitude change was 51.9–53.2 within groups and 101.5 at every tenth-frame boundary, supporting contiguous repeats.
2. Subtract one volume-mean spectrum. The [shared reconstruction code](src/shared/reconstruction.py) inverts all 2,048 increasing first-row values in the [850 nm workbook](src/shared/850nmCalibrationCurve_0904.xlsx) by linear lookup on a zero-based grid. It then uses four-point Catmull–Rom interpolation with clamped edges. The inverse differs by at most 0.343 pixels from the cubic fit used for comparison. The external OCTSharp project supplied the reference for that fit. Reproduction requires only the Python code, workbook and scan inputs listed below.
3. Use a real-input FFT without padding, taper or added dispersion phase. Retain complex64 bins 130–369, selected from the bright tissue band. A focus check on 512 A-scans (every 16th y, repeat 6, alternate x) gave mean p ln p of 2.318 without calibration, 3.455 with the cubic inverse and 3.459 with lookup, where p is slab power divided by its mean. Higher means greater concentration. No spatial registration or row deletion was applied.

## Algorithms and sources

I interpreted “spectral variance” as phase-free **speckle variance** across reconstructed repeats. This focused literature search used PubMed, PMC and Optica results on 22 December 2026 for OCTA speckle/phase variance comparisons, complex differences, CDV, phase stabilization and split-spectrum fusion. I prioritized short, reproducible methods that need no training data. The equations below specify the adaptations used on L8.

Let S be the complex voxel, A its magnitude, V temporal population variance using squared modulus, M temporal mean and B an 11-bin axial box mean. E = B M(A²) and f = 400 in unscaled FFT amplitude units. The floor reduces low-signal instability. Take the depth maximum after each calculation.

- [Speckle variance](https://pubmed.ncbi.nlm.nih.gov/18594688/) and [amplitude/phase comparison](https://pmc.ncbi.nlm.nih.gov/articles/PMC4866465/). SV = √[B V(A)], intensity SV substitutes A², and NSV = SV / √(E + f²). Square roots return the pooled variance to SD units.
- [Complex differential variance](https://pmc.ncbi.nlm.nih.gov/articles/PMC4242020/). For adjacent pairs let P = S₂ conj(S₁) and D = B M[(A₁² + A₂²)/2]. Local CDV = √[(D − M abs(B P))/(D + f²)]. Common phase cancels inside each window. The amplitude control replaces M abs(B P) with B M abs(P). Both are regularized variants. The floor is simpler than [model-based noise correction](https://pubmed.ncbi.nlm.nih.gov/29552388/).
- [Phase stabilization](https://pmc.ncbi.nlm.nih.gov/articles/PMC8086438/). For each pair, normalize the depth sum of P to unit length, Gaussian-average across x (σ = 7), then normalize again to give h. Align repeats by cumulative multiplication by conj(h), giving C. NCV = √[B V(C)/(E + f²)]. This is our variance adaptation. Using S directly gives the uncorrected control. Large moving regions can bias h.
- [Complex differences and phase variance](https://pmc.ncbi.nlm.nih.gov/articles/PMC4541504/). ACD = B M abs(S₂ − h S₁). Circular PV = B of [1 − abs(M(unit(P) conj(h)))] with values set to zero before pooling where M(A) ≤ 300. Circular averaging avoids angle wrap.
- [Split-spectrum averaging](https://pmc.ncbi.nlm.nih.gov/articles/PMC3381646/) and [2025 phase–intensity fusion](https://pubmed.ncbi.nlm.nih.gov/41236962/) motivated a simpler test. Apply Gaussian windows centered at uniform grid indices 900, 1200 and 1500 (σ = 170), normalize each windowed mean spectrum to the full L2 norm, recompute NSV and NCV per band and average before projection. Three FFTs bought little here.

## Robustness and implementation

Stabilization reduced [row variation](results/row_variation.csv) from 0.101 to 0.013. This measure divides the mean absolute change between adjacent tissue-row medians by the tissue 99th–50th percentile spread. NSV retained higher CNR than NCV for all [five window and floor settings](results/sensitivity.csv). Across [five disjoint adjacent pairs](results/pairs.csv), average two-repeat CNR was 0.875 for NSV and 0.821 for NCV. The remaining eight repeats provided the amplitude references for each pair.

![Alternative projection with the structural acceptance count, amplitude SD and complex SD.](results/projection_check.png)

A post hoc sum of √SD over bins with M(A) > 300 raised amplitude CNR to 1.42 and early/late r to .864. Per-A-line phase correction with the same projection gave 1.30 and .852. Both maps correlate with accepted depth count (r = .58 and .52), so some repeatability reflects structure. These two panels use linear percentiles 10–99.8. See [all 30 projection combinations](results/projections.csv). A useful next test is a second acquisition with independently marked vessels and the settings fixed.

The extended study batches four slow positions for reconstruction and eight for angiography, with six FFT workers. The shared two-method pipeline uses eight concurrent positions by default and one FFT worker per position. Both keep all repeats at a position together. A GPU version could reuse interpolation weights, batch cuFFT and reduce repeats and depth on-device. GPU throughput was not measured.

## Reproduce this report

**For the figures and all 11 rows in this report**, use the extended study. Keep [src/l8/](src/l8/), [src/shared/](src/shared/), [`src/__init__.py`](src/__init__.py) and [requirements.txt](requirements.txt). Supply `dataset/L8.raw` and `dataset/L8_metadata.txt` separately. The [reconstruction record](results/reconstruction.json) includes the input hashes and software versions.

Run from the repository root with Python 3.14. The [shared OCTA methods](src/shared/octa.py) supply the reference algorithms. The [shared checks](src/shared/checks.py) use `--study` to verify the cached complex volume, projections, magnitude-only control, band calculation and split-repeat metrics.

```powershell
python -m pip install -r requirements.txt
python -m src.l8.reconstruct
python -m src.l8.compare
python -m src.l8.bands
python -m src.l8.supplement
python -m src.shared.checks L8 --study
python -m src.l8.figures
```

This run writes the complex volume to `work/complex.npy` and the study outputs directly to [results/](results/). The [comparison figure](results/comparison.png) uses SV, NSV and NCV from [full.npz](results/full.npz).

**For the same two-method workflow as L2**, run the following commands after installation. This preset uses `dataset/L8.raw` and FFT bins 130–369. It creates a separate `results/L8/` directory containing the SV and NCV images, the NSV control in `projections.npz` and the comparison PNG. Its display scaling follows the [shared renderer](src/shared/render.py). The extended study uses [its own figure settings](src/l8/figures.py).

```powershell
python -m src.shared.pipeline L8
python -m src.shared.checks L8
```

See the [README](README.md#new-acquisitions) for other acquisitions. The research workflow used guidance from [Kassis et al., Scientific Agent Skills (2026)](https://arxiv.org/abs/2609.00065).
