# L2 · Does phase information make vessels easier to see in a newt eye?

## Background

Optical coherence tomography angiography (OCTA) highlights changes between repeated scans of the same tissue. Moving blood cells can change both the strength of the reflected light (amplitude) and its position in the wave cycle (phase). We applied two methods to a single scan of a newt eye to see whether using phase made vessel branches easier to follow.

**Speckle variance (SV)** measures how much the signal amplitude varies across repeats. Moving cells change the grainy pattern called speckle, so regions with flow can stand out even when only amplitude is available. We used the amplitude-based definition in [Gorczynska et al. (2016), equation 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC4866465/).

**Phase-stabilized normalized complex standard deviation (NCV)** uses both amplitude and phase. A small movement of the whole eye can shift the phase of stationary tissue, making it look like flow. We estimate and remove that shared shift before measuring how much the signal still varies. [Wei, Hormel and Jia (2021)](https://pmc.ncbi.nlm.nih.gov/articles/PMC8086438/) motivated this stabilization step. Their method measures complex decorrelation. Our implementation computes the standard deviation of the corrected complex signal and normalizes it by local signal strength.

## Methods

### How to run the comparison

Open PowerShell in the repository root and use Python 3.14. The first command installs the dependencies. The second produces both images. Replace the example path with the location of your 40 GiB `L2.raw` file.

```powershell
python -m pip install -r requirements.txt
python -m src.shared.pipeline L2 --raw "D:\data\L2.raw"
```

In the second command, `python -m src.shared.pipeline` runs [src/shared/pipeline.py](src/shared/pipeline.py#L112-L123). The dots follow the folder path. `L2` selects the scan dimensions and depth range defined in [paths.py](src/shared/paths.py#L49-L50), and `--raw` specifies the input file. Open [results/L2/L2_comparison.png](results/L2/L2_comparison.png) to see the two images side by side.

### How the code turns spectra into images

**1. Reconstruct the same input for both methods.** The scanner recorded 10 cross-sections at each of 512 positions. Each cross-section contained 2,048 depth scans, each sampled at 2,048 detector pixels. [`pipeline.py`](src/shared/pipeline.py#L21-L42) computes and subtracts the mean background spectrum. [`reconstruction.py`](src/shared/reconstruction.py) uses the [850 nm calibration curve](src/shared/850nmCalibrationCurve_0904.xlsx) to resample the spectra at uniform wavenumber intervals. A Fourier transform then recovers amplitude and phase at each depth.

**2. Compute the two OCTA signals.** Both algorithms run inside [`measures()` in pipeline.py](src/shared/pipeline.py#L45-L59).

- **SV** uses the amplitude at each location and computes its variance across the 10 repeats.
- **NCV** first estimates the phase shift shared across depths in each pair of consecutive scans. [`bulk_phase()` in octa.py](src/shared/octa.py#L13-L16) smooths those estimates across neighboring scan lines with a Gaussian filter (σ = 7 samples). Back in `measures()`, the code aligns all repeats to the first one and computes the variance of the corrected complex signal.

Both methods average variance over 11 depth bins and take the square root. Before taking the square root, NCV divides by local mean signal power plus 400² to limit noise in weak signals.

**3. Make the top-down view.** [`process_row()`](src/shared/pipeline.py#L62-L68) keeps the strongest response in depth bins 12–1011 at each location. This produces an *en face* map, as if looking down at the eye. [`render.py`](src/shared/render.py#L36) exports the maps and draws the comparison below.

### How we evaluated the images

We looked for branches that could be followed around the eye and checked for streaks. To measure where the methods agreed, [`print_overlap()`](src/shared/render.py#L24-L33) selected the brightest 10% of each native map before display scaling. The **Dice score** is twice the number of shared pixels divided by the total number selected across both maps. A score of 1 means identical selections and 0 means no overlap.

Because NCV also normalizes signal strength, we repeated the comparison using **normalized SV (NSV)**. This control applies the same normalization to the amplitude-only calculation, so we can see how much the agreement changes without adding phase.

## Results

![Speckle variance on the left shows a bright ring and faint peripheral branches. The phase-stabilized map on the right makes the branching network below and beside the ring easier to follow.](results/L2/L2_comparison.png)

*Both panels show the same field. For display, we averaged four neighboring columns to produce 512 × 512 images and scaled each panel independently using its 25th and 99.8th percentiles and a power of 0.55. The measurements use the original 2,048 × 512 maps.*

**The clearest difference was below the bright ring.** In the SV image, several branches fade into the surrounding tissue. In the NCV image, the same branches are easier to follow as they divide and extend toward the lower edge. NCV also shows horizontal streaks across the dark center.

| Comparison | Shared pixels out of 104,858 per map | Dice |
|---|---:|---:|
| Speckle variance vs. NCV | 74,888 | 0.714 |
| Normalized speckle variance vs. NCV | 91,539 | 0.873 |

Normalizing SV brought 16,651 more pixels into agreement with NCV. **NCV gave the clearer view of peripheral branches in this eye, but the comparison cannot attribute that improvement to phase alone.** Without an independent vessel map, we cannot tell which method detected vessels more accurately.

The [SV map](results/L2/L2_SV_native.tif), [NCV map](results/L2/L2_NCV_native.tif) and [numerical projections](results/L2/projections.npz) are available for analysis. To reproduce the figure and scores from the saved projections without the raw file, run `python -m src.l2.render`.
