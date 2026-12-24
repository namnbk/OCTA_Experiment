"""Repository paths and settings for repeated B-scan acquisitions."""
import argparse
from dataclasses import dataclass, replace
from math import prod
import os
from pathlib import Path
import re

SHARED = Path(__file__).resolve().parent
ROOT = SHARED.parents[1]
CAL = SHARED / "850nmCalibrationCurve_0904.xlsx"
OUT = ROOT / "results"
CACHE = ROOT / "work"


@dataclass(frozen=True)
class Acquisition:
    name: str
    raw: Path
    shape: tuple[int, int, int, int]  # slow positions, repeats, fast scans, detector
    depth: slice
    bin_x: int = 1
    calibration: Path = CAL

    def __post_init__(self):
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*", self.name):
            raise ValueError("Use letters, digits, underscores or hyphens in the dataset name")
        y, repeats, x, samples = self.shape
        if min(y, x) < 1 or repeats < 2 or samples < 4:
            raise ValueError("Expected positive dimensions, at least two repeats and four samples")
        if not 0 <= self.depth.start < self.depth.stop <= samples // 2 + 1:
            raise ValueError("Depth must be a nonempty interval within the real FFT")
        if self.bin_x < 1 or x % self.bin_x:
            raise ValueError("The fast-axis display bin must divide the number of A-scans")

    @property
    def target(self):
        return OUT / self.name

    @property
    def profile(self):
        return CACHE / f"{self.name}_reference.npz"

    def validate(self):
        if self.raw.stat().st_size != prod(self.shape)*2:
            raise ValueError(f"Expected {prod(self.shape)*2:,} bytes in {self.raw}")


L2 = Acquisition("L2", Path(os.getenv("OCTA_L2_RAW", r"E:\RawData\OCTA\Albino\Part3\intact\3\L2.raw")),
                 (512, 10, 2048, 2048), slice(12, 1012), 4)
L8 = Acquisition("L8", ROOT / "dataset/L8.raw", (128, 10, 128, 2048), slice(130, 370))


def arguments(description, *, checking=False):
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("name", help="L2, L8 or a new output directory name")
    parser.add_argument("--raw", type=Path)
    parser.add_argument("--shape", type=int, nargs=4, metavar=("Y", "REPEATS", "X", "SAMPLES"))
    parser.add_argument("--depth", type=int, nargs=2, metavar=("START", "STOP"),
                        help="FFT bins, excluding STOP")
    parser.add_argument("--bin-x", type=int, help="horizontal display averaging factor")
    parser.add_argument("--calibration", type=Path, help="first-row calibration workbook")
    if checking:
        parser.add_argument("--study", action="store_true", help="check the extended L8 study")
    else:
        parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    preset = {"L2": L2, "L8": L8}.get(args.name.upper())
    if preset:
        if any(v is not None for v in (args.shape, args.depth, args.bin_x, args.calibration)):
            parser.error("Use a new dataset name when changing preset settings")
        spec = replace(preset, raw=args.raw or preset.raw)
    else:
        if args.raw is None or not args.shape or not args.depth:
            parser.error("A new dataset requires --raw, --shape and --depth")
        spec = Acquisition(args.name, args.raw, tuple(args.shape), slice(*args.depth),
                           args.bin_x if args.bin_x is not None else 1, args.calibration or CAL)
    if checking and args.study and spec.name != "L8":
        parser.error("--study applies to the extended L8 experiment only")
    if not checking and args.workers < 1:
        parser.error("--workers must be positive")
    return spec, args
