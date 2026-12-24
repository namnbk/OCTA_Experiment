"""Run the shared process stage with the L2 preset."""
from ..shared.paths import L2
from ..shared.pipeline import process


if __name__ == "__main__":
    process(L2)
