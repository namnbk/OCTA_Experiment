"""Run the shared background stage with the L2 preset."""
from ..shared.paths import L2
from ..shared.pipeline import background


if __name__ == "__main__":
    background(L2)
