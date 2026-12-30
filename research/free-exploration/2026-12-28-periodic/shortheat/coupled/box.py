"""Apply the two q<=44 proofs with the curvature correction."""

from table import PROFIT
from bands.box import main

if __name__ == "__main__":
    main(improvements=PROFIT)
