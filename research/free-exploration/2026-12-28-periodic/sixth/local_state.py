"""Apply the four-axis periodic vacuum estimate to the verified table."""

from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "limit"))
from windows import rates, ratios  # noqa: E402

if __name__ == "__main__":
    ratios()
    rates(HERE / "table.csv")
