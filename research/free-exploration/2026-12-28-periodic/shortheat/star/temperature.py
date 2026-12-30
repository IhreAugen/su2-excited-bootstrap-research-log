"""Dual thermal enclosures for the gradient-based pressure."""

from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
POINTS = [(50, 210, 163600, 138), (55, 216, 162560, 115), (60, 222, 161520, 102)]
if __name__ == "__main__":
    if sys.argv[1] == "primary":
        from vertex.thermal import main

        main([(k, x * 1000, y, c) for k, x, y, c in POINTS], HERE, HERE / "1160")
    elif sys.argv[1] in ("alternate", "emit"):
        from vertex.cross_thermal import main

        main(
            [(k, x, c) for k, x, y, c in POINTS],
            160,
            114095,
            HERE,
            emit=sys.argv[1] == "emit",
        )
    else:
        raise ValueError("primary, alternate or emit")
