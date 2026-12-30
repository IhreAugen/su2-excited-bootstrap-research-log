"""Dual thermal enclosures for the gradient-based pressure."""

from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
POINTS = [
    (k, x, x * 1000 - 190 * (10 * k - x), c)
    for k, x, c in (
        (42, 205, 184),
        (45, 209, 155),
        (50, 216, 127),
        (55, 223, 113),
        (60, 231, 108),
    )
]
if __name__ == "__main__":
    if sys.argv[1] == "primary":
        from vertex.thermal import main

        main([(k, x * 1000, y, c) for k, x, y, c in POINTS], HERE, HERE / "1190")
    elif sys.argv[1] in ("alternate", "emit"):
        from vertex.cross_thermal import main

        main(
            [(k, x, c) for k, x, y, c in POINTS],
            190,
            120682,
            HERE,
            emit=sys.argv[1] == "emit",
        )
    else:
        raise ValueError("primary, alternate or emit")
