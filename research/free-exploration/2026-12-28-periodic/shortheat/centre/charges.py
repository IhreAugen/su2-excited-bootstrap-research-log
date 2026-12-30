"""Independent, outward-rounded four-link traces for u=3.8, t=2.01."""

from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from vertex.cross_thermal import main

if __name__ == "__main__":
    main([(38, 201, 500)], 190, 120682, HERE, emit=sys.argv[1:] == ["--emit"])
