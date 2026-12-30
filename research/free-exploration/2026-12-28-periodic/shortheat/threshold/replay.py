"""Check both lower witnesses and match all nine values and slopes."""

from pathlib import Path
import subprocess, sys

HERE = Path(__file__).resolve().parent


def main():
    rows = []
    for tag in ("minor", "corners"):
        text = subprocess.check_output([sys.executable, "-BO", HERE / (tag + ".py")])
        if text != (HERE / (tag + ".txt")).read_bytes():
            print(text.decode())
            raise ValueError(tag)
        sel = []
        for row in text.decode().splitlines():
            if not row.startswith("row "):
                continue
            v = row.split()
            sel.append((v[1], v[2], *((v[-4], v[-2]) if tag == "minor" else v[-2:])))
        rows.append(sel)
        print("PASS", tag, len(text), "bytes")
    if rows[0] != rows[1] or len(rows[0]) != 9:
        raise ValueError(rows)
    print("PASS nine values and slopes at 1e-12")


if __name__ == "__main__":
    main()
