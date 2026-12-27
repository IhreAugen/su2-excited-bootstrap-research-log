"""Pack the finite calculation, retaining upstream paths. Run from this checkout.

Usage: python3 -BS make_supplement.py /new/path/supplement.zip
"""

from hashlib import sha256
from pathlib import Path
from sys import argv
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
SOLVERS = BASE / "research" / "free-exploration"
IND = SOLVERS / "2026-12-27-independent"


def members():
    yield BASE / "LICENSE"
    for name in (
        "article.tex",
        "README.md",
        "verify.py",
        "ledger.py",
        "bounds.py",
        "audit.py",
        "test_certificate.py",
        "certificate.json",
        "verification.txt",
        "make_supplement.py",
    ):
        yield HERE / name
    yield SOLVERS / "2026-12-25-local-gap" / "geometry.py"
    for name in ("clusters.py", "clusters.txt", "trace_algebra.py"):
        yield SOLVERS / "2026-12-26-gap" / name
    for name in (
        "by_spin",
        "characters",
        "compare",
        "generate",
        "geometry",
        "lattice",
        "plain",
        "selftest",
        "solve",
        "vacuum",
    ):
        yield IND / "check" / (name + ".py")
    for name in ("jobs.jsonl.gz", "waves.jsonl.gz", "raw.sha256", "zeros.jsonl", "plain.txt"):
        yield IND / "evidence" / name


def build(dest):
    blobs = {f.relative_to(BASE).as_posix(): f.read_bytes() for f in members()}
    blobs["START.txt"] = (
        "Paper I. Exact finite calculations at fixed spacing\n"
        "Use Python 3.10 or later. No network or nonstandard Python packages are needed.\n"
        "From this directory run\n\n"
        "  shasum -a 256 -c SHA256SUMS\n"
        "  cd paper/01-uniform-physical-gap\n"
        "  python3 -BOS verify.py\n"
        "  python3 -BOS test_certificate.py\n"
        "  python3 -BOS verify.py --full\n\n"
        "The last command redoes both coefficient calculations, including the slow comparisons.\n"
        "See README.md there. The PDF and other papers are distributed separately.\n"
        "All research paths required by the scripts are present. Do not flatten this archive.\n"
        "The root LICENSE applies. The code package includes the original attribution.\n"
    ).encode()
    blobs["SHA256SUMS"] = "".join(
        sha256(b).hexdigest() + "  " + p + "\n" for p, b in sorted(blobs.items())
    ).encode()
    with ZipFile(dest, "x") as f:
        for p, b in sorted(blobs.items()):
            info = ZipInfo("su2-physical-gap-I/" + p, date_time=(2026, 12, 28, 0, 0, 0))
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            f.writestr(info, b, compress_type=ZIP_DEFLATED, compresslevel=9)
    print(sha256(Path(dest).read_bytes()).hexdigest(), Path(dest).name)


if __name__ == "__main__":
    build(argv[1])
