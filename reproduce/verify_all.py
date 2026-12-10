"""Replay the release in a disposable copy, preserving archived research inputs."""
from pathlib import Path
from hashlib import sha256
from datetime import datetime, timezone
import argparse
import ast
import json
import os
import platform
import shutil
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parents[1]


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def verify_legacy():
    data = json.loads((ROOT/"results/legacy_manifest.json").read_text(encoding="utf-8"))
    for name, record in data["files"].items():
        path = ROOT/name
        require(path.is_file(), "missing original: "+name)
        blob = path.read_bytes()
        require(len(blob) == record["bytes"] and sha256(blob).hexdigest() == record["sha256"],
                "original changed: "+name)
    original = ROOT/"archive/note-and-audit-2026-11-19.zip"
    require(sha256(original.read_bytes()).hexdigest() == data["original_archive_sha256"],
            "original archive hash mismatch")
    return len(data["files"])


def no_removable_asserts():
    files = list((ROOT/"reproduce").glob("*.py"))+list((ROOT/"legacy").rglob("*.py"))
    for path in files:
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        require(not any(isinstance(n, ast.Assert) for n in ast.walk(tree)),
                "removable assertion: "+str(path.relative_to(ROOT)))
    return len(files)


def run_job(workspace, logdir, name, relative, extra=()):
    path = workspace/relative
    command = [sys.executable, "-O", "-B", "-S", path.name, *extra]
    begin = time.monotonic()
    with (logdir/(name+".stdout.txt")).open("w", encoding="utf-8") as out, \
         (logdir/(name+".stderr.txt")).open("w", encoding="utf-8") as err:
        proc = subprocess.Popen(command, cwd=path.parent, stdout=out, stderr=err)
        rss = None
        if hasattr(os, "wait4"):
            _, status, usage = os.wait4(proc.pid, 0)
            proc.returncode = os.waitstatus_to_exitcode(status)
            rss = usage.ru_maxrss/(1024 if sys.platform == "darwin" else 1)
        else:
            proc.wait()
    record = {"name": name, "script": relative, "arguments": list(extra),
              "exit_code": proc.returncode, "seconds": round(time.monotonic()-begin, 6),
              "peak_rss_KiB": rss}
    print(("PASS" if proc.returncode == 0 else "FAIL")+" "+relative, flush=True)
    require(proc.returncode == 0, name+" failed; inspect "+str(logdir))
    return record


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--full", action="store_true", help="add the 20-job historical replay and basis benchmark")
    p.add_argument("--output", type=Path, default=ROOT/"run_outputs"/"latest")
    args = p.parse_args()
    if args.full:
        require(hasattr(os, "wait4"), "full historical resource replay requires Linux/macOS; use WSL on Windows")
    logdir = args.output.resolve()
    logdir.mkdir(parents=True, exist_ok=True)
    start = time.monotonic()
    report = {"created_utc": datetime.now(timezone.utc).isoformat(), "python": sys.version,
              "platform": platform.platform(), "mode": "full" if args.full else "core",
              "legacy_files_verified": verify_legacy(), "python_files_without_assert": no_removable_asserts(),
              "jobs": [], "status": "RUNNING",
              "scope": "Finite algebra, stored coefficients, exact matrices and budgets; not an automated proof of analytic infinite-volume theorems"}
    try:
        with tempfile.TemporaryDirectory(prefix="su2-release-check-") as temp:
            work = Path(temp)
            shutil.copytree(ROOT/"legacy", work/"legacy")
            shutil.copytree(ROOT/"reproduce", work/"reproduce")
            shutil.copytree(ROOT/"results", work/"results")
            jobs = [
                ("interfaces", "reproduce/check_interfaces.py", []),
                ("finite_ledger", "reproduce/build_result_tables.py", ["--check"]),
                ("note_dual", "legacy/note_20261119/verify_dual_entries.py", []),
                ("note_additions", "legacy/note_20261119/verify_note_additions.py", []),
                ("complete_torus", "legacy/full_backend/independent.py", []),
                ("earlier_restricted_duals", "legacy/infinite_su2/finite_examples.py", []),
                ("initial_nine_witnesses", "legacy/src/verify.py", []),
            ]
            if args.full:
                jobs += [("historical_20", "legacy/stage15/replay.py", []),
                         ("basis_benchmark", "legacy/full_backend/benchmark.py", ["--torus2"])]
            for name, relative, extra in jobs:
                report["jobs"].append(run_job(work, logdir, name, relative, extra))
            if args.full:
                pth = work/"legacy/stage15/logs/optimized.json"
                report["historical_jobs"] = json.loads(pth.read_text(encoding="utf-8"))
                shutil.copy2(work/"legacy/stage15/logs/optimized.txt", logdir/"historical_20_detail.txt")
        require(verify_legacy() == report["legacy_files_verified"], "snapshot changed while checking")
        report["status"] = "PASS"
    except Exception as exc:
        report["status"] = "FAIL"
        report["error"] = str(exc)
        raise
    finally:
        report["seconds_total"] = round(time.monotonic()-start, 6)
        (logdir/"verification.json").write_text(json.dumps(report, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({"status": report["status"], "mode": report["mode"],
                      "jobs": len(report["jobs"]), "seconds": report["seconds_total"],
                      "report": str(logdir/"verification.json")}, ensure_ascii=False))


if __name__ == "__main__":
    main()
