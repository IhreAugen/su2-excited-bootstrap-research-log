"""Run disjoint batches of a fixed degree. Recheck input and output hashes on restart."""

import subprocess
import json
import time
import argparse
from pathlib import Path
from hashlib import sha256
from contextlib import contextmanager
import fcntl


def digest(raw):
    return sha256(raw).hexdigest()


def need(x, *args):
    if not x:
        raise RuntimeError(args)


@contextmanager
def lock(path):
    with path.open("a+b") as gate:
        try:
            fcntl.flock(gate, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            yield False
            return
        yield True


def check(rows, data, mode):
    keys = []
    for src, val in zip(rows, data.splitlines(keepends=True), strict=True):
        word = src.split(None, 1)[0]
        key, _, tail = val.partition(b" ")
        need(word == key.rstrip() and val.endswith(b"\n"), "index", word)
        need(mode != "pressure" or tail.strip(), "missing pressure", word)
        keys.append(int(word))
    return keys


def run(args):
    feed = args.file.read_bytes()
    words = feed.splitlines(keepends=True)
    n = args.split
    need(
        0 < n <= len(words)
        and all(row.split(None, 1)[0] == str(i).encode() for i, row in enumerate(words)),
        "input",
    )
    root = args.root
    root.mkdir(parents=True, exist_ok=True)
    meta = dict(words=len(words), source=digest(feed), mode=args.mode, split=n)
    page = root / "input.json"
    if not page.exists():
        candidate = root / ("input-" + str(time.time_ns()) + ".tmp")
        candidate.write_text(json.dumps(meta, sort_keys=True) + "\n")
        candidate.replace(page)
    need(json.loads(page.read_text()) == meta, "different calculation")
    done = 0
    for k in range(args.start, n, args.stride):
        group = words[k::n]
        tag = root / f"{k:04}"
        with lock(tag.with_suffix(".lock")) as free:
            if not free:
                continue
            record = tag.with_suffix(".json")
            output = tag.with_suffix(".txt")
            source = b"".join(group)
            if record.exists():
                rec = json.loads(record.read_text())
                need(
                    rec["group"] == k
                    and rec["input"] == digest(source)
                    and rec["result"] == digest(output.read_bytes()),
                    "batch",
                    k,
                )
                continue
            nonce = str(time.time_ns())
            tmp = tag.with_suffix("." + nonce + ".part")
            t = time.perf_counter()
            with tmp.open("xb") as f:
                subprocess.run([args.tool.resolve(), args.mode], input=source, stdout=f, check=True)
            raw = tmp.read_bytes()
            ids = check(group, raw, args.mode)
            row = dict(
                group=k,
                count=len(ids),
                input=digest(source),
                result=digest(raw),
                binary=digest(args.tool.read_bytes()),
            )
            note = tag.with_suffix("." + nonce + ".new")
            note.write_text(json.dumps(row, sort_keys=True) + "\n")
            need(not output.exists(), "inspect unconfirmed output", k)
            tmp.rename(output)
            note.rename(record)
            done += 1
            print(k, len(ids), round(time.perf_counter() - t, 3), row["result"], flush=True)
            if args.limit and done >= args.limit:
                break


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("tool", type=Path)
    p.add_argument("mode", choices=["pressure", "6", "7", "8", "9"])
    p.add_argument("file", type=Path)
    p.add_argument("root", type=Path)
    p.add_argument("--split", type=int, default=512)
    p.add_argument("--start", type=int, default=0)
    p.add_argument("--stride", type=int, default=1)
    p.add_argument("--limit", type=int)
    a = p.parse_args()
    need(0 <= a.start < a.split and a.stride > 0, "assignment")
    run(a)
