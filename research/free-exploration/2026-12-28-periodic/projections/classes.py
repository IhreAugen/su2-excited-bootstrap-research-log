"""Collect identical diagonal dominance tests, retaining every off-diagonal absolute value."""

from pathlib import Path
from collections import Counter
from dataclasses import dataclass
import json
import argparse
from combine import Catalog
from basis import check


@dataclass
class Rows:
    labels: list
    patterns: list
    blocks: list
    ids: list

    def dump(self, path):
        with path.open("x") as f:
            print(
                json.dumps([self.labels, self.patterns, self.blocks, self.ids], separators=(",", ":")),
                file=f,
            )

    @classmethod
    def load(cls, path):
        return cls(*json.loads(path.read_text()))


def classify(book):
    labels = book.labels
    n = len(labels)
    links = [[] for i in labels]
    diag = [None] * n
    for i, j, p in book.pairs:
        if i == j:
            diag[i] = p
        else:
            links[i].append((j, p))
            links[j].append((i, p))
    # U vanishes on the length-two lines, with no magnetic diagonal.
    # The term n_i E_i is always added separately.
    patterns = list(book.patterns)
    if None in diag:
        print("only the free diagonal", sum(t is None for t in diag))
        diag = [len(patterns) if t is None else t for t in diag]
        patterns.append([])
    ids = list(map(tuple, labels))
    while True:
        table = {}
        newer = []
        for i, edges in enumerate(links):
            row = tuple(sorted(Counter((ids[j], p) for j, p in edges).items()))
            key = (ids[i], diag[i], row)
            newer.append(table.setdefault(key, len(table)))
        if ids == newer:
            break
        ids = newer
    groups = [None] * len(table)
    for i, key in enumerate(ids):
        groups[key] = labels[i]
    counts = Counter(ids)
    blocks = []
    for (i, d, row), k in table.items():
        check(i == k == len(blocks), "stable refinement")
        blocks.append([counts[i], d, [[j, p, v] for (j, p), v in row]])
    print(
        "classes",
        len(blocks),
        "rows",
        sum(counts.values()),
        "sizes",
        sorted(Counter(counts.values()).items()),
    )
    return Rows(groups, patterns, blocks, ids)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("catalog", type=Path)
    ap.add_argument("output", type=Path)
    args = ap.parse_args()
    classify(Catalog.load(args.catalog)).dump(args.output)
