"""Input builder. The active links are the entire star of a vertex box.

The central signs of external paths are fixed. The signed word for each
incident plaquette contains every active link and no external variables.
"""
from collections import Counter
from itertools import combinations, product
from pathlib import Path
import sys


def check(ok, msg):
    if not ok:
        raise RuntimeError(msg)


def shift(x, i, d=1):
    return tuple(t+d*(a == i) for a, t in enumerate(x))


def links(x, i, j):
    return [(x, i), (shift(x, i), j), (shift(x, j), i), (x, j)]


def box(width, boundary, length=5):
    check(length>=5 and width>=2,'interior dimensions')
    shape = (length, width, width)
    vertices = frozenset(product(*(range(t) for t in shape)))
    active = sorted({(y, i) for x in vertices for i in range(3)
                     for y in [x, shift(x, i, -1)]})
    ids = {e: k+1 for k, e in enumerate(active)}
    faces, labels, modes = [], [], []
    counts = Counter()
    for i, j in combinations(range(3), 2):
        for x in product(*(range(-int(k in (i, j)), t) for k, t in enumerate(shape))):
            side = links(x, i, j)
            constant = 1
            word = []
            for e, sign in zip(side, [1, 1, -1, -1]):
                if e in ids:
                    counts[e] += 1
                    word.append(sign*ids[e])
                elif boundary == 'flux':
                    u, a = e
                    if sum(u[:a]) % 2:
                        constant *= -1
            check(2 <= len(word) <= 4, 'missing face')
            faces.append((constant, word))
            if (i, j) == (1, 2) and x[0] in (1, 2, 3):
                labels.append((len(faces)-1, x[0]-1, len(word)-2))
    check(len(faces) == length*(width+1)**2+2*(length+1)*width*(width+1), 'face count')
    check(len(active) == (length+1)*width**2+2*length*width*(width+1), 'link count')
    check(all(counts[e] == 4 for e in active), 'coordination')
    for (x, a), edge in ids.items():
        if a and x[0] in (1, 2, 3):
            degree = int(x in vertices)+int(shift(x, a) in vertices)
            check(degree in (1, 2), 'layer edge')
            modes.append((edge, x[0]-1, degree-1))
    # Every tagged face and every temporal word is supported on one layer.
    for idx, layer, _ in labels:
        check(all(active[abs(e)-1][0][0] == layer+1 and active[abs(e)-1][1]
                  for e in faces[idx][1]), 'bad observable')
    return len(active), faces, labels, modes


def build(tag):
    if tag == 'pair':
        result = 2, [(1, [1, -2])], [], []
    else:
        boundary, width = tag.split('-')
        check(boundary in ('flat', 'flux') and int(width) >= 2, 'boundary')
        result = box(int(width), boundary)
    n, faces, labels, modes = result
    rows = [[n, len(faces), len(labels), len(modes)]]
    rows.extend([k, len(w), *w] for k, w in faces)
    rows.extend(labels)
    rows.extend(modes)
    return ''.join(' '.join(map(str, row))+'\n' for row in rows)


if __name__ == '__main__':
    sys.stdout.write(build(sys.argv[1]))
