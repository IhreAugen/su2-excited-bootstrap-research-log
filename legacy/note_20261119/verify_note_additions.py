"""Exact arithmetic for the additions made while preparing the paper note.

Only upper() is imported from the previous independent Lagrange-inversion
checker. No certificate generator is imported. Fourth-order local amplitudes
come from the archived exact calculation, while geometry, multiplicities,
subset subtraction and the final coefficient are reconstructed here.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product
from pathlib import Path
import hashlib
import json
import resource
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / 'novelty_bounds'))
from independent import upper


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def common_source():
    r_source = F(1, 47)
    t = F(32, 3) * r_source
    k = F(259, 1000)
    d = F(5, 18)
    nonlinear_source = t - F(11, 16) * t**2
    require(0 < t < k < min(F(1, 2), d), 'small-root and resolvent domains')
    root_margin = k * (1 - k) - nonlinear_source
    require(root_margin > 0, 'rational upper enclosure of the small root')
    amplitude = k / 4 + 3 * (k - F(31, 32) * t) * (k - F(5, 8) * t) / (d - k)
    require(amplitude < F(4, 5), 'common positive-axis source amplitude')
    return dict(r_source=r_source, energy_cap=F(13, 4), root_upper=k,
                root_margin=root_margin, denominator_margin=d-k,
                amplitude=amplitude, amplitude_margin=F(4, 5)-amplitude)


def low_energy_exclusion():
    r = F(1, 48)
    z = F(14, 5)
    diagonal_positive_part = F(1, 4) + 4 / (8 - z)
    adjacency_coefficient = 3 * z / (16 * (F(9, 2) - z) * (F(13, 2) - z))
    diagonal = diagonal_positive_part - 12 * adjacency_coefficient
    require(diagonal > 0, 'second-order diagonal at z=14/5')
    # For 0<=x<=z, a(x)-12c(x) is decreasing:
    # 12c'(x) >= 9/[4(9/2-x)(13/2-x)] > 4/(8-x)^2.
    # The final inequality has positive numerator 108+32x-7x^2.
    require(32 - 7 * z > 0, 'diagonal monotonicity on the entire lower strip')
    # The 12 off-diagonal absolute entries cancel the -12c in the
    # positive diagonal. This is the exact full plaquette column norm.
    second_order_column_norm = r**2 * diagonal_positive_part / 9
    fourth_order_tail = upper(r, z, False) * r**4
    margin = 3 - z - second_order_column_norm - fourth_order_tail
    require(fourth_order_tail > 0 and margin > F(3, 20),
            'full lower strip exclusion margin')
    manuscript_second_order_bound = r**2 * (
        diagonal_positive_part + 24 * adjacency_coefficient) / 9
    manuscript_margin = 3 - z - manuscript_second_order_bound - fourth_order_tail
    require(manuscript_margin > F(3, 20),
            'the more conservative triangle bound printed in the note')
    return dict(r_max=r, energy_interval=[F(0), z],
                second_order_diagonal=diagonal,
                second_order_column_norm=second_order_column_norm,
                fourth_and_higher_tail=fourth_order_tail,
                invertibility_margin=margin,
                manuscript_second_order_bound=manuscript_second_order_bound,
                manuscript_invertibility_margin=manuscript_margin,
                margin_above_three_twentieths=margin-F(3, 20))


def corners(face):
    origin, i, j = face
    return tuple(tuple(origin[axis] + (first if axis == i else 0)
                       + (second if axis == j else 0) for axis in range(3))
                 for first, second in ((0, 0), (1, 0), (1, 1), (0, 1)))


def face_edges(face):
    vertices = corners(face)
    return frozenset(tuple(sorted((vertices[index], vertices[(index+1) % 4])))
                     for index in range(4))


def canonical_shape(cluster):
    candidates = []
    vertices = [corners(face) for face in cluster]
    for axes in permutations(range(3)):
        for signs in product((-1, 1), repeat=3):
            transformed = []
            for square in vertices:
                points = [tuple(signs[axis] * vertex[axes[axis]] for axis in range(3))
                          for vertex in square]
                anchor = tuple(min(vertex[axis] for vertex in points) for axis in range(3))
                active = tuple(axis for axis in range(3)
                               if max(vertex[axis] for vertex in points) > anchor[axis])
                require(len(active) == 2, 'transformed unit square')
                transformed.append((anchor, *active))
            translation = tuple(min(face[0][axis] for face in transformed) for axis in range(3))
            translated = tuple(sorted((tuple(anchor[axis] - translation[axis] for axis in range(3)),
                                       i, j) for anchor, i, j in transformed))
            candidates.append(translated)
    return min(candidates)


def geometric_multiplicities():
    # A connected cluster with at most three plaquettes containing the seed
    # can reach at most two further anchor steps. This finite box is exhaustive.
    edge_index = defaultdict(set)
    for origin in product(range(-2, 3), repeat=3):
        for axes in combinations(range(3), 2):
            face = (origin, *axes)
            for edge in face_edges(face):
                edge_index[edge].add(face)
    seed = ((0, 0, 0), 0, 1)
    level = {frozenset((seed,))}
    multiplicities = {}
    for size in range(1, 4):
        counts = Counter(canonical_shape(cluster) for cluster in level)
        multiplicities.update({shape: F(count, size) for shape, count in counts.items()})
        if size < 3:
            enlarged = set()
            for cluster in level:
                neighbors = set()
                for face in cluster:
                    for edge in face_edges(face):
                        neighbors.update(edge_index[edge])
                for face in neighbors - set(cluster):
                    enlarged.add(cluster | {face})
            level = enlarged
    return multiplicities


def fourth_order_coefficient():
    source = ROOT / 'novelty_fourth/coeff.json'
    raw = json.loads(source.read_text())
    entries = {}
    for shape, multiplicity, amplitude, stored_weight in raw['clusters']:
        key = tuple((tuple(origin), i, j) for origin, i, j in shape)
        entries[key] = dict(multiplicity=F(multiplicity), amplitude=F(amplitude),
                            stored_weight=F(stored_weight))
    require(len(entries) == 12, 'twelve stored connected geometry classes')
    multiplicities = geometric_multiplicities()
    require(set(multiplicities) == set(entries), 'independent exhaustive geometry classes')
    weights = {}
    rows = []
    for shape in sorted(entries, key=lambda key: (len(key), key)):
        entry = entries[shape]
        require(multiplicities[shape] == entry['multiplicity'], 'geometric multiplicity')
        weight = entry['amplitude']
        for subset_size in range(1, len(shape)):
            for subset in combinations(shape, subset_size):
                # Disconnected pairs have zero connected fourth-order weight,
                # by the separate additivity proof retained in the archive.
                weight -= weights.get(canonical_shape(subset), F(0))
        require(weight == entry['stored_weight'], 'independent subset subtraction')
        weights[shape] = weight
        rows.append(dict(shape=shape, multiplicity=multiplicities[shape],
                         raw_amplitude=entry['amplitude'], connected_weight=weight,
                         contribution=multiplicities[shape]*weight))
    repeated_face_sum = sum(multiplicities[shape] * weight for shape, weight in weights.items())
    cube_term = -F(73, 432)
    coefficient = repeated_face_sum + cube_term
    require(coefficient == -F(12097402853, 63567504000), 'complete fourth-order coefficient')
    require(coefficient == F(raw['coefficient']), 'stored aggregate coefficient')
    return dict(source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                geometry_classes=len(entries), contributions=rows,
                repeated_face_sum=repeated_face_sum, cube_term=cube_term,
                fourth_order_coefficient=coefficient)


def shared_interval_width():
    r = F(1, 2500)
    c6 = 592303
    eta = r**6 / 64
    width = 2 * c6 * r**6 + 16 * eta
    require(width == F('4.8521472e-15'), 'reported shared interval width')
    records = json.loads((ROOT / 'stage15/core/rows.json').read_text())
    row = next(row for row in records['rows'] if F(row['r']) == r)
    require(row['C6'] == c6 and F(row['eta']) == eta, 'archived interval parameters')
    require(F(row['upper']) - F(row['original_floor']) == width == F(row['width']),
            'archived interval endpoints and width')
    return dict(r=r, C6=c6, eta=eta, shared_width=width,
                shared_width_decimal='4.8521472e-15')


def main():
    started = time.perf_counter()
    result = dict(common_source=common_source(), low_energy_exclusion=low_energy_exclusion(),
                  fourth_order=fourth_order_coefficient(), shared_interval=shared_interval_width())
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    result['resources'] = dict(elapsed_seconds=time.perf_counter()-started,
                               peak_RSS_KiB=peak/1024 if sys.platform == 'darwin' else peak)
    result['status'] = 'all exact checks passed'
    output = json.dumps(result, default=str, indent=2, ensure_ascii=False) + '\n'
    destination = HERE / 'logs/note_additions.json'
    destination.parent.mkdir(exist_ok=True)
    destination.write_text(output)
    print(output, end='')


if __name__ == '__main__':
    main()

