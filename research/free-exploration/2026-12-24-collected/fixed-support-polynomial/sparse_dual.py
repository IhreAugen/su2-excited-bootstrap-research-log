"""Sparse rational SDP dual checker; no dense F_0,...,F_n allocation.

JSON schema (call verify_sparse_sdp_dual(**json.load(...))):
  num_variables: int; objective: [[var, coefficient], ...]; constant: number
  bounds: {"var": [lower, upper], ...}
  inequalities/equalities: [{"row": [[var, coefficient], ...],
                              "rhs": number, "dual": number}, ...]
  lmis: [{"size": int, "constant_upper": [[i,j,value], ...],
          "variable_upper": [[var,i,j,value], ...], "dual": dense_Z}, ...]
Indices are zero based. LMI entries are ordinary upper-triangle matrix
elements, NOT svec coordinates; off-diagonal trace contributions carry 2.
Repeated sparse coordinates in one array are rejected. Bounds can be omitted
or null only if the final stationarity residual is EXACTLY zero there.
In particular, unbounded electric moments cannot be assigned guessed bounds.
Strings such as "1/3" or "0.01" encode exact rational numbers.
"""
from __future__ import annotations
import argparse
import json
from fractions import Fraction
from moment_cert import rational, exact_psd, jsonable, verify_sdp_dual


def verify_sparse_sdp_dual(num_variables, objective, bounds, *, constant=0,
                          inequalities=None, equalities=None, lmis=None):
    if type(num_variables) is not int or num_variables < 1:
        raise ValueError("num_variables must be a positive integer")
    residual = {}
    def index(v, size):
        if type(v) is not int or not 0 <= v < size:
            raise ValueError("Sparse index outside its range")
        return v
    def add(v, value):
        index(v, num_variables)
        residual[v] = residual.get(v, Fraction(0)) + value
    def row(items):
        seen = set()
        for v, a in items:
            index(v, num_variables)
            if v in seen:
                raise ValueError("Duplicate sparse row coordinate")
            seen.add(v)
            yield v, rational(a)
    for v, a in row(objective):
        add(v, a)
    bound = rational(constant)
    for constraints, positive in [(inequalities or [], True), (equalities or [], False)]:
        for item in constraints:
            multiplier = rational(item["dual"])
            if positive and multiplier < 0:
                raise ValueError("Inequality dual must be nonnegative")
            bound += multiplier * rational(item["rhs"])
            for v, a in row(item["row"]):
                add(v, -multiplier * a)
    for block in lmis or []:
        size, Z = block["size"], block["dual"]
        if type(size) is not int or size < 1 or len(Z) != size:
            raise ValueError("Wrong LMI size")
        if any(len(r) != size for r in Z) or not exact_psd(Z):
            raise ValueError("Dual matrix must be exactly symmetric PSD")
        Z = [[rational(x) for x in r] for r in Z]
        for variable, entries in [(False, block.get("constant_upper", [])),
                                  (True, block.get("variable_upper", []))]:
            seen = set()
            for entry in entries:
                if len(entry) != (4 if variable else 3):
                    raise ValueError("Wrong sparse LMI entry length")
                if variable:
                    v, i, j, a = entry
                    index(v, num_variables)
                else:
                    i, j, a = entry
                index(i, size); index(j, size)
                if i > j:
                    raise ValueError("LMI coordinates must be upper triangular")
                key = (v, i, j) if variable else (i, j)
                if key in seen:
                    raise ValueError("Duplicate sparse LMI coordinate")
                seen.add(key)
                term = (1 if i == j else 2) * Z[i][j] * rational(a)
                if variable:
                    add(v, term)
                else:
                    bound += term
    box = {}
    for key, interval in bounds.items():
        v = int(key) if isinstance(key, str) and key.isdecimal() else key
        index(v, num_variables)
        if v in box:
            raise ValueError("Duplicate bound index")
        if interval is None:
            box[v] = None
        else:
            lo, hi = interval
            box[v] = None if lo is None or hi is None else (rational(lo), rational(hi))
            if box[v] is not None and box[v][0] > box[v][1]:
                raise ValueError("Empty variable interval")
    residual = {v: a for v, a in residual.items() if a}
    correction = Fraction(0)
    for v, a in residual.items():
        if box.get(v) is None:
            raise ValueError(f"Variable {v} has nonzero residual and no finite certified bounds")
        lo, hi = box[v]
        correction += max(a * lo, a * hi)
    return {"upper": bound + correction, "raw_dual_bound": bound,
            "box_residual_correction": correction,
            "stationarity_residual": [[v, a] for v, a in sorted(residual.items())],
            "certified": True,
            "method": "exact sparse rational SDP dual plus finite-box residual correction"}


def self_test():
    # Nonzero off-diagonals detect svec/sign mistakes.
    Z = [[2, 1], [1, 1]]
    example = {"num_variables": 2, "objective": [[0, 3], [1, -2]],
               "bounds": {"0": [-1, 2], "1": [-2, 3]}, "constant": "1/7",
               "inequalities": [{"row": [[0, 1], [1, 2]], "rhs": 4, "dual": "1/3"}],
               "equalities": [{"row": [[0, -1], [1, 1]], "rhs": "1/2", "dual": "-2/5"}],
               "lmis": [{"size": 2, "constant_upper": [[0, 0, 2], [0, 1, "1/2"], [1, 1, 3]],
                         "variable_upper": [[0, 0, 0, 1], [0, 0, 1, 2], [0, 1, 1, -1],
                                            [1, 0, 0, -2], [1, 0, 1, -1], [1, 1, 1, 4]],
                         "dual": Z}]}
    sparse = verify_sparse_sdp_dual(**example)
    dense = verify_sdp_dual([3, -2], [(-1, 2), (-2, 3)], constant="1/7",
                            A_ub=[[1, 2]], b_ub=[4], y=["1/3"],
                            A_eq=[[-1, 1]], b_eq=["1/2"], z=["-2/5"],
                            lmi_blocks=[[[[2, "1/2"], ["1/2", 3]], [[1, 2], [2, -1]],
                                         [[-2, -1], [-1, 4]]]], dual_psd=[Z])
    for key in ["upper", "raw_dual_bound", "box_residual_correction"]:
        assert sparse[key] == dense[key], key
    assert dict(sparse["stationarity_residual"]) == dict(enumerate(dense["stationarity_residual"]))
    invalid = json.loads(json.dumps(example)); invalid["lmis"][0]["dual"] = [[0, 1], [1, 0]]
    try:
        verify_sparse_sdp_dual(**invalid)
        raise AssertionError("Indefinite dual accepted")
    except ValueError:
        pass
    assert verify_sparse_sdp_dual(44019, [[44018, 1]], {},
        equalities=[{"row": [[44018, 1]], "rhs": 2, "dual": 1}])["upper"] == 2
    try:
        verify_sparse_sdp_dual(44019, [[44018, 1]], {})
        raise AssertionError("Unbounded residual accepted")
    except ValueError:
        pass
    return {"status": "passed", "dense_sparse_upper": sparse["upper"], "example": example}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", nargs="?", help="JSON certificate to verify")
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        print(json.dumps(jsonable(self_test()), indent=2))
    elif args.input:
        with open(args.input, encoding="utf-8") as stream:
            print(json.dumps(jsonable(verify_sparse_sdp_dual(**json.load(stream))), indent=2))
    else:
        parser.print_help()
