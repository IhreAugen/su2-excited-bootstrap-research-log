"""Integer audit, independent of bounds.py and ledger.py.

Use the Casimir ledger as the input for the six numbers. Check each next
coefficient by its two defining integer inequalities. A second check uses
the Haar scalar products via ledger.py in the main driver.
"""

from fractions import Fraction as Q
from math import lcm
from pathlib import Path
import json
import sys


def require(test, reason):
    if not test:
        raise ArithmeticError(reason)


def read_costs(filename):
    a = [Q() for i in range(7)]
    belt = 0
    with open(filename) as file:
        next(file)
        for line in file:
            count, root, shape, multiplicities, blocks, cost = line.split("|")
            k = int(count)
            n = sum(map(int, multiplicities))
            require(k == len(multiplicities) and k <= n <= 6, "multiplicity")
            if shape == "periodic-belt":
                require(k == 6 and root == "2" and int(blocks) > 0, "belt")
                belt += 1
            a[n] += Q(cost) * int(root) / k
    require(belt == 1, "belt coverage")
    return a


def integers(row, start):
    values = [Q(0)] + list(map(Q, row["coefficients"]))
    require(row["length"] == 64 and len(values) == 65 and values[:7] == start, "prefix")
    unit = lcm(10**12, *(x.denominator for x in start))
    require(all(unit % x.denominator == 0 and x >= 0 for x in values), "grid")
    b = [int(x * unit) for x in values]
    # Cauchy product via the coefficients of one integer polynomial square.
    z = [0] * 129
    for i in range(1, 65):
        z[2 * i] += b[i] ** 2
        for j in range(1, i):
            z[i + j] += 2 * b[i] * b[j]
    for i in range(7, 65):
        cell, remainder = divmod(b[i] * 10**12, unit)
        require(not remainder, "off rounding grid")
        p = 10**12 * (27 * i + 20) * z[i]
        q = (27 * i + 24) * unit**2
        require((cell - 1) * q < p <= cell * q, ("wrong rounding", i))
    s = sum(b)
    beta = unit * s - sum(z[:65])
    require(Q(row["B"]) * unit**2 == beta, "tail polynomial")
    require(Q(row["s"]) * unit == s and Q(row["J"]) * unit**2 == sum(z[65:]), "tail data")
    if row["status"] == "no scalar certificate":
        require(2 * s >= unit or 4 * beta > unit**2, "false failure")
        return
    require(row["status"] == "certified", "status")
    d = Q(row["d"])
    require(d * unit >= s and 2 * d <= 1 and d * (1 - d) * unit**2 >= beta, "tail barrier")
    require(Q(row["slack"]) == d * (1 - d) - Q(beta, unit**2), "tail slack")
    # Check the direct sums of the *retained* costs, with an undamped tail.
    bounds = []
    for name, e2 in (("P", 6), ("Q", 9)):
        total = d - Q(s, unit)
        for i in range(1, 65):
            m = 3 * i + 2 * e2 // 3
            cost = Q(9 * m + 11, 9 * m + 15)
            if name == "P" and i == 1:
                cost = Q(9, 4) * Q(2, 3) + 9 * (1 + Q(35, 39))
                cost /= 24
            total += cost * Q(b[i], unit)
        value = e2 * (Q(1, 2) - total)
        require(value == Q(row[name]) and value > 0, ("column", name))
        bounds.append(value)
    g = row["floor_thousandths"]
    require(g <= min(bounds) * 1000 < g + 1, "incorrect display")


def audit(data, archive):
    totals = read_costs(archive)
    require(totals[1:] == list(map(Q, data["ledger"])), "ledger totals")
    rounded = [Q(0)] + list(map(Q, data["rounded"]))
    require(rounded[:3] == totals[:3], "low orders")
    for k in range(3, 7):
        grid = 100 if k == 6 else 1000
        c = grid * rounded[k]
        require(c.denominator == 1 and c - 1 < grid * totals[k] <= c, "prefix enclosure")
    for key, row in data["weighted"].items():
        integers(row, [x * Q(key) ** i for i, x in enumerate(rounded)])
    return totals


if __name__ == "__main__":
    audit(json.loads(Path(sys.argv[1]).read_text()), sys.argv[2])
    print("All printed scalar runs pass the integer audit.")
