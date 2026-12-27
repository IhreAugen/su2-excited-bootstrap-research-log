"""Regression and rejection tests. Run with python3 -BOS test_certificate.py."""

import copy
from fractions import Fraction as Q
import json
from pathlib import Path
import tempfile
import unittest

import audit
import bounds
import ledger

HERE = Path(__file__).resolve().parent
CAS = HERE.parents[1] / "research" / "free-exploration" / "2026-12-26-gap" / "clusters.txt"


def cas(j):
    return j * (j + 1)


def w(j):
    return cas(j) if j == Q(1, 2) else 2 * cas(j) / 3


class Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.report = json.loads((HERE / "certificate.json").read_text())

    def test_fusion_direct(self):
        # Evaluate the actual p_l |g_l|, not the second moment bound.
        for m in range(1, 25):
            for n in range(m, 25):
                j, k = Q(m, 2), Q(n, 2)
                exact = []
                for ell in range(n - m, n + m + 1, 2):
                    spin = Q(ell, 2)
                    prob = Q(ell + 1, (m + 1) * (n + 1))
                    g = abs(cas(j) + cas(k) - cas(spin)) / 2
                    self.assertLessEqual(g, 4 * w(j) * w(k) / 3)
                    exact.append(prob * g)
                limit = 2 * w(j) * w(k) / 3
                self.assertLessEqual(sum(exact), limit)
                if m == 1:
                    self.assertEqual(exact[0], exact[1])
                else:
                    self.assertLessEqual(sum(exact), Q(15, 16) * limit)
                for size in (7, 8, 19, 193):
                    worst = sum(exact) if m > 1 else sum(exact) - exact[1] * Q(8, 9 * size + 15)
                    self.assertLessEqual(worst, limit * (1 - Q(4, 9 * size + 15)))

    def test_hand(self):
        row = bounds.analytic()
        self.assertEqual(list(map(Q, row["coefficients"])), [Q(4, 15), Q(161, 2925), Q(18584, 658125)])
        self.assertEqual(Q(row["slack"]), Q(2323, 168480000))
        self.assertGreater(min(Q(row["P"]), Q(row["Q"])), Q(13, 40))
        self.assertEqual(Q(7, 4) * Q(161, 117), Q(1127, 468))
        x = Q(3, 7)
        y = Q(1, 2) - x
        self.assertEqual((x + x * y / 12 + y * y / 4) * 3 / 4, Q(1017, 3136))

    def test_failed_points(self):
        for key in ("2231/10000", "1/4"):
            self.assertGreater(Q(self.report["weighted"][key]["B"]), Q(1, 4))
        self.assertGreater(Q(self.report["legacy"]["223/1000"]["B"]), Q(1, 4))
        self.assertLess(Q(self.report["weighted"]["223/1000"]["B"]), Q(1, 4))

    def test_single_plaquette(self):
        edges = (ledger.polygon((0, 1, 1), 0),)
        # F_(one face)=chi/6.
        self.assertEqual(ledger.block_value(edges, (1,), Q(1, 36), (1,)), Q(4, 3))
        with self.assertRaisesRegex(ArithmeticError, "forbidden spin"):
            ledger.block_value(edges, (2,), Q(1, 36), (1,))
        bad = (edges[0][:-1],)
        with self.assertRaisesRegex(ArithmeticError, "no singlet"):
            ledger.block_value(bad, (1,), Q(1, 36), (1,))

    def test_missing_periodic_geometry(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "altered"
            path.write_text(
                "".join(s for s in CAS.read_text().splitlines(True) if "periodic-belt" not in s)
            )
            with self.assertRaisesRegex(ArithmeticError, "belt coverage"):
                audit.read_costs(path)

    def test_bad_sixth_order_and_tail(self):
        audit.audit(self.report, CAS)
        for name, error in [
            ("prefix", "prefix enclosure"),
            ("coefficient", "wrong rounding"),
            ("barrier", "tail barrier"),
            ("printed", "incorrect display"),
        ]:
            bad = copy.deepcopy(self.report)
            row = bad["weighted"]["2/9"]
            if name == "prefix":
                bad["rounded"][5] = str(Q(bad["rounded"][5]) - Q(1, 100))
            elif name == "coefficient":
                a = row["coefficients"]
                a[6] = str(Q(a[6]) - Q(1, 10**12))
            elif name == "barrier":
                row["d"] = str(Q(row["d"]) - Q(1, 10**6))
            else:
                row["floor_thousandths"] += 1
            with self.assertRaisesRegex(ArithmeticError, error):
                audit.audit(bad, CAS)

    def test_printed_witnesses(self):
        table = {
            "1/5": (73, 1166, 1303),
            "21/100": (1395, 977, 997),
            "11/50": (693, 694, 550),
            "2/9": (321, 571, 360),
            "223/1000": (149, 476, 216),
            "22309/100000": (8, 438, 159),
        }
        for key, expected in table.items():
            r = self.report["weighted"][key]
            got = tuple(
                int(Q(r[f]) * scale) for f, scale in (("slack", 10**10), ("P", 1000), ("Q", 1000))
            )
            self.assertEqual(expected, got)


if __name__ == "__main__":
    unittest.main(verbosity=2)
