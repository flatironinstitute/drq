"""Output parsing and CSV merging of the example runner."""

from __future__ import annotations

import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "examples"))
from cases.runner import parse, read_rows, upsert  # noqa: E402
from cases.studies import cases, window_cases  # noqa: E402

OUTPUT = """RESULT geom=torus p=8 n=3 npatches=1296 m=11 eps= 1.0E-08 eta= 0.4000 h= 0.2967 delta= 1.187E-01 nqnear=28 nqsmooth=20
  npts=46656 niter=17 rres= 7.29E-15 tsolve= 4.947E+01 tmv= 2.909E+00
  ntarg=892932 ntarg_close=1234 teval= 5.513E+00 err= 4.634E-06
  worst x= -0.05000  0.45000 -0.12500 dnode= 3.457E-03 dnode/delta= 2.913E-02
"""


class RunnerTests(unittest.TestCase):
    def test_parse(self) -> None:
        f = parse(OUTPUT)
        self.assertEqual(f["geom"], "torus")
        self.assertEqual(f["p"], "8")
        self.assertEqual(f["eps"], "1.0E-08")
        self.assertEqual(f["eta"], "0.4000")
        self.assertEqual(f["niter"], "17")
        self.assertEqual(f["ntarg_close"], "1234")
        self.assertEqual(float(f["err"]), 4.634e-06)
        self.assertEqual(f["dnode_over_delta"], "2.913E-02")

    def test_upsert_replaces_equal_keys(self) -> None:
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "x.csv"
            keys = ("geom", "p", "n")
            upsert(path, keys, [{"geom": "torus", "p": "8", "n": "3", "err": "1"}])
            upsert(path, keys, [{"geom": "torus", "p": "6", "n": "3", "err": "2"},
                                {"geom": "torus", "p": "8", "n": "3", "err": "3",
                                 "wall": "4"}])
            rows = read_rows(path)
            self.assertEqual([(r["p"], r["err"]) for r in rows],
                             [("6", "2"), ("8", "3")])
            self.assertEqual(rows[1]["wall"], "4")

    def test_cases(self) -> None:
        self.assertEqual(cases("stellarator", [8, 14], [3, 5]),
                         [(8, 3), (8, 5), (14, 3), (14, 5)])
        self.assertEqual(len(cases("torus", None, None)), 45)
        self.assertEqual(cases("cushion", [6], [9, 13]),
                         [(6, 9), (6, 13)])

    def test_window_cases(self) -> None:
        todo = window_cases([4], [1e-4], [1])
        self.assertEqual(len(todo), 11)
        self.assertIn("rho=0.4", todo[0]["argv"])
        self.assertIn("window=1", todo[0]["argv"])
        self.assertIn("nqref=12", todo[0]["argv"])
        self.assertFalse(any(a.startswith("eta=") for a in todo[0]["argv"]))


if __name__ == "__main__":
    unittest.main()
