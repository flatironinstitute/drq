#!/usr/bin/env python3
"""Run the numerical studies of the article.

Usage:
    python3 examples/run.py STUDY [GEOM] [options]

Studies:
    bie          exterior Dirichlet problem of the RRQ study on the RRQ
                 meshes (GEOM: torus, cushion, iltori); not in the article
    green        Green's identity on the RRQ grid (GEOM: sphere with RRQ's
                 test, torus, cushion, iltori)
    stellarator  on-surface Green identity and single-core timing of S
                 and D on the stellarator
    offsurf      single-core off-surface timing of S and D on the RRQ grid
                 (GEOM: iltori)
    window       Gaussian and prolate windows at equal radii of the local part on
                 the stellarator
    mollified    errors of the rules for the mollified potentials on the
                 stellarator: the surface nodes at several radii and the
                 rules of the timing studies
    near         the rule for the local terms of the rules of higher order
                 raised and lowered on the meshes of the stellarator
                 throughput table
    smooth       the same for the rule for the mollified potentials
    radius       the rules of higher order with a larger radius on the
                 meshes of the stellarator throughput table
    order        the rules of higher order with higher and lower
                 regularization orders on the same meshes
    adaptive     Green's identity on the warped torus refined toward a
                 point source near the surface (single-core timing)
    adaptive_near  the same with the potentials also evaluated on the
                 points of a grid off the surface
    adaptive_conv  the adaptive meshes with the tolerance of the accuracy
                 study for every order, on base meshes up to n = 10
    wobbly       exterior Dirichlet problem on the adaptive mesh of the
                 wobbly torus with pins, solved with the sparse matrices
                 of the local parts (--file gives the .go3 mesh;
                 single-core timing)

Use ``python3 examples/run.py STUDY --help`` for the options.  Build the
programs first with ``make examples``.  Rows go to examples/data and raw
output to examples/logs; existing rows are kept unless --force is given.
Timing studies pin one process to one core; do not run two at once.
"""

from __future__ import annotations

import sys

from cases import studies

STUDIES = ("bie", "green", "stellarator", "offsurf", "window",
           "mollified", "near", "smooth", "radius", "order", "adaptive",
           "adaptive_near", "adaptive_conv", "wobbly")


def main(argv: list[str] | None = None) -> int:
    args = list(sys.argv[1:] if argv is None else argv)
    if not args or args[0] in {"-h", "--help"}:
        print(__doc__.strip())
        return 0
    study = args.pop(0)
    if study not in STUDIES:
        print(f"unknown study {study!r}; choose one of: {', '.join(STUDIES)}",
              file=sys.stderr)
        return 2
    return studies.main(study, args)


if __name__ == "__main__":
    raise SystemExit(main())
