"""Studies of the numerical section, run through examples/run.py.

bie          exterior Dirichlet problems of the RRQ study (torus, cushion,
             interlocking tori): GMRES solve on the RRQ meshes and the
             relative l-inf error at the exterior points of the RRQ grid.
stellarator  RRQ on-surface study: Green's identity on the stellarator,
             S and D timed separately on one pinned core.
offsurf      off-surface timing on the RRQ grid (S and D separately, one
             pinned core), with Green's identity as the accuracy check.
green        Green's identity off the surface on the RRQ grid (accuracy;
             on the sphere RRQ's test on the 102^3 grid).
window       Gaussian and prolate windows on the stellarator: the
             quadrature error of the mollified part against a rule of higher
             order at a range of radii of the local part (accuracy only).
mollified    errors of the rules for the mollified potentials on the
             stellarator against a rule of higher order (accuracy only).
near         the rules of higher order (REFERENCE) with rules for the
             local terms of higher and lower order on the meshes of the
             stellarator throughput table (accuracy only).
smooth       the same with rules for the mollified potentials of higher
             and lower order (accuracy only).
radius       REFERENCE with a larger radius on the meshes of the
             stellarator throughput table (accuracy only).
order        REFERENCE with higher and lower regularization orders on
             the meshes of the stellarator throughput table (accuracy
             only).
adaptive     Green's identity on the warped torus refined toward a point
             source near the surface (S and D timed on one pinned core).
adaptive_near  the same off the surface, at the points of the grid near
             the surface (S and D timed on one pinned core).
adaptive_conv  the same on the surface for the base meshes 1 to 10, for
             the convergence of the error (accuracy only).
wobbly       exterior Dirichlet problem on the adaptive mesh of the
             wobbly torus with pins read from the .go3 file given by
             --file, solved by GMRES with the sparse matrices of the
             local parts, at the node order and tolerances of WOBBLY
             (one pinned core).

The studies bie, stellarator, offsurf, green, adaptive, adaptive_near,
adaptive_conv and wobbly give only the tolerance (wobbly also the GMRES
tolerance); the other parameters are the library's defaults
(drq_params).  The other studies give every parameter.

Each row is written to examples/data/<study>_<geom>.csv as soon as its
run finishes, with the raw output under examples/logs/<study>_<geom>/.
"""

from __future__ import annotations

import argparse
import concurrent.futures as cf

from .runner import DATA, LOGS, read_rows, run, upsert

# Rules of higher order for the node order p: regularization order m,
# eta = delta/h with h the mean patch diameter, node orders of the local
# (nqnear) and smooth (nqsmooth) source rules, and the tolerance eps,
# which is RRQ's FMM tolerance for p.  On the meshes of STELLARATOR_ROWS,
# E_inf changes by at most 4% when either order is raised (studies near
# and smooth); it is the reference of the choice of the rules.
REFERENCE = {
    4: dict(m=7, eta=0.4, nqnear=14, nqsmooth=10, eps=1e-4, transfer=0),
    6: dict(m=11, eta=0.4, nqnear=22, nqsmooth=14, eps=1e-6, transfer=0),
    8: dict(m=11, eta=0.4, nqnear=28, nqsmooth=20, eps=1e-8, transfer=0),
    10: dict(m=13, eta=0.4, nqnear=36, nqsmooth=24, eps=1e-9, transfer=0),
    12: dict(m=13, eta=0.4, nqnear=44, nqsmooth=24, eps=1e-10, transfer=0),
    14: dict(m=13, eta=0.4, nqnear=44, nqsmooth=24, eps=1e-12, transfer=0),
}

# Parameters of the timing studies: the tolerance of REFERENCE, and the
# library's defaults for it.
SETTINGS = {p: dict(eps=REFERENCE[p]["eps"]) for p in REFERENCE}

# Parameters of the accuracy studies, for every p: RRQ solves the
# exterior problems with FMM tolerance 1e-13 for all p; the library's
# defaults for 1e-12.
ACCURACY = dict(eps=1e-12)

# The adaptive example: the source at distance d inside the warped torus
# and the refinement factor alpha of lap_green, for the orders p and base
# meshes n.
ADAPTIVE = dict(d=0.05, alpha=1, p=(4, 6, 8, 10, 12, 14), n=(1, 2, 3, 4, 5),
                ngrid=101, conv_n=tuple(range(1, 11)))

# The wobbly torus with pins: the node order of the file's patches plus
# one (the lowest that geom_go3 accepts), low tolerances, and the GMRES
# tolerance relative to eps.
WOBBLY = dict(p=7, eps=(1e-4, 1e-6), tol=1e-2)

# Orders and meshes of the RRQ study; n is the mesh parameter of
# examples/programs/ex_geom.f90.
MESHES = {
    "sphere": dict(p=(4, 6, 8, 10, 12, 14), n=(2, 4, 6, 8, 10, 12, 14)),
    "torus": dict(p=(6, 8, 10, 12, 14), n=tuple(range(2, 11))),
    "cushion": dict(p=(6, 8, 10, 12, 14), n=(9, 13, 17, 21, 25, 29, 33)),
    "iltori": dict(p=(4, 6, 8, 10, 12, 14), n=(1, 2, 3, 4)),
    "stellarator": dict(p=(4, 6, 8, 10, 12, 14), n=(1, 2, 3, 4, 5)),
}

# RRQ's stellarator throughput table pairs the order p with the scale n.
STELLARATOR_ROWS = {4: 2, 6: 2, 8: 3, 10: 3, 12: 4, 14: 5}

KEYS = ("geom", "p", "n")

# Errors of the rules for the mollified potentials on the stellarator with
# scale n, for each p with the tolerance of REFERENCE, against the rule of
# node order nqref: the surface nodes at delta = eta*h for every eta, at
# eta = 0.4 the rule of REFERENCE and the next lower one (node order
# lower by two), and at eta = 0.5 the rule nqacc of the previous
# accuracy studies.
MOLLIFIED = dict(n=2, nqref=32, nqacc=24,
                 eta=(0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 1.4, 1.6,
                      1.8, 2.0))

# The rules, the radius and the regularization order checked on the
# meshes of the throughput table: REFERENCE with nqnear raised and
# lowered by NEAR_STEP, with nqsmooth raised and lowered by SMOOTH_STEP,
# with eta = RADIUS_ETA, and with m raised (up to MAX_ORDER, the largest
# order of drq_onsurf_guru) and lowered by ORDER_STEP.
NEAR_STEP = 4
SMOOTH_STEP = 2
RADIUS_ETA = 0.5
ORDER_STEP = 2
MAX_ORDER = 13

def grid(geom: str, n: int, ngrid: int) -> int:
    """Grid size: RRQ pairs the n-th interlocking-tori mesh with a
    (100n+1)^3 grid; the other geometries use ngrid."""
    return 100*n + 1 if geom == "iltori" else ngrid


def settings_args(p: int | None = None) -> list[str]:
    """Parameters of the timing studies for p, or of the accuracy studies."""
    s = ACCURACY if p is None else SETTINGS[p]
    return [f"{k}={v}" for k, v in s.items()]


def cases(geom: str, ps: list[int] | None,
          ns: list[int] | None) -> list[tuple[int, int]]:
    mesh = MESHES[geom]
    return [(p, n) for p in mesh["p"] for n in mesh["n"]
            if (not ps or p in ps) and (not ns or n in ns)]


def execute(csv_name: str, program: str, todo: list[dict], keys: tuple,
            jobs: int, threads: int, core: int | None, force: bool,
            dry_run: bool) -> int:
    """Run the cases in todo and merge each result into data/csv_name.

    A case is a dict with 'label' (log name), 'argv', 'key' (its values
    of the key columns) and 'extra' (fields added to the row).
    """
    out = DATA / csv_name
    done = {tuple(r.get(k, "") for k in keys) for r in read_rows(out)}
    todo = [c for c in todo if force or c["key"] not in done]
    for c in todo:
        print(f"{c['label']}: {program} {' '.join(c['argv'])}", flush=True)
    if dry_run or not todo:
        return 0

    def one(c):
        log = LOGS / csv_name.removesuffix(".csv") / f"{c['label']}.log"
        row = run(program, c["argv"], log, threads=threads, core=core)
        row.update(c["extra"])
        return row

    status = 0
    with cf.ThreadPoolExecutor(max_workers=jobs) as pool:
        futures = {pool.submit(one, c): c for c in todo}
        for fut in cf.as_completed(futures):
            c = futures[fut]
            try:
                row = fut.result()
            except RuntimeError as exc:
                print(f"FAILED {c['label']}: {exc}", flush=True)
                status = 1
                continue
            upsert(out, keys, [row])
            print(f"done {c['label']}: err={row.get('err')} wall={row['wall']}s",
                  flush=True)
    return status


def mesh_cases(geom: str, pairs, argv_of) -> list[dict]:
    return [dict(label=f"{geom}_p{p}_n{n}", argv=argv_of(p, n),
                 key=(geom, str(p), str(n)), extra={}) for p, n in pairs]


# Window comparison on the stellarator: for each tolerance eps and both
# windows, the quadrature error of the mollified part (lap_green err_sm) of
# the rule of node order nqsmooth against the rule of order nqref, at the
# radii rho = smax*delta of the local part, rho/h in RHO; the smallest radius at
# which it reaches eps is compared between the windows.  The program sets
# delta = rho*h/smax with smax from drq_smax: 1 for the
# prolate window, and for the Gaussian window the radius beyond which its
# residuals and the order-m local regularized kernels are below eps.  The rules for each
# eps are those of the sources of DMK in drq_params (0: the
# surface nodes) and a rule eight orders higher.
WINDOW = dict(p=4, n=2, m=7, nqnear=28,
              rules={1e-4: (0, 12), 1e-6: (8, 16), 1e-8: (12, 20)},
              rho=(0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.2, 2.4))


def window_cases(ps, epss, windows=None) -> list[dict]:
    out = []
    p = WINDOW["p"]
    if ps and p not in ps:
        return out
    for eps, (qs, qr) in WINDOW["rules"].items():
        if epss and eps not in epss:
            continue
        for w in (2, 1):
            if windows and w not in windows:
                continue
            for rho in WINDOW["rho"]:
                label = f"stellarator_p{p}_eps{eps:.0e}_w{w}_rho{rho}"
                argv = ["stellarator", str(p), str(WINDOW["n"]),
                        f"m={WINDOW['m']}", f"eps={eps}", f"rho={rho}",
                        f"nqnear={WINDOW['nqnear']}", f"window={w}",
                        f"nqsmooth={qs}", f"nqref={qr}", "transfer=0"]
                out.append(dict(label=label, argv=argv,
                                key=(f"{eps:.0e}", str(w), str(rho)),
                                extra=dict(case=label, rho=str(rho),
                                           eps_req=f"{eps:.0e}")))
    return out


def main(study: str, argv: list[str]) -> int:
    parser = argparse.ArgumentParser(prog=f"run.py {study}")
    parser.add_argument("geom", nargs="?",
                        choices=[*sorted(MESHES), "wobbly"],
                        default="stellarator"
                        if study in ("stellarator", "window", "mollified",
                                     "near", "smooth", "radius", "order")
                        else "torus" if study in ("adaptive", "adaptive_near",
                                                  "adaptive_conv")
                        else "wobbly" if study == "wobbly" else None)
    parser.add_argument("--p", type=int, nargs="*", help="node orders")
    parser.add_argument("--n", type=int, nargs="*", help="mesh parameters")
    parser.add_argument("--jobs", type=int, default=1,
                        help="concurrent runs (accuracy studies only)")
    parser.add_argument("--threads", type=int, default=1,
                        help="OpenMP threads per run (accuracy studies only)")
    parser.add_argument("--core", type=int, default=0,
                        help="core for the pinned timing runs")
    parser.add_argument("--reps", type=int, default=1,
                        help="repetitions of the on-surface timings "
                             "(the data of the paper use 1)")
    parser.add_argument("--ngrid", type=int, default=101)
    parser.add_argument("--eps", type=float, nargs="*",
                        help="tolerances (window study)")
    parser.add_argument("--window", type=int, nargs="*",
                        help="windows, 1 Gaussian and 2 prolate (window study)")
    parser.add_argument("--file", help="the .go3 mesh (wobbly study)")
    parser.add_argument("--force", action="store_true",
                        help="rerun cases already in the CSV")
    parser.add_argument("--dry-run", action="store_true")
    a = parser.parse_args(argv)
    if a.geom is None:
        parser.error("geom is required")

    if study == "bie":
        todo = mesh_cases(a.geom, cases(a.geom, a.p, a.n),
                          lambda p, n: [a.geom, str(p), str(n),
                                        *settings_args(),
                                        f"ngrid={grid(a.geom, n, a.ngrid)}"])
        return execute(f"bie_{a.geom}.csv", "lap_bie", todo, KEYS, a.jobs,
                       a.threads, None, a.force, a.dry_run)
    if study == "stellarator":
        todo = mesh_cases("stellarator",
                          cases("stellarator", a.p, a.n),
                          lambda p, n: ["stellarator", str(p), str(n),
                                        *settings_args(p),
                                        f"reps={a.reps}"])
        return execute("stellarator_stellarator.csv", "lap_green", todo, KEYS,
                       1, 1, a.core, a.force, a.dry_run)
    if study == "offsurf":
        todo = mesh_cases(a.geom, cases(a.geom, a.p, a.n),
                          lambda p, n: [a.geom, str(p), str(n),
                                        *settings_args(p),
                                        f"ngrid={grid(a.geom, n, a.ngrid)}"])
        return execute(f"offsurf_{a.geom}.csv", "lap_green", todo, KEYS,
                       1, 1, a.core, a.force, a.dry_run)
    if study == "green":
        ngrid = 102 if a.ngrid == 101 else a.ngrid
        todo = mesh_cases(a.geom, cases(a.geom, a.p, a.n),
                          lambda p, n: [a.geom, str(p), str(n),
                                        *settings_args(), f"ngrid={ngrid}"])
        return execute(f"green_{a.geom}.csv", "lap_green", todo, KEYS, a.jobs,
                       a.threads, None, a.force, a.dry_run)
    if study == "adaptive":
        pairs = [(p, n) for p in ADAPTIVE["p"] for n in ADAPTIVE["n"]
                 if (not a.p or p in a.p) and (not a.n or n in a.n)]
        todo = mesh_cases("torus", pairs,
                          lambda p, n: ["torus", str(p), str(n),
                                        *settings_args(p),
                                        f"adapt={ADAPTIVE['d']}",
                                        f"alpha={ADAPTIVE['alpha']}",
                                        f"reps={a.reps}"])
        return execute("adaptive_torus.csv", "lap_green", todo, KEYS,
                       1, 1, a.core, a.force, a.dry_run)
    if study == "adaptive_near":
        pairs = [(p, n) for p in ADAPTIVE["p"] for n in ADAPTIVE["n"]
                 if (not a.p or p in a.p) and (not a.n or n in a.n)]
        todo = mesh_cases("torus", pairs,
                          lambda p, n: ["torus", str(p), str(n),
                                        *settings_args(p),
                                        f"adapt={ADAPTIVE['d']}",
                                        f"alpha={ADAPTIVE['alpha']}",
                                        f"ngrid={ADAPTIVE['ngrid']}"])
        return execute("adaptive_near_torus.csv", "lap_green", todo, KEYS,
                       1, 1, a.core, a.force, a.dry_run)
    if study == "adaptive_conv":
        pairs = [(p, n) for p in ADAPTIVE["p"] for n in ADAPTIVE["conv_n"]
                 if (not a.p or p in a.p) and (not a.n or n in a.n)]
        todo = mesh_cases("torus", pairs,
                          lambda p, n: ["torus", str(p), str(n),
                                        *settings_args(),
                                        f"adapt={ADAPTIVE['d']}",
                                        f"alpha={ADAPTIVE['alpha']}"])
        return execute("adaptive_conv_torus.csv", "lap_green", todo, KEYS,
                       a.jobs, a.threads, None, a.force, a.dry_run)
    if study == "wobbly":
        if a.file is None:
            parser.error("the wobbly study needs --file")
        p = WOBBLY["p"]
        todo = [dict(label=f"wobbly_p{p}_eps{eps:.0e}",
                     argv=["wobbly", str(p), "0", f"eps={eps}",
                           f"tol={eps*WOBBLY['tol']:g}", f"file={a.file}"],
                     key=("wobbly", str(p), f"{eps:.1E}"), extra={})
                for eps in WOBBLY["eps"] if not a.eps or eps in a.eps]
        return execute("wobbly.csv", "lap_bie", todo, ("geom", "p", "eps"),
                       1, 1, a.core, a.force, a.dry_run)
    if study == "window":
        return execute("window_stellarator.csv", "lap_green",
                       window_cases(a.p, a.eps, a.window),
                       ("eps_req", "window", "rho"), a.jobs,
                       a.threads, None, a.force, a.dry_run)
    if study == "mollified":
        todo = []
        for p, n in cases("stellarator", a.p, [MOLLIFIED["n"]]):
            rules = [(eta, 0) for eta in MOLLIFIED["eta"]]
            q = REFERENCE[p]["nqsmooth"]
            rules += [(0.4, q - 2), (0.4, q), (0.5, MOLLIFIED["nqacc"])]
            for eta, qs in rules:
                todo.append(dict(
                    label=f"stellarator_p{p}_eta{eta}_qs{qs}",
                    argv=["stellarator", str(p), str(n),
                          f"eps={REFERENCE[p]['eps']}", f"eta={eta}",
                          f"nqsmooth={qs}", f"nqref={MOLLIFIED['nqref']}"],
                    key=(str(p), f"{eta:.4f}", str(qs)), extra={}))
        return execute("mollified_stellarator.csv", "lap_mollified", todo,
                       ("p", "eta", "nqsmooth"), a.jobs, a.threads, None,
                       a.force, a.dry_run)
    if study in ("near", "smooth", "radius", "order"):
        varied = ("m",) if study == "order" else ("nqnear", "nqsmooth")
        todo = []
        for p, n in STELLARATOR_ROWS.items():
            if a.p and p not in a.p:
                continue
            s = REFERENCE[p]
            if study == "near":
                variants = [dict(s, nqnear=s["nqnear"] + k*NEAR_STEP)
                            for k in (1, -1)]
            elif study == "smooth":
                variants = [dict(s, nqsmooth=s["nqsmooth"] + k*SMOOTH_STEP)
                            for k in (1, -1)]
            elif study == "radius":
                variants = [dict(s, eta=RADIUS_ETA)]
            else:
                variants = [dict(s, m=s["m"] + k*ORDER_STEP) for k in (1, -1)
                            if s["m"] + k*ORDER_STEP <= MAX_ORDER]
            for v in variants:
                tag = (f"m{v['m']}" if study == "order"
                       else f"qn{v['nqnear']}_qs{v['nqsmooth']}")
                todo.append(dict(
                    label=f"stellarator_p{p}_n{n}_{tag}",
                    argv=["stellarator", str(p), str(n),
                          *[f"{k}={x}" for k, x in v.items()]],
                    key=("stellarator", str(p), str(n),
                         *[str(v[k]) for k in varied]),
                    extra={}))
        return execute(f"{study}_stellarator.csv", "lap_green", todo,
                       KEYS + varied, a.jobs, a.threads, None, a.force,
                       a.dry_run)
    raise ValueError(study)
