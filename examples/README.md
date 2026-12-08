# Examples

| Path | Contents |
|---|---|
| `drq_example.f90` | usage example: `S` and `D` on a sphere, on and off the surface, against their exact values |
| `programs/` | the programs that produce the numerical results of the paper, and the module `ex_geom` of their test surfaces |
| `run.py`, `cases/` | runs the studies of the paper; `cases/studies.py` defines them |
| `data/` | the results of the studies (CSV), used by the tables and figures of the paper |
| `plots/` | MATLAB programs of the figures of the paper |

`make example` builds and runs `drq_example`; `make examples` builds
every program in `bin/`.

## Usage example

`drq_example.f90` builds a mesh of the unit sphere with
`drq_sphere`, takes the density `u = x_1**3 - 3 x_1 x_2**2` (a harmonic
polynomial of degree 3), and evaluates `S[u]` and `D[u]` with
`drq_onsurf` at the surface nodes and with `drq_offsurf` at
targets inside and outside the sphere, some within 1% of the radius of
the surface.  It prints the errors relative to the exact values

```text
on the sphere:  S[u] = u/7,           D[u] = -u/14,
inside:         S[u] = u(x)/7,        D[u] = -4 u(x)/7,
outside:        S[u] = u(x)/(7 r^7),  D[u] = 3 u(x)/(7 r^7).
```

## Programs of the paper

```sh
bin/lap_green geom p n [eps=1e-12] [m] [eta] [rho=0] [nqnear] [nqsmooth] \
    [transfer] [nqdiff] [ratio=2] [window=2] [cband=0] [ngrid=0] [reps=1] \
    [adapt=0] [alpha=1] [nqref=0] [file=path] [mesh=path]
bin/lap_bie geom p n [eps=1e-12] [m] [eta] [nqnear] [nqsmooth] [transfer] \
    [nqdiff] [ratio=2] [cband=0] [ngrid=101] [tol=1e-14] [maxit=200] \
    [sparse=1] [nskip=16] [file=path] [slices=FILE]
bin/lap_mollified geom p n [eps=1e-12] [eta=1] [nqsmooth=0] [nqref=28]
```

- `lap_green` compares the potentials with exact values on the sphere and
  checks Green's identities on the stellarator, the torus, the cushion,
  and the interlocking tori, on the surface and at the points of a grid;
  it times `S` and `D` separately.
- `lap_bie` solves an exterior Dirichlet problem by GMRES, with the local
  parts stored as sparse matrices (`sparse=1`).
- `lap_mollified` measures the quadrature error of the rule for the
  mollified part against a rule of higher order.

`geom` is one of `sphere`, `stellarator`, `torus`, `cushion`, `iltori`
(interlocking tori), and `wobbly` (the adaptive mesh of a `.go3` file
given by `file=`); `p` is the node order (patches of order `p-1`) and `n`
the mesh parameter of `ex_geom`.  The keywords `m`, `eta = delta_0/h`,
`nqnear`, `nqsmooth`, `nqdiff`, and `transfer` are the regularization
order, the ratio of the cutoff of level 0 to the mean patch diameter, the
node orders `p_loc`, `p_sm`, `p_diff` of the rules for the local part,
the mollified part and the difference kernel, and the switch of the
difference kernel; those not given are those of `drq_params` for `p`
and `eps`.  `adapt=d` (torus only) puts a point source at distance `d`
inside the surface and refines the mesh toward it.  Each program prints a
`RESULT` line of `name=value` fields; the header of each program lists
them.

## Studies

`examples/run.py` runs the studies of the paper and writes one CSV row per
run to `data/<study>_<geom>.csv` and the output of the run to `logs/`:

```sh
python3 examples/run.py --help
python3 examples/run.py green sphere --jobs 3 --threads 4
python3 examples/run.py stellarator --core 1
python3 examples/run.py offsurf iltori --core 1
python3 examples/run.py adaptive --core 1
python3 examples/run.py window --jobs 2 --threads 2
python3 examples/run.py wobbly --file path/to/mesh.go3 --core 1
```

The timing studies (`stellarator`, `offsurf`, `adaptive`, `adaptive_near`,
`wobbly`) run
one process with one OpenMP thread on one pinned core; do not run two of
them at once.  They give only the tolerance and use the parameters of
`drq_params`; the parameter studies (`window`, `mollified`, `near`,
`smooth`, `radius`, `order`) give every parameter.  Existing rows are
kept unless `--force` is given; `--p` and `--n` select cases and
`--dry-run` lists them.  The `wobbly` study needs the mesh of the torus
with pins, which is not included.

## Figures

```sh
matlab -batch "run('examples/plots/plot_accuracy.m')"
matlab -batch "run('examples/plots/plot_evaluation_performance.m')"
matlab -batch "run('examples/plots/plot_wobbly_geometry.m')"
```
