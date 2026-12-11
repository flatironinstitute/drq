# DRQ

**DMK-accelerated regularized quadrature for Laplace layer potentials in
three dimensions**

DRQ evaluates the single and double layer potentials

```text
S[sigma](x) = int_Gamma G(x,y) sigma(y) dS_y,
D[sigma](x) = int_Gamma n(y).grad_y G(x,y) sigma(y) dS_y,     G(x,y) = 1/(4 pi |x-y|),
```

or any combination `alpha*S[sigma] + beta*D[sigma]`, with high-order
accuracy on a surface `Gamma` discretized by curved triangular patches:

- at the discretization nodes on the surface (`D` is the principal value),
- at arbitrary targets off the surface, including targets very close to
  it and the points of volume grids,
- on quasi-uniform meshes and on adaptive meshes whose patches differ in
  size by many levels.

The Green's function is split with the prolate spheroidal window into a
smooth, mollified part and a localized residual.  The mollified part is
evaluated for all targets at once by a modified dual-space multilevel
kernel-splitting (DMK) algorithm.  Near each target, the residual is
replaced by a regularized kernel whose integrals against smooth densities
match those of the residual to high order, so that standard quadrature
rules apply; there is no target-specific quadrature.  On adaptive meshes,
difference kernels between the cutoffs of neighboring levels make the
local part the same near every target.  For iterative solvers, the local
parts can be stored once as sparse matrices.

The surface data follow the conventions of
[fmm3dbie](https://github.com/fastalgorithms/fmm3dbie), so triangular
meshes built with fmm3dbie (patches of one order, `iptype = 1`) can be
used directly.

## Installation

Requirements: GNU Make, `gfortran` and `g++` (C++17), OpenMP, BLAS and
LAPACK (for example OpenBLAS).  The code has been tested with GCC 13 on
Linux.  The SIMD kernels use AVX2 when the compiler targets it (`-march=native`
on recent x86 processors) and fall back to portable loops otherwise.

```sh
git clone https://github.com/flatironinstitute/drq.git
cd drq
make lib
```

This builds the static library `lib-static/libdrq.a`; the Fortran module
files are in `build/mod`.  Compiler names and flags are set in `make.inc`
(Linux).  On macOS, install GCC and OpenBLAS with Homebrew and use

```sh
make lib MAKE_INC=make.inc.macos
```

To link a program with the library:

```sh
gfortran -O3 -fopenmp myprog.f90 lib-static/libdrq.a -lstdc++ -llapack -lopenblas
```

DRQ can be linked in the same program with FMM3D and fmm3dbie: the
routines it shares with them carry the prefix `drq_`.

## Testing

```sh
make test
```

builds and runs the tests in `tests/` (about one minute on one core) and
prints one line per test and a summary; the output of each test is in
`build/test/`.  The tests compare the potentials on spheres with their
exact values, the sparse-matrix evaluation with the direct one, the
kernels and tables with their formulas, the SIMD kernels with plain
loops, and DMK with direct summation.

## Usage

A surface is given by `npatches` triangular patches of one order
`norder`, each discretized at the `(norder+1)(norder+2)/2`
Vioreanu-Rokhlin nodes, in the arrays of fmm3dbie:

| Array | Contents |
|---|---|
| `norders(npatches)` | order of each patch (all equal) |
| `ixyzs(npatches+1)` | index of the first node of each patch; `ixyzs(npatches+1) = npts+1` |
| `iptype(npatches)` | patch type, `1` (triangle) |
| `srcvals(12,npts)` | at each node: x, dx/du, dx/dv, and the unit outward normal |
| `srccoefs(9,npts)` | Koornwinder coefficients of x, dx/du, dx/dv on each patch |
| `icomp(npatches)` | connected component of each patch (all `1` for one surface) |
| `ilevs(npatches)` | level of each patch (all `0` on a quasi-uniform mesh) |

The simplest calls choose all parameters from the tolerance `eps`:

```fortran
dpars(1) = alpha      ! weight of S
dpars(2) = beta       ! weight of D

! pot(i) = (alpha*S + beta*D)[sigma] at the surface node i
call drq_onsurf(npatches, norders, ixyzs, iptype, npts, srccoefs, &
     srcvals, icomp, ilevs, eps, dpars, sigma, pot, ier)

! pot(i) = (alpha*S + beta*D)[sigma] at the target targs(1:3,i) off the surface
call drq_offsurf(npatches, norders, ixyzs, iptype, npts, srccoefs, &
     srcvals, icomp, ilevs, eps, ndtarg, ntarg, targs, dpars, sigma, pot, &
     ier)
```

`eps` is the requested accuracy, from `1e-4` to `1e-12`.  The parameters
were chosen for patches of node order `p` = 4, 6, 8, 10, 12, 14 with
`eps` = `1e-4`, `1e-6`, `1e-8`, `1e-9`, `1e-10`, `1e-12`; on a given
mesh, the error also depends on how well the patches resolve the surface
and the density.  `examples/drq_example.f90` builds a sphere,
evaluates both potentials on and off the surface, and compares them with
their exact values:

```sh
make example
```

| Routine | Purpose |
|---|---|
| `drq_onsurf`, `drq_offsurf` | `alpha*S + beta*D` on and off the surface, parameters chosen from `eps` |
| `drq_onsurf_guru`, `drq_offsurf_guru` | the same with every parameter given |
| `drq_params` | the parameters for the node order `p` and the tolerance `eps` |
| `drq_options`, `drq_diffker_rule`, `drq_diffker_ratio` | optional settings |
| `drq_nearquad_mem`, `drq_nearquad` | the local parts on the surface as sparse matrices |
| `drq_lpcomp` | `alpha*S + beta*D` at the surface nodes from DMK and the sparse matrices |
| `drq_sphere`, `drq_ellipsoid`, `drq_startorus`, `drq_stellarator` | meshes of some test surfaces |

The arguments, parameters, timings, and error codes are described in
[docs/user_guide.md](docs/user_guide.md), and every routine has a header
in its source file.

## Documentation

| Document | Contents |
|---|---|
| [docs/user_guide.md](docs/user_guide.md) | the user-callable routines, their arguments and parameters |
| [docs/code_map.md](docs/code_map.md) | the source tree, file by file, and the call structure |
| [examples/README.md](examples/README.md) | the example programs and the numerical results of the paper |

## Numerical results of the paper

`examples/programs/` contains the programs that produce the numerical
results of the paper, and `examples/run.py` runs its studies and writes
their results to `examples/data/`; see
[examples/README.md](examples/README.md).

## Citing

If you use DRQ, please cite this repository and the paper

S. Jiang and L. Greengard, *DMK-accelerated regularized quadrature for
Laplace layer potentials in three dimensions*,
[arXiv:2612.14285](https://arxiv.org/abs/2612.14285), 2026.

## Author

Shidong Jiang (Flatiron Institute)

## License

DRQ is released under the Apache License, Version 2.0; see
[LICENSE](LICENSE), which also lists two data files of fmm3dbie with a
GPL notice.  It contains routines adapted from
[DMK](https://github.com/flatironinstitute/DMK),
[FMM3D](https://github.com/flatironinstitute/FMM3D) and
[fmm3dbie](https://github.com/fastalgorithms/fmm3dbie).
