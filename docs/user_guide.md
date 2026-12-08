# DRQ user guide

DRQ evaluates

```text
pot(x) = alpha*S[sigma](x) + beta*D[sigma](x),

S[sigma](x) = int_Gamma G(x,y) sigma(y) dS_y,
D[sigma](x) = int_Gamma n(y).grad_y G(x,y) sigma(y) dS_y,      G(x,y) = 1/(4 pi |x-y|),
```

with `n` the unit outward normal, at the nodes of a triangulated surface
`Gamma` (where `D` is the principal value; no jump term is added) or at
targets off it.  The driver routines are in `src/drivers/`, and the mesh
builders and surface utilities in `src/surface/`; every routine has a
header with its full argument list in its source file.  This guide
explains how they fit together.

## How DRQ splits the work

Each potential is the sum of three parts, separated by scale; the first
two form the mollified part `S^moll = S^sm + S^diff`:

- `S^sm`: the kernel `Phi(r/delta_0)/r`, smooth on the scale `delta_0`,
  evaluated for all targets at once by DMK with the surface nodes (or
  the nodes of a rule of node order `nqsm`) as sources;
- `S^diff`, the difference kernel between the cutoffs `delta_0` and
  `delta_0/2`, integrated by a rule of node order `nqdiff` on the patches
  that meet the ball of radius `delta_0` about each target;
- `S^loc`, the local part: a local regularized kernel of regularization
  order `m` with the cutoff `delta_0/2`, integrated by a rule of node
  order `nqloc` on the patches that meet the ball of radius `delta_0/2`
  about each target.

`delta_0` is the cutoff of the patches of level 0.  On an adaptive mesh a
patch of level `l` has the cutoff `delta_0/2**l`, and difference kernels
bring the patches near a target to a common cutoff.  Off the surface, the
coefficients of the local regularized kernel depend on the height of the
target above the surface, which DRQ computes from its closest point.

## Surface data

The surface is described by the arrays of
[fmm3dbie](https://github.com/fastalgorithms/fmm3dbie):

| Argument | Type | Contents |
|---|---|---|
| `npatches` | `integer *8` | number of patches |
| `norders` | `integer *8 (npatches)` | order of each patch; all equal, at most 20 |
| `ixyzs` | `integer *8 (npatches+1)` | location of the first node of each patch; `ixyzs(npatches+1) = npts+1` |
| `iptype` | `integer *8 (npatches)` | patch type; must be `1` (triangle with Vioreanu-Rokhlin nodes) |
| `npts` | `integer *8` | number of nodes, `npatches*(norder+1)*(norder+2)/2` |
| `srccoefs` | `real *8 (9,npts)` | Koornwinder coefficients of x, dx/du, dx/dv on each patch |
| `srcvals` | `real *8 (12,npts)` | x, dx/du, dx/dv, and the unit outward normal at each node |
| `icomp` | `integer *8 (npatches)` | connected component of each patch, `1,...,ncomp` |
| `ilevs` | `integer *8 (npatches)` | level of each patch, `0` for the largest |

The node order is `p = norder+1`.  On a quasi-uniform mesh `ilevs` is
zero.  On an adaptive mesh, `ilevs(j)` is the number of times patch `j`
is smaller by half than the patches of level 0; the mesh should be 2:1
balanced (patches that touch differ by at most one level), and it must
have one component.  `icomp` matters only for surfaces of several
components that come closer to each other than the cutoff; for them,
the local part on one component is computed off the surface of the
others.

Meshes of test surfaces, in this format:

| Routine | Surface |
|---|---|
| `drq_sphere_mem`, `drq_sphere` | sphere of radius `a`: the cube projected radially, `12*na**2` patches |
| `drq_ellipsoid_mem`, `drq_ellipsoid` | ellipsoid with semi-axes `abc` |
| `drq_startorus_mem`, `drq_startorus` | star-shaped torus of fmm3dbie |
| `drq_stellarator_mem`, `drq_stellarator` | stellarator of fmm3dbie |
| `drq_srccoefs` | `srccoefs` from `srcvals` |
| `drq_mesh_size` | the mean patch diameter `h` |

## Evaluation with parameters chosen from eps

```fortran
call drq_onsurf(npatches, norders, ixyzs, iptype, npts, srccoefs, &
     srcvals, icomp, ilevs, eps, dpars, sigma, pot, ier)
call drq_offsurf(npatches, norders, ixyzs, iptype, npts, srccoefs, &
     srcvals, icomp, ilevs, eps, ndtarg, ntarg, targs, dpars, sigma, pot, &
     ier)
```

| Argument | Meaning |
|---|---|
| `eps` | requested accuracy, from `1e-4` to `1e-12` |
| `dpars(2)` | `alpha = dpars(1)`, `beta = dpars(2)` |
| `sigma(npts)` | density at the surface nodes |
| `ndtarg`, `ntarg`, `targs(ndtarg,ntarg)` | targets off the surface; `targs(1:3,i)` is target `i` |
| `pot` | the potential at the surface nodes (`npts`) or at the targets (`ntarg`) |
| `ier` | error code, `0` on success |

These routines take the parameters of `drq_params` for the node order
`norders(1)+1` and `eps`, and the cutoff `delta_0 = 0.8*h`, with `h` the
mean patch diameter of `drq_mesh_size`.  They set the options of
`drq_options`, `drq_diffker_rule` and `drq_diffker_ratio` to these
values (the difference kernel, the prolate window, the ratio 2), which
later calls of the guru and sparse-matrix routines inherit.  Their error
codes are those of the guru routines.  Targets on the surface itself
must be evaluated with `drq_onsurf`; off the surface, targets at any
distance, including very close to the surface, are allowed.

## Parameters

`drq_params(p, eps, m, eta, ifdiff, nqloc, nqsm, nqdiff)` returns the
parameters of the first row whose `eps` is at most the requested `eps`
(the last row below `1e-12`).  They were chosen on the stellarator and
the tori of the paper with the node order `p` of the row.

| eps | p | m | nqsm | nqdiff | nqloc |
|---|---|---|---|---|---|
| 1e-4 | 4 | 7 | 0 | 8 | 14 |
| 1e-6 | 6 | 11 | 8 | 14 | 22 |
| 1e-8 | 8 | 11 | 12 | 18 | 24 |
| 1e-9 | 10 | 13 | 14 | 22 | 33 |
| 1e-10 | 12 | 13 | 16 | 22 | 41 |
| 1e-12 | 14 | 13 | 18 | 24 | 42 |

| Parameter | Meaning |
|---|---|
| `m` | regularization order of the local regularized kernel (odd, 3 to 13) |
| `eta` | `delta_0/h = 0.8` (the paper writes `delta_0 = 2*eta*h` with `eta = 0.4`) |
| `ifdiff` | `1`: the difference kernel is used, and the local part acts at `delta_0/2` |
| `nqsm` | node order of the rule for the sources of DMK; the surface nodes if `nqsm <= p` |
| `nqdiff` | node order of the rule for the difference kernel |
| `nqloc` | node order of the rule for the local part |

Rules of node order up to 21 are Vioreanu-Rokhlin rules with
`q(q+1)/2` nodes; higher orders use Stroud's conical product rule with
`q**2` nodes.  The mean patch diameter `h` is the average over the
patches of twice the largest distance from a corner to the centroid of
the corners, times `2**ilevs(j)` for patch `j`.

## Evaluation with given parameters

```fortran
call drq_params(p, eps, m, eta, ifdiff, nqloc, nqsm, nqdiff)
call drq_options(ifdiff, 2_8, 0.0d0)
call drq_diffker_rule(nqdiff)
call drq_mesh_size(npatches, norders, ixyzs, iptype, npts, srcvals, &
     ilevs, h, ier)
delta = eta*h
call drq_onsurf_guru(npatches, norders, ixyzs, iptype, npts, &
     srccoefs, srcvals, icomp, ilevs, eps, m, delta, nqloc, nqsm, dpars, &
     sigma, pot, timeinfo, ier)
call drq_offsurf_guru(npatches, norders, ixyzs, iptype, npts, &
     srccoefs, srcvals, icomp, ilevs, eps, m, delta, nqloc, nqsm, &
     ndtarg, ntarg, targs, dpars, sigma, pot, timeinfo, ier)
```

`delta` is `delta_0`, the cutoff of the patches of level 0.  `eps` sets
the accuracy of DMK and of the tables of the kernels and, unless
`drq_options` sets one, the bandlimit of the prolate window.  The
options are kept until they are set again:

| Routine | Setting |
|---|---|
| `drq_options(ifdiff, iwin, cband)` | `ifdiff`: `1` uses the difference kernel (default `0`); `iwin`: `2` the prolate window (default), `1` the Gaussian window (on the surface of a quasi-uniform mesh with one component and `ifdiff = 0`, for comparisons); `cband`: the prolate bandlimit, `0` to choose it from `eps` |
| `drq_diffker_rule(nqdiff)` | node order of the rule for the difference kernel; needed with `ifdiff = 1` |
| `drq_diffker_ratio(rho)` | ratio of the two cutoffs of the difference kernel, default `2` |
| `drq_smax(eps, m, smax)` | radius of the local part in units of its cutoff: `1` for the prolate window |

## Sparse matrices for repeated evaluations

On the surface, `S^diff` and `S^loc` depend only on the surface and are
linear in the density.  For an iterative solver they can be stored once
as two sparse matrices, so that each product costs one DMK evaluation
and two sparse matrix-vector products.  After the parameters and options
are set as above:

```fortran
npols = (norder+1)*(norder+2)/2
call drq_nearquad_mem(1_8, npatches, norders, ixyzs, iptype, &
     npts, srccoefs, srcvals, icomp, ilevs, delta, nqloc, nnz_loc, ier)
nquad_loc = nnz_loc*npols
allocate(row_ptr_loc(npts+1), col_ind_loc(nnz_loc), &
     iquad_loc(nnz_loc+1), wnear_loc(nquad_loc))
call drq_nearquad(1_8, npatches, norders, ixyzs, iptype, npts, &
     srccoefs, srcvals, icomp, ilevs, eps, m, delta, nqloc, dpars, &
     nnz_loc, row_ptr_loc, col_ind_loc, iquad_loc, nquad_loc, wnear_loc, &
     ier)
! the same with ipart = 2 for the difference kernels (*_diff), with the
! rule nqdiff, or nqsm on an adaptive mesh with ifdiff = 0

! for each density sigma
call drq_lpcomp(npatches, norders, ixyzs, iptype, npts, srccoefs, &
     srcvals, icomp, ilevs, eps, delta, nqsm, dpars, nnz_loc, &
     row_ptr_loc, col_ind_loc, iquad_loc, nquad_loc, wnear_loc, &
     nnz_diff, row_ptr_diff, col_ind_diff, iquad_diff, nquad_diff, &
     wnear_diff, sigma, pot, timeinfo, ier)
```

The matrices use the row-sparse format of fmm3dbie: target `i`, the
`i`-th surface node, interacts with the patches
`col_ind(row_ptr(i):row_ptr(i+1)-1)`, and `wnear(iquad(j)+l-1)` is the
weight of the density at the `l`-th node of patch `col_ind(j)`.  The
weights are those of `alpha*S + beta*D` for the `dpars` of the build,
which `drq_lpcomp` must use as well; they include the interpolation
of the density to the rule of each part and the factor `1/(4 pi)`.
`drq_lpcomp` reproduces `drq_onsurf_guru` to rounding error.
`drq_near_apply` adds the product of one matrix and a density.  The
surface must be one closed surface with the prolate window.  The second
matrix exists only with the difference kernel (`ifdiff = 1`) or on an
adaptive mesh; otherwise `nnz_diff = 0`.

## Timings

The guru routines return wall-clock times in seconds in
`timeinfo(12)`:

| Entry | Contents |
|---:|---|
| 1 | total |
| 2 | mollified part: 6 + 7 + 12 |
| 3 | local part: 8 + 9 + 10 + 11 |
| 4 | closest points (off the surface, or several components) |
| 5 | number of targets that receive a local part |
| 6 | quadrature weights, density coefficients, interpolation to the sources of DMK |
| 7 | DMK |
| 8 | tables of the kernels |
| 9 | search for the patches near each target |
| 10 | coefficients of the off-surface local regularized kernels |
| 11 | quadrature of the local part (on an adaptive mesh, all of 3 but 8 and 9) |
| 12 | difference kernels |

`drq_lpcomp` returns `timeinfo(3)`: the total time (1); the checks, the
density coefficients, the interpolation to the sources of DMK and DMK
(2); and the two sparse matrix-vector products (3).

## Error codes

The driver routines return these codes; the mesh builders have their own,
listed in their headers.


| `ier` | Meaning |
|---:|---|
| 0 | success |
| 4 | invalid regularization order |
| 8 | `npatches < 1`, `delta <= 0`, `eps <= 0`, or `ndtarg < 3` |
| 16 | `ixyzs` does not match `npts` |
| 18 | a negative level, or `eps < 1e-14` |
| 20 | patches of different orders, or of a type other than 1 |
| 24 | a patch with a wrong number of nodes |
| 26 | `icomp(j) < 1` |
| 34 | an unsupported combination of options: levels with several components; `ifdiff = 1` without `drq_diffker_rule` or with `rho <= 1`; `rho` other than 2 on an adaptive mesh; the Gaussian window with levels, several components, `ifdiff = 1`, or off the surface; for the sparse matrices, several components, the Gaussian window, `ipart` other than 1 or 2, `ipart = 2` without difference kernels, or `rho > 2` |
| 36 | a term of the sparse matrices needs more than six divisions of a patch (the mesh is not balanced) |
| 40 | no closest point found for a target |
| 44 | `nnz` or `nquad` of a sparse matrix does not match the surface, or `drq_lpcomp` has no matrix of the difference kernels (`nnz_diff = 0`) although they are needed |

Other values are passed on from the routines called inside.

## Threads

The construction of the sparse matrices, the sparse products, and the
closest points use OpenMP threads (`OMP_NUM_THREADS`).  The local parts
run on one thread, and DMK gains little from more threads, so the
evaluations of `drq_onsurf` and `drq_offsurf` are essentially serial;
the timings of the paper are on one core.  The C++ kernels use AVX2
when the compiler targets it.
