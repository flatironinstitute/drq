# Code map

## Directories

| Directory | Contents |
|---|---|
| `src/drivers/` | the user-callable routines for the Laplace layer potentials |
| `src/kernels/` | the prolate window, the local regularized kernels, the difference kernels, and their tables |
| `src/local/` | the local parts near each target: on the surface, off the surface, on adaptive meshes; SIMD kernels |
| `src/dmk/` | DMK for the mollified part `S^sm` |
| `src/surface/` | meshes of test surfaces, surface utilities, closest points |
| `src/common/` | Legendre, Chebyshev, prolate, and Koornwinder routines, trees, options, timing |
| `tests/` | the tests, in subdirectories named after those of `src/`, and in `tests/examples` the tests of the Python scripts |
| `examples/` | the usage example and the programs of the paper |
| `docs/` | this map and the user guide |

Names: the user-callable routines and the utilities begin with `drq_`
(`drq_onsurf`, `drq_offsurf`, `drq_params`, `drq_nearquad`,
`drq_lpcomp`, ...; the last two follow fmm3dbie's `getnearquad_*` and
`lpcomp_*`), and the Laplace computations begin with `l3d_`.  Copied
routines whose names exist in FMM3D or fmm3dbie carry the prefix `drq_`
(whatever their origin), so that DRQ can be linked with those
libraries; the other routines copied from DMK keep their names.

## The path of an evaluation on the surface

```text
drq_onsurf                                   src/drivers/drq.f90
  drq_params, drq_mesh_size                  parameters and delta_0 = 0.8 h
  drq_onsurf_guru
    drq_check                                input checks
    drq_qwts, drq_vals_to_coefs              weights and density coefficients
    drq_sm                                   S^sm, the part of the mollified part by DMK
      drq_oversample                         sources of DMK on the rule nqsm
      l3d_dmk_uniform / l3d_dmk_adaptive     src/dmk/l3d_dmk.f, dmk_core.f
        l3d_dmk_adaptive_pts                 tree, source sort, batches of targets
          l3d_dmk_main                       proxy charges, plane waves, local expansions
          l3d_dmk_leaf_eval                  evaluation at the targets of a leaf
    l3d_reg_slptab, l3d_reg_dlptab           tables of the local regularized kernels
    l3d_diffker_slptab, l3d_diffker_dlptab   tables of the difference kernels
    drq_onsurf_loc                           S^diff and S^loc, quasi-uniform mesh
      l3d_loc_eval -> l3d_loc_eval_list      src/local/onsurf.f: active source nodes
        l3d_loc_direct                       direct sums
          l3d_loc_box / l3d_loc_targ_cpp     src/local/direct.f, direct_simd.cpp
    drq_onsurf_comps                         several components (off-surface parts between them)
    l3d_adap_eval                            adaptive mesh: src/local/adaptive.f
```

Off the surface, `drq_offsurf_guru` computes the same `S^sm`; for the
targets near the surface, `drq_closest` (`src/drivers/drq.f90`, with the
closest point on a patch from `drq_proj_*` in
`src/surface/closest_point.f`) gives the height, and
`l3d_off_eval` (`src/local/offsurf.f`) integrates the off-surface local
regularized kernel, whose coefficients `l3d_off_coefs` takes from the
tables of `l3d_regoff_*` (`src/kernels/reg_kernels.f`).  With the sparse
matrices, `drq_nearquad` computes the weights of `S^diff` and
`S^loc` (`drq_near_patch`, `l3d_wnear_cpp`), and `drq_lpcomp`
adds `drq_sm` and two sparse products (`drq_near_apply`).

## Files

Every file of DRQ's own begins with a header that lists its routines,
and every routine has a header after its signature; the files copied
from DMK, FMM3D and fmm3dbie keep their own comments under a short
header that names their origin.

### `src/drivers`

| File | Contents |
|---|---|
| `drq.f90` | `drq_onsurf`, `drq_offsurf`, their guru forms, `drq_params`, the options, and the internal routines of the evaluation: the mollified part, the local parts on and off the surface, several components, closest points |
| `drq_near.f90` | the sparse matrices of `S^diff` and `S^loc`: `drq_nearquad_mem`, `drq_nearquad`, `drq_lpcomp`, `drq_near_apply` and their internal routines |

### `src/kernels`

| File | Contents |
|---|---|
| `prolate_window.f` | the prolate window `psi_0^c`, its construction and values, the residual `1 - Phi`, the mollified kernels, the difference kernels |
| `reg_kernels.f` | the local regularized kernels: moments of the window, the moment systems and their coefficients on the surface (`l3d_reg_*`) and off it (`l3d_regoff_*`), their tables, the Gaussian-window versions (`l3d_gauss_*`), small dense solvers |
| `diffker.f` | the tables of the difference kernels |

### `src/local`

| File | Contents |
|---|---|
| `onsurf.f` | the local parts at targets on the surface (`l3d_loc_*`), and the helpers for the active source nodes, the dyadic subtriangles, and the rules (`drq_src_*`, `drq_tri_*`) |
| `offsurf.f` | the local parts at targets off the surface (`l3d_off_*`), with coefficients that depend on the height |
| `adaptive.f` | the local parts on adaptive meshes (`l3d_adap_*`): the levels of the targets, the difference kernels between the levels, the patch-to-target lists |
| `direct.f` | the box kernel of a tabulated radial kernel |
| `direct_simd.cpp` | SIMD direct sums of the local parts (box and per-target kernels, on and off the surface) and the patch-to-target list |
| `wnear_simd.cpp` | SIMD weights of the sparse matrices |

### `src/dmk`

| File | Contents |
|---|---|
| `l3d_dmk.f` | DMK on surface data with one cutoff for all sources: `l3d_dmk_uniform` |
| `dmk_core.f` | DMK for point sources with their own cutoffs: `l3d_dmk_adaptive`, the tree, the source sort, the main pass `l3d_dmk_main`, the batches of targets; `pdmk_mpalloc` and `pdmk_coefspalloc` are modified from DMK's `src/pdmk/pdmk4.f` |
| `leaf_eval.f` | evaluation of the local expansions at the targets of a leaf, with truncation and splitting |
| `gauss_direct.f` | the mollified part of the Gaussian window by direct summation (comparisons) |
| `dmk_routs.f`, `pdmk_pwrouts.f`, `pdmk_pwterms.f`, `kernel_ft.f`, `tensor_prod_routs.f`, `dmk_utils.f` | routines copied from DMK: polynomial and plane-wave tables, proxy charges, kernel Fourier transforms, tensor-product transforms; each file header says what was changed |

### `src/surface`

| File | Contents |
|---|---|
| `sphere_mesh.f` | `drq_sphere`: the sphere as a projected cube, and the routines it shares with the ellipsoid (adapted from fmm3dbie) |
| `meshes.f` | `drq_ellipsoid`, `drq_startorus`, `drq_stellarator` and their charts |
| `surf_routs.f` | `drq_srccoefs`, `drq_patch_corners`, `drq_centroid_rads`, `drq_mesh_size`, bounding radii |
| `closest_point.f` | the closest point on a curved triangular patch (`drq_proj_*`) |
| `sphere_meshes.f90` | module `sphere_meshes`: allocating meshes of the unit sphere for the tests, uniform and adaptive |

### `src/common`

| File | Origin | Contents |
|---|---|---|
| `legeexps.f`, `chebexps.f`, `prolcrea.f` | DMK, `src/common/specialfunctions` (Rokhlin library) | Legendre and Chebyshev expansions, prolate spheroidal wave functions |
| `koornexps.f90`, `koorn-*-dat.txt` | fmm3dbie | Koornwinder polynomials, Vioreanu-Rokhlin nodes and weights (`drq_vr_*`) |
| `lapack_wrap.f90` | fmm3dbie | `drq_dinverse` |
| `cumsum.f`, `pts_tree3d.f`, `tree_routs3d.f` | FMM3D | prefix sums, point trees, colleagues, level restriction |
| `binsort3d.f`, `mknbor3d.f` | | sort into a uniform grid of boxes, neighbors of a box |
| `drq_opts.f` | | the options set by `drq_options` and the rule orders |
| `wall_clock.f` | | `drq_wtime` |

## Tests

| Test | What it checks |
|---|---|
| `tests/drivers/test_drq.f90` | `drq_onsurf_guru` and `drq_offsurf_guru` on spheres (uniform, adaptive, two spheres) against exact values |
| `tests/drivers/test_drq_near.f90` | the sparse matrices against the direct evaluation and exact values |
| `tests/drivers/test_sm_rules.f90` | the rules for the mollified part |
| `tests/kernels/test_moments.f` | the moment conditions of the local regularized kernels |
| `tests/kernels/test_reg_tables.f90`, `test_diffker.f90`, `test_regoff_tables.f90` | the tables of the kernels against their formulas |
| `tests/local/test_rules.f90` | the quadrature rules on triangles and the oversampling |
| `tests/local/test_simd.f90` | the SIMD kernels against plain loops |
| `tests/dmk/test_dmk.f90`, `test_dmk_surf.f90` | DMK against direct summation |
| `tests/dmk/test_leaf.f90` | the leaf evaluation against the full tensor-product evaluation |
| `tests/dmk/bench_dmk.f90` | DMK timings (`make bench`) |
| `tests/examples/test_runner.py` | the study runner of `examples/cases` (`make test-scripts`) |
