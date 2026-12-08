!
!  This file contains the routines that store the difference kernels and
!  the local parts of DRQ at the surface nodes as two sparse matrices,
!  for repeated evaluations of
!
!    u = (\alpha S + \beta D)[\sigma]
!
!  on one surface, as in an iterative solver, and the routine that
!  evaluates u from one DMK evaluation and two sparse matrix-vector
!  products.  S and D are as in drq.f90: the kernel
!  1/(4 \pi |x-y|), the outward normal, and D the principal value.
!
!  drq_onsurf_guru computes u in three parts by scale: DMK evaluates
!  S^sm down to the cutoff delta_0, and the difference kernels S^diff
!  and the local part S^loc, the local regularized kernels, are
!  integrated on the patches near each target.  The last two parts
!  depend only on the surface and are linear in the density; here they
!  are stored as sparse matrices.
!
!  The routines are combined as follows, after the parameters and the
!  options are set as for drq_onsurf_guru (see drq.f90):
!
!    npols = (norder+1)*(norder+2)/2
!    call drq_nearquad_mem(1_8, npatches, norders, ixyzs, &
!         iptype, npts, srccoefs, srcvals, icomp, ilevs, delta, nqloc, &
!         nnz_loc, ier)
!    nquad_loc = nnz_loc*npols
!    allocate(row_ptr_loc(npts+1), col_ind_loc(nnz_loc), &
!         iquad_loc(nnz_loc+1), wnear_loc(nquad_loc))
!    call drq_nearquad(1_8, npatches, norders, ixyzs, iptype, &
!         npts, srccoefs, srcvals, icomp, ilevs, eps, m, delta, nqloc, &
!         dpars, nnz_loc, row_ptr_loc, col_ind_loc, iquad_loc, &
!         nquad_loc, wnear_loc, ier)
!
!  then the same with ipart = 2 and nqdiff for the difference kernels
!  (the arrays *_diff), and for each density sigma
!
!    call drq_lpcomp(npatches, norders, ixyzs, iptype, npts, &
!         srccoefs, srcvals, icomp, ilevs, eps, delta, nqsm, dpars, &
!         nnz_loc, row_ptr_loc, col_ind_loc, iquad_loc, nquad_loc, &
!         wnear_loc, nnz_diff, row_ptr_diff, col_ind_diff, iquad_diff, &
!         nquad_diff, wnear_diff, sigma, pot, timeinfo, ier)
!
!  On a quasi-uniform mesh without the difference kernel (ifdiff = 0 in
!  drq_options), there are no difference kernels and nnz_diff = 0.
!
!  The sparse matrices use the row-sparse compressed format of fmm3dbie.
!  Target i, the i-th surface node, interacts with the patches
!  col_ind(j), j = row_ptr(i),...,row_ptr(i+1)-1, and
!  wnear(iquad(j)+l-1), l = 1,...,npols, is the weight of the density at
!  the l-th node of patch col_ind(j) for \alpha S + \beta D.  The weights
!  include the interpolation of the density to the rule of the part and
!  the factor 1/(4 \pi).  A target and a patch form a pair if a node of
!  the rule of a term of the part lies within the cutoff of the term.
!
!  The terms are those of drq_onsurf_guru.  Patch j has the level
!  ilevs(j) and the cutoff delta/2**ilevs(j).  The local regularized
!  kernel at a target has the cutoff of a level kt: with ifdiff = 1,
!  one level finer than the finest patch within half its cutoff of the
!  target, and with ifdiff = 0, the level of the finest patch within its
!  cutoff of the target (by their bounding balls).  The difference
!  kernels bring the residual kernels of the coarser patches near the
!  target to the level kt, each on the patch or on its descendants as
!  fine as its cutoff requires, and a finer patch, of level lev > kt,
!  that meets the ball of the cutoff of level kt takes the local
!  regularized kernel minus the difference kernels of the levels
!  kt,...,lev-1.  A term vanishes on a patch whose bounding ball lies
!  outside its cutoff and is then left out, so a patch is divided only
!  as deep as the terms that reach it require.  On a quasi-uniform mesh
!  with ifdiff = 1, every pair has the difference kernel between delta
!  and delta/rho and the local regularized kernel with the cutoff
!  delta/rho (rho = 2 unless drq_diffker_ratio sets it).
!
!  The surface must be one closed surface (icomp all ones), and the
!  window the prolate one (ier = 34 otherwise).
!
!  User-callable routines:
!    - drq_nearquad_mem: number of target-patch pairs of the
!        sparse matrix of one part
!    - drq_nearquad: the sparse matrix of one part, the local
!        regularized kernels or the difference kernels
!    - drq_lpcomp: u at the surface nodes from one DMK evaluation
!        and the two sparse matrices
!    - drq_near_apply: adds the product of one sparse matrix and
!        the density to u
!
!  Internal routines:
!    - drq_near_check: checks the surface and the options
!    - drq_near_order: order of the rule of a part
!    - drq_near_rule: the rule on the standard triangle and on its
!        descendants
!    - drq_near_terms: the terms of a part for one patch and one
!        target
!    - drq_near_pairs: the target-patch pairs of a part
!    - drq_near_keep: marks the candidate pairs of one patch that
!        are kept
!    - drq_rsc_to_csc: lists the pairs of a row-sparse matrix by patch
!    - drq_near_patch: the weights of the pairs of one patch
!
!
!
!
!
      subroutine drq_nearquad_mem(ipart, npatches, norders, &
        ixyzs, iptype, npts, srccoefs, srcvals, icomp, ilevs, delta, &
        nqrule, nnz, ier)
!
!  This subroutine returns the number of target-patch pairs of the
!  sparse matrix of part ipart, with the targets at the surface nodes.
!  It is the first call of the sequence at the top of this file.  The
!  settings of drq_options and drq_diffker_ratio apply.
!
!  Input arguments:
!    - ipart: integer *8
!        part of the near quadrature
!          * ipart = 1, the local regularized kernels
!          * ipart = 2, the difference kernels (needs ifdiff = 1 or
!            nonzero levels)
!    - npatches: integer *8
!        number of patches, at least 1
!    - norders: integer *8 (npatches)
!        order of discretization of each patch; all orders are equal,
!        norder <= 20
!    - ixyzs: integer *8 (npatches+1)
!        ixyzs(j) is the location in srccoefs and srcvals of the first
!        node of patch j; ixyzs(1) = 1 and ixyzs(npatches+1) = npts+1
!    - iptype: integer *8 (npatches)
!        type of each patch, must be 1 (triangular patch discretized
!        with Vioreanu-Rokhlin nodes)
!    - npts: integer *8
!        number of surface nodes, npatches*(norder+1)*(norder+2)/2
!    - srccoefs: real *8 (9,npts)
!        Koornwinder expansion coefficients of xyz, dxyz/du and dxyz/dv
!        on each patch
!    - srcvals: real *8 (12,npts)
!        xyz, dxyz/du, dxyz/dv and the normal at the surface nodes
!          * srcvals(1:3,i) - xyz
!          * srcvals(4:6,i) - dxyz/du
!          * srcvals(7:9,i) - dxyz/dv
!          * srcvals(10:12,i) - unit outward normal
!    - icomp: integer *8 (npatches)
!        connected component of each patch, must be all ones
!    - ilevs: integer *8 (npatches)
!        level of each patch, at least 0, as in drq_onsurf_guru; patch j
!        has the cutoff delta/2**ilevs(j)
!    - delta: real *8
!        the cutoff delta_0 of the patches of level 0, as in
!        drq_onsurf_guru
!    - nqrule: integer *8
!        node order of the rule of the part, as in drq_onsurf_guru:
!        nqloc for ipart = 1; for ipart = 2, nqdiff with ifdiff = 1 and
!        nqsm without it.  Up to 21 a Vioreanu-Rokhlin rule, above it
!        Stroud's conical product rule.  0 selects min(21,norder+7) for
!        ipart = 1 and norder+1 for ipart = 2, and values below
!        norder+1 are raised to norder+1.
!
!  Output arguments:
!    - nnz: integer *8
!        number of target-patch pairs
!    - ier: integer *8
!        error code
!          * ier = 0, success
!          * ier = 8, npatches < 1 or delta <= 0
!          * ier = 16, 18 (a negative level), 20, 24 or 26, as in
!            drq_onsurf_guru
!          * ier = 34, unsupported input: several components, the
!            Gaussian window, ipart other than 1 or 2, ipart = 2 on a
!            quasi-uniform mesh with ifdiff = 0, rho <= 1, or rho
!            other than 2 on an adaptive mesh
!          * ier = 36, a term needs a patch divided more than six
!            times (the patch sizes change too abruptly)
!          * other values are passed on from the called routines
!
      implicit none
      integer *8, intent(in) :: ipart, npatches, npts, nqrule
      integer *8, intent(in) :: norders(npatches), ixyzs(npatches+1)
      integer *8, intent(in) :: iptype(npatches), icomp(npatches)
      integer *8, intent(in) :: ilevs(npatches)
      real *8, intent(in) :: srccoefs(9,npts), srcvals(12,npts), delta
      integer *8, intent(out) :: nnz, ier

      integer *8 norder, npols, ifdiff, iadapt, norderq, nq, idum(1), maxdep
      real *8 rho
      integer *8, allocatable :: kt(:)

      nnz = 0
      call drq_near_check(ipart, npatches, norders, ixyzs, &
        iptype, npts, icomp, ilevs, delta, norder, npols, ifdiff, iadapt, &
        rho, ier)
      if (ier .ne. 0) return
      call drq_near_order(ipart, norder, nqrule, norderq)
      call drq_tri_rule_mem(norderq, nq, ier)
      if (ier .ne. 0) return
      allocate(kt(npts))
      call drq_near_pairs(0_8, ipart, npatches, norders, ixyzs, &
        iptype, npts, srccoefs, srcvals, ilevs, delta, ifdiff, rho, norder, &
        npols, norderq, nq, nnz, idum, idum, kt, maxdep, ier)

      return
      end
!
!
!
!
!
      subroutine drq_nearquad(ipart, npatches, norders, ixyzs, &
        iptype, npts, srccoefs, srcvals, icomp, ilevs, eps, iregord, &
        delta, nqrule, dpars, nnz, row_ptr, col_ind, iquad, nquad, &
        wnear, ier)
!
!  This subroutine returns the sparse matrix of part ipart of the near
!  quadrature for \alpha S + \beta D, with the targets at the surface
!  nodes, in the row-sparse compressed format of fmm3dbie (see the top
!  of this file).  nnz is that of drq_nearquad_mem for the same
!  input, and nquad = nnz*npols.  The settings of drq_options and
!  drq_diffker_ratio apply.
!
!  For a target x, a patch, and a term of the part with the cutoff dc,
!  the entries are
!
!    1/(4 \pi) \sum_k ( \alpha F_S(|x-y_k|^2/dc^2)/dc
!      + \beta n_k.(x-y_k) F_D(|x-y_k|^2/dc^2)/dc^3 ) w_k P(k,l),
!
!  where y_k, n_k, and w_k are the nodes, normals, and weights of the
!  rule of node order nqrule on the patch or on its descendants,
!  F_S and F_D are the tabulated kernels of the term (a local
!  regularized kernel or a difference kernel), and P interpolates the
!  density from the surface nodes of the patch to the nodes of the
!  rule.  The entries of a pair are summed over its terms.
!
!  Input arguments:
!    - ipart: integer *8
!        part of the near quadrature
!          * ipart = 1, the local regularized kernels
!          * ipart = 2, the difference kernels
!    - npatches: integer *8
!        number of patches, as in drq_nearquad_mem
!    - norders: integer *8 (npatches)
!        order of discretization of each patch, as in
!        drq_nearquad_mem
!    - ixyzs: integer *8 (npatches+1)
!        location of the first node of each patch, as in
!        drq_nearquad_mem
!    - iptype: integer *8 (npatches)
!        type of each patch, must be 1
!    - npts: integer *8
!        number of surface nodes
!    - srccoefs: real *8 (9,npts)
!        Koornwinder expansion coefficients of the geometry, as in
!        drq_nearquad_mem
!    - srcvals: real *8 (12,npts)
!        geometry at the surface nodes, as in drq_nearquad_mem
!    - icomp: integer *8 (npatches)
!        connected component of each patch, must be all ones
!    - ilevs: integer *8 (npatches)
!        level of each patch, as in drq_onsurf_guru
!    - eps: real *8
!        accuracy of the tables of the kernels, as in drq_onsurf_guru
!    - iregord: integer *8
!        regularization order m, odd, 3 <= m <= 13 (used for ipart = 1)
!    - delta: real *8
!        the cutoff delta_0 of the patches of level 0, as in
!        drq_onsurf_guru
!    - nqrule: integer *8
!        node order of the rule of the part, as in
!        drq_nearquad_mem
!    - dpars: real *8 (2)
!        kernel parameters
!          * dpars(1) = alpha, strength of the single layer potential
!          * dpars(2) = beta, strength of the double layer potential
!    - nnz: integer *8
!        number of target-patch pairs (drq_nearquad_mem)
!    - nquad: integer *8
!        number of weights, nnz*npols with
!        npols = (norder+1)*(norder+2)/2
!
!  Output arguments:
!    - row_ptr: integer *8 (npts+1)
!        row_ptr(i) is the location in col_ind where the patches of
!        target i start
!    - col_ind: integer *8 (nnz)
!        patches of all targets, sorted by the target number and, for
!        each target, by the patch number
!    - iquad: integer *8 (nnz+1)
!        iquad(j) = (j-1)*npols+1 is the location in wnear where the
!        weights of the pair j start
!    - wnear: real *8 (nquad)
!        weights of the pairs
!    - ier: integer *8
!        error code
!          * ier = 0, success
!          * ier = 4, invalid iregord (ipart = 1)
!          * ier = 8, eps <= 0
!          * ier = 34, a table of the kernels has more than one
!            interval (ipart = 2 with a ratio rho > 2)
!          * ier = 44, nnz or nquad does not match the surface
!          * other values, as in drq_nearquad_mem
!
      implicit none
      integer *8, intent(in) :: ipart, npatches, npts, iregord, nqrule
      integer *8, intent(in) :: norders(npatches), ixyzs(npatches+1)
      integer *8, intent(in) :: iptype(npatches), icomp(npatches)
      integer *8, intent(in) :: ilevs(npatches), nnz, nquad
      real *8, intent(in) :: srccoefs(9,npts), srcvals(12,npts)
      real *8, intent(in) :: eps, delta, dpars(2)
      integer *8, intent(out) :: row_ptr(npts+1), col_ind(nnz)
      integer *8, intent(out) :: iquad(nnz+1), ier
      real *8, intent(out) :: wnear(nquad)

      integer *8 norder, npols, ifdiff, iadapt, norderq, nq, maxdep, nsets
      integer *8 nordr, nintr, nordd, nintd, j, k, nnzp
      real *8 rho, smax
      integer *8, allocatable :: kt(:), col_ptr(:), row_ind(:), ipos(:)
      real *8, allocatable :: tabr(:,:,:), tabd(:,:,:)
      real *8, allocatable :: uvr(:,:,:), wr(:,:), polr(:,:,:)
      real *8, allocatable :: pmr(:,:,:), cms(:,:), rads(:)

      call drq_near_check(ipart, npatches, norders, ixyzs, &
        iptype, npts, icomp, ilevs, delta, norder, npols, ifdiff, iadapt, &
        rho, ier)
      if (ier .ne. 0) return
      if (ipart .eq. 1 .and. (iregord .lt. 3 .or. iregord .gt. 13 .or. &
          mod(iregord,2_8) .ne. 1)) then
        ier = 4
        return
      endif
      if (eps .le. 0) then
        ier = 8
        return
      endif
      if (nquad .ne. nnz*npols) then
        ier = 44
        return
      endif
!
!  the rule and the pairs
!
      call drq_near_order(ipart, norder, nqrule, norderq)
      call drq_tri_rule_mem(norderq, nq, ier)
      if (ier .ne. 0) return
      allocate(kt(npts))
      nnzp = nnz
      call drq_near_pairs(1_8, ipart, npatches, norders, ixyzs, &
        iptype, npts, srccoefs, srcvals, ilevs, delta, ifdiff, rho, norder, &
        npols, norderq, nq, nnzp, row_ptr, col_ind, kt, maxdep, ier)
      if (ier .ne. 0) return
      nsets = (4_8**(maxdep+1)-1)/3
      allocate(uvr(2,nq,nsets), wr(nq,nsets), polr(npols,nq,nsets))
      allocate(pmr(npols,nq,nsets))
      call drq_near_rule(norder, npols, norderq, nq, maxdep, nsets, &
        uvr, wr, polr, pmr, ier)
      if (ier .ne. 0) return
      allocate(cms(3,npatches), rads(npatches))
      call drq_patch_balls(npatches, norders, ixyzs, iptype, npts, &
        srcvals, srccoefs, cms, rads, ier)
      if (ier .ne. 0) return
      do j = 1, nnz+1
        iquad(j) = (j-1)*npols + 1
      enddo
      allocate(col_ptr(npatches+1), row_ind(nnz), ipos(nnz))
      call drq_rsc_to_csc(npatches, npts, nnz, row_ptr, &
        col_ind, col_ptr, row_ind, ipos)
!
!  tables of the kernels, as in drq_onsurf_guru: the local regularized
!  kernels for ipart = 1, and the difference kernels for ipart = 2 and
!  for the finer patches of ipart = 1 on adaptive meshes
!
      smax = 1
      call l3d_prol_seteps(eps)
      nordr = 1
      nintr = 1
      if (ipart .eq. 1) then
        call l3d_reg_tabpars(eps, iregord, smax, nordr, nintr)
      endif
      allocate(tabr(nordr,nintr,2))
      tabr = 0
      if (ipart .eq. 1) then
        call l3d_reg_slptab(iregord, smax, nordr, &
          nintr, tabr(1,1,1))
        call l3d_reg_dlptab(iregord, smax, nordr, &
          nintr, tabr(1,1,2))
      endif
      nordd = 1
      nintd = 1
      if (ipart .eq. 2 .or. iadapt .eq. 1) then
        call l3d_diffker_setrho(rho)
        call l3d_diffker_tabpars(eps, smax, nordd, nintd)
      endif
      if (nintr .ne. 1 .or. nintd .ne. 1) then
        ier = 34
        return
      endif
      allocate(tabd(nordd,nintd,2))
      tabd = 0
      if (ipart .eq. 2 .or. iadapt .eq. 1) then
        call l3d_diffker_slptab(smax, nordd, nintd, &
          tabd(1,1,1))
        call l3d_diffker_dlptab(smax, nordd, nintd, &
          tabd(1,1,2))
      endif
!
!  the weights, patch by patch
!
!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(j, k) SCHEDULE(DYNAMIC)
      do j = 1, npatches
        k = col_ptr(j)
        if (col_ptr(j+1) .eq. k) cycle
        call drq_near_patch(ipart, ilevs(j), npols, &
          srccoefs(1,ixyzs(j)), cms(1,j), rads(j), nq, nsets, polr, wr, &
          pmr, nordr, nintr, tabr, nordd, nintd, tabd, delta, rho, ifdiff, &
          dpars, npts, srcvals, kt, col_ptr(j+1)-k, row_ind(k), ipos(k), &
          nnz, iquad, nquad, wnear)
      enddo
!$OMP END PARALLEL DO

      return
      end
!
!
!
!
!
      subroutine drq_lpcomp(npatches, norders, ixyzs, iptype, npts, &
        srccoefs, srcvals, icomp, ilevs, eps, delta, nqsm, dpars, &
        nnz_loc, row_ptr_loc, col_ind_loc, iquad_loc, nquad_loc, &
        wnear_loc, nnz_diff, row_ptr_diff, col_ind_diff, iquad_diff, &
        nquad_diff, wnear_diff, sigma, pot, timeinfo, ier)
!
!  This subroutine evaluates
!
!    u = (\alpha S + \beta D)[\sigma]
!
!  at the surface nodes: S^sm by DMK, and the local regularized kernels
!  and the difference kernels by their sparse matrices
!  (drq_nearquad).  With the matrices built for the same
!  surface, eps, delta, dpars and settings, and with the rules nqloc
!  and nqdiff of drq_onsurf_guru, it returns the values of
!  drq_onsurf_guru to rounding error.
!
!  Input arguments:
!    - npatches: integer *8
!        number of patches, as in drq_nearquad_mem
!    - norders: integer *8 (npatches)
!        order of discretization of each patch, as in
!        drq_nearquad_mem
!    - ixyzs: integer *8 (npatches+1)
!        location of the first node of each patch, as in
!        drq_nearquad_mem
!    - iptype: integer *8 (npatches)
!        type of each patch, must be 1
!    - npts: integer *8
!        number of surface nodes
!    - srccoefs: real *8 (9,npts)
!        Koornwinder expansion coefficients of the geometry, as in
!        drq_nearquad_mem
!    - srcvals: real *8 (12,npts)
!        geometry at the surface nodes, as in drq_nearquad_mem
!    - icomp: integer *8 (npatches)
!        connected component of each patch, must be all ones
!    - ilevs: integer *8 (npatches)
!        level of each patch, as in drq_onsurf_guru
!    - eps: real *8
!        accuracy of DMK, as in drq_onsurf_guru
!    - delta: real *8
!        the cutoff delta_0 of the patches of level 0, as in
!        drq_onsurf_guru
!    - nqsm: integer *8
!        node order of the rule for the sources of DMK, as in
!        drq_onsurf_guru (0: the surface nodes)
!    - dpars: real *8 (2)
!        kernel parameters, as in drq_nearquad
!          * dpars(1) = alpha, strength of the single layer potential
!          * dpars(2) = beta, strength of the double layer potential
!        If both are zero, pot is zero on return.
!    - nnz_loc: integer *8
!        number of pairs of the sparse matrix of the local regularized
!        kernels (drq_nearquad with ipart = 1)
!    - row_ptr_loc: integer *8 (npts+1)
!        row pointers of that matrix
!    - col_ind_loc: integer *8 (nnz_loc)
!        patches of its pairs
!    - iquad_loc: integer *8 (nnz_loc+1)
!        locations of the weights of its pairs in wnear_loc
!    - nquad_loc: integer *8
!        number of its weights, nnz_loc*npols
!    - wnear_loc: real *8 (nquad_loc)
!        its weights
!    - nnz_diff: integer *8
!        number of pairs of the sparse matrix of the difference kernels
!        (drq_nearquad with ipart = 2); 0 on a quasi-uniform
!        mesh with ifdiff = 0, where there are no difference kernels
!    - row_ptr_diff: integer *8 (npts+1)
!        row pointers of that matrix
!    - col_ind_diff: integer *8 (nnz_diff)
!        patches of its pairs
!    - iquad_diff: integer *8 (nnz_diff+1)
!        locations of the weights of its pairs in wnear_diff
!    - nquad_diff: integer *8
!        number of its weights, nnz_diff*npols
!    - wnear_diff: real *8 (nquad_diff)
!        its weights
!    - sigma: real *8 (npts)
!        density at the surface nodes
!
!  Output arguments:
!    - pot: real *8 (npts)
!        u at the surface nodes
!    - timeinfo: real *8 (3)
!        wall-clock times in seconds
!          * timeinfo(1), total
!          * timeinfo(2), S^sm: checks, density coefficients,
!            interpolation to the sources of DMK, and DMK
!          * timeinfo(3), the sparse matrix-vector products
!    - ier: integer *8
!        error code: 0 on success, 8 if eps <= 0, 44 if nnz_diff = 0
!        although the difference kernel is used (ifdiff = 1 or nonzero
!        levels), the codes of drq_nearquad_mem for the surface and the
!        options, or those of DMK
!
      implicit none
      integer *8, intent(in) :: npatches, npts, nqsm
      integer *8, intent(in) :: norders(npatches), ixyzs(npatches+1)
      integer *8, intent(in) :: iptype(npatches), icomp(npatches)
      integer *8, intent(in) :: ilevs(npatches)
      integer *8, intent(in) :: nnz_loc, nquad_loc, nnz_diff, nquad_diff
      integer *8, intent(in) :: row_ptr_loc(npts+1), col_ind_loc(nnz_loc)
      integer *8, intent(in) :: iquad_loc(nnz_loc+1)
      integer *8, intent(in) :: row_ptr_diff(npts+1)
      integer *8, intent(in) :: col_ind_diff(nnz_diff)
      integer *8, intent(in) :: iquad_diff(nnz_diff+1)
      real *8, intent(in) :: srccoefs(9,npts), srcvals(12,npts)
      real *8, intent(in) :: eps, delta, dpars(2), sigma(npts)
      real *8, intent(in) :: wnear_loc(nquad_loc), wnear_diff(nquad_diff)
      real *8, intent(out) :: pot(npts), timeinfo(3)
      integer *8, intent(out) :: ier

      integer *8 norder, npols, ifdiff, iadapt, iker, i
      real *8 rho, alpha, beta, pi, tdmk, t0, t1
      real *8, allocatable :: wts(:), sigcoef(:), targs(:,:), potsm(:)
      real *8, external :: drq_wtime

      timeinfo = 0
      pot = 0
      t0 = drq_wtime()
      call drq_near_check(1_8, npatches, norders, ixyzs, iptype, &
        npts, icomp, ilevs, delta, norder, npols, ifdiff, iadapt, rho, ier)
      if (ier .ne. 0) return
      if (eps .le. 0) then
        ier = 8
        return
      endif
!     with the difference kernel or levels, the second matrix is needed
      if ((ifdiff .eq. 1 .or. iadapt .eq. 1) .and. nnz_diff .eq. 0) then
        ier = 44
        return
      endif
      alpha = dpars(1)
      beta = dpars(2)
      if (alpha .eq. 0 .and. beta .eq. 0) return
      iker = 3
      if (beta .eq. 0) iker = 1
      if (alpha .eq. 0) iker = 2
!
!  S^sm by DMK
!
      allocate(wts(npts), sigcoef(npts), targs(3,npts), potsm(npts))
      call drq_qwts(npatches, norder, npols, npts, srcvals, wts)
      call drq_vals_to_coefs(norder, npatches, npts, ixyzs, &
        sigma, sigcoef, ier)
      if (ier .ne. 0) return
      do i = 1, npts
        targs(1:3,i) = srcvals(1:3,i)
        potsm(i) = 0
      enddo
      call drq_sm(npatches, norder, npols, npts, ixyzs, &
        srccoefs, srcvals, wts, sigma, sigcoef, ilevs, iadapt, 2_8, eps, &
        delta, nqsm, alpha, beta, iker, npts, targs, potsm, tdmk, ier)
      if (ier .ne. 0) return
      pi = 4*atan(1.0d0)
      do i = 1, npts
        pot(i) = potsm(i)/(4*pi)
      enddo
      t1 = drq_wtime()
      timeinfo(2) = t1 - t0
!
!  local regularized kernels and difference kernels
!
      call drq_near_apply(npatches, ixyzs, npts, nnz_loc, &
        row_ptr_loc, col_ind_loc, iquad_loc, nquad_loc, wnear_loc, sigma, &
        pot)
      if (nnz_diff .gt. 0) then
        call drq_near_apply(npatches, ixyzs, npts, nnz_diff, &
          row_ptr_diff, col_ind_diff, iquad_diff, nquad_diff, wnear_diff, &
          sigma, pot)
      endif
      timeinfo(3) = drq_wtime() - t1
      timeinfo(1) = drq_wtime() - t0

      return
      end
!
!
!
!
!
      subroutine drq_near_apply(npatches, ixyzs, npts, nnz, &
        row_ptr, col_ind, iquad, nquad, wnear, sigma, pot)
!
!  This subroutine adds the product of one sparse matrix of the near
!  quadrature (drq_nearquad) and the density to pot:
!
!    pot(i) = pot(i) + \sum_j \sum_l wnear(iquad(j)+l-1)
!                              sigma(ixyzs(col_ind(j))+l-1),
!
!  with j = row_ptr(i),...,row_ptr(i+1)-1 and l = 1,...,npols.
!
!  Input arguments:
!    - npatches: integer *8
!        number of patches
!    - ixyzs: integer *8 (npatches+1)
!        ixyzs(j) is the location in sigma of the first node of patch j
!    - npts: integer *8
!        number of surface nodes, which are also the targets
!    - nnz: integer *8
!        number of target-patch pairs of the matrix
!    - row_ptr: integer *8 (npts+1)
!        row_ptr(i) is the location in col_ind where the patches of
!        target i start
!    - col_ind: integer *8 (nnz)
!        patches of all targets, sorted by the target number
!    - iquad: integer *8 (nnz+1)
!        iquad(j) is the location in wnear where the weights of the
!        pair j start
!    - nquad: integer *8
!        number of weights
!    - wnear: real *8 (nquad)
!        weights of the pairs
!    - sigma: real *8 (npts)
!        density at the surface nodes
!
!  Input/output arguments:
!    - pot: real *8 (npts)
!        values at the surface nodes, incremented
!
      implicit none
      integer *8, intent(in) :: npatches, npts, nnz, nquad
      integer *8, intent(in) :: ixyzs(npatches+1), row_ptr(npts+1)
      integer *8, intent(in) :: col_ind(nnz), iquad(nnz+1)
      real *8, intent(in) :: wnear(nquad), sigma(npts)
      real *8, intent(inout) :: pot(npts)

      integer *8 i, j, l, jpatch, jstart, jquadstart, npols
      real *8 s

!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(i, j, l, jpatch, jstart) &
!$OMP PRIVATE(jquadstart, npols, s)
      do i = 1, npts
        s = 0
        do j = row_ptr(i), row_ptr(i+1)-1
          jpatch = col_ind(j)
          npols = ixyzs(jpatch+1) - ixyzs(jpatch)
          jquadstart = iquad(j)
          jstart = ixyzs(jpatch)
          do l = 1, npols
            s = s + wnear(jquadstart+l-1)*sigma(jstart+l-1)
          enddo
        enddo
        pot(i) = pot(i) + s
      enddo
!$OMP END PARALLEL DO

      return
      end
!
!
!
!
!
      subroutine drq_near_check(ipart, npatches, norders, ixyzs, &
        iptype, npts, icomp, ilevs, delta, norder, npols, ifdiff, iadapt, &
        rho, ier)
!
!  This subroutine checks the surface data and the options for the
!  sparse matrices of part ipart (1: the local regularized kernels, 2:
!  the difference kernels).  It returns the order of the patches, their
!  number of nodes, ifdiff (0 or 1, as in drq_options), iadapt = 1
!  for nonzero levels, and the ratio rho of the two cutoffs of the
!  difference kernel (2 if ifdiff = 0).
!
!  Input arguments:
!    - ipart: integer *8
!        part of the near quadrature, as in drq_nearquad_mem
!    - npatches, norders, ixyzs, iptype, npts, icomp, ilevs, delta:
!        the surface, as in drq_nearquad_mem
!
!  Output arguments:
!    - norder, npols: integer *8
!        order of the patches and their number of nodes
!    - ifdiff: integer *8
!        1 for the difference kernel, 0 otherwise
!    - iadapt: integer *8
!        1 for nonzero levels, 0 otherwise
!    - rho: real *8
!        ratio of the two cutoffs of the difference kernel
!    - ier: integer *8
!        error code: 0, 8, 16, 18, 20, 24, 26 or 34, as in
!        drq_nearquad_mem
!
      implicit none
      integer *8, intent(in) :: ipart, npatches, npts
      integer *8, intent(in) :: norders(npatches), ixyzs(npatches+1)
      integer *8, intent(in) :: iptype(npatches), icomp(npatches)
      integer *8, intent(in) :: ilevs(npatches)
      real *8, intent(in) :: delta
      integer *8, intent(out) :: norder, npols, ifdiff, iadapt, ier
      real *8, intent(out) :: rho

      integer *8 j, iwin

      ier = 0
      norder = 0
      npols = 0
      ifdiff = 0
      iadapt = 0
      rho = 2
      if (npatches .lt. 1 .or. delta .le. 0) then
        ier = 8
        return
      endif
      if (ixyzs(1) .ne. 1 .or. ixyzs(npatches+1)-1 .ne. npts) then
        ier = 16
        return
      endif
      norder = norders(1)
      npols = (norder+1)*(norder+2)/2
      do j = 1, npatches
        if (norders(j) .ne. norder .or. iptype(j) .ne. 1) ier = 20
        if (ixyzs(j+1)-ixyzs(j) .ne. npols) ier = 24
        if (icomp(j) .lt. 1) ier = 26
        if (ilevs(j) .lt. 0) ier = 18
        if (icomp(j) .gt. 1) ier = 34
        if (ier .ne. 0) return
        if (ilevs(j) .gt. 0) iadapt = 1
      enddo
      call drq_get_ifdiff(ifdiff)
      if (ifdiff .ne. 1) ifdiff = 0
      call drq_get_window(iwin)
      if (ifdiff .eq. 1) call drq_get_ratio(rho)
      if (iwin .ne. 2 .or. ipart .lt. 1 .or. ipart .gt. 2 .or. &
          rho .le. 1 .or. (iadapt .eq. 1 .and. rho .ne. 2) .or. &
          (ipart .eq. 2 .and. ifdiff .eq. 0 .and. iadapt .eq. 0)) then
        ier = 34
        return
      endif

      return
      end
!
!
!
!
!
      subroutine drq_near_order(ipart, norder, nqrule, norderq)
!
!  This subroutine returns the order norderq of the rule of node order
!  nqrule of part ipart on patches of order norder, as in
!  drq_onsurf_guru: for ipart = 1, nqrule - 1, or
!  min(20,norder+6) for nqrule = 0; for ipart = 2, nqrule - 1, or
!  norder for nqrule = 0; in both cases at least norder.
!
      implicit none
      integer *8, intent(in) :: ipart, norder, nqrule
      integer *8, intent(out) :: norderq

      norderq = norder
      if (ipart .eq. 1) norderq = min(20_8, norder+6)
      if (nqrule .gt. 0) norderq = nqrule - 1
      norderq = max(norderq, norder)

      return
      end
!
!
!
!
!
      subroutine drq_near_rule(norder, npols, norderq, nq, maxdep, &
        nsets, uvr, wr, polr, pmr, ier)
!
!  This subroutine returns the rule of order norderq on the standard
!  triangle and on its descendants down to the depth maxdep, in the
!  breadth-first order of drq_tri_tree: set 1 is the triangle,
!  and the sets (4**d-1)/3+1,...,(4**(d+1)-1)/3 are its descendants at
!  depth d.  It also returns the Koornwinder polynomials of order norder
!  at the nodes and the matrices that map the values of a polynomial at
!  the Vioreanu-Rokhlin nodes of order norder to its values at the
!  nodes.
!
!  Input arguments:
!    - norder, npols: integer *8
!        order of the patches and their number of nodes
!    - norderq, nq: integer *8
!        order of the rule and its number of nodes
!        (drq_tri_rule_mem)
!    - maxdep, nsets: integer *8
!        largest depth and the number of sets, (4**(maxdep+1)-1)/3
!
!  Output arguments:
!    - uvr: real *8 (2,nq,nsets)
!        nodes of the rule on the standard triangle and its descendants
!    - wr: real *8 (nq,nsets)
!        weights of the rule, times the areas of the descendants
!    - polr: real *8 (npols,nq,nsets)
!        Koornwinder polynomials at the nodes
!    - pmr: real *8 (npols,nq,nsets)
!        interpolation from the surface nodes to the nodes of the rule:
!        pmr(l,k,is) is the weight of the value at the l-th surface node
!        in the value at node k of the set with index is
!    - ier: integer *8
!        error code: 0 on success, otherwise that of drq_tri_rule or
!        drq_tri_tree
!
      implicit none
      integer *8, intent(in) :: norder, npols, norderq, nq, maxdep, nsets
      real *8, intent(out) :: uvr(2,nq,nsets), wr(nq,nsets)
      real *8, intent(out) :: polr(npols,nq,nsets), pmr(npols,nq,nsets)
      integer *8, intent(out) :: ier

      integer *8 i, k, l, is, ntree
      real *8 uvq(2,nq), wq(nq)
      integer *8, allocatable :: trilev(:)
      real *8, allocatable :: uvs(:,:), umat(:,:), vertsall(:,:,:)
      real *8, allocatable :: rat1(:,:), rat2(:,:,:), rsc1(:,:)
      real *8, allocatable :: polhit(:,:,:), polsrc(:,:,:)

      call drq_tri_rule(norderq, nq, uvq, wq, ier)
      if (ier .ne. 0) return
      allocate(rat1(2,0:norder), rat2(3,0:norder,0:norder))
      allocate(rsc1(0:norder,0:norder), uvs(2,npols), umat(npols,npols))
      allocate(trilev(nsets), vertsall(2,3,nsets))
      allocate(polhit(npols,4,nsets), polsrc(npols,npols,nsets))
      call drq_koornf_init(norder, rat1, rat2, rsc1)
      call drq_vr_nodes(norder, npols, uvs)
      call drq_koorn_vals2coefs(norder, npols, uvs, umat)
      call drq_tri_tree(maxdep, norder, npols, uvs, nsets, ntree, &
        trilev, vertsall, polhit, polsrc, rat1, rat2, rsc1, ier)
      if (ier .ne. 0) return
      do is = 1, nsets
        do k = 1, nq
          if (is .eq. 1) then
            uvr(1:2,k,is) = uvq(1:2,k)
            wr(k,is) = wq(k)
          else
            call drq_tri_map(vertsall(1,1,is), uvq(1,k), &
              uvr(1,k,is))
            wr(k,is) = wq(k)*0.25d0**trilev(is)
          endif
          call drq_koornf_pols(uvr(1,k,is), norder, npols, polr(1,k,is), rat1, &
            rat2, rsc1)
        enddo
        do k = 1, nq
          do l = 1, npols
            pmr(l,k,is) = 0
            do i = 1, npols
              pmr(l,k,is) = pmr(l,k,is) + polr(i,k,is)*umat(i,l)
            enddo
          enddo
        enddo
      enddo

      return
      end
!
!
!
!
!
      subroutine drq_near_terms(ipart, lev, kt, ifdiff, dlow, delta, &
        rho, nterm, itab, klev, sgn, isub)
!
!  This subroutine returns the terms of part ipart for a patch of level
!  lev and a target whose local regularized kernel has the cutoff of the
!  level kt (kt = -1 if no patch is within its cutoff of the target), as
!  in l3d_adap_eval.  Term t has the kernel itab(t) (1: local
!  regularized kernel, 2: difference kernel) with the cutoff of level
!  klev(t), the sign sgn(t), and lies on the descendants of the patch
!  at the depth isub(t) (0: the patch itself).  A term whose cutoff
!  delta/rho**klev(t) is at most dlow, a lower bound of the distance
!  from the target to the patch, vanishes on the patch and is left out.
!
!    cases (i) and (ii), lev <= kt - ifdiff: for ipart = 1, the local
!      regularized kernel at kt; for ipart = 2, the difference kernels
!      at the levels lev,...,kt-1
!    with ifdiff = 1, lev = kt: for ipart = 1, the local regularized
!      kernel at kt, on the patch (its residual kernel has the cutoff
!      of kt)
!    case (iii), lev > kt: for ipart = 1, the local regularized kernel
!      at kt minus the difference kernels at kt,...,lev-1, on the patch
!
!  Input arguments:
!    - ipart: integer *8
!        part, as in drq_nearquad
!    - lev, kt: integer *8
!        level of the patch and level of the target
!    - ifdiff: integer *8
!        1 for the difference kernel, as in drq_options
!    - dlow: real *8
!        lower bound of the distance from the target to the patch
!    - delta, rho: real *8
!        cutoff of level 0 and ratio of the cutoffs of consecutive
!        levels
!
!  Output arguments:
!    - nterm: integer *8
!        number of terms
!    - itab, klev: integer *8 (*)
!        kernel and level of the cutoff of each term
!    - sgn: real *8 (*)
!        sign of each term
!    - isub: integer *8 (*)
!        depth of the descendants of each term
!
      implicit none
      integer *8, intent(in) :: ipart, lev, kt, ifdiff
      real *8, intent(in) :: dlow, delta, rho
      integer *8, intent(out) :: nterm, itab(*), klev(*), isub(*)
      real *8, intent(out) :: sgn(*)

      integer *8 k

      nterm = 0
      if (kt .lt. 0) return
      if (lev .le. kt-ifdiff) then
        if (ipart .eq. 1) then
          if (delta/rho**kt .le. dlow) return
          nterm = 1
          itab(1) = 1
          klev(1) = kt
          sgn(1) = 1
          isub(1) = max(0_8, kt-lev-ifdiff)
        else
          do k = lev, kt-1
            if (delta/rho**k .le. dlow) exit
            nterm = nterm + 1
            itab(nterm) = 2
            klev(nterm) = k
            sgn(nterm) = 1
            isub(nterm) = max(0_8, k-lev+1-ifdiff)
          enddo
        endif
      else if (lev .eq. kt .and. ipart .eq. 1) then
        if (delta/rho**kt .le. dlow) return
        nterm = 1
        itab(1) = 1
        klev(1) = kt
        sgn(1) = 1
        isub(1) = 0
      else if (lev .gt. kt .and. ipart .eq. 1) then
        if (delta/rho**kt .le. dlow) return
        nterm = 1
        itab(1) = 1
        klev(1) = kt
        sgn(1) = 1
        isub(1) = 0
        do k = kt, lev-1
          if (delta/rho**k .le. dlow) exit
          nterm = nterm + 1
          itab(nterm) = 2
          klev(nterm) = k
          sgn(nterm) = -1
          isub(nterm) = 0
        enddo
      endif

      return
      end
!
!
!
!
!
      subroutine drq_near_pairs(ifill, ipart, npatches, norders, &
        ixyzs, iptype, npts, srccoefs, srcvals, ilevs, delta, ifdiff, rho, &
        norder, npols, norderq, nq, nnz, row_ptr, col_ind, kt, maxdep, &
        ier)
!
!  This subroutine finds the target-patch pairs of the sparse matrix of
!  part ipart, as in l3d_adap_eval.  The candidates of a target are the
!  patches within their cutoff of it (by their bounding balls).  The
!  target gets the level kt of drq_near_terms: with ifdiff = 1, one
!  more than the finest level of the patches whose bounding balls lie
!  within half their cutoff of it (of its candidates if there are none),
!  and with ifdiff = 0, the finest level of its candidates.  The finer
!  patches whose bounding balls lie within the cutoff of level kt of the
!  target are added (case (iii)).  A candidate pair is kept if a node of
!  the rule of one of its terms lies within the cutoff of the term, on
!  the descendants of the patch at the depth of the term
!  (drq_near_terms).
!
!  Input arguments:
!    - ifill: integer *8
!          * ifill = 0, return the number of pairs in nnz only
!          * ifill = 1, return the pairs in row_ptr and col_ind
!    - ipart: integer *8
!        part of the near quadrature, as in drq_nearquad
!    - npatches, norders, ixyzs, iptype, npts, srccoefs, srcvals,
!      ilevs, delta:
!        the surface, as in drq_nearquad_mem
!    - ifdiff, rho: integer *8, real *8
!        1 for the difference kernel, and the ratio of its two cutoffs
!    - norder, npols: integer *8
!        order of the patches and their number of nodes
!    - norderq, nq: integer *8
!        order of the rule of the part and its number of nodes
!
!  Input/output arguments:
!    - nnz: integer *8
!        number of pairs; output for ifill = 0, input for ifill = 1
!
!  Output arguments:
!    - row_ptr, col_ind: integer *8 (npts+1), integer *8 (nnz)
!        the pairs in row-sparse compressed format (ifill = 1)
!    - kt: integer *8 (npts)
!        level of each target
!    - maxdep: integer *8
!        largest depth of the descendants on which a term of a
!        candidate pair lies
!    - ier: integer *8
!        error code
!          * ier = 0, success
!          * ier = 36, a term needs a patch divided more than six
!            times (the patch sizes change too abruptly)
!          * ier = 44, nnz does not match the surface (ifill = 1)
!          * other values, from drq_patch_balls, drq_near_list and
!            drq_near_rule
!
      implicit none
      integer *8, intent(in) :: ifill, ipart, npatches, npts, ifdiff
      integer *8, intent(in) :: norder, npols, norderq, nq
      integer *8, intent(in) :: norders(npatches), ixyzs(npatches+1)
      integer *8, intent(in) :: iptype(npatches), ilevs(npatches)
      real *8, intent(in) :: srccoefs(9,npts), srcvals(12,npts)
      real *8, intent(in) :: delta, rho
      integer *8, intent(inout) :: nnz
      integer *8, intent(out) :: row_ptr(*), col_ind(*), kt(npts)
      integer *8, intent(out) :: maxdep, ier
      interface
        subroutine drq_near_list(npatches, kpatch, cms, radnear, &
          ntarg, targs, nnz, ptptr, ptlist, ier)
        integer *8 npatches, ntarg, nnz, ier, kpatch(npatches)
        real *8 cms(3,npatches), radnear(npatches), targs(3,ntarg)
        integer *8, allocatable :: ptptr(:), ptlist(:)
        end subroutine
      end interface

      integer *8 nnzn, nnzc, n3, nn3, i, j, k, l, it, kmax, klev
      integer *8 nt3, np3, ipt, nterm, nsets
      integer *8 itab(64), kl(64), isub(64)
      real *8 sgn(64), dlow
      real *8, allocatable :: uvr(:,:,:), wr(:,:), polr(:,:,:), pmr(:,:,:)
      integer *8, allocatable :: ptn(:), pln(:), pp3(:), pl3(:), lz3(:)
      integer *8, allocatable :: id3(:), map3(:), p3(:), q3(:), tmp(:)
      integer *8, allocatable :: cnt(:), col_ptr(:), row_ind(:), kh(:)
      logical, allocatable :: keep(:)
      real *8, allocatable :: cms(:,:), rads(:), radn(:), targs(:,:)
      real *8, allocatable :: t3(:,:), cms3(:,:), rad3(:)

      ier = 0
      allocate(cms(3,npatches), rads(npatches), radn(npatches))
      call drq_patch_balls(npatches, norders, ixyzs, iptype, npts, &
        srcvals, srccoefs, cms, rads, ier)
      if (ier .ne. 0) return
      do j = 1, npatches
        radn(j) = rads(j) + delta/rho**ilevs(j)
      enddo
      allocate(targs(3,npts))
      do i = 1, npts
        targs(1:3,i) = srcvals(1:3,i)
      enddo
!
!  the patches within their cutoff of each target, as lists of targets
!  by patch
!
      call drq_near_list(npatches, ilevs, cms, radn, npts, targs, &
        nnzn, ptn, pln, ier)
      if (ier .ne. 0) return
!
!  with ifdiff = 1, the finest level of the patches whose bounding
!  balls lie within half their cutoff of the target, if any (as in
!  l3d_adap_eval); then kt
!
      kt = -1
      allocate(kh(npts))
      kh = -1
      do j = 1, npatches
        do k = ptn(j), ptn(j+1)-1
          i = pln(k)
          kt(i) = max(kt(i), ilevs(j))
          if (sqrt(sum((srcvals(1:3,i)-cms(1:3,j))**2)) - rads(j) .lt. &
              delta/rho**(ilevs(j)+1)) kh(i) = max(kh(i), ilevs(j))
        enddo
      enddo
      do i = 1, npts
        if (ifdiff .eq. 1 .and. kh(i) .ge. 0) kt(i) = kh(i)
        if (kt(i) .ge. 0) kt(i) = kt(i) + ifdiff
      enddo
      deallocate(kh)
!
!  case (iii): the patches finer than kt whose bounding balls lie
!  within the cutoff of level kt of the target, level by level; their
!  patches and targets go to p3 and q3
!
      kmax = maxval(ilevs)
      allocate(cnt(npatches), p3(1), q3(1))
      cnt = 0
      n3 = 0
      do klev = 0, kmax-1
        nt3 = count(kt .eq. klev)
        np3 = count(ilevs .gt. klev)
        if (nt3 .eq. 0 .or. np3 .eq. 0) cycle
        allocate(t3(3,nt3), id3(nt3), cms3(3,np3), rad3(np3), map3(np3))
        allocate(lz3(np3))
        k = 0
        do i = 1, npts
          if (kt(i) .eq. klev) then
            k = k + 1
            t3(1:3,k) = srcvals(1:3,i)
            id3(k) = i
          endif
        enddo
        k = 0
        do j = 1, npatches
          if (ilevs(j) .gt. klev) then
            k = k + 1
            cms3(1:3,k) = cms(1:3,j)
            rad3(k) = rads(j) + delta/rho**klev
            map3(k) = j
          endif
        enddo
        lz3 = 0
        call drq_near_list(np3, lz3, cms3, rad3, nt3, t3, nn3, &
          pp3, pl3, ier)
        if (ier .ne. 0) return
        if (n3 + nn3 .gt. size(p3)) then
          allocate(tmp(max(2*size(p3), n3+nn3)))
          tmp(1:n3) = p3(1:n3)
          call move_alloc(tmp, p3)
          allocate(tmp(size(p3)))
          tmp(1:n3) = q3(1:n3)
          call move_alloc(tmp, q3)
        endif
        do l = 1, np3
          do k = pp3(l), pp3(l+1)-1
            n3 = n3 + 1
            p3(n3) = map3(l)
            q3(n3) = id3(pl3(k))
            cnt(map3(l)) = cnt(map3(l)) + 1
          enddo
        enddo
        deallocate(t3, id3, cms3, rad3, map3, lz3, pp3, pl3)
      enddo
!
!  candidates, patch by patch: the targets within the cutoff of the
!  patch, then those of case (iii)
!
      allocate(col_ptr(npatches+1))
      col_ptr(1) = 1
      do j = 1, npatches
        col_ptr(j+1) = col_ptr(j) + ptn(j+1) - ptn(j) + cnt(j)
      enddo
      nnzc = col_ptr(npatches+1) - 1
      allocate(row_ind(max(nnzc,1_8)), keep(max(nnzc,1_8)))
      do j = 1, npatches
        l = col_ptr(j)
        do k = ptn(j), ptn(j+1)-1
          row_ind(l) = pln(k)
          l = l + 1
        enddo
        cnt(j) = l
      enddo
      do l = 1, n3
        row_ind(cnt(p3(l))) = q3(l)
        cnt(p3(l)) = cnt(p3(l)) + 1
      enddo
!
!  the deepest descendants that the terms of the candidates need, and
!  the rule on the patch and its descendants down to that depth
!
      maxdep = 0
      do j = 1, npatches
        do k = col_ptr(j), col_ptr(j+1)-1
          it = row_ind(k)
          dlow = sqrt(sum((srcvals(1:3,it)-cms(1:3,j))**2)) - rads(j)
          call drq_near_terms(ipart, ilevs(j), kt(it), ifdiff, dlow, &
            delta, rho, nterm, itab, kl, sgn, isub)
          do l = 1, nterm
            maxdep = max(maxdep, isub(l))
          enddo
        enddo
      enddo
      if (maxdep .gt. 6) then
        ier = 36
        return
      endif
      nsets = (4_8**(maxdep+1)-1)/3
      allocate(uvr(2,nq,nsets), wr(nq,nsets), polr(npols,nq,nsets))
      allocate(pmr(npols,nq,nsets))
      call drq_near_rule(norder, npols, norderq, nq, maxdep, nsets, &
        uvr, wr, polr, pmr, ier)
      if (ier .ne. 0) return
!
!  keep the candidates with a node of a term within its cutoff
!
!$OMP PARALLEL DO DEFAULT(SHARED) SCHEDULE(DYNAMIC) PRIVATE(j)
      do j = 1, npatches
        if (col_ptr(j+1) .eq. col_ptr(j)) cycle
        call drq_near_keep(ipart, ilevs(j), npols, &
          srccoefs(1,ixyzs(j)), cms(1,j), rads(j), nq, nsets, polr, delta, &
          rho, ifdiff, npts, srcvals, kt, col_ptr(j+1)-col_ptr(j), &
          row_ind(col_ptr(j)), keep(col_ptr(j)))
      enddo
!$OMP END PARALLEL DO

      if (ifill .eq. 0) then
        nnz = count(keep(1:nnzc))
        return
      endif
      if (count(keep(1:nnzc)) .ne. nnz) then
        ier = 44
        return
      endif
!
!  the kept pairs by target, each row in the order of the patches
!
      deallocate(cnt)
      allocate(cnt(npts))
      cnt = 0
      do k = 1, nnzc
        if (keep(k)) cnt(row_ind(k)) = cnt(row_ind(k)) + 1
      enddo
      row_ptr(1) = 1
      do i = 1, npts
        row_ptr(i+1) = row_ptr(i) + cnt(i)
        cnt(i) = row_ptr(i)
      enddo
      do j = 1, npatches
        do k = col_ptr(j), col_ptr(j+1)-1
          if (.not. keep(k)) cycle
          ipt = cnt(row_ind(k))
          col_ind(ipt) = j
          cnt(row_ind(k)) = ipt + 1
        enddo
      enddo

      return
      end
!
!
!
!
!
      subroutine drq_near_keep(ipart, lev, npols, coefs, cm, rad, &
        nq, nsets, polr, delta, rho, ifdiff, npts, srcvals, kt, ntp, itp, keep)
!
!  This subroutine marks the candidate pairs of one patch of level lev
!  that have a node of the rule of one of their terms within the cutoff
!  of the term (drq_any_inside_cpp in wnear_simd.cpp).
!
!  Input arguments:
!    - ipart, lev, npols, coefs:
!        part, level of the patch, its number of nodes, and the
!        Koornwinder coefficients of its geometry, as in
!        drq_near_patch
!    - cm, rad: real *8 (3), real *8
!        center and radius of the bounding ball of the patch
!    - nq, nsets, polr:
!        the rule, as in drq_near_rule
!    - delta, rho, ifdiff:
!        as in drq_near_patch
!    - npts, srcvals, kt:
!        the surface nodes, which are the targets, and their levels
!    - ntp, itp: integer *8, integer *8 (ntp)
!        number of candidate targets of the patch and the targets
!
!  Output arguments:
!    - keep: logical (ntp)
!        whether each candidate pair is kept
!
      implicit none
      integer *8, intent(in) :: ipart, lev, npols, nq, nsets, ifdiff, npts
      integer *8, intent(in) :: ntp, kt(npts), itp(ntp)
      real *8, intent(in) :: coefs(9,npols), cm(3), rad
      real *8, intent(in) :: polr(npols,nq,nsets), delta, rho
      real *8, intent(in) :: srcvals(12,npts)
      logical, intent(out) :: keep(ntp)

      integer *8 i, k, l, is, it, nterm, nsub, maxd, inside
      integer *8 itab(64), kl(64), isub(64)
      real *8 sgn(64), x(3), s, dc, dlow
      real *8, allocatable :: px(:,:), py(:,:), pz(:,:)

      keep(1:ntp) = .false.
      maxd = -1
      do i = 1, ntp
        it = itp(i)
        dlow = sqrt(sum((srcvals(1:3,it)-cm)**2)) - rad
        call drq_near_terms(ipart, lev, kt(it), ifdiff, dlow, delta, &
          rho, nterm, itab, kl, sgn, isub)
        do l = 1, nterm
          maxd = max(maxd, isub(l))
        enddo
      enddo
      if (maxd .lt. 0) return
!
!  the nodes of the rule on the patch and its descendants
!
      nsub = (4_8**(maxd+1)-1)/3
      allocate(px(nq,nsub), py(nq,nsub), pz(nq,nsub))
      do is = 1, nsub
        do k = 1, nq
          s = 0
          do l = 1, npols
            s = s + coefs(1,l)*polr(l,k,is)
          enddo
          px(k,is) = s
          s = 0
          do l = 1, npols
            s = s + coefs(2,l)*polr(l,k,is)
          enddo
          py(k,is) = s
          s = 0
          do l = 1, npols
            s = s + coefs(3,l)*polr(l,k,is)
          enddo
          pz(k,is) = s
        enddo
      enddo
!
!  the terms of each pair, on the descendants at their depths
!
      do i = 1, ntp
        it = itp(i)
        x(1:3) = srcvals(1:3,it)
        dlow = sqrt(sum((x-cm)**2)) - rad
        call drq_near_terms(ipart, lev, kt(it), ifdiff, dlow, delta, &
          rho, nterm, itab, kl, sgn, isub)
        inside = 0
        do l = 1, nterm
          dc = delta/rho**kl(l)
          do is = (4_8**isub(l)-1)/3+1, (4_8**(isub(l)+1)-1)/3
            call drq_any_inside_cpp(nq, x, px(1,is), py(1,is), &
              pz(1,is), dc, inside)
            if (inside .eq. 1) exit
          enddo
          if (inside .eq. 1) exit
        enddo
        keep(i) = inside .eq. 1
      enddo

      return
      end
!
!
!
!
!
      subroutine drq_rsc_to_csc(npatches, ntarg, nnz, row_ptr, &
        col_ind, col_ptr, row_ind, ipos)
!
!  This subroutine lists the pairs of a row-sparse compressed matrix by
!  patch: the pairs of patch j are k = col_ptr(j),...,col_ptr(j+1)-1,
!  with the target row_ind(k) and the location ipos(k) of the pair in
!  col_ind.
!
!  Input arguments:
!    - npatches, ntarg, nnz: integer *8
!        number of patches, of targets, and of pairs
!    - row_ptr, col_ind: integer *8 (ntarg+1), integer *8 (nnz)
!        the pairs in row-sparse compressed format
!
!  Output arguments:
!    - col_ptr: integer *8 (npatches+1)
!        col_ptr(j) is the location in row_ind of the first pair of
!        patch j
!    - row_ind: integer *8 (nnz)
!        target of each pair, by patch
!    - ipos: integer *8 (nnz)
!        location of each pair in col_ind
!
      implicit none
      integer *8, intent(in) :: npatches, ntarg, nnz
      integer *8, intent(in) :: row_ptr(ntarg+1), col_ind(nnz)
      integer *8, intent(out) :: col_ptr(npatches+1), row_ind(nnz)
      integer *8, intent(out) :: ipos(nnz)

      integer *8 i, j, k
      integer *8, allocatable :: inext(:)

      allocate(inext(npatches))
      inext = 0
      do j = 1, nnz
        inext(col_ind(j)) = inext(col_ind(j)) + 1
      enddo
      col_ptr(1) = 1
      do j = 1, npatches
        col_ptr(j+1) = col_ptr(j) + inext(j)
        inext(j) = col_ptr(j)
      enddo
      do i = 1, ntarg
        do j = row_ptr(i), row_ptr(i+1)-1
          k = inext(col_ind(j))
          row_ind(k) = i
          ipos(k) = j
          inext(col_ind(j)) = k + 1
        enddo
      enddo

      return
      end
!
!
!
!
!
      subroutine drq_near_patch(ipart, lev, npols, coefs, cm, rad, &
        nq, nsets, polr, wr, pmr, nordr, nintr, tabr, nordd, nintd, tabd, &
        delta, rho, ifdiff, dpars, npts, srcvals, kt, ntp, itp, ipos, nnz, &
        iquad, nquad, wnear)
!
!  This subroutine computes the weights of the pairs of one patch of
!  level lev: the nodes, normals, and weights of the rule on the patch
!  and on its descendants from the coefficients of its geometry, and,
!  for each pair and each term, the tabulated kernels at the nodes
!  within the cutoff times the interpolation (l3d_wnear_cpp in
!  wnear_simd.cpp).  The weights of the pair with the target itp(i) go
!  to wnear(iquad(ipos(i)):).
!
!  Input arguments:
!    - ipart: integer *8
!        part of the near quadrature, as in drq_nearquad
!    - lev: integer *8
!        level of the patch
!    - npols: integer *8
!        number of nodes of the patch
!    - coefs: real *8 (9,npols)
!        Koornwinder coefficients of xyz, dxyz/du, dxyz/dv on the patch
!    - cm, rad: real *8 (3), real *8
!        center and radius of the bounding ball of the patch
!    - nq, nsets, polr, wr, pmr:
!        the rule, as in drq_near_rule
!    - nordr, nintr, tabr:
!        tables of the local regularized kernels, polynomials of order
!        nordr in t = 2 r^2/dc^2 - 1 on r < dc (nintr = 1), tabr(:,1,1)
!        for S and tabr(:,1,2) for D
!    - nordd, nintd, tabd:
!        tables of the difference kernel, in the same form
!    - delta, rho, ifdiff:
!        cutoff of level 0, ratio of the cutoffs of consecutive levels,
!        and 1 for the difference kernel (drq_options)
!    - dpars: real *8 (2)
!        kernel parameters alpha and beta
!    - npts, srcvals:
!        the surface nodes, which are the targets
!    - kt: integer *8 (npts)
!        level of each target
!    - ntp: integer *8
!        number of targets of the patch
!    - itp: integer *8 (ntp)
!        the targets
!    - ipos: integer *8 (ntp)
!        locations of the pairs in iquad
!    - nnz, iquad, nquad:
!        as in drq_nearquad
!
!  Input/output arguments:
!    - wnear: real *8 (nquad)
!        weights of the pairs; those of the pairs of the patch are set
!
      implicit none
      integer *8, intent(in) :: ipart, lev, npols, nq, nordr, nintr
      integer *8, intent(in) :: nordd, nintd, ifdiff, npts, ntp, nnz, nquad
      integer *8, intent(in) :: kt(npts), itp(ntp), ipos(ntp)
      integer *8, intent(in) :: iquad(nnz+1)
      integer *8, intent(in) :: nsets
      real *8, intent(in) :: coefs(9,npols), cm(3), rad
      real *8, intent(in) :: polr(npols,nq,nsets), wr(nq,nsets)
      real *8, intent(in) :: pmr(npols,nq,nsets), tabr(nordr,nintr,2)
      real *8, intent(in) :: tabd(nordd,nintd,2), delta, rho, dpars(2)
      real *8, intent(in) :: srcvals(12,npts)
      real *8, intent(inout) :: wnear(nquad)

      integer *8 i, k, l, m, is, it, iq, nterm, nsub, maxd
      integer *8 itab(64), kl(64), isub(64)
      real *8 sgn(64), xq(9), cr(3), ds, x(3), s, dc, fs, fd, pi4, dlow
      real *8, allocatable :: px(:,:), py(:,:), pz(:,:), ws(:,:)
      real *8, allocatable :: wnx(:,:), wny(:,:), wnz(:,:), w(:)

      pi4 = 16*atan(1.0d0)
!
!  the nodes, the weights, and the normals times the weights of the
!  rule on the patch and on the descendants that the terms need
!
      maxd = 0
      do i = 1, ntp
        it = itp(i)
        dlow = sqrt(sum((srcvals(1:3,it)-cm)**2)) - rad
        call drq_near_terms(ipart, lev, kt(it), ifdiff, dlow, delta, &
          rho, nterm, itab, kl, sgn, isub)
        do l = 1, nterm
          maxd = max(maxd, isub(l))
        enddo
      enddo
      nsub = (4_8**(maxd+1)-1)/3
      allocate(px(nq,nsub), py(nq,nsub), pz(nq,nsub), ws(nq,nsub))
      allocate(wnx(nq,nsub), wny(nq,nsub), wnz(nq,nsub), w(npols))
      do is = 1, nsub
        do k = 1, nq
          do m = 1, 9
            s = 0
            do l = 1, npols
              s = s + coefs(m,l)*polr(l,k,is)
            enddo
            xq(m) = s
          enddo
          cr(1) = xq(5)*xq(9) - xq(6)*xq(8)
          cr(2) = xq(6)*xq(7) - xq(4)*xq(9)
          cr(3) = xq(4)*xq(8) - xq(5)*xq(7)
          ds = sqrt(cr(1)**2 + cr(2)**2 + cr(3)**2)
          px(k,is) = xq(1)
          py(k,is) = xq(2)
          pz(k,is) = xq(3)
          ws(k,is) = ds*wr(k,is)
          wnx(k,is) = cr(1)*wr(k,is)
          wny(k,is) = cr(2)*wr(k,is)
          wnz(k,is) = cr(3)*wr(k,is)
        enddo
      enddo
!
!  the terms of each pair at its target
!
      do i = 1, ntp
        it = itp(i)
        x(1:3) = srcvals(1:3,it)
        dlow = sqrt(sum((x-cm)**2)) - rad
        call drq_near_terms(ipart, lev, kt(it), ifdiff, dlow, delta, &
          rho, nterm, itab, kl, sgn, isub)
        w = 0
        do l = 1, nterm
          dc = delta/rho**kl(l)
          fs = sgn(l)*dpars(1)/dc
          fd = sgn(l)*dpars(2)/dc**3
          do is = (4_8**isub(l)-1)/3+1, (4_8**(isub(l)+1)-1)/3
            if (itab(l) .eq. 1) then
              call l3d_wnear_cpp(nq, npols, nordr, tabr(1,1,1), &
                tabr(1,1,2), x, px(1,is), py(1,is), pz(1,is), ws(1,is), &
                wnx(1,is), wny(1,is), wnz(1,is), pmr(1,1,is), dc, fs, fd, w)
            else
              call l3d_wnear_cpp(nq, npols, nordd, tabd(1,1,1), &
                tabd(1,1,2), x, px(1,is), py(1,is), pz(1,is), ws(1,is), &
                wnx(1,is), wny(1,is), wnz(1,is), pmr(1,1,is), dc, fs, fd, w)
            endif
          enddo
        enddo
        iq = iquad(ipos(i))
        do m = 1, npols
          wnear(iq+m-1) = w(m)/pi4
        enddo
      enddo

      return
      end
