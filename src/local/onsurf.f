c
c  This file contains the evaluation of the local parts of a tabulated
c  radial kernel (on the surface, and for the difference kernels also
c  off it), and the helpers for the source nodes, the dyadic
c  subtriangles of the patches, and the rules that offsurf.f and
c  adaptive.f share.  The patches near a target are divided into dyadic
c  subtriangles (or not divided), and the nodes of a rule on the
c  subtriangles that come within the support radius of the kernel of
c  one of the targets of the patch, the active nodes, are formed from
c  the Koornwinder expansions of the geometry and the densities.  A
c  tabulated radial kernel, the local regularized kernel or the
c  difference kernel, is summed over them directly.
c
c  Routines in this file:
c    - l3d_loc_eval: local part of a tabulated kernel at targets on the
c        surface
c    - l3d_loc_eval_list: the same for a given patch-to-target list
c    - drq_list_transpose: transpose of a list in compressed row form
c    - drq_patch_centers: the chart of every patch at one point
c    - drq_patch_binsort: sorts the patches into boxes by their centers
c    - drq_src_count: number of active nodes of a patch
c    - drq_src_append: appends the active nodes of a patch, on the rule
c        of the surface nodes
c    - drq_src_append_q: appends the active nodes of a patch, on a rule
c        of another order
c    - drq_tri_hit: tests whether a subtriangle comes within a distance
c        of one of the targets
c    - drq_src_node: geometry, weight, and densities at one node
c    - l3d_loc_direct: direct sum of a tabulated kernel over the given
c        sources and targets
c    - drq_bbox: bounding cube of the sources and the targets
c    - drq_tri_tree: dyadic subtriangles of the standard simplex
c    - drq_tri_copy: copies the vertices of a triangle
c    - drq_tri_children: the four children of a triangle
c    - drq_tri_pols: Koornwinder polynomials at the vertices, the
c        centroid, and the nodes of a subtriangle
c    - drq_vals_to_coefs: Koornwinder coefficients of a function from
c        its values at the surface nodes
c    - drq_tri_map: map from the standard simplex to a dyadic
c        subtriangle
c    - drq_tri_rule_mem: number of nodes of the rule of a given order
c    - drq_tri_rule: nodes and weights of the rule of a given order
c    - drq_oversample: geometry and one density at the nodes of a rule
c        on every patch
c
      subroutine l3d_loc_eval(delta,isrclev,
     1     norder,npatches,npts,ixyzs,srccoefs,sigcoef_s,
     2     sigcoef_d,ntarg,targs,itargid,cms,rad_near,
     3     tab,nord,nint,smax,iker,slp,dlp,
     4     timeinfo,nnz,ier)
c
c  This subroutine adds at the targets x_i the local part of a
c  tabulated radial kernel with the cutoff delta (the local regularized
c  kernel at surface nodes, or a difference kernel at any target),
c  without the factor 1/(4 pi):
c
c    slp(itargid(i)) += sum_j F_S(u_ij) sigma(y_j) w_j/delta,
c    dlp(itargid(i)) += sum_j F_D(u_ij) n_j.(x_i-y_j) mu(y_j)
c                         w_j/delta**3,
c
c  where u_ij = |x_i-y_j|**2/delta**2 < smax**2, and F_S and F_D are the
c  local regularized kernels or the difference kernels.  The sums run
c  over the nodes y_j, with the weights w_j and the unit normals n_j, of
c  the rule of node order p_loc (drq_get_ploc; default min(21,norder+7),
c  at least norder+1) on the patches (isrclev = 0) or on their four
c  children (isrclev = 1) that come within smax*delta of a target of the
c  patch; the targets of a patch are those within rad_near of its
c  center.  The routine builds this patch-to-target list
c  (drq_near_mem_cpp) and calls l3d_loc_eval_list.
c
c  Input arguments:
c    - delta: real *8
c        cutoff of the kernels
c    - isrclev: integer *8
c        0: the nodes of the rule on the patches, 1: on their four
c        children
c    - norder: integer *8
c        order of the Koornwinder expansions on the patches
c    - npatches: integer *8
c        number of patches
c    - npts: integer *8
c        number of surface nodes, npatches*(norder+1)*(norder+2)/2
c    - ixyzs: integer *8 (npatches+1)
c        ixyzs(j) is the first node of patch j
c    - srccoefs: real *8 (9,npts)
c        Koornwinder coefficients of xyz, dxyz/du, dxyz/dv on each patch
c    - sigcoef_s: real *8 (npts)
c        Koornwinder coefficients of the single layer density
c    - sigcoef_d: real *8 (npts)
c        Koornwinder coefficients of the double layer density
c    - ntarg: integer *8
c        number of targets
c    - targs: real *8 (3,ntarg)
c        the targets
c    - itargid: integer *8 (ntarg)
c        position of each target in slp and dlp
c    - cms: real *8 (3,npatches)
c        patch centers
c    - rad_near: real *8 (npatches)
c        radius about the center of each patch that holds its targets
c        (the patch radius plus smax*delta)
c    - tab: real *8 (nord,nint,2)
c        tables of F_S (tab(:,:,1)) and F_D (tab(:,:,2)) on
c        0 <= u <= smax**2, as in l3d_loc_box
c    - nord: integer *8
c        order of the tables (coefficients per interval)
c    - nint: integer *8
c        number of intervals of the tables
c    - smax: real *8
c        support radius of the kernels in units of delta
c    - iker: integer *8
c        1 single layer, 2 double layer, 3 both
c
c  Input/output arguments:
c    - slp: real *8 (*)
c        single layer potential, incremented if iker is 1 or 3
c    - dlp: real *8 (*)
c        double layer potential, incremented if iker is 2 or 3
c    - timeinfo: real *8 (10)
c        timings and counts, incremented: (1) wall-clock time of the
c        patch-to-target list, (2) time of forming the active nodes,
c        (3) time of the binning, (4) time of the sums, (5) number of
c        active subtriangles, (6) number of active nodes, (7) number of
c        calls of drq_src_append and drq_src_append_q, (8) number of
c        calls of l3d_loc_direct with sources and targets, (9) time of
c        the loop over the boxes of patches; timeinfo(10) is set to
c        p_loc-1
c
c  Output arguments:
c    - nnz: integer *8
c        number of patch-target pairs of the list
c    - ier: integer *8
c        error code: 0 on success, 4 if no rad_near is positive, or the
c        code of l3d_loc_eval_list
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 isrclev,norder,npatches,npts,ntarg
      integer *8 nord,nint,iker,ier,nnz
      integer *8 ixyzs(npatches+1),itargid(ntarg)
      real *8 delta,smax,srccoefs(9,npts)
      real *8 sigcoef_s(npts),sigcoef_d(npts),targs(3,ntarg)
      real *8 cms(3,npatches),rad_near(npatches)
      real *8 tab(nord,nint,2),slp(*),dlp(*)
      real *8 timeinfo(10)
      integer *8, allocatable :: ptptr(:),ptlist(:)
      real *8 t0,t1,drq_wtime
      external drq_wtime

      t0 = drq_wtime()
      call drq_near_mem_cpp(cms,npatches,rad_near,
     1   targs,ntarg,nnz,ier)
      if (ier.ne.0) goto 900
      allocate(ptptr(npatches+1),ptlist(max(1_8,nnz)))
      call drq_near_copy_cpp(npatches,nnz,ptptr,
     1   ptlist,ier)
      t1 = drq_wtime()
      timeinfo(1) = timeinfo(1) + t1-t0
      if (ier.ne.0) goto 900
      call l3d_loc_eval_list(delta,isrclev,
     1   norder,npatches,npts,ixyzs,srccoefs,sigcoef_s,
     2   sigcoef_d,ntarg,targs,itargid,ptptr,ptlist,
     3   tab,nord,nint,smax,iker,slp,dlp,
     4   timeinfo,ier)

 900  continue
      if (allocated(ptptr)) deallocate(ptptr)
      if (allocated(ptlist)) deallocate(ptlist)
      return
      end

c
c
c
      subroutine l3d_loc_eval_list(delta,isrclev,
     1     norder,npatches,npts,ixyzs,srccoefs,sigcoef_s,
     2     sigcoef_d,ntarg,targs,itargid,ptptr,ptlist,
     3     tab,nord,nint,smax,iker,slp,dlp,
     4     timeinfo,ier)
c
c  This subroutine adds the local part of a tabulated radial kernel at
c  the targets, as l3d_loc_eval, for a given patch-to-target list.  The
c  targets are surface nodes for the local regularized kernel; the
c  difference kernels are also summed at targets off the surface.
c  The patches are sorted into boxes of side smax*delta by their
c  centers.  For the patches of a box, the active nodes are formed
c  (drq_src_append or drq_src_append_q) and summed at the union of the
c  targets of the patches in one call of l3d_loc_direct, which skips
c  the pairs farther apart than smax*delta.
c
c  Input arguments:
c    - delta: real *8
c        cutoff of the kernels
c    - isrclev: integer *8
c        0: the nodes of the rule on the patches, 1: on their four
c        children
c    - norder: integer *8
c        order of the Koornwinder expansions on the patches
c    - npatches: integer *8
c        number of patches
c    - npts: integer *8
c        number of surface nodes, npatches*(norder+1)*(norder+2)/2
c    - ixyzs: integer *8 (npatches+1)
c        ixyzs(j) is the first node of patch j
c    - srccoefs: real *8 (9,npts)
c        Koornwinder coefficients of xyz, dxyz/du, dxyz/dv on each patch
c    - sigcoef_s: real *8 (npts)
c        Koornwinder coefficients of the single layer density
c    - sigcoef_d: real *8 (npts)
c        Koornwinder coefficients of the double layer density
c    - ntarg: integer *8
c        number of targets
c    - targs: real *8 (3,ntarg)
c        the targets
c    - itargid: integer *8 (ntarg)
c        position of each target in slp and dlp
c    - ptptr: integer *8 (npatches+1)
c        the targets of patch j are ptlist(ptptr(j):ptptr(j+1)-1)
c    - ptlist: integer *8 (*)
c        target numbers, in 1..ntarg
c    - tab: real *8 (nord,nint,2)
c        tables of the kernels, as in l3d_loc_box
c    - nord: integer *8
c        order of the tables (coefficients per interval)
c    - nint: integer *8
c        number of intervals of the tables
c    - smax: real *8
c        support radius of the kernels in units of delta
c    - iker: integer *8
c        1 single layer, 2 double layer, 3 both
c
c  Input/output arguments:
c    - slp: real *8 (*)
c        single layer potential, incremented if iker is 1 or 3
c    - dlp: real *8 (*)
c        double layer potential, incremented if iker is 2 or 3
c    - timeinfo: real *8 (10)
c        timings and counts, incremented as in l3d_loc_eval except
c        timeinfo(1); timeinfo(10) is set to p_loc-1
c
c  Output arguments:
c    - ier: integer *8
c        error code: 0 on success, 4 if delta <= 0 or isrclev is not
c        0 or 1, 5 if iker is not 1, 2, or 3, 8 if npts is wrong, 9 if
c        norder > 20, 16 if the arrays of the subtriangles would be too
c        large, 24 if l3d_loc_direct would need more than 2e7 boxes, or
c        the code of another routine called
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 isrclev,norder,npatches,npts,ntarg
      integer *8 nord,nint,iker,ier
      integer *8 norderq,npolsq,ploc
      integer *8 ixyzs(npatches+1),itargid(ntarg)
      integer *8 ptptr(npatches+1),ptlist(*)
      real *8 delta,smax,srccoefs(9,npts)
      real *8 sigcoef_s(npts),sigcoef_d(npts),targs(3,ntarg)
      real *8 tab(nord,nint,2),slp(*),dlp(*)
      real *8 timeinfo(10)
      integer *8, allocatable :: trilev(:)
      real *8, allocatable :: vertsall(:,:,:),areas(:)
      real *8, allocatable :: uvs(:,:),wts(:),uvsq(:,:),wtsq(:)
      real *8, allocatable :: rat1(:,:),rat2(:,:,:),rsc1(:,:)
      real *8, allocatable :: polhit(:,:,:),polsrc(:,:,:)
      integer *8, allocatable :: pbox(:),ipaddr(:),pstart(:)
      integer *8, allocatable :: pcnt(:),mark(:),tboxid(:)
      real *8, allocatable :: tpatch(:,:),tbox(:,:),pcen(:,:)
      real *8, allocatable :: srcvals(:,:)
      real *8, allocatable :: srcpts(:,:),srcwts(:),sigs(:),sigd(:)
      real *8 t0,t1,ctr(3),boxsize,cellsize0

      ier = 0
      ifsort = 0
      ifsrcalloc = 0
      if (delta.le.0.0d0 .or. isrclev.lt.0
     1   .or. isrclev.gt.1) then
         ier = 4
         return
      endif
      if (iker.lt.1 .or. iker.gt.3) then
         ier = 5
         return
      endif
      npols = (norder+1)*(norder+2)/2
      if (npts.ne.npatches*npols) then
         ier = 8
         return
      endif
      norderq = min(20_8,norder+6_8)
      call drq_get_ploc(ploc)
      if (ploc.gt.0) norderq = ploc - 1
      if (norderq.lt.norder) norderq = norder
      if (norder.gt.20) then
         ier = 9
         return
      endif
      timeinfo(10) = dble(norderq)
      call drq_tri_rule_mem(norderq,npolsq,ier)
      if (ier.ne.0) return
      maxlev = isrclev
      ntreemax = 1
      npow = 1
      do ilev = 1,maxlev
         npow = 4*npow
         ntreemax = ntreemax + npow
      enddo
      memd = ntreemax*npols*npols
      if (memd.gt.80000000) then
         ier = 16
         return
      endif
      allocate(trilev(ntreemax))
      allocate(vertsall(2,3,ntreemax))
      allocate(areas(maxlev+1))
      allocate(uvs(2,npols),wts(npols))
      allocate(uvsq(2,npolsq),wtsq(npolsq))
      allocate(rat1(2,0:norder),rat2(3,0:norder,0:norder))
      allocate(rsc1(0:norder,0:norder))
      allocate(polhit(npols,4,ntreemax))
      allocate(polsrc(npols,npols,ntreemax))
      allocate(tpatch(3,ntarg),tbox(3,ntarg),pcen(3,npatches))
      allocate(mark(ntarg),tboxid(ntarg))

      call drq_vr_nodes_wts(norder,npols,uvs,wts)
      call drq_tri_rule(norderq,npolsq,uvsq,
     1   wtsq,ier)
      if (ier.ne.0) goto 900
      call drq_koornf_init(norder,rat1,rat2,rsc1)
      call drq_tri_tree(maxlev,norder,npols,uvs,
     1   ntreemax,ntree,trilev,vertsall,polhit,polsrc,rat1,
     2   rat2,rsc1,ier)
      if (ier.ne.0) goto 900
      areas(1) = 1.0d0
      do ilev = 1,maxlev
         areas(ilev+1) = 0.25d0*areas(ilev)
      enddo
      call drq_patch_centers(npatches,npols,npts,
     1   ixyzs,srccoefs,polhit(1,4,1),pcen)
      cellsize0 = smax*delta
      call drq_bbox(pcen,npatches,targs,ntarg,
     1   cellsize0,ctr,boxsize)
      nside0 = int(boxsize/cellsize0)
      if (nside0.lt.1) nside0 = 1
c     larger boxes only make the groups of patches larger
      do while (nside0*nside0*nside0.gt.2000000)
         nside0 = (nside0+1)/2
      enddo
      nboxes0 = nside0*nside0*nside0
      allocate(pbox(npatches),ipaddr(npatches))
      allocate(pstart(nboxes0),pcnt(nboxes0))
      ifsort = 1
      call drq_patch_binsort(pcen,npatches,ctr,boxsize,nside0,
     1   pbox,ipaddr,pstart,pcnt)
      do itarg = 1,ntarg
         mark(itarg) = 0
      enddo

      t0 = drq_wtime()
      do isbox = 1,nboxes0
         if (pcnt(isbox).le.0) goto 400
         ntbox = 0
         do jp = 1,pcnt(isbox)
            ipatch = ipaddr(pstart(isbox)+jp-1)
            do k = ptptr(ipatch),ptptr(ipatch+1)-1
               itarg = ptlist(k)
               if (mark(itarg).ne.isbox) then
                  mark(itarg) = isbox
                  ntbox = ntbox + 1
                  tboxid(ntbox) = itargid(itarg)
                  do m = 1,3
                     tbox(m,ntbox) = targs(m,itarg)
                  enddo
               endif
            enddo
         enddo
         if (ntbox.le.0) goto 400

         nsrcmax = 0
         do jp = 1,pcnt(isbox)
            ipatch = ipaddr(pstart(isbox)+jp-1)
            ntloc = ptptr(ipatch+1) - ptptr(ipatch)
            if (ntloc.le.0) goto 150
            do k = 1,ntloc
               itarg = ptlist(ptptr(ipatch)+k-1)
               do m = 1,3
                  tpatch(m,k) = targs(m,itarg)
               enddo
            enddo
            call drq_src_count(ipatch,isrclev,
     1      npols,npts,ixyzs,srccoefs,ntloc,tpatch,
     2      smax*delta,ntree,trilev,polhit,polsrc,
     3      nsrcadd,ier)
            if (ier.ne.0) goto 900
            if (npolsq.ne.npols) nsrcadd = (nsrcadd/npols)
     1         *npolsq
            nsrcmax = nsrcmax + nsrcadd
  150       continue
         enddo
         if (nsrcmax.le.0) goto 300
         allocate(srcvals(12,nsrcmax),srcpts(3,nsrcmax))
         allocate(srcwts(nsrcmax),sigs(nsrcmax),sigd(nsrcmax))
         ifsrcalloc = 1
         nsrc = 0
         do jp = 1,pcnt(isbox)
            ipatch = ipaddr(pstart(isbox)+jp-1)
            ntloc = ptptr(ipatch+1) - ptptr(ipatch)
            if (ntloc.le.0) goto 200
            do k = 1,ntloc
               itarg = ptlist(ptptr(ipatch)+k-1)
               do m = 1,3
                  tpatch(m,k) = targs(m,itarg)
               enddo
            enddo
            if (npolsq.eq.npols) then
               call drq_src_append(ipatch,isrclev,
     1         npols,npts,ixyzs,srccoefs,sigcoef_s,
     2         sigcoef_d,ntloc,tpatch,smax*delta,ntree,
     3         trilev,polhit,polsrc,areas(isrclev+1),wts,
     4         nsrcmax,srcvals,srcpts,srcwts,sigs,sigd,
     5         nsrc,timeinfo,ier)
            else
               call drq_src_append_q(ipatch,
     1         isrclev,norder,npols,npts,ixyzs,srccoefs,
     2         sigcoef_s,sigcoef_d,ntloc,tpatch,
     3         smax*delta,ntree,trilev,vertsall,polhit,
     4         polsrc,areas(isrclev+1),npolsq,uvsq,
     5         wtsq,rat1,rat2,rsc1,nsrcmax,srcvals,srcpts,
     6         srcwts,sigs,sigd,nsrc,timeinfo,ier)
            endif
            if (ier.ne.0) goto 850
 200        continue
         enddo
         if (nsrc.le.0) goto 300
         call l3d_loc_direct(delta,
     1      nsrc,srcvals,srcpts,srcwts,sigs,sigd,
     2      ntbox,tbox,tboxid,tab,nord,nint,
     3      smax,iker,slp,dlp,timeinfo,ier)
         if (ier.ne.0) goto 850
 300     continue
         if (ifsrcalloc.eq.1) then
            deallocate(srcvals,srcpts,srcwts,sigs,sigd)
            ifsrcalloc = 0
         endif
 400     continue
      enddo
      t1 = drq_wtime()
      timeinfo(9) = timeinfo(9) + t1-t0

      goto 900
 850  continue
      if (ifsrcalloc.eq.1) then
         deallocate(srcvals,srcpts,srcwts,sigs,sigd)
         ifsrcalloc = 0
      endif
 900  continue
      deallocate(trilev,vertsall)
      deallocate(areas,uvs,wts,uvsq,wtsq)
      deallocate(rat1,rat2,rsc1)
      deallocate(polhit,polsrc)
      deallocate(tpatch,tbox,pcen,mark,tboxid)
      if (ifsort.eq.1) deallocate(pbox,ipaddr,pstart,pcnt)
      if (ifsrcalloc.eq.1) deallocate(srcvals,srcpts,srcwts,
     1   sigs,sigd)
      return
      end

c
c
c
      subroutine drq_list_transpose(nrow,ncol,irptr,
     1     icind,icptr,irind,ier)
c
c  This subroutine transposes a list in compressed row form: given the
c  columns icind(irptr(i):irptr(i+1)-1) of each row i = 1..nrow,
c  it returns the rows irind(icptr(j):icptr(j+1)-1) of each column
c  j = 1..ncol, in increasing order.  Its only call
c  (drq_offsurf_loc) passes the list of targets by patch and
c  receives the list of patches by target.
c
c  Input arguments:
c    - nrow: integer *8
c        number of rows
c    - ncol: integer *8
c        number of columns
c    - irptr: integer *8 (nrow+1)
c        the columns of row i are icind(irptr(i):irptr(i+1)-1)
c    - icind: integer *8 (*)
c        column indices, in 1..ncol
c
c  Output arguments:
c    - icptr: integer *8 (ncol+1)
c        the rows of column j are irind(icptr(j):icptr(j+1)-1)
c    - irind: integer *8 (*)
c        row indices
c    - ier: integer *8
c        error code: 0 on success, 4 if a column index is out of range
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 nrow,ncol,ier
      integer *8 irptr(nrow+1),icind(*)
      integer *8 icptr(ncol+1),irind(*)
      integer *8, allocatable :: icnt(:)

      ier = 0
      allocate(icnt(ncol))
      do icol = 1,ncol
         icnt(icol) = 0
      enddo

      do irow = 1,nrow
         do jj = irptr(irow),irptr(irow+1)-1
            icol = icind(jj)
            if (icol.lt.1 .or. icol.gt.ncol) then
               ier = 4
               deallocate(icnt)
               return
            endif
            icnt(icol) = icnt(icol) + 1
         enddo
      enddo

      icptr(1) = 1
      do icol = 1,ncol
         icptr(icol+1) = icptr(icol) + icnt(icol)
         icnt(icol) = icptr(icol)
      enddo

      do irow = 1,nrow
         do jj = irptr(irow),irptr(irow+1)-1
            icol = icind(jj)
            loc = icnt(icol)
            irind(loc) = irow
            icnt(icol) = loc + 1
         enddo
      enddo

      deallocate(icnt)
      return
      end

c
c
c
      subroutine drq_patch_centers(npatches,npols,
     1     npts,ixyzs,srccoefs,polcent,pcen)
c
c  This subroutine evaluates the chart of every patch at one point of
c  the standard simplex, given the Koornwinder polynomials polcent
c  there; with the point at the centroid, pcen holds the patch centers.
c
c  Input arguments:
c    - npatches: integer *8
c        number of patches
c    - npols: integer *8
c        number of Koornwinder polynomials on each patch
c    - npts: integer *8
c        number of surface nodes, npatches*npols
c    - ixyzs: integer *8 (*)
c        ixyzs(j) is the first node of patch j
c    - srccoefs: real *8 (9,npts)
c        Koornwinder coefficients of xyz, dxyz/du, dxyz/dv on each patch
c    - polcent: real *8 (npols)
c        Koornwinder polynomials at the point
c
c  Output arguments:
c    - pcen: real *8 (3,npatches)
c        the chart of each patch at the point
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 npatches,npols,npts,ixyzs(*)
      real *8 srccoefs(9,npts),polcent(npols),pcen(3,npatches)

      do ipatch = 1,npatches
         istart = ixyzs(ipatch)
         do m = 1,3
            pcen(m,ipatch) = 0.0d0
            do l = 1,npols
               pcen(m,ipatch) = pcen(m,ipatch)
     1            + srccoefs(m,istart+l-1)*polcent(l)
            enddo
         enddo
      enddo

      return
      end

c
c
c
      subroutine drq_patch_binsort(pcen,npatches,ctr,boxsize,
     1     nside,pbox,ipaddr,pstart,pcnt)
c
c  This subroutine sorts the patches by their centers into the nside**3
c  boxes of the cube of side boxsize about ctr (get_box3d).
c
c  Input arguments:
c    - pcen: real *8 (3,npatches)
c        patch centers
c    - npatches: integer *8
c        number of patches
c    - ctr: real *8 (3)
c        center of the cube
c    - boxsize: real *8
c        side of the cube
c    - nside: integer *8
c        number of boxes along each side
c
c  Output arguments:
c    - pbox: integer *8 (npatches)
c        box of each patch
c    - ipaddr: integer *8 (npatches)
c        the patches sorted by box: those of box ib are
c        ipaddr(pstart(ib):pstart(ib)+pcnt(ib)-1)
c    - pstart: integer *8 (*)
c        first position of each box in ipaddr (nside**3 entries)
c    - pcnt: integer *8 (*)
c        number of patches in each box (nside**3 entries)
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 npatches,nside
      integer *8 pbox(npatches),ipaddr(npatches)
      integer *8 pstart(*),pcnt(*)
      real *8 pcen(3,npatches),ctr(3),boxsize
      integer *8, allocatable :: iptr(:)

      nboxes = nside*nside*nside
      allocate(iptr(nboxes))
      do ib = 1,nboxes
         pcnt(ib) = 0
      enddo
      do ipatch = 1,npatches
         call get_box3d(pcen(1,ipatch),ctr,boxsize,nside,ib)
         pbox(ipatch) = ib
         pcnt(ib) = pcnt(ib) + 1
      enddo
      pstart(1) = 1
      do ib = 2,nboxes
         pstart(ib) = pstart(ib-1) + pcnt(ib-1)
      enddo
      do ib = 1,nboxes
         iptr(ib) = pstart(ib)
      enddo
      do ipatch = 1,npatches
         ib = pbox(ipatch)
         loc = iptr(ib)
         ipaddr(loc) = ipatch
         iptr(ib) = loc + 1
      enddo

      deallocate(iptr)
      return
      end

c
c
c
      subroutine drq_src_count(ipatch,ilevcur,
     1     npols,npts,ixyzs,srccoefs,ntloc,tloc,
     2     rcut,ntree,trilev,polhit,polsrc,nsrcadd,ier)
c
c  This subroutine counts the active nodes of patch ipatch at the level
c  ilevcur: npols nodes for each subtriangle of that level that comes
c  within rcut of one of the targets tloc (drq_tri_hit).
c
c  Input arguments:
c    - ipatch: integer *8
c        the patch
c    - ilevcur: integer *8
c        level of the subtriangles (0: the patch itself)
c    - npols: integer *8
c        number of surface nodes on each patch
c    - npts: integer *8
c        number of surface nodes
c    - ixyzs: integer *8 (*)
c        ixyzs(j) is the first node of patch j
c    - srccoefs: real *8 (9,npts)
c        Koornwinder coefficients of xyz, dxyz/du, dxyz/dv on each patch
c    - ntloc: integer *8
c        number of targets
c    - tloc: real *8 (3,ntloc)
c        the targets of the patch
c    - rcut: real *8
c        support radius of the kernel
c    - ntree: integer *8
c        number of subtriangles (drq_tri_tree)
c    - trilev: integer *8 (ntree)
c        level of each subtriangle
c    - polhit: real *8 (npols,4,ntree)
c        Koornwinder polynomials at the vertices and the centroid of
c        each subtriangle
c    - polsrc: real *8 (npols,npols,ntree)
c        Koornwinder polynomials at the nodes of each subtriangle
c
c  Output arguments:
c    - nsrcadd: integer *8
c        number of active nodes
c    - ier: integer *8
c        error code, 0
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 ipatch,ilevcur,npols,npts,ntloc,ntree
      integer *8 nsrcadd,ier
      integer *8 ixyzs(*),trilev(ntree)
      real *8 srccoefs(9,npts),tloc(3,ntloc),rcut
      real *8 polhit(npols,4,ntree),polsrc(npols,npols,ntree)

      ier = 0
      nsrcadd = 0
      do itri = 1,ntree
         if (trilev(itri).ne.ilevcur) goto 100
         call drq_tri_hit(ipatch,npols,npts,
     1      ixyzs,srccoefs,polhit(1,1,itri),
     2      polsrc(1,1,itri),ntloc,tloc,rcut,ifhit)
         if (ifhit.eq.0) goto 100
         nsrcadd = nsrcadd + npols
 100     continue
      enddo

      return
      end

c
c
c
      subroutine drq_src_append(ipatch,ilevcur,
     1     npols,npts,ixyzs,srccoefs,sigcoef_s,
     2     sigcoef_d,ntloc,tloc,rcut,ntree,trilev,polhit,
     3     polsrc,area,wts,nsrcmax,srcvals,srcpts,srcwts,
     4     sigs,sigd,nsrc,timeinfo,ier)
c
c  This subroutine appends to the source arrays, after their first nsrc
c  entries, the active nodes of patch ipatch at the level ilevcur: on
c  each subtriangle of that level that comes within rcut of one of the
c  targets tloc (drq_tri_hit), the images of the surface nodes of the
c  patch (drq_src_node).
c
c  Input arguments:
c    - ipatch: integer *8
c        the patch
c    - ilevcur: integer *8
c        level of the subtriangles (0: the patch itself)
c    - npols: integer *8
c        number of surface nodes on each patch
c    - npts: integer *8
c        number of surface nodes
c    - ixyzs: integer *8 (*)
c        ixyzs(j) is the first node of patch j
c    - srccoefs: real *8 (9,npts)
c        Koornwinder coefficients of xyz, dxyz/du, dxyz/dv on each patch
c    - sigcoef_s: real *8 (npts)
c        Koornwinder coefficients of the single layer density
c    - sigcoef_d: real *8 (npts)
c        Koornwinder coefficients of the double layer density
c    - ntloc: integer *8
c        number of targets
c    - tloc: real *8 (3,ntloc)
c        the targets of the patch
c    - rcut: real *8
c        support radius of the kernel
c    - ntree: integer *8
c        number of subtriangles (drq_tri_tree)
c    - trilev: integer *8 (ntree)
c        level of each subtriangle
c    - polhit: real *8 (npols,4,ntree)
c        Koornwinder polynomials at the vertices and the centroid of
c        each subtriangle
c    - polsrc: real *8 (npols,npols,ntree)
c        Koornwinder polynomials at the nodes of each subtriangle
c    - area: real *8
c        area of a subtriangle of level ilevcur relative to the
c        standard simplex, 4**(-ilevcur)
c    - wts: real *8 (npols)
c        weights of the surface rule on the standard simplex
c    - nsrcmax: integer *8
c        size of the source arrays
c
c  Input/output arguments:
c    - srcvals: real *8 (12,nsrcmax)
c        xyz, dxyz/du, dxyz/dv, and the unit normal at the nodes
c    - srcpts: real *8 (3,nsrcmax)
c        the nodes
c    - srcwts: real *8 (nsrcmax)
c        quadrature weights of the nodes
c    - sigs: real *8 (nsrcmax)
c        single layer density at the nodes
c    - sigd: real *8 (nsrcmax)
c        double layer density at the nodes
c    - nsrc: integer *8
c        number of nodes in the arrays, incremented
c    - timeinfo: real *8 (10)
c        timeinfo(2), (5), (6), and (7) incremented, as in l3d_loc_eval
c
c  Output arguments:
c    - ier: integer *8
c        error code: 0 on success, 12 if nsrcmax is too small
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 ipatch,ilevcur,npols,npts,ntloc,ntree
      integer *8 nsrcmax,nsrc,ier
      integer *8 ixyzs(*),trilev(ntree)
      real *8 srccoefs(9,npts),sigcoef_s(npts),sigcoef_d(npts)
      real *8 tloc(3,ntloc),rcut,area,wts(npols)
      real *8 polhit(npols,4,ntree),polsrc(npols,npols,ntree)
      real *8 srcvals(12,nsrcmax),srcpts(3,nsrcmax)
      real *8 srcwts(nsrcmax),sigs(nsrcmax),sigd(nsrcmax)
      real *8 timeinfo(10),t0,t1

      ier = 0
      t0 = drq_wtime()
      nsrc0 = nsrc
      timeinfo(7) = timeinfo(7) + 1.0d0
      do itri = 1,ntree
         if (trilev(itri).ne.ilevcur) goto 100
         call drq_tri_hit(ipatch,npols,npts,
     1      ixyzs,srccoefs,polhit(1,1,itri),
     2      polsrc(1,1,itri),ntloc,tloc,rcut,ifhit)
         if (ifhit.eq.0) goto 100
         timeinfo(5) = timeinfo(5) + 1.0d0
         do inode = 1,npols
            nsrc = nsrc + 1
            if (nsrc.gt.nsrcmax) then
               ier = 12
               return
            endif
            call drq_src_node(ipatch,npols,
     1         npts,ixyzs,srccoefs,sigcoef_s,sigcoef_d,
     2         polsrc(1,inode,itri),area,wts(inode),
     3         srcvals(1,nsrc),srcpts(1,nsrc),srcwts(nsrc),
     4         sigs(nsrc),sigd(nsrc))
         enddo
 100     continue
      enddo
      timeinfo(6) = timeinfo(6) + nsrc - nsrc0
      t1 = drq_wtime()
      timeinfo(2) = timeinfo(2) + t1-t0

      return
      end

c
c
c
      subroutine drq_src_append_q(ipatch,ilevcur,
     1     norder,npols,npts,ixyzs,srccoefs,sigcoef_s,
     2     sigcoef_d,ntloc,tloc,rcut,ntree,trilev,vertsall,
     3     polhit,polsrc,area,npolsq,uvsq,wtsq,rat1,
     4     rat2,rsc1,nsrcmax,srcvals,srcpts,srcwts,sigs,sigd,
     5     nsrc,timeinfo,ier)
c
c  This subroutine appends the active nodes of patch ipatch at the level
c  ilevcur as drq_src_append, on the rule with the npolsq nodes uvsq
c  and the weights wtsq in place of the surface rule: on each active
c  subtriangle, the images of the nodes uvsq (drq_tri_map), at which the
c  Koornwinder polynomials are evaluated here.
c
c  Input arguments:
c    - ipatch: integer *8
c        the patch
c    - ilevcur: integer *8
c        level of the subtriangles (0: the patch itself)
c    - norder: integer *8
c        order of the Koornwinder expansions on the patches
c    - npols: integer *8
c        number of surface nodes on each patch
c    - npts: integer *8
c        number of surface nodes
c    - ixyzs: integer *8 (*)
c        ixyzs(j) is the first node of patch j
c    - srccoefs: real *8 (9,npts)
c        Koornwinder coefficients of xyz, dxyz/du, dxyz/dv on each patch
c    - sigcoef_s: real *8 (npts)
c        Koornwinder coefficients of the single layer density
c    - sigcoef_d: real *8 (npts)
c        Koornwinder coefficients of the double layer density
c    - ntloc: integer *8
c        number of targets
c    - tloc: real *8 (3,ntloc)
c        the targets of the patch
c    - rcut: real *8
c        support radius of the kernel
c    - ntree: integer *8
c        number of subtriangles (drq_tri_tree)
c    - trilev: integer *8 (ntree)
c        level of each subtriangle
c    - vertsall: real *8 (2,3,ntree)
c        vertices of each subtriangle
c    - polhit: real *8 (npols,4,ntree)
c        Koornwinder polynomials at the vertices and the centroid of
c        each subtriangle
c    - polsrc: real *8 (npols,npols,ntree)
c        Koornwinder polynomials at the images of the surface nodes on
c        each subtriangle
c    - area: real *8
c        area of a subtriangle of level ilevcur relative to the
c        standard simplex, 4**(-ilevcur)
c    - npolsq: integer *8
c        number of nodes of the rule
c    - uvsq: real *8 (2,npolsq)
c        nodes of the rule on the standard simplex
c    - wtsq: real *8 (npolsq)
c        weights of the rule
c    - rat1: real *8 (2,0:norder)
c        recurrence coefficients of the Koornwinder polynomials
c        (drq_koornf_init)
c    - rat2: real *8 (3,0:norder,0:norder)
c        recurrence coefficients of the Koornwinder polynomials
c    - rsc1: real *8 (0:norder,0:norder)
c        scaling factors of the Koornwinder polynomials
c    - nsrcmax: integer *8
c        size of the source arrays
c
c  Input/output arguments:
c    - srcvals: real *8 (12,nsrcmax)
c        xyz, dxyz/du, dxyz/dv, and the unit normal at the nodes
c    - srcpts: real *8 (3,nsrcmax)
c        the nodes
c    - srcwts: real *8 (nsrcmax)
c        quadrature weights of the nodes
c    - sigs: real *8 (nsrcmax)
c        single layer density at the nodes
c    - sigd: real *8 (nsrcmax)
c        double layer density at the nodes
c    - nsrc: integer *8
c        number of nodes in the arrays, incremented
c    - timeinfo: real *8 (10)
c        timeinfo(2), (5), (6), and (7) incremented, as in l3d_loc_eval
c
c  Output arguments:
c    - ier: integer *8
c        error code: 0 on success, 12 if nsrcmax is too small
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 ipatch,ilevcur,norder,npols,npts,ntloc,ntree
      integer *8 npolsq,nsrcmax,nsrc,ier
      integer *8 ixyzs(*),trilev(ntree)
      real *8 srccoefs(9,npts),sigcoef_s(npts),sigcoef_d(npts)
      real *8 tloc(3,ntloc),rcut,area,uvsq(2,npolsq)
      real *8 wtsq(npolsq),vertsall(2,3,ntree)
      real *8 polhit(npols,4,ntree),polsrc(npols,npols,ntree)
      real *8 rat1(2,0:norder),rat2(3,0:norder,0:norder)
      real *8 rsc1(0:norder,0:norder)
      real *8 srcvals(12,nsrcmax),srcpts(3,nsrcmax)
      real *8 srcwts(nsrcmax),sigs(nsrcmax),sigd(nsrcmax)
      real *8 timeinfo(10),t0,t1,uv(2)
      real *8, allocatable :: pols(:)

      ier = 0
      t0 = drq_wtime()
      allocate(pols(npols))
      nsrc0 = nsrc
      timeinfo(7) = timeinfo(7) + 1.0d0
      do itri = 1,ntree
         if (trilev(itri).ne.ilevcur) goto 100
         call drq_tri_hit(ipatch,npols,npts,
     1      ixyzs,srccoefs,polhit(1,1,itri),
     2      polsrc(1,1,itri),ntloc,tloc,rcut,ifhit)
         if (ifhit.eq.0) goto 100
         timeinfo(5) = timeinfo(5) + 1.0d0
         do inode = 1,npolsq
            call drq_tri_map(vertsall(1,1,itri),
     1         uvsq(1,inode),uv)
            call drq_koornf_pols(uv,norder,npols,pols,rat1,rat2,
     1         rsc1)
            nsrc = nsrc + 1
            if (nsrc.gt.nsrcmax) then
               ier = 12
               goto 900
            endif
            call drq_src_node(ipatch,npols,
     1         npts,ixyzs,srccoefs,sigcoef_s,sigcoef_d,
     2         pols,area,wtsq(inode),srcvals(1,nsrc),
     3         srcpts(1,nsrc),srcwts(nsrc),sigs(nsrc),sigd(nsrc))
         enddo
  100    continue
      enddo
      timeinfo(6) = timeinfo(6) + nsrc - nsrc0

  900 continue
      if (allocated(pols)) deallocate(pols)
      t1 = drq_wtime()
      timeinfo(2) = timeinfo(2) + t1-t0

      return
      end

c
c
c
      subroutine drq_tri_hit(ipatch,npols,npts,
     1     ixyzs,srccoefs,polhit,polsrc,ntloc,tloc,rcut,
     2     ifhit)
c
c  This subroutine tests whether a subtriangle of patch ipatch comes
c  within rcut of one of the targets.  The images of its nodes, its
c  vertices, and its centroid are formed; xc is the center of their
c  bounding box and rad the largest distance of one of them from xc.
c  The subtriangle is hit if a target lies within rcut+rad of xc.
c
c  Input arguments:
c    - ipatch: integer *8
c        the patch
c    - npols: integer *8
c        number of surface nodes on each patch
c    - npts: integer *8
c        number of surface nodes
c    - ixyzs: integer *8 (*)
c        ixyzs(j) is the first node of patch j
c    - srccoefs: real *8 (9,npts)
c        Koornwinder coefficients of xyz, dxyz/du, dxyz/dv on each patch
c    - polhit: real *8 (npols,4)
c        Koornwinder polynomials at the vertices and the centroid of the
c        subtriangle
c    - polsrc: real *8 (npols,npols)
c        Koornwinder polynomials at the nodes of the subtriangle
c    - ntloc: integer *8
c        number of targets
c    - tloc: real *8 (3,ntloc)
c        the targets
c    - rcut: real *8
c        support radius of the kernel
c
c  Output arguments:
c    - ifhit: integer *8
c        1 if the subtriangle is hit, 0 otherwise
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 ipatch,npols,npts,ixyzs(*)
      integer *8 ntloc,ifhit
      real *8 srccoefs(9,npts),polhit(npols,4)
      real *8 polsrc(npols,npols)
      real *8 tloc(3,ntloc),rcut,xc(3),xmin(3),xmax(3),xv

      istart = ixyzs(ipatch)
      do m = 1,3
         xmin(m) = 1.0d300
         xmax(m) = -1.0d300
      enddo
      do inode = 1,npols
         do m = 1,3
            xv = 0.0d0
            do l = 1,npols
               xv = xv + srccoefs(m,istart+l-1)*polsrc(l,inode)
            enddo
            xmin(m) = min(xmin(m),xv)
            xmax(m) = max(xmax(m),xv)
         enddo
      enddo
      do ic = 1,4
         do m = 1,3
            xv = 0.0d0
            do l = 1,npols
               xv = xv + srccoefs(m,istart+l-1)*polhit(l,ic)
            enddo
            xmin(m) = min(xmin(m),xv)
            xmax(m) = max(xmax(m),xv)
         enddo
      enddo
      do m = 1,3
         xc(m) = 0.5d0*(xmin(m)+xmax(m))
      enddo
      rad = 0.0d0
      do inode = 1,npols
         dx = 0.0d0
         dy = 0.0d0
         dz = 0.0d0
         do l = 1,npols
            dx = dx + srccoefs(1,istart+l-1)*polsrc(l,inode)
            dy = dy + srccoefs(2,istart+l-1)*polsrc(l,inode)
            dz = dz + srccoefs(3,istart+l-1)*polsrc(l,inode)
         enddo
         dx = dx - xc(1)
         dy = dy - xc(2)
         dz = dz - xc(3)
         rad = max(rad,dsqrt(dx*dx+dy*dy+dz*dz))
      enddo
      do ic = 1,4
         dx = 0.0d0
         dy = 0.0d0
         dz = 0.0d0
         do l = 1,npols
            dx = dx + srccoefs(1,istart+l-1)*polhit(l,ic)
            dy = dy + srccoefs(2,istart+l-1)*polhit(l,ic)
            dz = dz + srccoefs(3,istart+l-1)*polhit(l,ic)
         enddo
         dx = dx - xc(1)
         dy = dy - xc(2)
         dz = dz - xc(3)
         rad = max(rad,dsqrt(dx*dx+dy*dy+dz*dz))
      enddo

      ifhit = 0
      cut = rcut + rad + 1.0d-14
      cut2 = cut*cut
      do it = 1,ntloc
         dx = tloc(1,it) - xc(1)
         dy = tloc(2,it) - xc(2)
         dz = tloc(3,it) - xc(3)
         rr = dx*dx + dy*dy + dz*dz
         if (rr.le.cut2) then
            ifhit = 1
            return
         endif
      enddo

      return
      end

c
c
c
      subroutine drq_src_node(ipatch,npols,
     1     npts,ixyzs,srccoefs,sigcoef_s,sigcoef_d,pols,
     2     area,wt,srcval,srcpt,srcwt,sigs,sigd)
c
c  This subroutine evaluates the Koornwinder expansions of patch ipatch
c  at one point, given the polynomials pols there: xyz, dxyz/du,
c  dxyz/dv, the unit normal n = dxyz/du x dxyz/dv/|dxyz/du x dxyz/dv|,
c  the quadrature weight area*wt*|dxyz/du x dxyz/dv|, and the two
c  densities.
c
c  Input arguments:
c    - ipatch: integer *8
c        the patch
c    - npols: integer *8
c        number of Koornwinder polynomials on each patch
c    - npts: integer *8
c        number of surface nodes
c    - ixyzs: integer *8 (*)
c        ixyzs(j) is the first node of patch j
c    - srccoefs: real *8 (9,npts)
c        Koornwinder coefficients of xyz, dxyz/du, dxyz/dv on each patch
c    - sigcoef_s: real *8 (npts)
c        Koornwinder coefficients of the single layer density
c    - sigcoef_d: real *8 (npts)
c        Koornwinder coefficients of the double layer density
c    - pols: real *8 (npols)
c        Koornwinder polynomials at the point
c    - area: real *8
c        Jacobian of the map from the standard simplex to the
c        subtriangle of the point
c    - wt: real *8
c        weight of the point in the rule on the standard simplex
c
c  Output arguments:
c    - srcval: real *8 (12)
c        xyz, dxyz/du, dxyz/dv, and the unit normal
c    - srcpt: real *8 (3)
c        xyz
c    - srcwt: real *8
c        quadrature weight
c    - sigs: real *8
c        single layer density
c    - sigd: real *8
c        double layer density
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 ipatch,npols,npts,ixyzs(*)
      real *8 srccoefs(9,npts),sigcoef_s(npts),sigcoef_d(npts)
      real *8 pols(npols),area,wt,srcval(12),srcpt(3),srcwt
      real *8 xu(3),xv(3),cr(3)

      istart = ixyzs(ipatch)
      do m = 1,3
         srcval(m) = 0.0d0
         xu(m) = 0.0d0
         xv(m) = 0.0d0
      enddo
      sigs = 0.0d0
      sigd = 0.0d0
      do l = 1,npols
         ipt = istart + l - 1
         polv = pols(l)
         sigs = sigs + sigcoef_s(ipt)*polv
         sigd = sigd + sigcoef_d(ipt)*polv
         srcval(1) = srcval(1) + srccoefs(1,ipt)*polv
         srcval(2) = srcval(2) + srccoefs(2,ipt)*polv
         srcval(3) = srcval(3) + srccoefs(3,ipt)*polv
         xu(1) = xu(1) + srccoefs(4,ipt)*polv
         xu(2) = xu(2) + srccoefs(5,ipt)*polv
         xu(3) = xu(3) + srccoefs(6,ipt)*polv
         xv(1) = xv(1) + srccoefs(7,ipt)*polv
         xv(2) = xv(2) + srccoefs(8,ipt)*polv
         xv(3) = xv(3) + srccoefs(9,ipt)*polv
      enddo
      cr(1) = xu(2)*xv(3) - xu(3)*xv(2)
      cr(2) = xu(3)*xv(1) - xu(1)*xv(3)
      cr(3) = xu(1)*xv(2) - xu(2)*xv(1)
      ds = dsqrt(cr(1)*cr(1)+cr(2)*cr(2)+cr(3)*cr(3))
      srcval(4) = xu(1)
      srcval(5) = xu(2)
      srcval(6) = xu(3)
      srcval(7) = xv(1)
      srcval(8) = xv(2)
      srcval(9) = xv(3)
      srcval(10) = cr(1)/ds
      srcval(11) = cr(2)/ds
      srcval(12) = cr(3)/ds
      srcpt(1) = srcval(1)
      srcpt(2) = srcval(2)
      srcpt(3) = srcval(3)
      srcwt = ds*area*wt

      return
      end

c
c
c
      subroutine l3d_loc_direct(delta,nsrc,
     1     srcvals,srcpts,srcwts,sigs,sigd,ntarg,targs,itargid,
     2     tab,nord,nint,smax,iker,slp,dlp,
     3     timeinfo,ier)
c
c  This subroutine adds at the targets a tabulated kernel with the
c  cutoff delta, summed over the given sources within smax*delta (the
c  sums of l3d_loc_eval).  Unless the option irefk is set
c  (drq_set_refker), the per-target kernel l3d_loc_targ_cpp is used if
c  it applies (tables of one interval and the orders of loc_targ_nord in
c  direct_simd.cpp, 16 to 36, with AVX2); otherwise the sources and the
c  targets are sorted into boxes of side smax*delta and summed by
c  l3d_loc_box.
c
c  Input arguments:
c    - delta: real *8
c        cutoff of the kernels
c    - nsrc: integer *8
c        number of sources
c    - srcvals: real *8 (12,nsrc)
c        sources: srcvals(1:3,j) the node and srcvals(10:12,j) the unit
c        normal
c    - srcpts: real *8 (3,nsrc)
c        the source nodes
c    - srcwts: real *8 (nsrc)
c        quadrature weights of the sources
c    - sigs: real *8 (nsrc)
c        single layer density at the sources
c    - sigd: real *8 (nsrc)
c        double layer density at the sources
c    - ntarg: integer *8
c        number of targets
c    - targs: real *8 (3,ntarg)
c        the targets
c    - itargid: integer *8 (ntarg)
c        position of each target in slp and dlp
c    - tab: real *8 (nord,nint,2)
c        tables of the kernels, as in l3d_loc_box
c    - nord: integer *8
c        order of the tables (coefficients per interval)
c    - nint: integer *8
c        number of intervals of the tables
c    - smax: real *8
c        support radius of the kernels in units of delta
c    - iker: integer *8
c        1 single layer, 2 double layer, 3 both
c
c  Input/output arguments:
c    - slp: real *8 (*)
c        single layer potential, incremented if iker is 1 or 3
c    - dlp: real *8 (*)
c        double layer potential, incremented if iker is 2 or 3
c    - timeinfo: real *8 (10)
c        timeinfo(3), the time of the binning, timeinfo(4), the time of
c        the sums, and timeinfo(8), the number of calls with sources
c        and targets, incremented
c
c  Output arguments:
c    - ier: integer *8
c        error code: 0 on success, 24 if there would be more than 2e7
c        boxes
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 nsrc,ntarg,itargid(ntarg),nord,nint,iker
      integer *8 ier
      real *8 delta,srcvals(12,nsrc),srcpts(3,nsrc)
      real *8 srcwts(nsrc),sigs(nsrc),sigd(nsrc)
      real *8 targs(3,ntarg),tab(nord,nint,2),smax
      real *8 slp(*),dlp(*),timeinfo(10),ctr(3),boxsize
      integer *8, allocatable :: ibox(:),iatadr(:),iboxt(:)
      integer *8, allocatable :: iatadrt(:),istart(:),icnt(:)
      integer *8, allocatable :: istartt(:),icntt(:)

      ier = 0
      if (nsrc.le.0 .or. ntarg.le.0) return
      timeinfo(8) = timeinfo(8) + 1.0d0
      call drq_get_refker(irefk)
      if (irefk.eq.0) then
         t0 = drq_wtime()
         call l3d_loc_targ_cpp(delta,srcvals,srcwts,
     1      sigs,sigd,nsrc,ntarg,targs,itargid,tab,nord,
     2      nint,smax,iker,slp,dlp,idone)
         t1 = drq_wtime()
         if (idone.eq.1) then
            timeinfo(4) = timeinfo(4) + t1-t0
            return
         endif
      endif
      cellsize = smax*delta
      call drq_bbox(srcpts,nsrc,targs,ntarg,
     1   cellsize,ctr,boxsize)
      nside = int(boxsize/cellsize)
      if (nside.lt.1) nside = 1
      nboxes = nside*nside*nside
      if (nboxes.gt.20000000) then
         ier = 24
         return
      endif

      allocate(ibox(nsrc),iatadr(nsrc),iboxt(ntarg),iatadrt(ntarg))
      allocate(istart(nboxes),icnt(nboxes),istartt(nboxes))
      allocate(icntt(nboxes))

      t0 = drq_wtime()
      call binsort3d(srcpts,nsrc,targs,ntarg,
     1   ctr,boxsize,nside,ibox,iatadr,istart,icnt,
     2   iboxt,iatadrt,istartt,icntt)
      t1 = drq_wtime()
      timeinfo(3) = timeinfo(3) + t1-t0

      rmax2 = cellsize*cellsize
      t0 = drq_wtime()
      call l3d_loc_box(delta,srcvals,srcwts,sigs,sigd,
     1   nsrc,ntarg,targs,itargid,rmax2,ibox,iatadr,istart,
     2   icnt,iboxt,iatadrt,istartt,icntt,nside,tab,
     3   nord,nint,smax,iker,slp,dlp)
      t1 = drq_wtime()
      timeinfo(4) = timeinfo(4) + t1-t0

      deallocate(ibox,iatadr,iboxt,iatadrt)
      deallocate(istart,icnt,istartt,icntt)
      return
      end

c
c
c
      subroutine drq_bbox(srcpts,nsrc,targs,
     1     ntarg,pad,ctr,boxsize)
c
c  This subroutine returns the cube about the points srcpts and targs
c  (nsrc >= 1): its center ctr is the center of their bounding box, and
c  its side boxsize is the largest extent of the bounding box plus
c  2*pad+1e-12.
c
c  Input arguments:
c    - srcpts: real *8 (3,nsrc)
c        the first set of points
c    - nsrc: integer *8
c        number of points of the first set
c    - targs: real *8 (3,ntarg)
c        the second set of points
c    - ntarg: integer *8
c        number of points of the second set
c    - pad: real *8
c        margin on each side
c
c  Output arguments:
c    - ctr: real *8 (3)
c        center of the cube
c    - boxsize: real *8
c        side of the cube
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 nsrc,ntarg
      real *8 srcpts(3,nsrc),targs(3,ntarg),pad,ctr(3),boxsize

      do m = 1,3
         xmin = srcpts(m,1)
         xmax = srcpts(m,1)
         do i = 2,nsrc
            xmin = min(xmin,srcpts(m,i))
            xmax = max(xmax,srcpts(m,i))
         enddo
         do i = 1,ntarg
            xmin = min(xmin,targs(m,i))
            xmax = max(xmax,targs(m,i))
         enddo
         ctr(m) = 0.5d0*(xmin+xmax)
         if (m.eq.1) then
            boxsize = xmax - xmin
         else
            boxsize = max(boxsize,xmax-xmin)
         endif
      enddo
      boxsize = boxsize + 2.0d0*pad + 1.0d-12
      if (boxsize.le.0.0d0) boxsize = 2.0d0*pad + 1.0d0

      return
      end

c
c
c
      subroutine drq_tri_tree(maxlev,norder,npols,uvs,
     1     ntreemax,ntree,trilev,vertsall,polhit,polsrc,rat1,
     2     rat2,rsc1,ier)
c
c  This subroutine divides the standard simplex dyadically down to the
c  level maxlev (drq_tri_children).  Subtriangle 1 is the simplex,
c  and the four children of each subtriangle follow in breadth-first
c  order, so that the subtriangles of level l are those numbered
c  (4**l-1)/3+1,...,(4**(l+1)-1)/3.  For each subtriangle the routine
c  stores its vertices and the Koornwinder polynomials at its vertices,
c  its centroid, and the images of the nodes uvs (drq_tri_pols).
c
c  Input arguments:
c    - maxlev: integer *8
c        deepest level
c    - norder: integer *8
c        order of the Koornwinder polynomials
c    - npols: integer *8
c        number of Koornwinder polynomials and of the nodes uvs,
c        (norder+1)*(norder+2)/2
c    - uvs: real *8 (2,npols)
c        nodes on the standard simplex
c    - ntreemax: integer *8
c        size of the arrays, at least (4**(maxlev+1)-1)/3
c    - rat1: real *8 (2,0:norder)
c        recurrence coefficients of the Koornwinder polynomials
c        (drq_koornf_init)
c    - rat2: real *8 (3,0:norder,0:norder)
c        recurrence coefficients of the Koornwinder polynomials
c    - rsc1: real *8 (0:norder,0:norder)
c        scaling factors of the Koornwinder polynomials
c
c  Output arguments:
c    - ntree: integer *8
c        number of subtriangles
c    - trilev: integer *8 (ntreemax)
c        level of each subtriangle
c    - vertsall: real *8 (2,3,ntreemax)
c        vertices of each subtriangle
c    - polhit: real *8 (npols,4,ntreemax)
c        Koornwinder polynomials at the three vertices and the centroid
c        of each subtriangle
c    - polsrc: real *8 (npols,npols,ntreemax)
c        Koornwinder polynomials at the images of the nodes uvs on each
c        subtriangle
c    - ier: integer *8
c        error code: 0 on success, 8 if ntreemax is too small
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 maxlev,norder,npols,ntreemax,ntree,ier
      integer *8 trilev(ntreemax)
      real *8 uvs(2,npols),vertsall(2,3,ntreemax)
      real *8 polhit(npols,4,ntreemax)
      real *8 polsrc(npols,npols,ntreemax)
      real *8 rat1(2,0:norder),rat2(3,0:norder,0:norder)
      real *8 rsc1(0:norder,0:norder)
      real *8 c1(2,3),c2(2,3),c3(2,3),c4(2,3)

      ier = 0
      ntree = 1
      trilev(1) = 0
      vertsall(1,1,1) = 0.0d0
      vertsall(2,1,1) = 0.0d0
      vertsall(1,2,1) = 1.0d0
      vertsall(2,2,1) = 0.0d0
      vertsall(1,3,1) = 0.0d0
      vertsall(2,3,1) = 1.0d0

      itri = 1
 100  if (itri.gt.ntree) goto 200
      ilev = trilev(itri)
      call drq_tri_pols(norder,npols,uvs,
     1   vertsall(1,1,itri),polhit(1,1,itri),
     2   polsrc(1,1,itri),rat1,rat2,rsc1)
      if (ilev.lt.maxlev) then
         if (ntree+4.gt.ntreemax) then
            ier = 8
            return
         endif
         call drq_tri_children(vertsall(1,1,itri),
     1      c1,c2,c3,c4)
         do j = 1,4
            ntree = ntree + 1
            trilev(ntree) = ilev + 1
            if (j.eq.1) then
               call drq_tri_copy(c1,vertsall(1,1,ntree))
            else if (j.eq.2) then
               call drq_tri_copy(c2,vertsall(1,1,ntree))
            else if (j.eq.3) then
               call drq_tri_copy(c3,vertsall(1,1,ntree))
            else
               call drq_tri_copy(c4,vertsall(1,1,ntree))
            endif
         enddo
      endif
      itri = itri + 1
      goto 100
 200  continue

      return
      end

c
c
c
      subroutine drq_tri_copy(vin,vout)
c
c  This subroutine copies the vertices vin(2,3) of a triangle to
c  vout(2,3).
c
c  Input arguments:
c    - vin: real *8 (2,3)
c        vertices of the triangle
c
c  Output arguments:
c    - vout: real *8 (2,3)
c        a copy of vin
c
      implicit real *8 (a-h,o-z)
      real *8 vin(2,3),vout(2,3)

      do j = 1,3
         vout(1,j) = vin(1,j)
         vout(2,j) = vin(2,j)
      enddo

      return
      end

c
c
c
      subroutine drq_tri_children(v0,v1,v2,v3,v4)
c
c  The four children v1, v2, v3, v4 of the triangle v0 in the uv plane,
c  obtained by joining the midpoints of its edges, in the order of
c  fmm3dbie's gettrichildren: v1, v2 and v3 contain the vertices 1, 2
c  and 3 of v0, and v4 is the middle triangle.
c
c  Input arguments:
c    - v0: real *8 (2,3)
c        vertices of the triangle
c
c  Output arguments:
c    - v1, v2, v3, v4: real *8 (2,3)
c        vertices of the four children
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      real *8 v0(2,3),v1(2,3),v2(2,3),v3(2,3),v4(2,3)
      real *8 vm(2,3)

      vm(1,1) = (v0(1,1) + v0(1,2))/2.0d0
      vm(2,1) = (v0(2,1) + v0(2,2))/2.0d0
      vm(1,2) = (v0(1,3) + v0(1,2))/2.0d0
      vm(2,2) = (v0(2,3) + v0(2,2))/2.0d0
      vm(1,3) = (v0(1,1) + v0(1,3))/2.0d0
      vm(2,3) = (v0(2,1) + v0(2,3))/2.0d0

      v1(1,1) = v0(1,1)
      v1(2,1) = v0(2,1)
      v1(1,2) = vm(1,1)
      v1(2,2) = vm(2,1)
      v1(1,3) = vm(1,3)
      v1(2,3) = vm(2,3)

      v2(1,1) = vm(1,1)
      v2(2,1) = vm(2,1)
      v2(1,2) = v0(1,2)
      v2(2,2) = v0(2,2)
      v2(1,3) = vm(1,2)
      v2(2,3) = vm(2,2)

      v3(1,1) = vm(1,3)
      v3(2,1) = vm(2,3)
      v3(1,2) = vm(1,2)
      v3(2,2) = vm(2,2)
      v3(1,3) = v0(1,3)
      v3(2,3) = v0(2,3)

      v4(1,1) = vm(1,2)
      v4(2,1) = vm(2,2)
      v4(1,2) = vm(1,3)
      v4(2,2) = vm(2,3)
      v4(1,3) = vm(1,1)
      v4(2,3) = vm(2,1)

      return
      end

c
c
c
      subroutine drq_tri_pols(norder,npols,uvs,verts,
     1     polhit,polsrc,rat1,rat2,rsc1)
c
c  This subroutine evaluates the Koornwinder polynomials at the three
c  vertices and the centroid of the subtriangle with the vertices verts,
c  and at the images of the nodes uvs on it (drq_tri_map).
c
c  Input arguments:
c    - norder: integer *8
c        order of the Koornwinder polynomials
c    - npols: integer *8
c        number of Koornwinder polynomials and of the nodes uvs
c    - uvs: real *8 (2,npols)
c        nodes on the standard simplex
c    - verts: real *8 (2,3)
c        vertices of the subtriangle
c    - rat1: real *8 (2,0:norder)
c        recurrence coefficients of the Koornwinder polynomials
c        (drq_koornf_init)
c    - rat2: real *8 (3,0:norder,0:norder)
c        recurrence coefficients of the Koornwinder polynomials
c    - rsc1: real *8 (0:norder,0:norder)
c        scaling factors of the Koornwinder polynomials
c
c  Output arguments:
c    - polhit: real *8 (npols,4)
c        Koornwinder polynomials at the vertices and the centroid
c    - polsrc: real *8 (npols,npols)
c        Koornwinder polynomials at the images of the nodes
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 norder,npols
      real *8 uvs(2,npols),verts(2,3),polhit(npols,4)
      real *8 polsrc(npols,npols)
      real *8 rat1(2,0:norder),rat2(3,0:norder,0:norder)
      real *8 rsc1(0:norder,0:norder)
      real *8 uv(2)

      do ic = 1,3
         uv(1) = verts(1,ic)
         uv(2) = verts(2,ic)
         call drq_koornf_pols(uv,norder,npols,polhit(1,ic),
     1      rat1,rat2,rsc1)
      enddo
      uv(1) = (verts(1,1)+verts(1,2)+verts(1,3))/3.0d0
      uv(2) = (verts(2,1)+verts(2,2)+verts(2,3))/3.0d0
      call drq_koornf_pols(uv,norder,npols,polhit(1,4),
     1   rat1,rat2,rsc1)

      do inode = 1,npols
         call drq_tri_map(verts,uvs(1,inode),uv)
         call drq_koornf_pols(uv,norder,npols,polsrc(1,inode),
     1      rat1,rat2,rsc1)
      enddo

      return
      end

c
c
c
      subroutine drq_vals_to_coefs(norder,npatches,npts,
     1     ixyzs,vals,coefs,ier)
c
c  This subroutine converts the values of a function at the surface
c  nodes, the Vioreanu-Rokhlin nodes of order norder on every patch, to
c  the coefficients of its Koornwinder expansions
c  (drq_koorn_vals2coefs).
c
c  Input arguments:
c    - norder: integer *8
c        order of the Koornwinder expansions on the patches
c    - npatches: integer *8
c        number of patches
c    - npts: integer *8
c        number of surface nodes, npatches*(norder+1)*(norder+2)/2
c    - ixyzs: integer *8 (npatches+1)
c        ixyzs(j) is the first node of patch j
c    - vals: real *8 (npts)
c        values at the surface nodes
c
c  Output arguments:
c    - coefs: real *8 (npts)
c        Koornwinder coefficients on each patch
c    - ier: integer *8
c        error code: 0 on success, 4 if npts is wrong
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 norder,npatches,npts,ixyzs(npatches+1),ier
      real *8 vals(npts),coefs(npts)
      real *8, allocatable :: uvs(:,:),umat(:,:)

      ier = 0
      npols = (norder+1)*(norder+2)/2
      if (npts.ne.npatches*npols) then
         ier = 4
         return
      endif
      allocate(uvs(2,npols),umat(npols,npols))
      call drq_vr_nodes(norder,npols,uvs)
      call drq_koorn_vals2coefs(norder,npols,uvs,umat)

      do ipatch = 1,npatches
         istart = ixyzs(ipatch)
         do k = 1,npols
            coefs(istart+k-1) = 0.0d0
            do j = 1,npols
               coefs(istart+k-1) = coefs(istart+k-1)
     1            + umat(k,j)*vals(istart+j-1)
            enddo
         enddo
      enddo

      deallocate(uvs,umat)
      return
      end

c
c
c
      subroutine drq_tri_map(verts,uvin,uvout)
c
c  This subroutine maps the point uvin of the standard simplex to the
c  subtriangle with the vertices verts,
c  uvout = verts(:,1) + (uvin(1)*(verts(1,2)-verts(1,1)),
c                        uvin(2)*(verts(2,3)-verts(2,1))).
c  This is the affine map onto the subtriangle only if its first two
c  vertices differ in u alone and its first and third vertices in v
c  alone, as for the dyadic subtriangles of drq_tri_tree; it is wrong
c  for a general triangle.
c
c  Input arguments:
c    - verts: real *8 (2,3)
c        vertices of the subtriangle
c    - uvin: real *8 (2)
c        point of the standard simplex
c
c  Output arguments:
c    - uvout: real *8 (2)
c        its image on the subtriangle
c
      implicit real *8 (a-h,o-z)
      real *8 verts(2,3),uvin(2),uvout(2)

      dx = verts(1,2) - verts(1,1)
      dy = verts(2,3) - verts(2,1)
      uvout(1) = verts(1,1) + dx*uvin(1)
      uvout(2) = verts(2,1) + dy*uvin(2)

      return
      end

c
c
c
      subroutine drq_tri_rule_mem(norder,nquad,ier)
c
c  This subroutine returns the number of nodes of the rule of order
c  norder (node order norder+1) on the standard simplex: the
c  Vioreanu-Rokhlin rule, with (norder+1)*(norder+2)/2 nodes, for
c  norder <= 20, and the variant of Stroud's conical product rule of
c  drq_tri_rule, with (norder+1)**2 nodes, above.
c
c  Input arguments:
c    - norder: integer *8
c        order of the rule
c
c  Output arguments:
c    - nquad: integer *8
c        number of nodes
c    - ier: integer *8
c        error code: 0 on success, 4 if norder < 0, 8 if norder is too
c        large for nquad
c
      implicit none
      integer *8 norder,nquad,ier,p

      ier = 0
      nquad = 0
      if (norder.lt.0) then
         ier = 4
         return
      endif
      if (norder.le.20) then
         nquad = (norder+1)*(norder+2)/2
      else
         if (norder.ge.int(dsqrt(dble(huge(nquad))),8)-1) then
            ier = 8
            return
         endif
         p = norder+1
         nquad = p*p
      endif

      return
      end

c
c
c
      subroutine drq_tri_rule(norder,nquad,
     1   uvs,wts,ier)
c
c  This subroutine returns the nodes and weights of the rule of order
c  norder (node order norder+1) on the standard simplex.  For
c  norder <= 20 it is the Vioreanu-Rokhlin rule.  Above, it is a variant
c  of Stroud's conical product rule: the p-point Gauss-Legendre rules in
c  x and in y on [0,1], p = norder+1, mapped to the simplex by the Duffy
c  transformation u = x, v = (1-x)*y, with the Jacobian 1-x in the
c  weights.  These nodes serve as quadrature nodes only; the geometry
c  and the densities are interpolated to them from their Koornwinder
c  expansions.
c
c  Input arguments:
c    - norder: integer *8
c        order of the rule
c    - nquad: integer *8
c        number of nodes (drq_tri_rule_mem)
c
c  Output arguments:
c    - uvs: real *8 (2,nquad)
c        the nodes
c    - wts: real *8 (nquad)
c        the weights, which sum to 1/2, the area of the simplex
c    - ier: integer *8
c        error code: 0 on success, 12 if nquad is wrong, or the code of
c        drq_tri_rule_mem
c
      implicit none
      integer *8 norder,nquad,ier,nexpected,p,i,j,k
      real *8 uvs(2,nquad),wts(nquad),x,y
      real *8 umat(1),vmat(1)
      real *8, allocatable :: xs(:),ws(:)

      call drq_tri_rule_mem(norder,nexpected,ier)
      if (ier.ne.0) return
      if (nquad.ne.nexpected) then
         ier = 12
         return
      endif
      if (norder.le.20) then
         call drq_vr_nodes_wts(norder,nquad,uvs,wts)
         return
      endif

      p = norder+1
      allocate(xs(p),ws(p))
      call drq_legeexps(1,int(p),xs,umat,vmat,ws)
      k = 0
      do i = 1,p
         x = 0.5d0*(xs(i)+1.0d0)
         do j = 1,p
            y = 0.5d0*(xs(j)+1.0d0)
            k = k+1
            uvs(1,k) = x
            uvs(2,k) = (1.0d0-x)*y
            wts(k) = 0.25d0*ws(i)*ws(j)*(1.0d0-x)
         enddo
      enddo
      deallocate(xs,ws)

      return
      end

c
c
c
      subroutine drq_oversample(norder,npatches,
     1   npts,ixyzs,srccoefs,sigcoef,norderq,nptsq,srcvalsq,
     2   qwtsq,densityq,ier)
c
c  This subroutine evaluates the geometry and one density at the nodes
c  of the rule of order norderq (drq_tri_rule) on every patch, from
c  their Koornwinder expansions: xyz, dxyz/du, dxyz/dv, the unit normal,
c  the quadrature weight, and the density.  The nodes of patch j are
c  those numbered (j-1)*nquad+1,...,j*nquad, with nquad from
c  drq_tri_rule_mem.
c
c  Input arguments:
c    - norder: integer *8
c        order of the Koornwinder expansions on the patches
c    - npatches: integer *8
c        number of patches
c    - npts: integer *8
c        number of surface nodes, npatches*(norder+1)*(norder+2)/2
c    - ixyzs: integer *8 (npatches+1)
c        ixyzs(j) is the first node of patch j
c    - srccoefs: real *8 (9,npts)
c        Koornwinder coefficients of xyz, dxyz/du, dxyz/dv on each patch
c    - sigcoef: real *8 (npts)
c        Koornwinder coefficients of the density
c    - norderq: integer *8
c        order of the rule
c    - nptsq: integer *8
c        number of nodes, npatches*nquad
c
c  Output arguments:
c    - srcvalsq: real *8 (12,nptsq)
c        xyz, dxyz/du, dxyz/dv, and the unit normal at the nodes
c    - qwtsq: real *8 (nptsq)
c        quadrature weights of the nodes
c    - densityq: real *8 (nptsq)
c        the density at the nodes
c    - ier: integer *8
c        error code: 0 on success, 4 if norder is not in 0..20 or
c        ixyzs(npatches+1)-1 /= npts, 8 if npatches*nquad is too large,
c        12 if nptsq /= npatches*nquad, or the code of drq_tri_rule_mem
c
      implicit none
      integer *8 norder,npatches,npts,norderq,nptsq,ier
      integer *8 ixyzs(npatches+1),npols,nquad,ipatch,inode,k
      real *8 srccoefs(9,npts),sigcoef(npts)
      real *8 srcvalsq(12,nptsq),qwtsq(nptsq),densityq(nptsq)
      real *8 srcpt(3),dummy
      real *8, allocatable :: uvs(:,:),wts(:),pols(:,:)
      real *8, allocatable :: rat1(:,:),rat2(:,:,:),rsc1(:,:)

      ier = 0
      npols = (norder+1)*(norder+2)/2
      if (norder.lt.0 .or. norder.gt.20 .or.
     1   ixyzs(npatches+1)-1.ne.npts) then
         ier = 4
         return
      endif
      call drq_tri_rule_mem(norderq,nquad,ier)
      if (ier.ne.0) return
      if (npatches.gt.huge(nptsq)/nquad) then
         ier = 8
         return
      endif
      if (nptsq.ne.npatches*nquad) then
         ier = 12
         return
      endif
      allocate(uvs(2,nquad),wts(nquad),pols(npols,nquad))
      allocate(rat1(2,0:norder),rat2(3,0:norder,0:norder))
      allocate(rsc1(0:norder,0:norder))
      call drq_tri_rule(norderq,nquad,uvs,wts,ier)
      if (ier.ne.0) goto 900
      call drq_koornf_init(norder,rat1,rat2,rsc1)
      do inode = 1,nquad
         call drq_koornf_pols(uvs(1,inode),norder,npols,
     1      pols(1,inode),rat1,rat2,rsc1)
      enddo
      k = 0
      do ipatch = 1,npatches
         do inode = 1,nquad
            k = k+1
            call drq_src_node(ipatch,npols,npts,
     1         ixyzs,srccoefs,sigcoef,sigcoef,pols(1,inode),
     2         1.0d0,wts(inode),srcvalsq(1,k),srcpt,qwtsq(k),
     3         densityq(k),dummy)
         enddo
      enddo

 900  continue
      deallocate(uvs,wts,pols,rat1,rat2,rsc1)
      return
      end
