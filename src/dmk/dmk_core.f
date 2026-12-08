c
c  This file contains the modified DMK that evaluates S^sm, the part of
c  the mollified part S^moll = S^sm + S^diff with the cutoffs of the
c  sources.  Each source carries a cutoff delta0/2**k, and its kernel
c  is split down to this cutoff: the tree is refined until the source
c  lies in a box whose side is its cutoff (its terminal box), and the
c  outgoing plane waves of a box are formed only from the sources whose
c  terminal boxes are finer.  The plane waves thus carry the whole
c  mollified kernel Phi(r/delta)/r of each source, and DMK does no
c  direct sum.  The uniform version is the adaptive one with every k
c  zero.  The local expansions are evaluated at the targets of each
c  leaf; more than sv_nbatch targets are evaluated in batches with the
c  saved source phase.
c
c  Routines in this file:
c    - l3d_dmk_adaptive: mollified potentials on surface data, with a
c        cutoff for each source
c    - l3d_dmk_adaptive_pts: mollified potentials of charges and
c        dipoles at points, with a cutoff for each source
c    - l3d_dmk_uniform_pts: the same with one cutoff for every source
c    - l3d_dmk_eval_batch: evaluation of a batch of targets with the
c        saved source phase
c    - l3d_dmk_free_saved: release of the saved source phase
c    - l3d_dmk_set_batch: largest number of targets evaluated with one
c        tree
c    - l3d_dmk_main: the passes of DMK on a given tree
c    - l3d_dmk_src2proxy: proxy charges of the sources of a box
c    - l3d_dmk_listpw: boxes whose plane waves each box receives
c    - l3d_dmk_src_sort: sorting of the sources by terminal box
c    - l3d_dmk_src_box: terminal box of one source
c    - l3d_dmk_tree_build: tree of the sources
c    - l3d_dmk_tree_to_i4: default-integer copy of the tree
c    - l3d_dmk_order_eps: tolerance for the tables of orders
c    - l3d_dmk_orders: plane-wave and polynomial orders
c    - pdmk_mpalloc: addresses of the plane-wave expansions
c    - pdmk_coefspalloc: addresses of the proxy charges and local
c        expansions
c    - l3d_dmk_save_tree (module l3d_dmk_saved): moves the tree of the
c        sources into the module
c
c  pdmk_mpalloc and pdmk_coefspalloc are modified from DMK's
c  src/pdmk/pdmk4.f.
c
c  The module l3d_dmk_saved keeps the source phase between
c  l3d_dmk_adaptive_pts and l3d_dmk_eval_batch.
c
      module l3d_dmk_saved
c
c  The source phase of DMK, kept for the evaluation of targets in
c  batches: the tree of the sources with neighbor completion, as
c  default-integer arrays for the DMK routines (sv_itree, ...) and as
c  integer *8 arrays for sorting the targets (sv_itree8, ...); the
c  proxy charges and local expansions sv_coefsp with their addresses
c  sv_lpaddr; and, for every box, the box sv_iboxloc whose local
c  expansion its targets use.  l3d_dmk_adaptive_pts sets it and
c  l3d_dmk_eval_batch reads it.  sv_nbatch is the largest number of
c  targets evaluated with one tree of sources and targets, sv_tolev the
c  truncation tolerance of the local expansions (l3d_dmk_leaf_eval),
c  and sv_ifold = 1 folds the dipoles into the proxy charges
c  (l3d_dmk_main).
c
      implicit none
      integer, allocatable :: sv_itree(:)
      integer, allocatable :: sv_iboxloc(:)
      integer sv_iptr(8),sv_nboxes,sv_nlevels,sv_ltree
      integer *8, allocatable :: sv_itree8(:),sv_lpaddr(:,:)
      integer *8 sv_iptr8(8),sv_ltree8,sv_nboxes8,sv_nlevel8
      real *8, allocatable :: sv_centers(:,:),sv_boxsize(:)
      real *8, allocatable :: sv_center8(:,:),sv_bsize8(:)
      real *8, allocatable :: sv_coefsp(:)
      integer sv_nd,sv_ndeval,sv_norder
      real *8 sv_tolev
      integer *8 :: sv_nbatch = 2000000
      integer :: sv_ifold = 1

      contains

      subroutine l3d_dmk_save_tree(nd,nboxes,nlevels,ltree,iptr,
     1   nboxes8,nlevels8,ltree8,iptr8,itree,centers,boxsize,itree8,
     2   centers8,boxsize8)
c
c  Move the tree of the sources into the module: the allocatable
c  arrays are moved (and are deallocated on return), the sizes and
c  pointers are copied.  l3d_dmk_main has already moved the proxy
c  charges and local expansions.
c
c  Input arguments:
c    - nd: integer
c        number of densities
c    - nboxes, nlevels, ltree: integer
c        number of boxes, number of levels, and length of itree
c    - iptr: integer (8)
c        pointers into itree
c    - nboxes8, nlevels8, ltree8: integer *8
c        the same for itree8
c    - iptr8: integer *8 (8)
c        pointers into itree8
c
c  Input/output arguments (moved into the module, deallocated on
c  return):
c    - itree: integer, allocatable (ltree)
c        the tree with default integers, for the DMK routines
c    - centers: real *8, allocatable (3,nboxes)
c        centers of the boxes
c    - boxsize: real *8, allocatable (0:nlevels)
c        side of the boxes of each level
c    - itree8, centers8, boxsize8: as above, for the tree with
c        integer *8 indices
c
      integer nd
      integer nboxes,nlevels,ltree,iptr(8)
      integer *8 nboxes8,nlevels8,ltree8,iptr8(8)
      integer, allocatable :: itree(:)
      integer *8, allocatable :: itree8(:)
      real *8, allocatable :: centers(:,:),boxsize(:)
      real *8, allocatable :: centers8(:,:),boxsize8(:)
      call move_alloc(itree,sv_itree)
      call move_alloc(centers,sv_centers)
      call move_alloc(boxsize,sv_boxsize)
      call move_alloc(itree8,sv_itree8)
      call move_alloc(centers8,sv_center8)
      call move_alloc(boxsize8,sv_bsize8)
      sv_iptr = iptr
      sv_iptr8 = iptr8
      sv_nboxes = nboxes
      sv_nlevels = nlevels
      sv_ltree = ltree
      sv_nboxes8 = nboxes8
      sv_nlevel8 = nlevels8
      sv_ltree8 = ltree8
      sv_nd = nd
      end subroutine l3d_dmk_save_tree

      end module l3d_dmk_saved
c
c
c
      subroutine l3d_dmk_adaptive(delta0,ksrc,eps,ntarg,
     1     targs,itargid,npot,nsrc,srcvals,srcwts,slpden,dlpden,
     2     iker,pot,timeinfo,ier)
c
c  Add to pot the mollified potentials, without the factor 1/(4 pi),
c  at the targets, where source j has the cutoff
c  delta_j = delta0/2**ksrc(j):
c
c    pot(itargid(i)) += sum_j srcwts(j) [ slpden(j) Phi(r/delta_j)/r
c         - dlpden(j) n_j.(x_i-y_j) Theta(r/delta_j)/r**3 ],
c
c  with x_i = targs(:,i), y_j = srcvals(1:3,j), n_j = srcvals(10:12,j),
c  r = |x_i-y_j|, Phi the antiderivative of the prolate window phi, and
c  Theta(t) = Phi(t) - t phi(t).  The second term is minus the
c  derivative of the first along n_j at y_j.  The root box is the
c  smallest box of side delta0*2**L that holds the sources and targets
c  with a small margin, so that source j terminates in a box of level
c  L+ksrc(j) and side
c  delta_j.  Targets with itargid(i) outside 1..npot are skipped.
c  Requires the prolate window.
c
c  Input arguments:
c    - delta0: real *8
c        cutoff of the sources with ksrc = 0
c    - ksrc: integer *8 (nsrc)
c        level of each source, at least 0
c    - eps: real *8
c        requested accuracy, at least 1e-14
c    - ntarg: integer *8
c        number of targets
c    - targs: real *8 (3,ntarg)
c        the targets
c    - itargid: integer *8 (ntarg)
c        index in pot of each target
c    - npot: integer *8
c        length of pot
c    - nsrc: integer *8
c        number of sources
c    - srcvals: real *8 (12,nsrc)
c        the sources in rows 1:3 and their unit normals in rows 10:12
c    - srcwts: real *8 (nsrc)
c        quadrature weights of the sources
c    - slpden: real *8 (nsrc)
c        single layer density
c    - dlpden: real *8 (nsrc)
c        double layer density
c    - iker: integer *8
c        1 for the single layer potential, 2 for the double layer
c        potential, 3 for both
c
c  Input/output arguments:
c    - pot: real *8 (npot)
c        incremented by the potentials at the targets
c
c  Output arguments:
c    - timeinfo: real *8 (10)
c        times of the steps of DMK (see l3d_dmk_adaptive_pts)
c    - ier: integer *8
c        error code: 0 on success, 4 if delta0 <= 0 or eps <= 0, 8 if
c        iker is not 1, 2 or 3, 12 if ntarg or nsrc is 2**31 or more,
c        16 if the window is not the prolate window, 18 if
c        eps < 1e-14, 20 if some ksrc(j) < 0, other values from
c        l3d_dmk_adaptive_pts
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 ntarg,npot,nsrc,iker,ier
      integer *8 ksrc(nsrc),itargid(ntarg)
      real *8 delta0,eps,targs(3,ntarg),srcvals(12,nsrc)
      real *8 srcwts(nsrc),slpden(nsrc),dlpden(nsrc)
      real *8 pot(npot),timeinfo(10)
      real *8, allocatable :: sources(:,:),targ(:,:)
      real *8, allocatable :: charge(:,:),dipstr(:,:),rnormal(:,:)
      real *8, allocatable :: pottarg(:,:)
      integer, allocatable :: ksrc4(:)
      real *8 rpars(10),cen0(3),bmin(3),bmax(3)
      real *8 span,bs0,margin
      integer nd4,dim4,ikernel4,ns4,nt4,nbase4
      integer ifcharge4,ifdipole4,ier4

      ier = 0
      do i = 1,10
         timeinfo(i) = 0.0d0
      enddo
      if (delta0.le.0.0d0 .or. eps.le.0.0d0) then
         ier = 4
         return
      endif
c     the plane-wave tables are validated down to eps = 1e-14
      if (eps.lt.1.0d-14) then
         ier = 18
         return
      endif
      if (iker.lt.1 .or. iker.gt.3) then
         ier = 8
         return
      endif
      if (ntarg.gt.2147483647_8 .or. nsrc.gt.2147483647_8) then
         ier = 12
         return
      endif

      call drq_get_window(iwindow)
      if (iwindow.ne.2) then
         ier = 16
         return
      endif

      do k = 1,3
         bmin(k) = 1.0d300
         bmax(k) = -1.0d300
      enddo
      do j = 1,nsrc
         if (ksrc(j).lt.0) then
            ier = 20
            return
         endif
         do k = 1,3
            bmin(k) = min(bmin(k),srcvals(k,j))
            bmax(k) = max(bmax(k),srcvals(k,j))
         enddo
      enddo

      do i = 1,ntarg
         do k = 1,3
            bmin(k) = min(bmin(k),targs(k,i))
            bmax(k) = max(bmax(k),targs(k,i))
         enddo
      enddo

      span = 0.0d0
      do k = 1,3
         span = max(span,bmax(k)-bmin(k))
      enddo
      margin = max(1.0d-10*max(1.0d0,span),1.0d-8*delta0)
      span = span + 2.0d0*margin
      bs0 = delta0
      nbase4 = 0
 1000 continue
      if (bs0.le.span) then
         bs0 = 2.0d0*bs0
         nbase4 = nbase4 + 1
         goto 1000
      endif
      do k = 1,3
         cen0(k) = 0.5d0*(bmin(k)+bmax(k))
      enddo

      ns4 = int(nsrc)
      nt4 = int(ntarg)
      allocate(sources(3,nsrc),targ(3,ntarg))
      allocate(charge(1,max(1_8,nsrc)),dipstr(1,max(1_8,nsrc)))
      allocate(rnormal(3,max(1_8,nsrc)),pottarg(1,ntarg))
      allocate(ksrc4(nsrc))

c     charges w*slpden; dipoles -w*dlpden along the normals give -D
      do j = 1,nsrc
         ksrc4(j) = int(ksrc(j))
         do k = 1,3
            sources(k,j) = srcvals(k,j)
            rnormal(k,j) = srcvals(9+k,j)
         enddo
         if (iker.ne.2) then
            charge(1,j) = slpden(j)*srcwts(j)
         else
            charge(1,j) = 0.0d0
         endif
         if (iker.ne.1) then
            dipstr(1,j) = -dlpden(j)*srcwts(j)
         else
            dipstr(1,j) = 0.0d0
         endif
      enddo
      do it = 1,ntarg
         do k = 1,3
            targ(k,it) = targs(k,it)
         enddo
         pottarg(1,it) = 0.0d0
      enddo

      nd4 = 1
      dim4 = 3
      ikernel4 = 1
      ifcharge4 = 0
      if (iker.ne.2) ifcharge4 = 1
      ifdipole4 = 0
      if (iker.ne.1) ifdipole4 = 1
      do i = 1,10
         rpars(i) = 0.0d0
      enddo

      call l3d_dmk_adaptive_pts(nd4,dim4,eps,ikernel4,
     1   rpars,ns4,sources,ifcharge4,charge,ifdipole4,rnormal,
     2   dipstr,ksrc4,nt4,targ,cen0,bs0,nbase4,pottarg,
     3   timeinfo,ier4)
      if (ier4.ne.0) then
         ier = ier4
         goto 900
      endif

      do it = 1,ntarg
         i = itargid(it)
         if (i.ge.1 .and. i.le.npot) pot(i) = pot(i) + pottarg(1,it)
      enddo

 900  continue
      deallocate(sources,targ,charge,dipstr,rnormal,pottarg,ksrc4)
      return
      end
c
c
c
      subroutine l3d_dmk_adaptive_pts(nd,dim,eps,ikernel,
     1    rpars,ns,sources,ifcharge,charge,ifdipole,rnormal,dipstr,
     2    ksrc,nt,targ,cen0,bs0,nbase,pottarg,timeinfo,ier)
c
c  Mollified potentials of charges and dipoles at points, where source
c  j has the cutoff delta_j = bs0/2**(nbase+ksrc(j)), the side of its
c  terminal box:
c
c    pottarg(:,i) = sum_j [ charge(:,j) Phi(r/delta_j)/r
c         + dipstr(:,j) rnormal(:,j).(x_i-y_j) Theta(r/delta_j)/r**3 ],
c
c  with x_i = targ(:,i), y_j = sources(:,j), r = |x_i-y_j|, and Phi and
c  Theta as in l3d_dmk_adaptive.  The routine builds the tree of the
c  sources, sorts each source into its terminal box, and calls
c  l3d_dmk_main.  With more than sv_nbatch targets, the tree holds the
c  sources only, with neighbor completion, and the targets are
c  evaluated afterwards in batches.
c
c  Input arguments:
c    - nd: integer
c        number of densities
c    - dim: integer
c        dimension of the space; must be 3
c    - eps: real *8
c        requested accuracy, at least 1e-14
c    - ikernel: integer
c        kernel type; must be 1 (Laplace)
c    - rpars: real *8 (*)
c        kernel parameters (not used)
c    - ns: integer
c        number of sources
c    - sources: real *8 (dim,ns)
c        the sources
c    - ifcharge: integer
c        1 if the sources have charges
c    - charge: real *8 (nd,*)
c        the charges
c    - ifdipole: integer
c        1 if the sources have dipoles
c    - rnormal: real *8 (dim,ns)
c        the dipole directions
c    - dipstr: real *8 (nd,*)
c        the dipole strengths
c    - ksrc: integer (ns)
c        level of each source below nbase, at least 0
c    - nt: integer
c        number of targets
c    - targ: real *8 (dim,nt)
c        the targets
c    - cen0: real *8 (dim)
c        center of the root box, which holds the sources and targets
c    - bs0: real *8
c        side of the root box
c    - nbase: integer
c        level of the sources with ksrc = 0
c
c  Output arguments:
c    - pottarg: real *8 (nd,nt)
c        the potentials at the targets
c    - timeinfo: real *8 (10)
c        times of the precomputation (1), the upward pass (2), the
c        outgoing plane waves (3), the incoming plane waves and local
c        expansions (4), the downward pass (5), and the evaluation at
c        the targets (6); the other entries are zero
c    - ier: integer
c        error code: 0 on success, 24 if dim is not 3 or ikernel is
c        not 1, 28 if some ksrc(j) < 0, 91 if the tree does not fit
c        after seven enlargements of its storage, 92 if the tree has
c        too many boxes for default integers (39*nboxes +
c        2*(nlevels+1) >= 2**31), 96-98 from l3d_dmk_src_sort, and the
c        errors of l3d_dmk_main
c
      use l3d_dmk_saved
      implicit none
      integer nd,dim,ikernel,ns,nt,nbase
      integer ifcharge,ifdipole,ier,ksrc(ns)
      real *8 eps,rpars(*),sources(dim,ns),targ(dim,nt)
      real *8 charge(nd,*),dipstr(nd,*),rnormal(dim,ns)
      real *8 cen0(dim),bs0,pottarg(nd,nt),timeinfo(10)

      integer i,k,ind,id,nbtry,maxk,maxlev
      integer nlevels,nboxes,ltree,nbmax
      integer iptr(8)
      integer, allocatable :: itree(:),itermse(:,:),itermidx(:)
      integer, allocatable :: itarg(:),itargse(:,:)
      integer *8 iptr8(8),ltree8,nlevels8,nboxes8
      integer *8, allocatable :: itree8(:),itarg8(:),itargse8(:,:)
      integer *8 ier8
      real *8, allocatable :: centers(:,:),boxsize(:)
      real *8, allocatable :: centers8(:,:),boxsize8(:)
      real *8, allocatable :: targetsort(:,:),ctargsort(:,:)
      real *8, allocatable :: potsort(:,:)
      real *8, allocatable :: sourceterm(:,:),densterm(:,:)
      integer ndform,ipos,isrc
      integer isplit,ntt,i0,nbt
      real *8 tinfo(10),tbatch

      ier = 0
      do i = 1,10
         timeinfo(i) = 0.0d0
      enddo
      do i = 1,nt
         do ind = 1,nd
            pottarg(ind,i) = 0.0d0
         enddo
      enddo
      if (ifcharge.eq.0 .and. ifdipole.eq.0) return
      if (dim.ne.3 .or. ikernel.ne.1) then
         ier = 24
         return
      endif

      maxk = 0
      do i = 1,ns
         if (ksrc(i).lt.0) then
            ier = 28
            return
         endif
         maxk = max(maxk,ksrc(i))
      enddo
      maxlev = nbase + maxk

c     with more than sv_nbatch targets, the tree holds the sources only
      isplit = 0
      if (int(nt,8).gt.sv_nbatch) isplit = 1
      ntt = nt
      if (isplit.eq.1) ntt = 0
      nbmax = max(100000,2*ns+1000)

      do nbtry = 1,8
         ltree8 = 2*(maxlev+1) + 39_8*int(nbmax,8)
         allocate(itree8(ltree8),centers8(3,nbmax))
         allocate(boxsize8(0:maxlev))
         call l3d_dmk_tree_build(ns,sources,ksrc,nbase,
     1      ntt,targ,isplit,cen0,bs0,maxlev,nbmax,ltree8,itree8,iptr8,
     2      centers8,boxsize8,nlevels8,nboxes8,ier8)
         if (ier8.eq.0) goto 1100
         deallocate(itree8,centers8,boxsize8)
         if (ier8.ne.91) then
            ier = int(ier8)
            return
         endif
         nbmax = 2*nbmax
      enddo
      ier = 91
      return

 1100 continue
c     the default-integer tree has 39*nboxes + 2*(nlevels+1) entries
      if (39_8*nboxes8 + 2_8*(nlevels8+1).gt.2147483647_8) then
         ier = 92
         goto 990
      endif
      nboxes = int(nboxes8)
      nlevels = int(nlevels8)
      ltree = 2*(nlevels+1) + 39*nboxes

      allocate(itree(ltree),centers(3,nboxes),boxsize(0:nlevels))
      call l3d_dmk_tree_to_i4(nlevels,nboxes,
     1   ltree8,itree8,iptr8,centers8,boxsize8,ltree,itree,
     2   iptr,centers,boxsize)

      allocate(itarg8(max(1,ntt)),itargse8(2,nboxes))
      if (ntt.gt.0) then
         call drq_pts_tree_sort(int(ntt,8),targ,itree8,ltree8,
     1      nboxes8,nlevels8,iptr8,centers8,itarg8,itargse8)
      else
         do i = 1,nboxes
            itargse8(1,i) = 1
            itargse8(2,i) = 0
         enddo
      endif

      allocate(itarg(max(1,ntt)),itargse(2,nboxes))
      allocate(targetsort(dim,max(1,ntt)),ctargsort(max(1,ntt),dim))
      allocate(potsort(nd,max(1,ntt)))
      do i = 1,ntt
         itarg(i) = int(itarg8(i))
      enddo
      do i = 1,nboxes
         itargse(1,i) = int(itargse8(1,i))
         itargse(2,i) = int(itargse8(2,i))
      enddo
      do i = 1,ntt
         isrc = itarg(i)
         do k = 1,dim
            targetsort(k,i) = targ(k,isrc)
            ctargsort(i,k) = targetsort(k,i)
         enddo
         do ind = 1,nd
            potsort(ind,i) = 0.0d0
         enddo
      enddo

      allocate(itermse(2,nboxes),itermidx(ns))
      call l3d_dmk_src_sort(ns,sources,ksrc,nbase,
     1   nlevels,nboxes,ltree,itree,iptr,centers,itermse,
     2   itermidx,ier)
      if (ier.ne.0) goto 990

c     the sources and their densities in the order of the terminal boxes
      ndform = 0
      if (ifcharge.eq.1) ndform = ndform + nd
      if (ifdipole.eq.1) ndform = ndform + nd*dim
      allocate(sourceterm(dim,ns),densterm(ndform,ns))
      do ipos = 1,ns
         isrc = itermidx(ipos)
         do k = 1,dim
            sourceterm(k,ipos) = sources(k,isrc)
         enddo
         id = 0
         if (ifcharge.eq.1) then
            do ind = 1,nd
               id = id + 1
               densterm(id,ipos) = charge(ind,isrc)
            enddo
         endif
         if (ifdipole.eq.1) then
            do k = 1,dim
               do ind = 1,nd
                  id = id + 1
                  densterm(id,ipos) =
     1               dipstr(ind,isrc)*rnormal(k,isrc)
               enddo
            enddo
         endif
      enddo

      call l3d_dmk_main(nd,dim,eps,ikernel,rpars,
     1   ifcharge,ifdipole,ns,sourceterm,densterm,
     2   ntt,targetsort,ctargsort,nboxes,nlevels,ltree,itree,
     3   iptr,centers,boxsize,itermse,itargse,1,potsort,
     4   isplit,isplit,tinfo,ier)
      if (ier.ne.0) goto 990

      do i = 1,7
         timeinfo(i) = tinfo(i)
      enddo

      do i = 1,ntt
         isrc = itarg(i)
         do ind = 1,nd
            pottarg(ind,isrc) = potsort(ind,i)
         enddo
      enddo

      if (isplit.eq.1) then
         call l3d_dmk_save_tree(nd,nboxes,nlevels,ltree,iptr,
     1      nboxes8,nlevels8,ltree8,iptr8,itree,centers,boxsize,
     2      itree8,centers8,boxsize8)
         do i0 = 1,nt,int(sv_nbatch)
            nbt = min(int(sv_nbatch),nt-i0+1)
            call l3d_dmk_eval_batch(nbt,targ(1,i0),pottarg(1,i0),
     1         tbatch,ier)
            if (ier.ne.0) exit
            timeinfo(6) = timeinfo(6) + tbatch
         enddo
         call l3d_dmk_free_saved()
      endif

 990  continue
      if (allocated(itree8)) deallocate(itree8)
      if (allocated(centers8)) deallocate(centers8)
      if (allocated(boxsize8)) deallocate(boxsize8)
      if (allocated(itree)) deallocate(itree)
      if (allocated(centers)) deallocate(centers)
      if (allocated(boxsize)) deallocate(boxsize)
      if (allocated(itarg8)) deallocate(itarg8)
      if (allocated(itargse8)) deallocate(itargse8)
      if (allocated(itarg)) deallocate(itarg)
      if (allocated(itargse)) deallocate(itargse)
      if (allocated(targetsort)) deallocate(targetsort)
      if (allocated(ctargsort)) deallocate(ctargsort)
      if (allocated(potsort)) deallocate(potsort)
      if (allocated(itermse)) deallocate(itermse)
      if (allocated(itermidx)) deallocate(itermidx)
      if (allocated(sourceterm)) deallocate(sourceterm)
      if (allocated(densterm)) deallocate(densterm)
      return
      end
c
c
c
      subroutine l3d_dmk_uniform_pts(nd,dim,eps,ikernel,
     1    rpars,ns,sources,ifcharge,charge,ifdipole,rnormal,dipstr,
     2    nt,targ,cen0,bs0,nbase,delta0,pottarg,timeinfo,ier)
c
c  Mollified potentials of charges and dipoles at points, all with the
c  cutoff delta0: l3d_dmk_adaptive_pts with every source at the level
c  nbase, whose boxes have the side delta0 = bs0/2**nbase.
c
c  Input arguments:
c    - nd: integer
c        number of densities
c    - dim: integer
c        dimension of the space; must be 3
c    - eps: real *8
c        requested accuracy, at least 1e-14
c    - ikernel: integer
c        kernel type; must be 1 (Laplace)
c    - rpars: real *8 (*)
c        kernel parameters (not used)
c    - ns: integer
c        number of sources
c    - sources: real *8 (dim,ns)
c        the sources
c    - ifcharge: integer
c        1 if the sources have charges
c    - charge: real *8 (nd,*)
c        the charges
c    - ifdipole: integer
c        1 if the sources have dipoles
c    - rnormal: real *8 (dim,ns)
c        the dipole directions
c    - dipstr: real *8 (nd,*)
c        the dipole strengths
c    - nt: integer
c        number of targets
c    - targ: real *8 (dim,nt)
c        the targets
c    - cen0: real *8 (dim)
c        center of the root box, which holds the sources and targets
c    - bs0: real *8
c        side of the root box
c    - nbase: integer
c        level whose boxes have the side delta0
c    - delta0: real *8
c        the cutoff, equal to bs0/2**nbase
c
c  Output arguments:
c    - pottarg: real *8 (nd,nt)
c        the potentials at the targets
c    - timeinfo: real *8 (10)
c        times of the steps of DMK, as in l3d_dmk_adaptive_pts
c    - ier: integer
c        error code: 0 on success, 25 if nbase < 0, delta0 <= 0, or
c        delta0 differs from bs0/2**nbase, and the errors of
c        l3d_dmk_adaptive_pts
c
      implicit none
      integer nd,dim,ikernel,ns,nt,nbase
      integer ifcharge,ifdipole,ier
      real *8 eps,rpars(*),sources(dim,ns),targ(dim,nt)
      real *8 charge(nd,*),dipstr(nd,*),rnormal(dim,ns)
      real *8 cen0(dim),bs0,delta0,pottarg(nd,nt)
      real *8 timeinfo(10)
      integer, allocatable :: ksrc(:)

      ier = 0
      if (nbase.lt.0 .or. delta0.le.0.0d0 .or.
     1    abs(bs0/2.0d0**nbase-delta0).gt.1.0d-12*delta0) then
         ier = 25
         return
      endif
      allocate(ksrc(max(1,ns)))
      ksrc = 0
      call l3d_dmk_adaptive_pts(nd,dim,eps,ikernel,rpars,ns,
     1   sources,ifcharge,charge,ifdipole,rnormal,dipstr,ksrc,nt,
     2   targ,cen0,bs0,nbase,pottarg,timeinfo,ier)
      deallocate(ksrc)
      return
      end
c
c
c
      subroutine l3d_dmk_eval_batch(nt,targ,pottarg,teval,ier)
c
c  Add to pottarg the mollified potentials of the saved source phase at
c  nt targets: sort the targets into the saved tree and evaluate at the
c  targets of each leaf the local expansion of the box sv_iboxloc of
c  the leaf.
c
c  Input arguments:
c    - nt: integer
c        number of targets
c    - targ: real *8 (3,nt)
c        the targets
c
c  Input/output arguments:
c    - pottarg: real *8 (sv_nd,nt)
c        incremented by the potentials at the targets
c
c  Output arguments:
c    - teval: real *8
c        time of the evaluation
c    - ier: integer
c        error code, always 0
c
      use l3d_dmk_saved
      implicit none
      real *8 drq_wtime
      integer nt,ier
      real *8 targ(3,nt),pottarg(sv_nd,nt),teval
      integer i,k,ind,ibox,jbox,ilev,istart,iend,npts,nchild
      integer *8, allocatable :: itarg8(:),itargse8(:,:)
      integer, allocatable :: itargse(:,:)
      real *8, allocatable :: targetsort(:,:),potsort(:,:)
      real *8 sc,t0,t1,omp_get_wtime

      ier = 0
      teval = 0.0d0
      if (nt.le.0) return
      t0 = drq_wtime()
C$    t0=omp_get_wtime()
      allocate(itarg8(nt),itargse8(2,sv_nboxes))
      call drq_pts_tree_sort(int(nt,8),targ,sv_itree8,
     1   sv_ltree8,sv_nboxes8,sv_nlevel8,sv_iptr8,sv_center8,
     2   itarg8,itargse8)
      allocate(itargse(2,sv_nboxes),targetsort(3,nt))
      allocate(potsort(sv_nd,nt))
      do i = 1,sv_nboxes
         itargse(1,i) = int(itargse8(1,i))
         itargse(2,i) = int(itargse8(2,i))
      enddo
      do i = 1,nt
         do k = 1,3
            targetsort(k,i) = targ(k,itarg8(i))
         enddo
         do ind = 1,sv_nd
            potsort(ind,i) = 0.0d0
         enddo
      enddo

      do ilev = 0,sv_nlevels
C$OMP PARALLEL DO DEFAULT(SHARED) SCHEDULE(DYNAMIC)
C$OMP$PRIVATE(ibox,jbox,sc,istart,iend,npts,nchild)
         do ibox = sv_itree(2*ilev+1),sv_itree(2*ilev+2)
            nchild = sv_itree(sv_iptr(4)+ibox-1)
            istart = itargse(1,ibox)
            iend = itargse(2,ibox)
            npts = iend - istart + 1
            if (nchild.eq.0 .and. npts.gt.0) then
               jbox = sv_iboxloc(ibox)
               if (sv_ndeval.eq.1) then
                  call l3d_dmk_leaf_eval(sv_norder,
     1               sv_coefsp(sv_lpaddr(2,jbox)),sv_centers(1,jbox),
     2               sv_boxsize(sv_itree(sv_iptr(2)+jbox-1)),sv_tolev,
     3               npts,targetsort(1,istart),potsort(1,istart))
               else
                  sc = 2.0d0/sv_boxsize(sv_itree(sv_iptr(2)+jbox-1))
                  call pdmk_ortho_evalt_nd(3,sv_ndeval,sv_norder,
     1               sv_coefsp(sv_lpaddr(2,jbox)),npts,
     2               targetsort(1,istart),sv_centers(1,jbox),sc,
     3               potsort(1,istart))
               endif
            endif
         enddo
C$OMP END PARALLEL DO
      enddo
      do i = 1,nt
         do ind = 1,sv_nd
            pottarg(ind,itarg8(i)) = pottarg(ind,itarg8(i))
     1         + potsort(ind,i)
         enddo
      enddo
      t1 = drq_wtime()
C$    t1=omp_get_wtime()
      teval = t1 - t0
      return
      end
c
c
c
      subroutine l3d_dmk_free_saved()
c
c  Release the saved source phase (module l3d_dmk_saved).
c
      use l3d_dmk_saved
      implicit none
      if (allocated(sv_itree)) deallocate(sv_itree)
      if (allocated(sv_itree8)) deallocate(sv_itree8)
      if (allocated(sv_lpaddr)) deallocate(sv_lpaddr)
      if (allocated(sv_centers)) deallocate(sv_centers)
      if (allocated(sv_boxsize)) deallocate(sv_boxsize)
      if (allocated(sv_center8)) deallocate(sv_center8)
      if (allocated(sv_bsize8)) deallocate(sv_bsize8)
      if (allocated(sv_coefsp)) deallocate(sv_coefsp)
      if (allocated(sv_iboxloc)) deallocate(sv_iboxloc)
      return
      end
c
c
c
      subroutine l3d_dmk_set_batch(nbatch)
c
c  Set the largest number of targets evaluated with one tree of sources
c  and targets (2000000 by default); more targets are evaluated in
c  batches with the saved source phase.  For tests and tuning.
c
c  Input arguments:
c    - nbatch: integer *8
c        the number of targets; values below 1 are taken as 1
c
      use l3d_dmk_saved
      implicit none
      integer *8 nbatch
      sv_nbatch = max(1_8,nbatch)
      return
      end
c
c
c
      subroutine l3d_dmk_main(nd,dim,eps,ikernel,
     1   rpars,ifcharge,ifdipole,nsource,sourceterm,densterm,
     2   ntarget,targetsort,ctargsort,nboxes,nlevels,ltree,
     3   itree,iptr,centers,boxsize,itermse,itargse,ifpghtarg,
     4   pottarg,ifevalall,ifsave,timeinfo,ier)
c
c  The passes of the modified DMK on a tree whose sources are sorted by
c  terminal box.  Each source is mollified at the side of its terminal
c  box, which its plane waves reach, so that there is no direct sum.
c  Step 1 forms the proxy charges and adds them up the tree, step 2
c  converts them to outgoing plane waves, step 3 shifts the plane waves
c  to the boxes that receive them and converts them to local
c  expansions, step 4 adds the local expansions down the tree, and
c  step 5 evaluates them at the targets of each leaf.
c
c  Input arguments:
c    - nd: integer
c        number of densities
c    - dim: integer
c        dimension of the space (3)
c    - eps: real *8
c        requested accuracy, at least 1e-14
c    - ikernel: integer
c        kernel type (1, Laplace)
c    - rpars: real *8 (*)
c        kernel parameters (not used)
c    - ifcharge: integer
c        1 if the sources have charges
c    - ifdipole: integer
c        1 if the sources have dipoles
c    - nsource: integer
c        number of sources
c    - sourceterm: real *8 (dim,nsource)
c        the sources, sorted by terminal box
c    - densterm: real *8 (*)
c        nd*(ifcharge+dim*ifdipole) densities for each source, in the
c        order of sourceterm: the nd charges (if ifcharge = 1), then
c        the nd x-, y- and z-components of the dipole vectors (if
c        ifdipole = 1)
c    - ntarget: integer
c        number of targets
c    - targetsort: real *8 (dim,ntarget)
c        the targets, sorted by box
c    - ctargsort: real *8 (ntarget,dim)
c        the sorted targets by coordinate (not used)
c    - nboxes: integer
c        number of boxes
c    - nlevels: integer
c        number of levels
c    - ltree: integer
c        length of itree
c    - itree: integer (ltree)
c        the tree: boxes of each level, and level, parent, children
c        and colleagues of each box
c    - iptr: integer (8)
c        pointers to the parts of itree
c    - centers: real *8 (dim,nboxes)
c        centers of the boxes
c    - boxsize: real *8 (0:nlevels)
c        side of the boxes of each level
c    - itermse: integer (2,nboxes)
c        first and last index in sourceterm of the sources whose
c        terminal box is the box
c    - itargse: integer (2,nboxes)
c        first and last index in targetsort of the targets in the box
c    - ifpghtarg: integer
c        the potentials are evaluated at the targets if ifpghtarg > 0
c    - ifevalall: integer
c        1 to treat every box as a box with targets, so that the
c        local expansions can be evaluated anywhere later (a box keeps
c        its own expansion only if it or a colleague forms plane
c        waves; the others use that of an ancestor)
c    - ifsave: integer
c        1 to move the proxy charges and local expansions, their
c        addresses, and iboxloc to the module l3d_dmk_saved
c
c  Input/output arguments:
c    - pottarg: real *8 (nd,ntarget)
c        incremented by the potentials at the sorted targets
c
c  Output arguments:
c    - timeinfo: real *8 (10)
c        times of the precomputation (1) and of steps 1-5 (2-6); the
c        other entries are zero
c    - ier: integer
c        error code: 0 on success, 90 if eps < 1e-14, 95 if the
c        prolate window cannot be set up, 99 if a box with a local
c        expansion has a parent without one, 93 or 94 if the
c        expansions cannot be allocated
c
      use l3d_dmk_saved
      implicit none
      real *8 drq_wtime
      integer nd,dim,ikernel,ifcharge,ifdipole,nsource,ntarget
      integer nboxes,nlevels,ltree,ifpghtarg,ier
      integer ifevalall,ifsave
      integer itree(ltree),iptr(8),itermse(2,nboxes)
      integer itargse(2,nboxes)
      real *8 eps,rpars(*),sourceterm(dim,nsource)
      real *8 densterm(*)
      real *8 targetsort(dim,ntarget),ctargsort(ntarget,dim)
      real *8 centers(dim,nboxes),boxsize(0:nlevels)
      real *8 pottarg(nd,ntarget),timeinfo(10)

      integer, allocatable :: nboxterm(:),nboxsrc(:)
      integer, allocatable :: nboxpwsrc(:)
      integer, allocatable :: nboxtarg(:),nboxeval(:)
      integer, allocatable :: ifpwbase(:),ifpwform(:)
      integer, allocatable :: ifpweval(:),ifpwnone(:)
      integer, allocatable :: iftpform(:)
      integer, allocatable :: ifproxy(:),ifpwsep(:),iflocal(:)
      integer, allocatable :: iboxloc(:)
      integer, allocatable :: actsrc(:),actpts(:),actpwsrc(:)
      integer, allocatable :: actpwpts(:),actleaf(:)
      integer, allocatable :: nsrclev(:),nptslev(:),npwsrclev(:)
      integer, allocatable :: npwptslev(:),nleaflev(:)
      integer, allocatable :: isrclev(:),iptslev(:),ipwsrclev(:)
      integer, allocatable :: ipwptslev(:),ileaflev(:)
      integer, allocatable :: nlistpw(:),listpw(:,:)
      integer, allocatable :: isgn(:,:)
      integer *8, allocatable :: lpaddr(:,:),iaddr(:,:),lpaddrw(:)
      real *8, allocatable :: coefsp(:),coefspw(:),rmlexp(:)
      real *8, allocatable :: localpw(:),formpw(:)
      real *8, allocatable :: xq(:),ts(:,:),rk(:,:,:)
      real *8, allocatable :: dkernelft(:,:),hpw(:),ws(:),rl(:)
      real *8, allocatable :: pswfft(:,:)
      real *8, allocatable :: c2pmat(:,:,:,:)
      real *8, allocatable :: p2cmat(:,:,:,:)
      complex *16, allocatable :: poly2pw(:,:,:)
      complex *16, allocatable :: pw2poly(:,:,:)
      complex *16, allocatable :: wpwshift(:,:,:),wpw1(:,:,:)

      integer i,j,k,ind,ibox,jbox,ilev,iact,nchild,npts,nterm
      integer istart,iend,istartt,iendt,nptstarg,ndform,ndeval
      integer ndin,ifold,ifchpw,ifdppw,ishl(3,27)
      integer *8 ioffl(27)
      integer npw,norder,npbox,mc,mnbors,nexp,nfourier,npw0
      integer nactsrc,nactpts,nactpwsrc,nactpwpts,nactleaf
      integer mnlistpw,nmax,ipoly,itype,ierloc
      integer *8 ntinfo,ier8
      integer *8 lcoefsp,lcoefspw,lmptot
      real *8 bs0,bsize,bsizebig,bsizesmall,sc,scl
c     wprolate is an argument of the kernel_ft.f routines, which do not
c     read it
      real *8 beta,scale,wprolate(1)
      real *8 wts,umat,vmat
      real *8 epsinfo,epsorder,tolev,csum
      integer *8 l
      real *8 time1,time2,omp_get_wtime

      ier = 0
      do i = 1,10
         timeinfo(i) = 0.0d0
      enddo
c     the plane-wave tables are validated down to eps = 1e-14
      if (eps.lt.1.0d-14) then
         ier = 90
         return
      endif

      time1 = drq_wtime()
C$    time1=omp_get_wtime()

      ndform = 0
      if (ifcharge.eq.1) ndform = ndform + nd
      if (ifdipole.eq.1) ndform = ndform + nd*dim
c     ndin densities per source; with the dipoles folded into the proxy
c     charges, the proxy and plane-wave stages carry nd densities
      ndin = ndform
      ifold = 0
      if (ifdipole.eq.1 .and. dim.eq.3 .and. sv_ifold.eq.1) ifold = 1
      ifchpw = ifcharge
      ifdppw = ifdipole
      if (ifold.eq.1) then
         ndform = nd
         ifchpw = 1
         ifdppw = 0
      endif
      ndeval = nd
      bs0 = boxsize(0)
      mc = 2**dim
      mnbors = 3**dim
      scale = 1.0d0
c     the prolate routines take integer *8 arguments
      call l3d_prol_init(eps*scale,ier8)
      if (ier8.ne.0) then
         ier = 95
         return
      endif
      call l3d_prol_info(epsinfo,beta,ntinfo,ier8)
      if (ier8.ne.0) then
         ier = 95
         return
      endif
      call l3d_dmk_order_eps(eps*scale,beta,epsorder)

c     numbers of the sources that terminate in each box (nboxterm), in
c     it or below it (nboxsrc), and below it (nboxpwsrc)
      allocate(nboxterm(nboxes),nboxsrc(nboxes))
      allocate(nboxpwsrc(nboxes))
      allocate(nboxtarg(nboxes),nboxeval(nboxes))
      do ibox = 1,nboxes
         nterm = itermse(2,ibox) - itermse(1,ibox) + 1
         nboxterm(ibox) = max(0,nterm)
         nboxsrc(ibox) = nboxterm(ibox)
         nboxpwsrc(ibox) = 0
         nptstarg = itargse(2,ibox) - itargse(1,ibox) + 1
         nboxtarg(ibox) = max(0,nptstarg)
         nboxeval(ibox) = nboxtarg(ibox)
         if (ifevalall.eq.1) nboxeval(ibox) = max(1,nboxtarg(ibox))
      enddo
      do ilev = nlevels-1,0,-1
         do ibox = itree(2*ilev+1),itree(2*ilev+2)
            nchild = itree(iptr(4)+ibox-1)
            do j = 1,nchild
               jbox = itree(iptr(5)+mc*(ibox-1)+j-1)
               nboxsrc(ibox) = nboxsrc(ibox)
     1            + nboxsrc(jbox)
            enddo
         enddo
      enddo
      do ibox = 1,nboxes
         nboxpwsrc(ibox) = nboxsrc(ibox) - nboxterm(ibox)
      enddo

c     ifpwbase: the root and the boxes with children or with a
c     colleague with children; ifpwform: those with sources that
c     terminate below them form outgoing plane waves; ifpweval: the
c     boxes with targets that receive plane waves
      allocate(ifpwbase(nboxes),ifpwform(nboxes))
      allocate(ifpweval(nboxes),ifpwnone(nboxes))
      allocate(iftpform(nboxes))
      do ibox = 1,nboxes
         ifpwbase(ibox) = 0
         ifpwform(ibox) = 0
         ifpweval(ibox) = 0
         ifpwnone(ibox) = 0
         iftpform(ibox) = 0
      enddo
      ifpwbase(1) = 1
      do ilev = 1,nlevels
         do ibox = itree(2*ilev+1),itree(2*ilev+2)
            nchild = itree(iptr(4)+ibox-1)
            if (nchild.gt.0) then
               ifpwbase(ibox) = 1
            else
               do j = 1,itree(iptr(6)+ibox-1)
                  jbox = itree(iptr(7)+mnbors*(ibox-1)+j-1)
                  if (itree(iptr(4)+jbox-1).gt.0) then
                     ifpwbase(ibox) = 1
                     exit
                  endif
               enddo
            endif
         enddo
      enddo
      do ibox = 1,nboxes
         if (ifpwbase(ibox).eq.1 .and.
     1      nboxpwsrc(ibox).gt.0)
     1      ifpwform(ibox) = 1
      enddo
      do ibox = 1,nboxes
         if (nboxeval(ibox).gt.0) then
            if (ifpwform(ibox).eq.1) ifpweval(ibox) = 1
            do j = 1,itree(iptr(6)+ibox-1)
               jbox = itree(iptr(7)+mnbors*(ibox-1)+j-1)
               if (ifpwform(jbox).eq.1) ifpweval(ibox) = 1
            enddo
         endif
      enddo
      if (nboxeval(1).gt.0) ifpweval(1) = 1

c     Tensor-product storage.  Only the root and the boxes that form
c     plane waves keep proxy charges; any other box with sources holds
c     terminal sources only, and they go straight onto the parent's
c     grid.  A box that forms plane waves and holds terminal sources
c     keeps a second array without them for its plane waves.  Only the
c     root and the boxes that receive plane waves keep a local
c     expansion; on any other box it is the parent's restricted to the
c     box, so targets use iboxloc, the nearest box above them that
c     keeps one.
      allocate(ifproxy(nboxes),ifpwsep(nboxes),iflocal(nboxes))
      allocate(iboxloc(nboxes))
      do ibox = 1,nboxes
         ifproxy(ibox) = ifpwform(ibox)
         ifpwsep(ibox) = 0
         if (ifpwform(ibox).eq.1 .and. nboxterm(ibox).gt.0)
     1      ifpwsep(ibox) = 1
         iflocal(ibox) = 0
         if (ifpweval(ibox).eq.1 .and. nboxeval(ibox).gt.0)
     1      iflocal(ibox) = 1
      enddo
      if (nboxsrc(1).gt.0) ifproxy(1) = 1
      do ilev = 0,nlevels
         do ibox = itree(2*ilev+1),itree(2*ilev+2)
            iboxloc(ibox) = 0
            if (iflocal(ibox).eq.1) iboxloc(ibox) = ibox
            if (ilev.gt.0) then
               jbox = itree(iptr(3)+ibox-1)
c              the boxes with local expansions are closed under
c              taking parents
               if (iflocal(ibox).eq.1 .and. iflocal(jbox).eq.0) then
                  ier = 99
                  return
               endif
               if (iflocal(ibox).eq.0) iboxloc(ibox) = iboxloc(jbox)
            endif
         enddo
      enddo

      allocate(actsrc(nboxes),actpts(nboxes),actpwsrc(nboxes))
      allocate(actpwpts(nboxes),actleaf(nboxes))
      allocate(nsrclev(0:nlevels),nptslev(0:nlevels))
      allocate(npwsrclev(0:nlevels),npwptslev(0:nlevels))
      allocate(nleaflev(0:nlevels),isrclev(0:nlevels))
      allocate(iptslev(0:nlevels),ipwsrclev(0:nlevels))
      allocate(ipwptslev(0:nlevels),ileaflev(0:nlevels))
      nactsrc = 0
      nactpts = 0
      nactpwsrc = 0
      nactpwpts = 0
      nactleaf = 0
      do ilev = 0,nlevels
         isrclev(ilev) = nactsrc + 1
         iptslev(ilev) = nactpts + 1
         ipwsrclev(ilev) = nactpwsrc + 1
         ipwptslev(ilev) = nactpwpts + 1
         ileaflev(ilev) = nactleaf + 1
         do ibox = itree(2*ilev+1),itree(2*ilev+2)
            if (nboxsrc(ibox).gt.0) then
               nactsrc = nactsrc + 1
               actsrc(nactsrc) = ibox
            endif
            if (nboxeval(ibox).gt.0) then
               nactpts = nactpts + 1
               actpts(nactpts) = ibox
            endif
            if (ifpwform(ibox).eq.1 .and.
     1          nboxpwsrc(ibox).gt.0) then
               nactpwsrc = nactpwsrc + 1
               actpwsrc(nactpwsrc) = ibox
            endif
            if (ifpweval(ibox).eq.1 .and.
     1          nboxeval(ibox).gt.0) then
               nactpwpts = nactpwpts + 1
               actpwpts(nactpwpts) = ibox
            endif
            nchild = itree(iptr(4)+ibox-1)
            if (nchild.eq.0 .and. nboxtarg(ibox).gt.0) then
               nactleaf = nactleaf + 1
               actleaf(nactleaf) = ibox
            endif
         enddo
         nsrclev(ilev) = nactsrc - isrclev(ilev) + 1
         nptslev(ilev) = nactpts - iptslev(ilev) + 1
         npwsrclev(ilev) = nactpwsrc - ipwsrclev(ilev) + 1
         npwptslev(ilev) = nactpwpts - ipwptslev(ilev) + 1
         nleaflev(ilev) = nactleaf - ileaflev(ilev) + 1
      enddo

      call l3d_dmk_orders(epsorder,ikernel,dim,
     1   ifdipole,npw,norder)
c     The derivatives of the proxy polynomials at the sources lose
c     about one order; folded dipoles take one more than the table.
      if (ifold.eq.1) norder = norder + 1
      allocate(xq(norder))
      itype = 0
      call drq_chebexps(itype,norder,xq,umat,vmat,wts)

      allocate(iaddr(2,nboxes))
      call pdmk_mpalloc(ndeval,ndeval,dim,npw,nlevels,itree,
     1   ifpwform,ifpwnone,iaddr,lmptot)
      allocate(rmlexp(lmptot),stat=ierloc)
      if (ierloc.ne.0) then
         ier = 93
         return
      endif
      nexp = npw**(dim-1)*((npw+1)/2)
      allocate(localpw(2*ndeval*nexp),stat=ierloc)
      if (ierloc.ne.0) then
         ier = 93
         return
      endif
      allocate(formpw(2*ndform*nexp),stat=ierloc)
      if (ierloc.ne.0) then
         ier = 93
         return
      endif

      npbox = norder**dim
      allocate(lpaddr(2,nboxes))
      call pdmk_coefspalloc(ndform,ndeval,dim,norder,nlevels,
     1   itree,ifproxy,iflocal,lpaddr,lcoefsp)
      allocate(coefsp(lcoefsp),stat=ierloc)
      if (ierloc.ne.0) then
         ier = 94
         return
      endif
      allocate(lpaddrw(nboxes))
      lcoefspw = 1
      do ibox = 1,nboxes
         lpaddrw(ibox) = 1
         if (ifpwsep(ibox).eq.1) then
            lpaddrw(ibox) = lcoefspw
            lcoefspw = lcoefspw + int(ndform*npbox,8)
         endif
      enddo
      allocate(coefspw(lcoefspw),stat=ierloc)
      if (ierloc.ne.0) then
         ier = 94
         return
      endif
      do ibox = 1,nboxes
         if (ifproxy(ibox).eq.1) call pdmk_coefsp_zero(ndform,
     1      npbox,coefsp(lpaddr(1,ibox)))
         if (ifpwsep(ibox).eq.1) call pdmk_coefsp_zero(ndform,
     1      npbox,coefspw(lpaddrw(ibox)))
         if (iflocal(ibox).eq.1) call pdmk_coefsp_zero(ndeval,
     1      npbox,coefsp(lpaddr(2,ibox)))
      enddo

      allocate(isgn(dim,mc))
      call get_child_box_sign(dim,isgn)
      allocate(p2cmat(norder,norder,dim,mc))
      allocate(c2pmat(norder,norder,dim,mc))
      ipoly = 1
      call dmk_get_coefs_translation_matrices(dim,ipoly,norder,
     1   isgn,p2cmat,c2pmat)

c     Fourier transforms of the windowed kernel of the root box (level
c     -1) and of the difference kernels of each level ilev, between the
c     cutoffs boxsize(ilev) and boxsize(ilev)/2
      nfourier = dim*(npw/2)**2
      allocate(dkernelft(0:nfourier,-1:nlevels))
      allocate(hpw(-1:nlevels),ws(-1:nlevels),rl(-1:nlevels))
      bsize = boxsize(0)
      call get_PSWF_windowed_kernel_pwterms(ikernel,rpars,
     1   beta,dim,bsize,eps,hpw(-1),npw0,ws(-1),rl(-1))
      call get_windowed_kernel_Fourier_transform(ikernel,rpars,
     1   dim,beta,bsize,rl(-1),npw,hpw(-1),ws(-1),wprolate,
     2   nfourier,dkernelft(0,-1))

      do ilev = 0,nlevels
         bsize = boxsize(ilev)
         bsizebig = bsize
         bsizesmall = bsize/2.0d0
         call get_PSWF_difference_kernel_pwterms(ikernel,rpars,
     1      beta,dim,bsize,eps,hpw(ilev),npw0,ws(ilev))
         if (ilev.eq.0) then
            call get_difference_kernel_Fourier_transform(ikernel,
     1         rpars,dim,beta,bsizesmall,bsizebig,npw,
     2         hpw(ilev),ws(ilev),wprolate,nfourier,
     3         dkernelft(0,ilev))
         else
            do i = 0,nfourier
               dkernelft(i,ilev) = 2.0d0*dkernelft(i,ilev-1)
            enddo
         endif
      enddo

      allocate(ts(-npw/2:(npw-1)/2,-1:nlevels))
      allocate(rk(dim,npw**dim,-1:nlevels))
      do ilev = -1,nlevels
         do i = -npw/2,(npw-1)/2
            ts(i,ilev) = i*hpw(ilev)
         enddo
         call meshnd(dim,ts(-npw/2,ilev),npw,rk(1,1,ilev))
      enddo

      allocate(poly2pw(npw,norder,-1:nlevels))
      allocate(pw2poly(npw,norder,-1:nlevels))
      nmax = 1
      if (dim.eq.3) then
c     one-dimensional shift factors exp(i k x), x = -bsize, 0, bsize
         allocate(wpw1(npw,-1:1,-1:nlevels))
      else
         allocate(wpwshift(nexp,(2*nmax+1)**dim,-1:nlevels))
      endif
      allocate(pswfft(nexp,-1:nlevels))
      do ilev = -1,nlevels
         if (ilev.eq.-1) then
            bsize = boxsize(0)
         else
            bsize = boxsize(ilev)
         endif
         call dmk_mk_coefs_pw_conversion_tables(ipoly,norder,npw,
     1      ts(-npw/2,ilev),xq,hpw(ilev),bsize,
     2      poly2pw(1,1,ilev),pw2poly(1,1,ilev))
         if (allocated(wpw1)) then
            do i = 1,npw
               wpw1(i,0,ilev) = 1
               wpw1(i,1,ilev) = exp(dcmplx(0.0d0,
     1            ts(i-npw/2-1,ilev)*bsize))
               wpw1(i,-1,ilev) = dconjg(wpw1(i,1,ilev))
            enddo
         else
            call mk_pw_translation_matrices(dim,bsize,npw,
     1         ts(-npw/2,ilev),nmax,wpwshift(1,1,ilev))
         endif
         call mk_tensor_product_Fourier_transform(dim,npw,
     1      nfourier,dkernelft(0,ilev),nexp,pswfft(1,ilev))
      enddo

      mnlistpw = 3**dim
      allocate(nlistpw(nboxes),listpw(mnlistpw,nboxes))
      call l3d_dmk_listpw(dim,nboxes,nlevels,
     1   ltree,itree,iptr,ifpwform,nboxeval,mnlistpw,
     2   nlistpw,listpw)

      time2 = drq_wtime()
C$    time2=omp_get_wtime()
      timeinfo(1) = time2 - time1

c     Step 1: upward pass.  Each source enters the proxy charges of its
c     terminal box, or of the parent if the box keeps none, and the
c     proxy charges of the children are added to those of the parent.
      time1 = drq_wtime()
C$    time1=omp_get_wtime()
      do ilev = nlevels,0,-1
         sc = 2.0d0/boxsize(ilev)
C$OMP PARALLEL DO DEFAULT(SHARED) SCHEDULE(DYNAMIC)
C$OMP$PRIVATE(iact,ibox,istart,iend,npts,nchild,j,jbox)
         do iact = isrclev(ilev),isrclev(ilev)+nsrclev(ilev)-1
            ibox = actsrc(iact)
            if (ifproxy(ibox).eq.0) cycle
            istart = itermse(1,ibox)
            iend = itermse(2,ibox)
            npts = iend - istart + 1
            if (npts.gt.0) then
               call l3d_dmk_src2proxy(dim,nd,ifcharge,ifold,ndform,
     1            ndin,norder,npts,sourceterm(1,istart),
     2            densterm((istart-1)*ndin+1),centers(1,ibox),sc,
     3            coefsp(lpaddr(1,ibox)))
               iftpform(ibox) = 1
            endif
            nchild = itree(iptr(4)+ibox-1)
            do j = 1,nchild
               jbox = itree(iptr(5)+mc*(ibox-1)+j-1)
               if (ifproxy(jbox).eq.0) then
                  istart = itermse(1,jbox)
                  iend = itermse(2,jbox)
                  npts = iend - istart + 1
                  if (npts.gt.0) then
                     call l3d_dmk_src2proxy(dim,nd,ifcharge,ifold,
     1                  ndform,ndin,norder,npts,sourceterm(1,istart),
     2                  densterm((istart-1)*ndin+1),
     3                  centers(1,ibox),sc,coefsp(lpaddr(1,ibox)))
                     if (ifpwsep(ibox).eq.1) then
                        call l3d_dmk_src2proxy(dim,nd,ifcharge,ifold,
     1                     ndform,ndin,norder,npts,sourceterm(1,istart),
     2                     densterm((istart-1)*ndin+1),
     3                     centers(1,ibox),sc,coefspw(lpaddrw(ibox)))
                     endif
                     iftpform(ibox) = 1
                  endif
               else if (iftpform(jbox).eq.1) then
                  call drq_tens_prod_trans_add(dim,ndform,norder,
     1               coefsp(lpaddr(1,jbox)),norder,
     2               coefsp(lpaddr(1,ibox)),
     3               c2pmat(1,1,1,j))
                  if (ifpwsep(ibox).eq.1) then
                     call drq_tens_prod_trans_add(dim,ndform,norder,
     1                  coefsp(lpaddr(1,jbox)),norder,
     2                  coefspw(lpaddrw(ibox)),
     3                  c2pmat(1,1,1,j))
                  endif
                  iftpform(ibox) = 1
               endif
            enddo
         enddo
C$OMP END PARALLEL DO
      enddo
      time2 = drq_wtime()
C$    time2=omp_get_wtime()
      timeinfo(2) = time2 - time1

c     Step 2: outgoing plane waves.  Those of the windowed kernel at the
c     root go into its local expansion; at each level, a box that forms
c     plane waves multiplies those of its proxy charges by the
c     transform of the difference kernel of the level.
      time1 = drq_wtime()
C$    time1=omp_get_wtime()
      ibox = 1
      if (ifproxy(ibox).eq.1 .and. iflocal(ibox).eq.1) then
         call dmk_proxycharge2pw(dim,ndform,norder,
     1      coefsp(lpaddr(1,ibox)),npw,poly2pw(1,1,-1),
     2      formpw)
         call dmk_multiply_kernelFT_cd2p(nd,dim,ifchpw,ifdppw,
     1      nexp,formpw,pswfft(1,-1),rk(1,1,-1))
         call dmk_pw2proxypot(dim,ndeval,norder,npw,
     1      formpw,pw2poly(1,1,-1),
     2      coefsp(lpaddr(2,ibox)))
      endif

      do ilev = 0,nlevels
C$OMP PARALLEL DO DEFAULT(SHARED) SCHEDULE(DYNAMIC)
C$OMP$PRIVATE(iact,ibox,formpw)
         do iact = ipwsrclev(ilev),
     1      ipwsrclev(ilev)+npwsrclev(ilev)-1
            ibox = actpwsrc(iact)
            if (ifpwsep(ibox).eq.1) then
               call dmk_proxycharge2pw(dim,ndform,norder,
     1            coefspw(lpaddrw(ibox)),npw,
     2            poly2pw(1,1,ilev),formpw)
            else
               call dmk_proxycharge2pw(dim,ndform,norder,
     1            coefsp(lpaddr(1,ibox)),npw,
     2            poly2pw(1,1,ilev),formpw)
            endif
            call dmk_multiply_kernelFT_cd2p(nd,dim,ifchpw,
     1         ifdppw,nexp,formpw,pswfft(1,ilev),
     2         rk(1,1,ilev))
            call dmk_copy_pwexp(ndeval,nexp,formpw,
     1         rmlexp(iaddr(1,ibox)))
         enddo
C$OMP END PARALLEL DO
      enddo
      time2 = drq_wtime()
C$    time2=omp_get_wtime()
      timeinfo(3) = time2 - time1

c     Step 3: a box that receives plane waves adds the outgoing plane
c     waves of itself and its colleagues, shifted to its center, and
c     converts the sum to its local expansion.
      time1 = drq_wtime()
C$    time1=omp_get_wtime()
      do ilev = 0,nlevels
         bsize = boxsize(ilev)
C$OMP PARALLEL DO DEFAULT(SHARED) SCHEDULE(DYNAMIC)
C$OMP$PRIVATE(iact,ibox,j,jbox,ind,localpw,k,ishl,ioffl)
         do iact = ipwptslev(ilev),
     1      ipwptslev(ilev)+npwptslev(ilev)-1
            ibox = actpwpts(iact)
            call dmk_pwzero(ndeval,nexp,localpw)
            if (ifpwform(ibox).eq.1) then
               call dmk_copy_pwexp(ndeval,nexp,
     1            rmlexp(iaddr(1,ibox)),localpw)
            endif
            if (allocated(wpw1)) then
c     all shifts into the box together, row by row
               do j = 1,nlistpw(ibox)
                  jbox = listpw(j,ibox)
                  do k = 1,3
                     ishl(k,j) = nint((centers(k,ibox)-centers(k,jbox))
     1                  /bsize)
                  enddo
                  ioffl(j) = (iaddr(1,jbox)-1)/2
               enddo
               call l3d_dmk_shiftpw_list(ndeval,npw,nexp,
     1            nlistpw(ibox),rmlexp,ioffl,ishl,wpw1(1,-1,ilev),
     2            localpw)
            else
               do j = 1,nlistpw(ibox)
                  jbox = listpw(j,ibox)
                  call dmk_find_pwshift_ind(dim,0,centers(1,ibox),
     1               centers(1,jbox),bs0,bsize,nmax,ind)
                  call dmk_shiftpw(ndeval,nexp,rmlexp(iaddr(1,jbox)),
     1               localpw,wpwshift(1,ind,ilev))
               enddo
            endif
            call dmk_pw2proxypot(dim,ndeval,norder,npw,
     1         localpw,pw2poly(1,1,ilev),
     2         coefsp(lpaddr(2,ibox)))
         enddo
C$OMP END PARALLEL DO
      enddo
      time2 = drq_wtime()
C$    time2=omp_get_wtime()
      timeinfo(4) = time2 - time1

c     Step 4: downward pass.  The local expansion of a box is added to
c     those of its children that keep one.
      time1 = drq_wtime()
C$    time1=omp_get_wtime()
      do ilev = 0,nlevels
C$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(iact,ibox,nchild,jbox,j)
C$OMP$SCHEDULE(DYNAMIC)
         do iact = iptslev(ilev),iptslev(ilev)+nptslev(ilev)-1
            ibox = actpts(iact)
            if (iflocal(ibox).eq.1 .and. ilev.lt.nlevels) then
               nchild = itree(iptr(4)+ibox-1)
               do j = 1,nchild
                  jbox = itree(iptr(5)+mc*(ibox-1)+j-1)
                  if (iflocal(jbox).eq.1) then
                     call drq_tens_prod_trans_add(dim,ndeval,norder,
     1                  coefsp(lpaddr(2,ibox)),norder,
     2                  coefsp(lpaddr(2,jbox)),
     3                  p2cmat(1,1,1,j))
                  endif
               enddo
            endif
         enddo
C$OMP END PARALLEL DO
      enddo
      time2 = drq_wtime()
C$    time2=omp_get_wtime()
      timeinfo(5) = time2 - time1

c     Step 5: the local expansion of iboxloc(ibox) is evaluated at the
c     targets of each leaf ibox.  The expansions are truncated to an
c     absolute tolerance of eps/10 times the size of the potential,
c     taken as the largest sum over a box of the absolute values of its
c     coefficients of degree at most 2 in each variable.  This
c     underestimates the size at worst, which only tightens the
c     tolerance.
      time1 = drq_wtime()
C$    time1=omp_get_wtime()
      tolev = 0.0d0
      do ibox = 1,nboxes
         if (iflocal(ibox).eq.1) then
            csum = 0.0d0
            do k = 0,min(2,norder-1)
               do j = 0,min(2,norder-1)
                  do i = 0,min(2,norder-1)
                     l = lpaddr(2,ibox) + i + norder*(j + norder*k)
                     csum = csum + abs(coefsp(l))
                  enddo
               enddo
            enddo
            tolev = max(tolev,csum)
         endif
      enddo
      tolev = 0.1d0*eps*tolev
      do ilev = 0,nlevels
C$OMP PARALLEL DO DEFAULT(SHARED)
C$OMP$PRIVATE(iact,ibox,jbox,scl,istartt,iendt,nptstarg)
C$OMP$SCHEDULE(DYNAMIC)
         do iact = ileaflev(ilev),ileaflev(ilev)+nleaflev(ilev)-1
            ibox = actleaf(iact)
            istartt = itargse(1,ibox)
            iendt = itargse(2,ibox)
            nptstarg = iendt - istartt + 1
            if (ifpghtarg.gt.0 .and. nptstarg.gt.0) then
               jbox = iboxloc(ibox)
               if (dim.eq.3 .and. ndeval.eq.1) then
                  call l3d_dmk_leaf_eval(norder,
     1               coefsp(lpaddr(2,jbox)),centers(1,jbox),
     2               boxsize(itree(iptr(2)+jbox-1)),tolev,nptstarg,
     3               targetsort(1,istartt),pottarg(1,istartt))
               else
                  scl = 2.0d0/boxsize(itree(iptr(2)+jbox-1))
                  call pdmk_ortho_evalt_nd(dim,ndeval,norder,
     1               coefsp(lpaddr(2,jbox)),nptstarg,
     2               targetsort(1,istartt),centers(1,jbox),scl,
     3               pottarg(1,istartt))
               endif
            endif
         enddo
C$OMP END PARALLEL DO
      enddo
      time2 = drq_wtime()
C$    time2=omp_get_wtime()
      timeinfo(6) = time2 - time1

      if (ifsave.eq.1) then
         call move_alloc(coefsp,sv_coefsp)
         call move_alloc(lpaddr,sv_lpaddr)
         call move_alloc(iboxloc,sv_iboxloc)
         sv_norder = norder
         sv_ndeval = ndeval
         sv_tolev = tolev
      endif
      return
      end
c
c
c
      subroutine l3d_dmk_src2proxy(dim,nd,ifcharge,ifold,ndform,ndin,
     1   norder,npts,sources,dens,cen,sc,coefs)
c
c  Add to coefs the proxy charges of npts sources in a box, with ndin
c  densities each: the charges and dipoles folded into nd proxy
c  densities (ifold = 1, l3d_dmk_cd2proxy) or one proxy density for
c  each input density (ndform = ndin, pdmk_charge2proxycharge).
c
c  Input arguments:
c    - dim: integer
c        dimension of the space
c    - nd: integer
c        number of densities
c    - ifcharge: integer
c        1 if the sources have charges
c    - ifold: integer
c        1 to fold the dipoles into the proxy charges
c    - ndform: integer
c        number of proxy densities
c    - ndin: integer
c        number of densities of each source
c    - norder: integer
c        order of the proxy charges in each dimension
c    - npts: integer
c        number of sources
c    - sources: real *8 (dim,npts)
c        the sources
c    - dens: real *8 (ndin*npts)
c        the densities of each source, ordered as densterm in
c        l3d_dmk_main
c    - cen: real *8 (dim)
c        center of the box
c    - sc: real *8
c        2 divided by the side of the box
c
c  Input/output arguments:
c    - coefs: real *8 (*)
c        the proxy charges of the box, incremented
c
      implicit none
      integer dim,nd,ifcharge,ifold,ndform,ndin,norder,npts
      real *8 sources(dim,npts),dens(ndin*npts),cen(dim),sc,coefs(*)
      if (ifold.eq.1) then
         call l3d_dmk_cd2proxy(nd,ifcharge,norder,npts,
     1      sources,dens,cen,sc,coefs)
      else
         call pdmk_charge2proxycharge(dim,ndform,norder,npts,sources,
     1      dens,cen,sc,coefs)
      endif
      return
      end
c
c
c
      subroutine l3d_dmk_listpw(dim,nboxes,
     1   nlevels,ltree,itree,iptr,ifpwform,nboxeval,
     2   mnlistpw,nlistpw,listpw)
c
c  For every box with evaluation points, list its colleagues other
c  than itself that form outgoing plane waves.
c
c  Input arguments:
c    - dim: integer
c        dimension of the space
c    - nboxes: integer
c        number of boxes
c    - nlevels: integer
c        number of levels
c    - ltree: integer
c        length of itree
c    - itree: integer (ltree)
c        the tree, as in l3d_dmk_main
c    - iptr: integer (8)
c        pointers to the parts of itree
c    - ifpwform: integer (nboxes)
c        1 if the box forms outgoing plane waves
c    - nboxeval: integer (nboxes)
c        number of evaluation points in the box
c    - mnlistpw: integer
c        leading dimension of listpw, at least 3**dim
c
c  Output arguments:
c    - nlistpw: integer (nboxes)
c        number of boxes in the list of each box
c    - listpw: integer (mnlistpw,nboxes)
c        the boxes in the list of each box
c
      implicit none
      integer dim,nboxes,nlevels,ltree,mnlistpw
      integer itree(ltree),iptr(8),ifpwform(nboxes)
      integer nboxeval(nboxes),nlistpw(nboxes)
      integer listpw(mnlistpw,nboxes)
      integer mnbors,ilev,ibox,jbox,i,ncoll

      mnbors = 3**dim
      do ibox = 1,nboxes
         nlistpw(ibox) = 0
      enddo
      do ilev = 0,nlevels
         do ibox = itree(2*ilev+1),itree(2*ilev+2)
            if (nboxeval(ibox).gt.0) then
               ncoll = itree(iptr(6)+ibox-1)
               do i = 1,ncoll
                  jbox = itree(iptr(7)+mnbors*(ibox-1)+i-1)
                  if (jbox.ne.ibox .and.
     1               ifpwform(jbox).eq.1) then
                     nlistpw(ibox) = nlistpw(ibox) + 1
                     if (nlistpw(ibox).le.mnlistpw) then
                        listpw(nlistpw(ibox),ibox) = jbox
                     endif
                  endif
               enddo
            endif
         enddo
      enddo

      return
      end
c
c
c
      subroutine l3d_dmk_src_sort(ns,sources,ksrc,
     1   nbase,nlevels,nboxes,ltree,itree,iptr,centers,itermse,
     2   itermidx,ier)
c
c  Sort the sources by terminal box; source i terminates in the box of
c  level nbase+ksrc(i) that contains it.
c
c  Input arguments:
c    - ns: integer
c        number of sources
c    - sources: real *8 (3,ns)
c        the sources
c    - ksrc: integer (ns)
c        level of each source below nbase
c    - nbase: integer
c        level of the sources with ksrc = 0
c    - nlevels: integer
c        number of levels
c    - nboxes: integer
c        number of boxes
c    - ltree: integer
c        length of itree
c    - itree: integer (ltree)
c        the tree, as in l3d_dmk_main
c    - iptr: integer (8)
c        pointers to the parts of itree
c    - centers: real *8 (3,nboxes)
c        centers of the boxes
c
c  Output arguments:
c    - itermse: integer (2,nboxes)
c        first and last position in the sorted order of the sources
c        that terminate in each box
c    - itermidx: integer (ns)
c        index of the source at each position of the sorted order
c    - ier: integer
c        error code: 0 on success, otherwise that of l3d_dmk_src_box
c
      implicit none
      integer ns,nbase,nlevels,nboxes,ltree,ier
      integer ksrc(ns),itree(ltree),iptr(8)
      integer itermse(2,nboxes),itermidx(ns)
      real *8 sources(3,ns),centers(3,nboxes)
      integer, allocatable :: nterm(:),ioff(:)
      integer i,ibox,pos

      ier = 0
      allocate(nterm(nboxes),ioff(nboxes))
      do ibox = 1,nboxes
         nterm(ibox) = 0
      enddo
      do i = 1,ns
         call l3d_dmk_src_box(sources(1,i),
     1      nbase+ksrc(i),nlevels,nboxes,ltree,itree,iptr,
     2      centers,ibox,ier)
         if (ier.ne.0) goto 900
         nterm(ibox) = nterm(ibox) + 1
      enddo

      pos = 1
      do ibox = 1,nboxes
         itermse(1,ibox) = pos
         itermse(2,ibox) = pos + nterm(ibox) - 1
         ioff(ibox) = pos
         pos = pos + nterm(ibox)
      enddo
      do i = 1,ns
         call l3d_dmk_src_box(sources(1,i),
     1      nbase+ksrc(i),nlevels,nboxes,ltree,itree,iptr,
     2      centers,ibox,ier)
         if (ier.ne.0) goto 900
         pos = ioff(ibox)
         itermidx(pos) = i
         ioff(ibox) = pos + 1
      enddo

 900  continue
      deallocate(nterm,ioff)
      return
      end
c
c
c
      subroutine l3d_dmk_src_box(x,lterm,nlevels,
     1   nboxes,ltree,itree,iptr,centers,ibox,ier)
c
c  The box of level lterm that contains the point x, found by
c  descending lterm levels from the root.
c
c  Input arguments:
c    - x: real *8 (3)
c        the point
c    - lterm: integer
c        level of the box
c    - nlevels: integer
c        number of levels
c    - nboxes: integer
c        number of boxes
c    - ltree: integer
c        length of itree
c    - itree: integer (ltree)
c        the tree, as in l3d_dmk_main
c    - iptr: integer (8)
c        pointers to the parts of itree
c    - centers: real *8 (3,nboxes)
c        centers of the boxes
c
c  Output arguments:
c    - ibox: integer
c        the box
c    - ier: integer
c        error code: 0 on success, 96 if lterm > nlevels, 97 if a box
c        above the level lterm has no children, 98 if a child is
c        missing
c
      implicit none
      integer lterm,nlevels,nboxes,ltree,ibox,ier
      integer itree(ltree),iptr(8)
      real *8 x(3),centers(3,nboxes)
      integer ilev,ich,nchild

      ier = 0
      ibox = 1
      if (lterm.gt.nlevels) then
         ier = 96
         return
      endif
      do ilev = 0,lterm-1
         nchild = itree(iptr(4)+ibox-1)
         if (nchild.le.0) then
            ier = 97
            return
         endif
         ich = 1
         if (x(1).ge.centers(1,ibox)) ich = ich + 1
         if (x(2).ge.centers(2,ibox)) ich = ich + 2
         if (x(3).ge.centers(3,ibox)) ich = ich + 4
         ibox = itree(iptr(5)+8*(ibox-1)+ich-1)
         if (ibox.le.0) then
            ier = 98
            return
         endif
      enddo

      return
      end
c
c
c
      subroutine l3d_dmk_tree_build(ns,sources,ksrc,
     1   nbase,nt,targ,icomplete,cen0,bs0,maxlev,nbmax,ltree,itree,
     2   iptr,centers,boxsize,nlevels,nboxes,ier)
c
c  Build the tree of the sources.  A box is refined while it contains a
c  source whose terminal level nbase+ksrc is deeper than the box;
c  targets do not refine boxes.  After the 2:1 level restriction at the
c  end, a target lies in a leaf at most one level coarser than any
c  terminal box next to it, so it receives the plane waves of every
c  level from the sources near it.  icomplete = 1 also refines every
c  colleague of a box refined for its sources.
c
c  Input arguments:
c    - ns: integer
c        number of sources
c    - sources: real *8 (3,ns)
c        the sources
c    - ksrc: integer (ns)
c        level of each source below nbase
c    - nbase: integer
c        level of the sources with ksrc = 0
c    - nt: integer
c        number of targets (not used)
c    - targ: real *8 (3,nt)
c        the targets (not used)
c    - icomplete: integer
c        1 to refine the colleagues of the boxes refined for their
c        sources
c    - cen0: real *8 (3)
c        center of the root box
c    - bs0: real *8
c        side of the root box
c    - maxlev: integer
c        largest level, nbase plus the largest ksrc
c    - nbmax: integer
c        largest number of boxes
c    - ltree: integer *8
c        length of itree, at least 2*(maxlev+1)+39*nbmax
c
c  Output arguments:
c    - itree: integer *8 (ltree)
c        the tree, as in l3d_dmk_main
c    - iptr: integer *8 (8)
c        pointers to the parts of itree
c    - centers: real *8 (3,nbmax)
c        centers of the boxes
c    - boxsize: real *8 (0:maxlev)
c        side of the boxes of each level
c    - nlevels: integer *8
c        number of levels
c    - nboxes: integer *8
c        number of boxes
c    - ier: integer *8
c        error code: 0 on success, 91 if ltree or nbmax is too small
c
      implicit none
      integer ns,nt,nbase,icomplete,maxlev,nbmax
      integer ksrc(ns)
      integer *8 ltree,itree(ltree),iptr(8),nlevels,nboxes,ier
      real *8 sources(3,ns),targ(3,nt),cen0(3),bs0
      real *8 centers(3,nbmax),boxsize(0:maxlev)
      integer *8, allocatable :: isrc(:),isrcse(:,:),irefine(:)
      integer *8, allocatable :: isrcref(:)
      integer *8 ns8,iper,nbloc,nbctr,ilev,ifirst,ilast
      integer *8 ibox,i,ii,is,nref,j,jbox

      ier = 0
      ns8 = int(ns,8)
      iper = 0
      iptr(1) = 1
      iptr(2) = 2*(maxlev+1) + 1
      iptr(3) = iptr(2) + nbmax
      iptr(4) = iptr(3) + nbmax
      iptr(5) = iptr(4) + nbmax
      iptr(6) = iptr(5) + 8_8*nbmax
      iptr(7) = iptr(6) + nbmax
      iptr(8) = iptr(7) + 27_8*nbmax
      if (iptr(8)-1.gt.ltree) then
         ier = 91
         return
      endif

      do ilev = 0,maxlev
         boxsize(ilev) = bs0/2.0d0**ilev
      enddo
      allocate(isrc(ns),isrcse(2,nbmax))
      do i = 1,ns
         isrc(i) = i
      enddo

      centers(1,1) = cen0(1)
      centers(2,1) = cen0(2)
      centers(3,1) = cen0(3)
      itree(1) = 1
      itree(2) = 1
      itree(iptr(2)) = 0
      itree(iptr(3)) = -1
      itree(iptr(4)) = 0
      do i = 1,8
         itree(iptr(5)+i-1) = -1
      enddo
      isrcse(1,1) = 1
      isrcse(2,1) = ns
      nbctr = 1
      nlevels = 0

      do ilev = 0,maxlev-1
         ifirst = itree(2*ilev+1)
         ilast = itree(2*ilev+2)
         nbloc = ilast - ifirst + 1
         allocate(irefine(nbloc),isrcref(nbloc))
         nref = 0
         do i = 1,nbloc
            ibox = ifirst + i - 1
            irefine(i) = 0
            do ii = isrcse(1,ibox),isrcse(2,ibox)
               is = isrc(ii)
               if (nbase+ksrc(is).gt.ilev) then
                  irefine(i) = 1
                  exit
               endif
            enddo
            isrcref(i) = irefine(i)
            nref = nref + irefine(i)
         enddo
c        neighbor completion: the colleagues of a box refined for its
c        sources are refined too, so that a target in a leaf receives
c        the plane waves of every level
         if (icomplete.eq.1 .and. nref.gt.0) then
c           drq_computecoll adds to the colleague counts
            do i = 1,nbctr
               itree(iptr(6)+i-1) = 0
            enddo
            call drq_computecoll(ilev,nbctr,itree(iptr(1)),
     1         boxsize,centers,itree(iptr(3)),itree(iptr(4)),
     2         itree(iptr(5)),iper,itree(iptr(6)),itree(iptr(7)))
            do i = 1,nbloc
               ibox = ifirst + i - 1
               if (isrcref(i).eq.1) then
                  do j = 1,itree(iptr(6)+ibox-1)
                     jbox = itree(iptr(7)+27*(ibox-1)+j-1)
                     irefine(jbox-ifirst+1) = 1
                  enddo
               endif
            enddo
            nref = 0
            do i = 1,nbloc
               nref = nref + irefine(i)
            enddo
         endif
         deallocate(isrcref)
         if (nref.eq.0) then
            deallocate(irefine)
            goto 1000
         endif
         if (nbctr+8*nref.gt.nbmax) then
            deallocate(irefine,isrc,isrcse)
            ier = 91
            return
         endif
         itree(2*(ilev+1)+1) = nbctr + 1
         call drq_tree_refine_boxes(irefine,int(nbmax,8),
     1      ifirst,nbloc,centers,boxsize(ilev+1),nbctr,ilev+1,
     2      itree(iptr(2)),itree(iptr(3)),itree(iptr(4)),
     3      itree(iptr(5)))
         do i = 1,nbloc
            ibox = ifirst + i - 1
            if (irefine(i).eq.1) then
               call drq_sort_pts_to_children(ibox,int(nbmax,8),
     1            centers,itree(iptr(5)),sources,ns8,isrc,isrcse)
            endif
         enddo
         itree(2*(ilev+1)+2) = nbctr
         nlevels = ilev + 1
         deallocate(irefine)
      enddo

 1000 continue
      nboxes = nbctr
      do i = 1,nboxes
         itree(iptr(6)+i-1) = 0
         do ii = 1,27
            itree(iptr(7)+27*(i-1)+ii-1) = -1
         enddo
      enddo
      call drq_computecoll(nlevels,nboxes,itree(iptr(1)),
     1   boxsize,centers,itree(iptr(3)),itree(iptr(4)),
     2   itree(iptr(5)),iper,itree(iptr(6)),itree(iptr(7)))

      if (nlevels.ge.2) then
         if (16*nboxes.gt.nbmax) then
            deallocate(isrc,isrcse)
            ier = 91
            return
         endif
         call drq_pts_tree_fix_lr(centers,nlevels,nboxes,
     1      boxsize,int(nbmax,8),int(maxlev,8),iper,itree(iptr(1)),
     2      itree(iptr(2)),itree(iptr(3)),itree(iptr(4)),
     3      itree(iptr(5)),itree(iptr(6)),itree(iptr(7)))
      endif

      deallocate(isrc,isrcse)
      return
      end
c
c
c
      subroutine l3d_dmk_tree_to_i4(nlevels,nboxes,
     1   ltree8,itree8,iptr8,centers8,boxsize8,ltree,itree,iptr,
     2   centers,boxsize)
c
c  Copy the integer *8 tree to the default-integer arrays of the DMK
c  routines.  The caller checks that nboxes and nlevels fit.
c
c  Input arguments:
c    - nlevels: integer
c        number of levels
c    - nboxes: integer
c        number of boxes
c    - ltree8: integer *8
c        length of itree8
c    - itree8: integer *8 (ltree8)
c        the tree, as in l3d_dmk_main
c    - iptr8: integer *8 (8)
c        pointers to the parts of itree8
c    - centers8: real *8 (3,nboxes)
c        centers of the boxes
c    - boxsize8: real *8 (0:nlevels)
c        side of the boxes of each level
c    - ltree: integer
c        length of itree, at least 2*(nlevels+1)+39*nboxes
c
c  Output arguments:
c    - itree: integer (ltree)
c        the tree
c    - iptr: integer (8)
c        pointers to the parts of itree
c    - centers: real *8 (3,nboxes)
c        centers of the boxes
c    - boxsize: real *8 (0:nlevels)
c        side of the boxes of each level
c
      implicit none
      integer nlevels,nboxes,ltree,iptr(8),itree(ltree)
      integer *8 ltree8,itree8(ltree8),iptr8(8)
      real *8 centers8(3,nboxes),boxsize8(0:nlevels)
      real *8 centers(3,nboxes),boxsize(0:nlevels)
      integer i,j,ilev

      iptr(1) = 1
      iptr(2) = 2*(nlevels+1) + 1
      iptr(3) = iptr(2) + nboxes
      iptr(4) = iptr(3) + nboxes
      iptr(5) = iptr(4) + nboxes
      iptr(6) = iptr(5) + 8*nboxes
      iptr(7) = iptr(6) + nboxes
      iptr(8) = iptr(7) + 27*nboxes

      do ilev = 0,nlevels
         itree(2*ilev+1) = int(itree8(2*ilev+1))
         itree(2*ilev+2) = int(itree8(2*ilev+2))
         boxsize(ilev) = boxsize8(ilev)
      enddo
      do i = 1,nboxes
         do j = 1,3
            centers(j,i) = centers8(j,i)
         enddo
         itree(iptr(2)+i-1) = int(itree8(iptr8(2)+i-1))
         itree(iptr(3)+i-1) = int(itree8(iptr8(3)+i-1))
         itree(iptr(4)+i-1) = int(itree8(iptr8(4)+i-1))
         do j = 1,8
            itree(iptr(5)+8*(i-1)+j-1) =
     1         int(itree8(iptr8(5)+8*(i-1)+j-1))
         enddo
         itree(iptr(6)+i-1) = int(itree8(iptr8(6)+i-1))
         do j = 1,27
            itree(iptr(7)+27*(i-1)+j-1) =
     1         int(itree8(iptr8(7)+27*(i-1)+j-1))
         enddo
      enddo

      return
      end
c
c
c
      subroutine l3d_dmk_order_eps(eps,beta,epsorder)
c
c  The tolerance for the tables of l3d_dmk_orders: the smaller of eps
c  and the tolerance 10**(-d) whose bandlimit (prolc180) is beta, with
c  d interpolated linearly between the bandlimits of 2 to 14 digits.
c  A bandlimit set above that of eps thus selects the orders of its
c  own tolerance.
c
c  Input arguments:
c    - eps: real *8
c        requested accuracy
c    - beta: real *8
c        bandlimit of the prolate window
c
c  Output arguments:
c    - epsorder: real *8
c        the tolerance for the tables
c
      implicit none
      real *8 eps,beta,epsorder
      real *8 cgrid(13),dgrid(13),epsbeta,dval,theta,log10v
      integer i

      log10v = dlog(10.0d0)
      do i = 1,13
         dgrid(i) = dble(i+1)
         epsbeta = dexp(-dgrid(i)*log10v)
         call prolc180(epsbeta,cgrid(i))
      enddo

      if (beta.le.cgrid(1)) then
         dval = dgrid(1)
      else if (beta.ge.cgrid(13)) then
         dval = dgrid(13)
      else
         dval = dgrid(13)
         do i = 1,12
            if (beta.ge.cgrid(i) .and. beta.le.cgrid(i+1)) then
               theta = (beta-cgrid(i))/(cgrid(i+1)-cgrid(i))
               dval = dgrid(i) + theta*(dgrid(i+1)-dgrid(i))
               goto 1000
            endif
         enddo
      endif

 1000 continue
      epsbeta = dexp(-dval*log10v)
      epsorder = eps
      if (epsbeta.lt.epsorder) epsorder = epsbeta

      return
      end
c
c
c
      subroutine l3d_dmk_orders(eps,ikernel,dim,
     1   ifdipole,npw,norder)
c
c  The number of plane waves and the polynomial order for the tolerance
c  eps, from tables measured against direct sums of the mollified
c  kernel for d = log10(1/eps) = 2, 3, ..., 15 digits, interpolated
c  linearly in d and rounded up (npw to an odd number); the values
c  of 2 and 15 digits are used outside this range.  Dipoles take
c  higher orders, since the expansion is differentiated.
c
c  Input arguments:
c    - eps: real *8
c        the tolerance
c    - ikernel: integer
c        kernel type (not used)
c    - dim: integer
c        dimension of the space (not used)
c    - ifdipole: integer
c        1 if the sources have dipoles
c
c  Output arguments:
c    - npw: integer
c        number of plane waves in each dimension
c    - norder: integer
c        order of the proxy charges and local expansions in each
c        dimension
c
      implicit none
      real *8 eps
      integer ikernel,dim,ifdipole,npw,norder
      integer ipw(14),iord(14),iseg,i0
      real *8 d,x0,x1,pwval,ordval,theta

      if (ifdipole.eq.1) then
         ipw(1) = 11
         ipw(2) = 15
         ipw(3) = 21
         ipw(4) = 25
         ipw(5) = 31
         ipw(6) = 35
         ipw(7) = 41
         ipw(8) = 45
         ipw(9) = 47
         ipw(10) = 51
         ipw(11) = 55
         ipw(12) = 61
         ipw(13) = 65
         ipw(14) = 65
         iord(1) = 7
         iord(2) = 10
         iord(3) = 14
         iord(4) = 18
         iord(5) = 20
         iord(6) = 24
         iord(7) = 26
         iord(8) = 29
         iord(9) = 32
         iord(10) = 37
         iord(11) = 42
         iord(12) = 46
         iord(13) = 50
         iord(14) = 50
      else
         ipw(1) = 9
         ipw(2) = 13
         ipw(3) = 19
         ipw(4) = 23
         ipw(5) = 27
         ipw(6) = 33
         ipw(7) = 39
         ipw(8) = 41
         ipw(9) = 45
         ipw(10) = 51
         ipw(11) = 53
         ipw(12) = 59
         ipw(13) = 63
         ipw(14) = 63
         iord(1) = 5
         iord(2) = 8
         iord(3) = 11
         iord(4) = 14
         iord(5) = 18
         iord(6) = 21
         iord(7) = 24
         iord(8) = 26
         iord(9) = 29
         iord(10) = 35
         iord(11) = 38
         iord(12) = 42
         iord(13) = 46
         iord(14) = 46
      endif

      d = dlog10(1.0d0/eps)
      if (d.le.2.0d0) then
         npw = ipw(1)
         norder = iord(1)
      else if (d.ge.15.0d0) then
         npw = ipw(14)
         norder = iord(14)
      else
         i0 = int(d)
         if (i0.lt.2) i0 = 2
         if (i0.gt.14) i0 = 14
         iseg = i0 - 1
         x0 = dble(i0)
         x1 = dble(i0+1)
         theta = (d-x0)/(x1-x0)
         pwval = dble(ipw(iseg))
     1      + theta*dble(ipw(iseg+1)-ipw(iseg))
         npw = int(pwval)
         if (dble(npw).lt.pwval) npw = npw + 1
         if (mod(npw,2).eq.0) npw = npw + 1
         ordval = dble(iord(iseg))
     1      + theta*dble(iord(iseg+1)-iord(iseg))
         norder = int(ordval)
         if (dble(norder).lt.ordval) norder = norder + 1
      endif

      return
      end
c
c
c
      subroutine pdmk_mpalloc(ndform,ndeval,dim,npw,nlevels,laddr,
     1    ifpwform,ifpweval,iaddr,lmptot)
c
c  Addresses in the array of plane-wave expansions (real *8 entries) of
c  the outgoing expansion of each box with ifpwform = 1 and of the
c  incoming expansion of each box with ifpweval = 1; the address is 1
c  for a box without the expansion.  Modified from pdmk_mpalloc of DMK
c  (src/pdmk/pdmk4.f), with a flag for each of the two expansions.
c
c  Input arguments:
c    - ndform: integer
c        number of densities of the outgoing expansions
c    - ndeval: integer
c        number of densities of the incoming expansions
c    - dim: integer
c        dimension of the space
c    - npw: integer
c        number of plane waves in each dimension
c    - nlevels: integer
c        number of levels
c    - laddr: integer (2,0:nlevels)
c        first and last box of each level
c    - ifpwform: integer (*)
c        1 if the box has an outgoing expansion
c    - ifpweval: integer (*)
c        1 if the box has an incoming expansion
c
c  Output arguments:
c    - iaddr: integer *8 (2,*)
c        addresses of the outgoing (1) and incoming (2) expansion of
c        each box
c    - lmptot: integer *8
c        length of the array of expansions
c
      implicit none
      integer dim
      integer nlevels,npw,ndform,ndeval
      integer laddr(2,0:nlevels),ifpwform(*),ifpweval(*)
      integer *8 iaddr(2,*)
      integer *8 lmptot,istart,nn,nn1,nn2
      integer ibox,i
c
      nn = npw**(dim-1)*((npw+1)/2)
c     the factor 2 is the (complex *16)/(real *8) ratio
      nn1 = nn*2*ndform
      nn2 = nn*2*ndeval

c     address 1 for the boxes without the expansion
      do i = 0,nlevels
         do ibox = laddr(1,i),laddr(2,i)
            iaddr(1,ibox) = 1
            iaddr(2,ibox) = 1
         enddo
      enddo

      istart = 1
      do i = 0,nlevels
         do ibox = laddr(1,i),laddr(2,i)
c          outgoing expansions
           if (ifpwform(ibox).eq.1) then
              iaddr(1,ibox) = istart
              istart = istart + nn1
           endif
         enddo
      enddo
c
      do i = 0,nlevels
         do ibox = laddr(1,i),laddr(2,i)
c          incoming expansions
           if (ifpweval(ibox).eq.1) then
              iaddr(2,ibox) = istart
              istart = istart + nn2
           endif
         enddo
      enddo

      lmptot = istart
      return
      end
c
c
c
      subroutine pdmk_coefspalloc(ndform,ndeval,dim,norder,nlevels,
     1    laddr,ifproxy,iflocal,iaddr,lmptot)
c
c  Addresses in the coefficient array of the proxy charges of each box
c  with ifproxy = 1 and of the local expansion of each box with
c  iflocal = 1; the address is 1 for a box without them.  Modified
c  from pdmk_coefspalloc of DMK (src/pdmk/pdmk4.f), with the flags
c  ifproxy and iflocal.
c
c  Input arguments:
c    - ndform: integer
c        number of densities of the proxy charges
c    - ndeval: integer
c        number of densities of the local expansions
c    - dim: integer
c        dimension of the space
c    - norder: integer
c        polynomial order in each dimension
c    - nlevels: integer
c        number of levels
c    - laddr: integer (2,0:nlevels)
c        first and last box of each level
c    - ifproxy: integer (*)
c        1 if the box keeps proxy charges
c    - iflocal: integer (*)
c        1 if the box keeps a local expansion
c
c  Output arguments:
c    - iaddr: integer *8 (2,*)
c        addresses of the proxy charges (1) and of the local expansion
c        (2) of each box
c    - lmptot: integer *8
c        length of the coefficient array
c
      implicit none
      integer dim
      integer nlevels,ndform,ndeval,norder
      integer *8 iaddr(2,*)
      integer laddr(2,0:nlevels), ifproxy(*),iflocal(*)
      integer *8 lmptot,istart,nn,nn1,nn2
      integer ibox,i
c
      istart = 1

      nn = norder**dim
      nn1 = nn*ndform
      nn2 = nn*ndeval
      do i = 0,nlevels
         do ibox = laddr(1,i),laddr(2,i)
            iaddr(1,ibox) = 1
            iaddr(2,ibox) = 1
         enddo
      enddo
      do i = 0,nlevels
         do ibox = laddr(1,i),laddr(2,i)
c     proxy charges
            if (ifproxy(ibox).eq.1) then
              iaddr(1,ibox) = istart
              istart = istart + nn1
            endif
         enddo
      enddo
c
      do i = 0,nlevels
         do ibox = laddr(1,i),laddr(2,i)
c     local expansions
            if (iflocal(ibox).eq.1) then
              iaddr(2,ibox) = istart
              istart = istart + nn2
            endif
         enddo
      enddo

      lmptot = istart

      return
      end
