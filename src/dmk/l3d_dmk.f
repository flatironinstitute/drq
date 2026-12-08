c
c  This file contains the evaluation by DMK of S^sm (the part of the
c  mollified part S^moll = S^sm + S^diff that DMK evaluates) on surface
c  data when every source has the same cutoff: the surface nodes with
c  their quadrature weights and densities become charges
c  and dipoles, and l3d_dmk_uniform_pts (dmk_core.f) evaluates their
c  mollified potentials at the targets.  The version in which each
c  source has its own cutoff is l3d_dmk_adaptive (dmk_core.f).
c
c  Routines in this file:
c    - l3d_dmk_uniform: mollified potentials of one pair of densities
c    - l3d_dmk_uniform_pair: mollified potentials of two pairs of
c        densities in one DMK evaluation
c
      subroutine l3d_dmk_uniform(delta,eps,ntarg,targs,itargid,
     1     npot,nsrc,srcvals,srcwts,slpden,dlpden,iker,pot,
     2     timeinfo,ier)
c
c  Add to pot the mollified potentials with the cutoff delta, without
c  the factor 1/(4 pi), at the targets,
c
c    pot(itargid(i)) += sum_j srcwts(j) [ slpden(j) Phi(r/delta)/r
c         - dlpden(j) n_j.(x_i-y_j) Theta(r/delta)/r**3 ],
c
c  with x_i = targs(:,i), y_j = srcvals(1:3,j), n_j = srcvals(10:12,j),
c  r = |x_i-y_j|, Phi the antiderivative of the prolate window phi, and
c  Theta(t) = Phi(t) - t phi(t).  The second term is minus the
c  derivative of the first along n_j at y_j.  The root box is the
c  smallest box of side delta*2**L that holds the sources and targets
c  with a small margin, so that the boxes with sources are refined to
c  the side delta, the plane waves carry the whole mollified kernel, and
c  DMK does no direct sum.  Targets with itargid(i) outside 1..npot are
c  skipped.  Requires the prolate window.
c
c  Input arguments:
c    - delta: real *8
c        the cutoff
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
c        error code: 0 on success, 4 if delta <= 0 or eps <= 0, 8 if
c        iker is not 1, 2 or 3, 12 if ntarg or nsrc is 2**31 or more,
c        16 if the window is not the prolate window, 18 if
c        eps < 1e-14, other values from l3d_dmk_uniform_pts
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 ntarg,npot,nsrc,iker,ier
      integer *8 itargid(ntarg)
      real *8 delta,eps,targs(3,ntarg),srcvals(12,nsrc)
      real *8 srcwts(nsrc),slpden(nsrc),dlpden(nsrc)
      real *8 pot(npot),timeinfo(10)
      real *8, allocatable :: sources(:,:),targ(:,:)
      real *8, allocatable :: charge(:,:),dipstr(:,:),rnormal(:,:)
      real *8, allocatable :: pottarg(:,:)
      real *8 rpars(10),cen0(3),bmin(3),bmax(3)
      real *8 span,bs0,margin
      integer nd4,dim4,ikernel4,ns4,nt4,nlevels4,ier4
      integer ifcharge4,ifdipole4

      ier = 0
      do i = 1,10
         timeinfo(i) = 0.0d0
      enddo
      if (delta.le.0.0d0 .or. eps.le.0.0d0) then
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
      margin = max(1.0d-10*max(1.0d0,span),1.0d-8*delta)
      span = span + 2.0d0*margin
      bs0 = delta
      nlevels4 = 0
 1000 continue
      if (bs0.le.span) then
         bs0 = 2.0d0*bs0
         nlevels4 = nlevels4 + 1
         goto 1000
      endif
      do k = 1,3
         cen0(k) = 0.5d0*(bmin(k)+bmax(k))
      enddo

      allocate(sources(3,nsrc),targ(3,ntarg))
      allocate(charge(1,max(1_8,nsrc)),dipstr(1,max(1_8,nsrc)))
      allocate(rnormal(3,max(1_8,nsrc)),pottarg(1,ntarg))

c     charges w*slpden; dipoles -w*dlpden along the normals give -D
      do j = 1,nsrc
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
      ns4 = int(nsrc)
      nt4 = int(ntarg)
      ifcharge4 = 0
      if (iker.ne.2) ifcharge4 = 1
      ifdipole4 = 0
      if (iker.ne.1) ifdipole4 = 1
      do i = 1,10
         rpars(i) = 0.0d0
      enddo

      call l3d_dmk_uniform_pts(nd4,dim4,eps,
     1   ikernel4,rpars,ns4,sources,ifcharge4,charge,
     2   ifdipole4,rnormal,dipstr,nt4,targ,cen0,bs0,
     3   nlevels4,delta,pottarg,timeinfo,ier4)
      if (ier4.ne.0) then
         ier = ier4
         goto 900
      endif

      do it = 1,ntarg
         i = itargid(it)
         if (i.ge.1 .and. i.le.npot) pot(i) = pot(i) + pottarg(1,it)
      enddo

 900  continue
      deallocate(sources,targ,charge,dipstr,rnormal,pottarg)
      return
      end
c
c
c
      subroutine l3d_dmk_uniform_pair(delta,eps,ntarg,
     1     targs,
     2     itargid,npot,nsrc,srcvals,srcwts,slpden1,dlpden1,
     3     slpden2,dlpden2,iker,pot1,pot2,timeinfo,ier)
c
c  l3d_dmk_uniform for two pairs of densities in one DMK evaluation:
c  pot1 is incremented by the mollified potentials of slpden1 and
c  dlpden1, and pot2 by those of slpden2 and dlpden2.
c
c  Input arguments:
c    - delta: real *8
c        the cutoff
c    - eps: real *8
c        requested accuracy, at least 1e-14
c    - ntarg: integer *8
c        number of targets
c    - targs: real *8 (3,ntarg)
c        the targets
c    - itargid: integer *8 (ntarg)
c        index in pot1 and pot2 of each target
c    - npot: integer *8
c        length of pot1 and pot2
c    - nsrc: integer *8
c        number of sources
c    - srcvals: real *8 (12,nsrc)
c        the sources in rows 1:3 and their unit normals in rows 10:12
c    - srcwts: real *8 (nsrc)
c        quadrature weights of the sources
c    - slpden1: real *8 (nsrc)
c        first single layer density
c    - dlpden1: real *8 (nsrc)
c        first double layer density
c    - slpden2: real *8 (nsrc)
c        second single layer density
c    - dlpden2: real *8 (nsrc)
c        second double layer density
c    - iker: integer *8
c        1 for the single layer potentials, 2 for the double layer
c        potentials, 3 for both
c
c  Input/output arguments:
c    - pot1: real *8 (npot)
c        incremented by the potentials of the first pair
c    - pot2: real *8 (npot)
c        incremented by the potentials of the second pair
c
c  Output arguments:
c    - timeinfo: real *8 (10)
c        times of the steps of DMK (see l3d_dmk_adaptive_pts)
c    - ier: integer *8
c        error code, as in l3d_dmk_uniform
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 ntarg,npot,nsrc,iker,ier
      integer *8 itargid(ntarg)
      real *8 delta,eps,targs(3,ntarg),srcvals(12,nsrc)
      real *8 srcwts(nsrc),slpden1(nsrc),dlpden1(nsrc)
      real *8 slpden2(nsrc),dlpden2(nsrc)
      real *8 pot1(npot),pot2(npot),timeinfo(10)
      real *8, allocatable :: sources(:,:),targ(:,:)
      real *8, allocatable :: charge(:,:),dipstr(:,:),rnormal(:,:)
      real *8, allocatable :: pottarg(:,:)
      real *8 rpars(10),cen0(3),bmin(3),bmax(3)
      real *8 span,bs0,margin
      integer nd4,dim4,ikernel4,ns4,nt4,nlevels4
      integer ifcharge4,ifdipole4,ier4

      ier = 0
      do i = 1,10
         timeinfo(i) = 0.0d0
      enddo
      if (delta.le.0.0d0 .or. eps.le.0.0d0) then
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
      margin = max(1.0d-10*max(1.0d0,span),1.0d-8*delta)
      span = span + 2.0d0*margin
      bs0 = delta
      nlevels4 = 0
 1000 continue
      if (bs0.le.span) then
         bs0 = 2.0d0*bs0
         nlevels4 = nlevels4 + 1
         goto 1000
      endif
      do k = 1,3
         cen0(k) = 0.5d0*(bmin(k)+bmax(k))
      enddo

      nd4 = 2
      dim4 = 3
      ikernel4 = 1
      ns4 = int(nsrc)
      nt4 = int(ntarg)
      ifcharge4 = 0
      if (iker.ne.2) ifcharge4 = 1
      ifdipole4 = 0
      if (iker.ne.1) ifdipole4 = 1
      do i = 1,10
         rpars(i) = 0.0d0
      enddo

      allocate(sources(3,nsrc),targ(3,ntarg))
      allocate(charge(nd4,max(1_8,nsrc)))
      allocate(dipstr(nd4,max(1_8,nsrc)))
      allocate(rnormal(3,max(1_8,nsrc)),pottarg(nd4,ntarg))

c     charges w*slpden; dipoles -w*dlpden along the normals give -D
      do j = 1,nsrc
         do k = 1,3
            sources(k,j) = srcvals(k,j)
            rnormal(k,j) = srcvals(9+k,j)
         enddo
         if (iker.ne.2) then
            charge(1,j) = slpden1(j)*srcwts(j)
            charge(2,j) = slpden2(j)*srcwts(j)
         else
            charge(1,j) = 0.0d0
            charge(2,j) = 0.0d0
         endif
         if (iker.ne.1) then
            dipstr(1,j) = -dlpden1(j)*srcwts(j)
            dipstr(2,j) = -dlpden2(j)*srcwts(j)
         else
            dipstr(1,j) = 0.0d0
            dipstr(2,j) = 0.0d0
         endif
      enddo
      do it = 1,ntarg
         do k = 1,3
            targ(k,it) = targs(k,it)
         enddo
         pottarg(1,it) = 0.0d0
         pottarg(2,it) = 0.0d0
      enddo

      call l3d_dmk_uniform_pts(nd4,dim4,eps,
     1   ikernel4,rpars,ns4,sources,ifcharge4,charge,
     2   ifdipole4,rnormal,dipstr,nt4,targ,cen0,bs0,
     3   nlevels4,delta,pottarg,timeinfo,ier4)
      ier = ier4
      if (ier.ne.0) goto 900

      do it = 1,ntarg
         i = itargid(it)
         if (i.ge.1 .and. i.le.npot) then
            pot1(i) = pot1(i) + pottarg(1,it)
            pot2(i) = pot2(i) + pottarg(2,it)
         endif
      enddo

 900  continue
      deallocate(sources,targ,charge,dipstr,rnormal,pottarg)
      return
      end
