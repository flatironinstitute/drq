c
c  This file contains the sorting of sources and targets into the
c  nside**3 boxes of a uniform grid on a cube.  The boxes are numbered
c  with x fastest, then y, then z.
c
c  Routines in this file:
c    - binsort3d: sort sources and targets into the boxes
c    - get_box3d: the box that contains a point
c
      subroutine binsort3d(srcpts,nsrc,targs,ntarg,
     1     ctr,boxsize,nside,ibox,iatadr,istart,icnt,
     2     iboxt,iatadrt,istartt,icntt)
c
c  Sort the sources and the targets into the nside**3 boxes of the
c  cube of side boxsize centered at ctr (get_box3d): the sources in box
c  i are iatadr(istart(i)),...,iatadr(istart(i)+icnt(i)-1), and the
c  targets in box i are given in the same way by iatadrt, istartt and
c  icntt.  A point outside the cube goes to the box nearest to it in
c  each coordinate.
c
c  Input arguments:
c    - srcpts: real *8 (3,nsrc)
c        sources
c    - nsrc: integer *8
c        number of sources
c    - targs: real *8 (3,ntarg)
c        targets
c    - ntarg: integer *8
c        number of targets
c    - ctr: real *8 (3)
c        center of the cube
c    - boxsize: real *8
c        side length of the cube
c    - nside: integer *8
c        number of boxes along each edge of the cube
c
c  Output arguments:
c    - ibox: integer *8 (nsrc)
c        box of each source
c    - iatadr: integer *8 (nsrc)
c        the sources, sorted by box
c    - istart: integer *8 (*)
c        istart(i) is the position in iatadr of the first source of
c        box i, i = 1,...,nside**3
c    - icnt: integer *8 (*)
c        icnt(i) is the number of sources in box i
c    - iboxt: integer *8 (ntarg)
c        box of each target
c    - iatadrt: integer *8 (ntarg)
c        the targets, sorted by box
c    - istartt: integer *8 (*)
c        istartt(i) is the position in iatadrt of the first target of
c        box i
c    - icntt: integer *8 (*)
c        icntt(i) is the number of targets in box i
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 nsrc,ntarg,nside
      integer *8 ibox(nsrc),iatadr(nsrc)
      integer *8 iboxt(ntarg),iatadrt(ntarg)
      integer *8 istart(*),icnt(*),istartt(*),icntt(*)
      real *8 srcpts(3,nsrc),targs(3,ntarg)
      real *8 ctr(3),boxsize
      integer *8 nboxes,i,ib,loc
      integer *8, allocatable :: iptr(:)

      nboxes = nside*nside*nside
      allocate(iptr(nboxes))

      do i = 1,nboxes
         icnt(i) = 0
         icntt(i) = 0
      enddo

      do i = 1,nsrc
         call get_box3d(srcpts(1,i),ctr,boxsize,nside,ib)
         ibox(i) = ib
         icnt(ib) = icnt(ib) + 1
      enddo

      do i = 1,ntarg
         call get_box3d(targs(1,i),ctr,boxsize,nside,ib)
         iboxt(i) = ib
         icntt(ib) = icntt(ib) + 1
      enddo

      istart(1) = 1
      istartt(1) = 1
      do i = 2,nboxes
         istart(i) = istart(i-1) + icnt(i-1)
         istartt(i) = istartt(i-1) + icntt(i-1)
      enddo

      do i = 1,nboxes
         iptr(i) = istart(i)
      enddo
      do i = 1,nsrc
         ib = ibox(i)
         loc = iptr(ib)
         iatadr(loc) = i
         iptr(ib) = loc + 1
      enddo

      do i = 1,nboxes
         iptr(i) = istartt(i)
      enddo
      do i = 1,ntarg
         ib = iboxt(i)
         loc = iptr(ib)
         iatadrt(loc) = i
         iptr(ib) = loc + 1
      enddo

      deallocate(iptr)
      return
      end

c
c
c
      subroutine get_box3d(pt,ctr,boxsize,nside,ibox)
c
c  The box ibox = ix + (iy-1)*nside + (iz-1)*nside**2 of the grid of
c  binsort3d that contains pt; an index outside 1,...,nside is moved
c  to the nearer of 1 and nside.
c
c  Input arguments:
c    - pt: real *8 (3)
c        point
c    - ctr: real *8 (3)
c        center of the cube
c    - boxsize: real *8
c        side length of the cube
c    - nside: integer *8
c        number of boxes along each edge of the cube
c
c  Output arguments:
c    - ibox: integer *8
c        box that contains pt
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 nside,ibox,ix,iy,iz
      real *8 pt(3),ctr(3),boxsize,xlo,ylo,zlo,tx,ty,tz

      xlo = ctr(1) - boxsize/2.0d0
      ylo = ctr(2) - boxsize/2.0d0
      zlo = ctr(3) - boxsize/2.0d0

      tx = (pt(1)-xlo)/boxsize
      ty = (pt(2)-ylo)/boxsize
      tz = (pt(3)-zlo)/boxsize

      ix = int(tx*nside) + 1
      iy = int(ty*nside) + 1
      iz = int(tz*nside) + 1

      if (ix.lt.1) ix = 1
      if (iy.lt.1) iy = 1
      if (iz.lt.1) iz = 1
      if (ix.gt.nside) ix = nside
      if (iy.gt.nside) iy = nside
      if (iz.gt.nside) iz = nside

      ibox = ix + (iy-1)*nside + (iz-1)*nside*nside
      return
      end
